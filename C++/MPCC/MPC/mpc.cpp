// Copyright 2019 Alexander Liniger

// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at

//     http://www.apache.org/licenses/LICENSE-2.0

// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
///////////////////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////////////////

#include "MPC/mpc.h"

#include <algorithm>
#include <cmath>
#include <iostream>

namespace mpcc {
MPC::MPC(int n_sqp, int n_reset, double sqp_mixing, double Ts,
         const PathToJson &path)
    : valid_initial_guess_(false),
      n_sqp_(n_sqp),
      sqp_mixing_(sqp_mixing),
      n_non_solves_(0),
      n_no_solves_sqp_(0),
      n_reset_(n_reset),
      merit_mu_(ls_options_.merit_mu_init),
      Ts_(Ts),
      model_(Model(Ts, path)),
      integrator_(Integrator(Ts, path)),
      cost_(Cost(path)),
      constraints_(Constraints(path)),
      track_(BoostSplines(path)),
      bounds_(BoundsParam(path.bounds_path), path),
      normalization_param_(NormalizationParam(path.normalization_path)),
      param_(Param(path.param_path)),
      solver_interface_(std::make_unique<HpipmInterface>()) {}

void MPC::setMPCProblem() {
  for (int i = 0; i <= N; i++) {
    setStage(initial_guess_[i].xk, initial_guess_[i].uk,
             initial_guess_[std::min(i + 1, N)].xk, i);
  }
}

void MPC::setStage(const State &xk, const Input &uk, const State &xk1,
                   const int time_step) {
  stages_[time_step].nx = NX;
  stages_[time_step].nu = NU;

  if (time_step == 0) {
    stages_[time_step].ng = 0;
    stages_[time_step].ns = 0;
  } else {
    stages_[time_step].ng = NPC;
    stages_[time_step].ns = NS;
  }

  State xk_nz = xk;
  xk_nz.vxNonZero(param_.vx_zero);
  State xk1_nz = xk1;
  xk1_nz.vxNonZero(param_.vx_zero);

  stages_[time_step].cost_mat =
      normalizeCost(cost_.getCost(track_, xk_nz, uk, time_step));
  stages_[time_step].lin_model =
      normalizeDynamics(model_.getLinModel(xk_nz, uk, xk1_nz));
  stages_[time_step].constrains_mat =
      normalizeCon(constraints_.getConstraints(track_, xk_nz, uk));

  stages_[time_step].l_bounds_x =
      normalization_param_.T_x_inv * bounds_.getBoundsLX(xk_nz);
  if (time_step == N) {
    double terminal_v_constraint = track_.getVelocity(xk_nz.s);
    stages_[time_step].u_bounds_x =
        normalization_param_.T_x_inv *
        (bounds_.addVeloUX(xk_nz, bounds_.getBoundsUX(xk_nz),
                           terminal_v_constraint));
  } else {
    stages_[time_step].u_bounds_x =
        normalization_param_.T_x_inv * bounds_.getBoundsUX(xk_nz);
  }
  stages_[time_step].l_bounds_u =
      normalization_param_.T_u_inv * bounds_.getBoundsLU(uk);
  stages_[time_step].u_bounds_u =
      normalization_param_.T_u_inv * bounds_.getBoundsUU(uk);
  stages_[time_step].l_bounds_s =
      normalization_param_.T_s_inv * bounds_.getBoundsLS();
  stages_[time_step].u_bounds_s =
      normalization_param_.T_s_inv * bounds_.getBoundsUS();
}

CostMatrix MPC::normalizeCost(const CostMatrix &cost_mat) {
  const Q_MPC Q =
      normalization_param_.T_x * cost_mat.Q * normalization_param_.T_x;
  const R_MPC R =
      normalization_param_.T_u * cost_mat.R * normalization_param_.T_u;
  const q_MPC q = normalization_param_.T_x * cost_mat.q;
  const r_MPC r = normalization_param_.T_u * cost_mat.r;
  const Z_MPC Z =
      normalization_param_.T_s * cost_mat.Z * normalization_param_.T_s;
  const z_MPC z = normalization_param_.T_s * cost_mat.z;
  return {Q, R, S_MPC::Zero(), q, r, Z, z};
}

LinModelMatrix MPC::normalizeDynamics(const LinModelMatrix &lin_model) {
  const A_MPC A =
      normalization_param_.T_x_inv * lin_model.A * normalization_param_.T_x;
  const B_MPC B =
      normalization_param_.T_x_inv * lin_model.B * normalization_param_.T_u;
  const g_MPC g = normalization_param_.T_x_inv * lin_model.g;
  return {A, B, g};
}

ConstrainsMatrix MPC::normalizeCon(const ConstrainsMatrix &con_mat) {
  const C_MPC C = con_mat.C * normalization_param_.T_x;
  const D_MPC D = con_mat.D * normalization_param_.T_u;
  const d_MPC dl = con_mat.dl;
  const d_MPC du = con_mat.du;
  return {C, D, dl, du};
}

std::array<OptVariables, N + 1> MPC::deNormalizeSolution(
    const std::array<OptVariables, N + 1> &solution) {
  std::array<OptVariables, N + 1> denormalized_solution;
  StateVector updated_x_vec;
  InputVector updated_u_vec;
  for (int i = 0; i <= N; i++) {
    updated_x_vec = normalization_param_.T_x * stateToVector(solution[i].xk);
    updated_u_vec = normalization_param_.T_u * inputToVector(solution[i].uk);

    denormalized_solution[i].xk = vectorToState(updated_x_vec);
    denormalized_solution[i].uk = vectorToInput(updated_u_vec);
  }
  return denormalized_solution;
}

void MPC::updateInitialGuess(const State &x0) {
  for (int i = 1; i <= N; i++) initial_guess_[i - 1] = initial_guess_[i];

  initial_guess_[0].xk = x0;

  initial_guess_[N].xk =
      integrator_.RK4(initial_guess_[N - 1].xk, initial_guess_[N - 1].uk, Ts_);
  initial_guess_[N].uk.setZero();

  unwrapInitialGuess();
}

void MPC::unwrapInitialGuess() {
  double L = track_.getLength();
  for (int i = 1; i <= N; i++) {
    if ((initial_guess_[i].xk.phi - initial_guess_[i - 1].xk.phi) < -PI) {
      initial_guess_[i].xk.phi += 2. * PI;
    }
    if ((initial_guess_[i].xk.phi - initial_guess_[i - 1].xk.phi) > PI) {
      initial_guess_[i].xk.phi -= 2. * PI;
    }

    if ((initial_guess_[i].xk.s - initial_guess_[i - 1].xk.s) > L / 2.) {
      initial_guess_[i].xk.s -= L;
    }
    if ((initial_guess_[i].xk.s - initial_guess_[i - 1].xk.s) < -L / 2.) {
      initial_guess_[i].xk.s += L;
    }
  }
}

void MPC::generateNewInitialGuess(const State &x0) {
  initial_guess_[0].xk = x0;
  initial_guess_[0].uk.setZero();

  for (int i = 1; i <= N; i++) {
    initial_guess_[i].xk.setZero();
    initial_guess_[i].uk.setZero();

    initial_guess_[i].xk.s =
        initial_guess_[i - 1].xk.s + Ts_ * param_.initial_velocity;
    Eigen::Vector2d track_pos_i = track_.getPostion(initial_guess_[i].xk.s);
    Eigen::Vector2d track_dpos_i = track_.getDerivative(initial_guess_[i].xk.s);
    initial_guess_[i].xk.X = track_pos_i(0);
    initial_guess_[i].xk.Y = track_pos_i(1);
    initial_guess_[i].xk.phi = atan2(track_dpos_i(1), track_dpos_i(0));
    initial_guess_[i].xk.vx = param_.initial_velocity;
    initial_guess_[i].xk.vs = param_.initial_velocity;
  }
  unwrapInitialGuess();
  valid_initial_guess_ = true;
}

std::array<OptVariables, N + 1> MPC::applyStep(
    const std::array<OptVariables, N + 1> &base,
    const std::array<OptVariables, N + 1> &delta, double alpha) const {
  std::array<OptVariables, N + 1> trial;
  for (int i = 0; i <= N; i++) {
    const StateVector x_vec =
        stateToVector(base[i].xk) + alpha * stateToVector(delta[i].xk);
    const InputVector u_vec =
        inputToVector(base[i].uk) + alpha * inputToVector(delta[i].uk);
    trial[i].xk = vectorToState(x_vec);
    trial[i].uk = vectorToInput(u_vec);
  }
  return trial;
}

void MPC::evalMeritTerms(const std::array<OptVariables, N + 1> &traj,
                         double *objective, double *dyn_defect,
                         double *con_violation) const {
  double obj = 0.0;
  double defect = 0.0;
  double con_viol = 0.0;

  for (int k = 0; k <= N; ++k) {
    State xk_nz = traj[k].xk;
    xk_nz.vxNonZero(param_.vx_zero);

    obj += cost_.evalStageCost(track_, xk_nz, traj[k].uk, k);

    if (k < N) {
      State xk1_nz = traj[k + 1].xk;
      xk1_nz.vxNonZero(param_.vx_zero);
      const StateVector f_next = model_.evalIntegrator(xk_nz, traj[k].uk);
      defect += (stateToVector(xk1_nz) - f_next).lpNorm<1>();
    }
    if (k > 0) {
      const d_MPC viol = constraints_.evalViolations(track_, xk_nz);
      obj += cost_.evalSoftConstraintCost(viol);
      con_viol += viol.lpNorm<1>();
    }
  }

  *objective = obj;
  *dyn_defect = defect;
  *con_violation = con_viol;
}

double MPC::computeDirectionalDerivative(
    const std::array<OptVariables, N + 1> &delta, double *quad_term) const {
  double grad_dot = 0.0;
  double quad = 0.0;
  for (int k = 0; k <= N; ++k) {
    const StateVector dx_norm =
        normalization_param_.T_x_inv * stateToVector(delta[k].xk);
    const InputVector du_norm =
        normalization_param_.T_u_inv * inputToVector(delta[k].uk);

    const auto &cm = stages_[k].cost_mat;
    grad_dot += cm.q.dot(dx_norm);
    quad += dx_norm.dot(cm.Q * dx_norm);
    if (k < N) {
      grad_dot += cm.r.dot(du_norm);
      quad += du_norm.dot(cm.R * du_norm);
    }
    if (k > 0 && stages_[k].ng > 0) {
      // Include the QP-predicted change in soft-constraint penalty so that
      // steps reducing track/tire violations are recognized as descent.
      const auto &con = stages_[k].constrains_mat;
      const d_MPC viol_0 = con.dl.cwiseMax(-con.du).cwiseMax(0.0);
      const d_MPC c_dx = con.C * dx_norm;
      const d_MPC viol_lin =
          (con.dl - c_dx).cwiseMax(c_dx - con.du).cwiseMax(0.0);
      grad_dot += cost_.evalSoftConstraintCost(viol_lin) -
                  cost_.evalSoftConstraintCost(viol_0);
    }
  }
  if (quad_term != nullptr) {
    *quad_term = quad;
  }
  return grad_dot;
}

std::array<OptVariables, N + 1> MPC::sqpSolutionUpdate(
    const std::array<OptVariables, N + 1> &last_solution,
    const std::array<OptVariables, N + 1> &delta_solution, double *alpha_out,
    double *merit_out, double *defect_out) {
  if (!ls_options_.enabled) {
    if (alpha_out != nullptr) *alpha_out = sqp_mixing_;
    if (merit_out != nullptr) *merit_out = 0.0;
    if (defect_out != nullptr) *defect_out = 0.0;
    return applyStep(last_solution, delta_solution, sqp_mixing_);
  }

  double obj_0 = 0.0;
  double defect_0 = 0.0;
  double viol_0 = 0.0;
  evalMeritTerms(last_solution, &obj_0, &defect_0, &viol_0);

  double quad_term = 0.0;
  const double grad_dot =
      computeDirectionalDerivative(delta_solution, &quad_term);

  // Adapt L1 merit penalty parameter mu on the hard dynamics equality defect
  // (Nocedal & Wright, Eq. 18.36). Soft constraints are already included in
  // obj_0 via their exact quadratic+linear penalty weights.
  if (defect_0 > 1e-6) {
    const double mu_req =
        (grad_dot + 0.5 * std::max(quad_term, 0.0)) /
        ((1.0 - ls_options_.merit_rho) * defect_0);
    if (mu_req > merit_mu_) {
      merit_mu_ = std::min(mu_req * 1.1, ls_options_.merit_mu_max);
    }
  }

  const double phi_0 = obj_0 + merit_mu_ * defect_0;
  const double dir_deriv = grad_dot - merit_mu_ * defect_0;

  // Backtracking line search starting from full step alpha = 1.0 with
  // Maratos-safe filter acceptance (prevents rejecting good Newton steps on
  // curved tracks when small O(alpha^2) dynamics curvature occurs).
  double alpha = 1.0;
  double best_alpha = alpha;
  double best_phi = std::numeric_limits<double>::infinity();
  double best_defect = defect_0;
  std::array<OptVariables, N + 1> best_trial =
      applyStep(last_solution, delta_solution, alpha);

  for (int ls = 0; ls < ls_options_.max_iter; ++ls) {
    std::array<OptVariables, N + 1> trial =
        (ls == 0) ? best_trial
                  : applyStep(last_solution, delta_solution, alpha);
    double obj_t = 0.0;
    double defect_t = 0.0;
    double viol_t = 0.0;
    evalMeritTerms(trial, &obj_t, &defect_t, &viol_t);
    const double phi_t = obj_t + merit_mu_ * defect_t;

    if (phi_t < best_phi) {
      best_phi = phi_t;
      best_alpha = alpha;
      best_defect = defect_t;
      best_trial = trial;
    }

    const bool armijo_ok =
        (dir_deriv < 0.0 &&
         phi_t <= phi_0 + ls_options_.armijo_eta * alpha * dir_deriv);
    const bool filter_obj_ok =
        (obj_t < obj_0 &&
         defect_t <= std::max(defect_0 * 1.15, ls_options_.filter_defect_tol));
    const bool filter_feas_ok =
        (defect_0 > ls_options_.filter_defect_tol &&
         defect_t <= 0.9 * defect_0);

    if (armijo_ok || filter_obj_ok || filter_feas_ok) {
      if (alpha_out != nullptr) *alpha_out = alpha;
      if (merit_out != nullptr) *merit_out = phi_t;
      if (defect_out != nullptr) *defect_out = defect_t;
      return trial;
    }

    const double next_alpha = alpha * ls_options_.backtrack_factor;
    if (next_alpha < ls_options_.alpha_min) {
      break;
    }
    alpha = next_alpha;
  }

  if (alpha_out != nullptr) *alpha_out = best_alpha;
  if (merit_out != nullptr) *merit_out = best_phi;
  if (defect_out != nullptr) *defect_out = best_defect;
  return best_trial;
}

MPCReturn MPC::runMPC(const State &x0) {
  auto t1 = std::chrono::high_resolution_clock::now();
  int solver_status = -1;
  int total_qp_iters = 0;
  double max_slack = 0.0;
  double last_alpha = sqp_mixing_;
  double last_merit = 0.0;
  double last_defect = 0.0;

  State x_mpc = x0;
  x_mpc.unwrap(track_.getLength());
  if (valid_initial_guess_)
    updateInitialGuess(x_mpc);
  else
    generateNewInitialGuess(x_mpc);

  n_no_solves_sqp_ = 0;
  merit_mu_ = ls_options_.merit_mu_init;
  for (int i = 0; i < n_sqp_; i++) {
    setMPCProblem();
    State x0_normalized;
    x0_normalized.setZero();
    SolverStats stats;
    optimal_solution_ = solver_interface_->solveMPC(&stages_, x0_normalized,
                                                    &solver_status, &stats);
    total_qp_iters += stats.iter;
    max_slack = std::max(max_slack, stats.max_slack);
    optimal_solution_ = deNormalizeSolution(optimal_solution_);
    if (solver_status != 0) n_no_solves_sqp_++;
    if (solver_status <= 1) {
      initial_guess_ = sqpSolutionUpdate(initial_guess_, optimal_solution_,
                                         &last_alpha, &last_merit,
                                         &last_defect);
    }
  }

  const int max_error = std::max(n_sqp_ - 1, 1);
  if (n_no_solves_sqp_ >= max_error)
    n_non_solves_++;
  else
    n_non_solves_ = 0;

  if (n_non_solves_ >= n_reset_) {
    valid_initial_guess_ = false;
    n_non_solves_ = 0;
  }

  auto t2 = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> time_span =
      std::chrono::duration_cast<std::chrono::duration<double>>(t2 - t1);
  double time_nmpc = time_span.count();

  return {initial_guess_[0].uk,
          initial_guess_,
          time_nmpc,
          solver_status,
          total_qp_iters,
          max_slack,
          last_alpha,
          last_merit,
          last_defect};
}

void MPC::setTrack(const TrackFull &track) {
  track_.genSplines(track);
}

}  // namespace mpcc
