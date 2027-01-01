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

#include "Cost/cost.h"

#include <algorithm>
#include <cmath>
#include <iostream>
namespace mpcc {
Cost::Cost(const PathToJson &path)
    : cost_param_(CostParam(path.cost_path)), param_(Param(path.param_path)) {}

TrackPoint Cost::getRefPoint(const BoostSplines &track, const State &x) const {
  // compute all the geometry information of the track at a given arc length
  const double s = x.s;

  // X-Y postion of the reference at s
  const Eigen::Vector2d pos_ref = track.getPostion(s);
  const double x_ref = pos_ref(0);
  const double y_ref = pos_ref(1);
  // reference path derivatives
  const Eigen::Vector2d dpos_ref = track.getDerivative(s);
  const double dx_ref = dpos_ref(0);
  const double dy_ref = dpos_ref(1);
  // angle of the reference path
  const double theta_ref = atan2(dy_ref, dx_ref);
  // second order derivatives
  Eigen::Vector2d ddpos_ref = track.getSecondDerivative(s);
  const double ddx_ref = ddpos_ref(0);
  const double ddy_ref = ddpos_ref(1);
  // curvature
  double dtheta_ref_nom = (dx_ref * ddy_ref - dy_ref * ddx_ref);
  double dtheta_ref_denom = (dx_ref * dx_ref + dy_ref * dy_ref);
  if (std::fabs(dtheta_ref_nom) < 1e-7) dtheta_ref_nom = 0;
  if (std::fabs(dtheta_ref_denom) < 1e-7) dtheta_ref_denom = 1e-7;
  double dtheta_ref = dtheta_ref_nom / dtheta_ref_denom;

  return {x_ref, y_ref, dx_ref, dy_ref, theta_ref, dtheta_ref};
}

ErrorInfo Cost::getErrorInfo(const BoostSplines &track, const State &x) const {
  // compute error between reference and X-Y position of the car
  const double X = x.X;
  const double Y = x.Y;
  const TrackPoint track_point = getRefPoint(track, x);
  // contouring  error
  Eigen::Matrix<double, 1, 2> contouring_error;
  contouring_error(0) =
      -std::sin(track_point.theta_ref) * (track_point.x_ref - X) +
      std::cos(track_point.theta_ref) * (track_point.y_ref - Y);
  // lag error
  contouring_error(1) =
      std::cos(track_point.theta_ref) * (track_point.x_ref - X) +
      std::sin(track_point.theta_ref) * (track_point.y_ref - Y);
  // partial derivatives of the lag and contouring error with respect to s
  const double dContouringError =
      -track_point.dtheta_ref * std::cos(track_point.theta_ref) *
          (track_point.x_ref - X) -
      track_point.dtheta_ref * std::sin(track_point.theta_ref) *
          (track_point.y_ref - Y) -
      track_point.dx_ref * std::sin(track_point.theta_ref) +
      track_point.dy_ref * std::cos(track_point.theta_ref);
  const double dLagError =
      -track_point.dtheta_ref * std::sin(track_point.theta_ref) *
          (track_point.x_ref - X) +
      track_point.dtheta_ref * std::cos(track_point.theta_ref) *
          (track_point.y_ref - Y) +
      track_point.dx_ref * std::cos(track_point.theta_ref) +
      track_point.dy_ref * std::sin(track_point.theta_ref);

  Eigen::Matrix<double, 2, NX> d_contouring_error =
      Eigen::Matrix<double, 2, NX>::Zero();
  // compute all remaining partial derivatives and store the in dError
  d_contouring_error(0, si_index.X) = std::sin(track_point.theta_ref);
  d_contouring_error(0, si_index.Y) = -std::cos(track_point.theta_ref);
  d_contouring_error(0, si_index.s) = dContouringError;

  d_contouring_error(1, si_index.X) = -std::cos(track_point.theta_ref);
  d_contouring_error(1, si_index.Y) = -std::sin(track_point.theta_ref);
  d_contouring_error(1, si_index.s) = dLagError;

  return {contouring_error, d_contouring_error};
}

CostMatrix Cost::getBetaCost(const State &x) const {
  const double vx = std::max(x.vx, param_.vx_zero);
  const double vy = x.vy;
  const double v_sq = vx * vx + vy * vy;
  // jacobian of beta
  Eigen::Matrix<double, 1, NX> d_beta = Eigen::Matrix<double, 1, NX>::Zero();
  d_beta(si_index.vx) = -vy / v_sq;
  d_beta(si_index.vy) = vx / v_sq;
  const double beta = std::atan(vy / vx);
  // Gauss-Newton expansion directly in delta-state dx:
  // q_beta * (beta + d_beta * dx)^2
  const Q_MPC Q_beta = 2.0 * cost_param_.q_beta * d_beta.transpose() * d_beta;
  const q_MPC q_beta = 2.0 * cost_param_.q_beta * beta * d_beta.transpose();

  return {Q_beta,        R_MPC::Zero(), S_MPC::Zero(), q_beta,
          r_MPC::Zero(), Z_MPC::Zero(), z_MPC::Zero()};
}

CostMatrix Cost::getBetaKinCost(const State &x) const {
  const double rel_center = param_.lr / (param_.lf + param_.lr);
  const double vx = std::max(x.vx, param_.vx_zero);
  const double vy = x.vy;
  const double v_sq = vx * vx + vy * vy;

  const double delta = x.delta;
  // jacobian of (beta_kin - beta)
  Eigen::Matrix<double, 1, NX> d_beta = Eigen::Matrix<double, 1, NX>::Zero();
  d_beta(si_index.vx) = vy / v_sq;
  d_beta(si_index.vy) = -vx / v_sq;

  d_beta(si_index.delta) =
      (rel_center * (1.0 / std::cos(delta)) * (1.0 / std::cos(delta))) /
      (rel_center * rel_center * std::tan(delta) * std::tan(delta) + 1.0);
  const double beta_err =
      std::atan(std::tan(delta) * rel_center) - std::atan(vy / vx);
  const Q_MPC Q_beta = 2.0 * cost_param_.q_beta * d_beta.transpose() * d_beta;
  const q_MPC q_beta = 2.0 * cost_param_.q_beta * beta_err * d_beta.transpose();

  return {Q_beta,        R_MPC::Zero(), S_MPC::Zero(), q_beta,
          r_MPC::Zero(), Z_MPC::Zero(), z_MPC::Zero()};
}

CostMatrix Cost::getAlphaRearCost(const State &x) const {
  if (cost_param_.q_alpha_r <= 0.0) {
    return {Q_MPC::Zero(), R_MPC::Zero(), S_MPC::Zero(), q_MPC::Zero(),
            r_MPC::Zero(), Z_MPC::Zero(), z_MPC::Zero()};
  }
  const double vx = std::max(x.vx, param_.vx_zero);
  const double u_r = x.vy - x.r * param_.lr;
  const double denom = vx * vx + u_r * u_r;

  Eigen::Matrix<double, 1, NX> d_alpha_r = Eigen::Matrix<double, 1, NX>::Zero();
  d_alpha_r(si_index.vx) = -u_r / denom;
  d_alpha_r(si_index.vy) = vx / denom;
  d_alpha_r(si_index.r) = -param_.lr * vx / denom;

  const double alpha_r = std::atan(u_r / vx);
  const Q_MPC Q_alpha =
      2.0 * cost_param_.q_alpha_r * d_alpha_r.transpose() * d_alpha_r;
  const q_MPC q_alpha =
      2.0 * cost_param_.q_alpha_r * alpha_r * d_alpha_r.transpose();

  return {Q_alpha,       R_MPC::Zero(), S_MPC::Zero(), q_alpha,
          r_MPC::Zero(), Z_MPC::Zero(), z_MPC::Zero()};
}

CostMatrix Cost::getThrottleBrakeCost(const State &x) const {
  // Linearized complementarity penalty for r_DB * D * B around (x.D, x.B):
  // keeps Q strictly PSD while penalizing simultaneous throttle and brake.
  q_MPC q_db = q_MPC::Zero();
  if (cost_param_.r_DB > 0.0) {
    q_db(si_index.D) = cost_param_.r_DB * std::max(x.B, 0.0);
    q_db(si_index.B) = cost_param_.r_DB * std::max(x.D, 0.0);
  }
  return {Q_MPC::Zero(), R_MPC::Zero(), S_MPC::Zero(), q_db,
          r_MPC::Zero(), Z_MPC::Zero(), z_MPC::Zero()};
}

CostMatrix Cost::getContouringCost(const BoostSplines &track, const State &x,
                                   const int k) const {
  // Compute contouring/lag error, yaw-rate regularization, and progress reward
  // directly in delta-state coordinates dx.
  const ErrorInfo error_info = getErrorInfo(track, x);
  const double q_c_k =
      k < N ? cost_param_.q_c : cost_param_.q_c_N_mult * cost_param_.q_c;
  const double q_l_k = cost_param_.q_l;
  const double q_r_k =
      k < N ? cost_param_.q_r : cost_param_.q_r_N_mult * cost_param_.q_r;

  const Eigen::Matrix<double, 1, NX> d_contouring_error =
      error_info.d_error.row(0);
  const Eigen::Matrix<double, 1, NX> d_lag_error = error_info.d_error.row(1);

  Q_MPC Q_contouring_cost =
      q_c_k * d_contouring_error.transpose() * d_contouring_error +
      q_l_k * d_lag_error.transpose() * d_lag_error;
  Q_contouring_cost(si_index.r, si_index.r) += q_r_k;
  Q_contouring_cost *= 2.0;

  q_MPC q_contouring_cost =
      2.0 * q_c_k * error_info.error(0) * d_contouring_error.transpose() +
      2.0 * q_l_k * error_info.error(1) * d_lag_error.transpose();
  q_contouring_cost(si_index.r) += 2.0 * q_r_k * x.r;
  // progress maximization part
  q_contouring_cost(si_index.vs) = -cost_param_.q_vs;

  // solver interface expects 0.5 dx^T Q dx + q^T dx
  return {Q_contouring_cost, R_MPC::Zero(), S_MPC::Zero(), q_contouring_cost,
          r_MPC::Zero(),     Z_MPC::Zero(), z_MPC::Zero()};
}

CostMatrix Cost::getHeadingCost(const BoostSplines &track, const State &x,
                                int k) const {
  // get heading of the track
  const Eigen::Vector2d dpos_ref = track.getDerivative(x.s);
  const double dx_ref = dpos_ref(0);
  const double dy_ref = dpos_ref(1);
  // angle of the reference path
  double theta_ref = atan2(dy_ref, dx_ref);
  theta_ref += 2.0 * PI * std::round((x.phi - theta_ref) / (2.0 * PI));

  const double q_mu =
      k < N ? cost_param_.q_mu : cost_param_.q_mu_N_mult * cost_param_.q_mu;

  Q_MPC Q_heading_cost = Q_MPC::Zero();
  Q_heading_cost(si_index.phi, si_index.phi) = 2.0 * q_mu;
  q_MPC q_heading_cost = q_MPC::Zero();
  q_heading_cost(si_index.phi) = 2.0 * q_mu * (x.phi - theta_ref);

  return {Q_heading_cost, R_MPC::Zero(), S_MPC::Zero(), q_heading_cost,
          r_MPC::Zero(),  Z_MPC::Zero(), z_MPC::Zero()};
}

CostMatrix Cost::getInputCost(const State &x, const Input &u) const {
  // input cost and rate of change of real inputs, directly in (dx, du)
  Q_MPC Q_input_cost = Q_MPC::Zero();
  R_MPC R_input_cost = R_MPC::Zero();
  q_MPC q_input_cost = q_MPC::Zero();
  r_MPC r_input_cost = r_MPC::Zero();

  Q_input_cost(si_index.D, si_index.D) = 2.0 * cost_param_.r_D;
  Q_input_cost(si_index.B, si_index.B) = 2.0 * cost_param_.r_B;
  Q_input_cost(si_index.delta, si_index.delta) = 2.0 * cost_param_.r_delta;
  Q_input_cost(si_index.vs, si_index.vs) = 2.0 * cost_param_.r_vs;

  q_input_cost(si_index.D) = 2.0 * cost_param_.r_D * x.D;
  q_input_cost(si_index.B) = 2.0 * cost_param_.r_B * x.B;
  q_input_cost(si_index.delta) = 2.0 * cost_param_.r_delta * x.delta;
  q_input_cost(si_index.vs) = 2.0 * cost_param_.r_vs * x.vs;

  R_input_cost(si_index.dD, si_index.dD) = 2.0 * cost_param_.r_dD;
  R_input_cost(si_index.dB, si_index.dB) = 2.0 * cost_param_.r_dB;
  R_input_cost(si_index.dDelta, si_index.dDelta) = 2.0 * cost_param_.r_dDelta;
  R_input_cost(si_index.dVs, si_index.dVs) = 2.0 * cost_param_.r_dVs;

  r_input_cost(si_index.dD) = 2.0 * cost_param_.r_dD * u.dD;
  r_input_cost(si_index.dB) = 2.0 * cost_param_.r_dB * u.dB;
  r_input_cost(si_index.dDelta) = 2.0 * cost_param_.r_dDelta * u.dDelta;
  r_input_cost(si_index.dVs) = 2.0 * cost_param_.r_dVs * u.dVs;

  return {Q_input_cost, R_input_cost,  S_MPC::Zero(), q_input_cost,
          r_input_cost, Z_MPC::Zero(), z_MPC::Zero()};
}

CostMatrix Cost::getSoftConstraintCost() const {
  // input cost and rate of chagen of real inputs
  Z_MPC Z_cost = Z_MPC::Identity();
  z_MPC z_cost = z_MPC::Ones();
  // cost of "real" inputs
  Z_cost(si_index.con_track, si_index.con_track) = cost_param_.sc_quad_track;
  Z_cost(si_index.con_tire_r, si_index.con_tire_r) = cost_param_.sc_quad_tire_r;
  Z_cost(si_index.con_tire_f, si_index.con_tire_f) = cost_param_.sc_quad_tire_f;

  z_cost(si_index.con_track) = cost_param_.sc_lin_track;
  z_cost(si_index.con_tire_r) = cost_param_.sc_lin_tire_r;
  z_cost(si_index.con_tire_f) = cost_param_.sc_lin_tire_f;

  return {Q_MPC::Zero(), R_MPC::Zero(), S_MPC::Zero(), q_MPC::Zero(),
          r_MPC::Zero(), Z_cost,        z_cost};
}

CostMatrix Cost::getCost(const BoostSplines &track, const State &x,
                         const Input &u, const int k) const {
  // Generate quadratic cost function directly in delta-state (dx, du)
  const CostMatrix contouring_cost = getContouringCost(track, x, k);
  const CostMatrix heading_cost = getHeadingCost(track, x, k);
  const CostMatrix input_cost = getInputCost(x, u);
  const CostMatrix db_cost = getThrottleBrakeCost(x);
  CostMatrix beta_cost;
  if (cost_param_.beta_kin_cost == 1)
    beta_cost = getBetaKinCost(x);
  else
    beta_cost = getBetaCost(x);
  const CostMatrix alpha_r_cost = getAlphaRearCost(x);
  const CostMatrix soft_con_cost = getSoftConstraintCost();

  const Q_MPC Q_not_sym = contouring_cost.Q + heading_cost.Q + input_cost.Q +
                          beta_cost.Q + alpha_r_cost.Q;
  const Q_MPC Q =
      0.5 * (Q_not_sym.transpose() + Q_not_sym) + 1e-9 * Q_MPC::Identity();
  const R_MPC R =
      contouring_cost.R + heading_cost.R + input_cost.R + beta_cost.R;
  const q_MPC q = contouring_cost.q + heading_cost.q + input_cost.q +
                  db_cost.q + beta_cost.q + alpha_r_cost.q;
  const r_MPC r =
      contouring_cost.r + heading_cost.r + input_cost.r + beta_cost.r;
  const Z_MPC Z = 2.0 * soft_con_cost.Z;
  const z_MPC z = soft_con_cost.z;

  return {Q, R, S_MPC::Zero(), q, r, Z, z};
}

double Cost::evalStageCost(const BoostSplines &track, const State &x,
                           const Input &u, const int k) const {
  const TrackPoint tp = getRefPoint(track, x);
  const double e_c =
      -std::sin(tp.theta_ref) * (tp.x_ref - x.X) +
      std::cos(tp.theta_ref) * (tp.y_ref - x.Y);
  const double e_l =
      std::cos(tp.theta_ref) * (tp.x_ref - x.X) +
      std::sin(tp.theta_ref) * (tp.y_ref - x.Y);

  const double q_c_k =
      k < N ? cost_param_.q_c : cost_param_.q_c_N_mult * cost_param_.q_c;
  const double q_r_k =
      k < N ? cost_param_.q_r : cost_param_.q_r_N_mult * cost_param_.q_r;
  const double q_mu_k =
      k < N ? cost_param_.q_mu : cost_param_.q_mu_N_mult * cost_param_.q_mu;

  double theta_ref = tp.theta_ref;
  theta_ref += 2.0 * PI * std::round((x.phi - theta_ref) / (2.0 * PI));
  const double mu = x.phi - theta_ref;

  double cost = q_c_k * e_c * e_c + cost_param_.q_l * e_l * e_l +
                q_r_k * x.r * x.r - cost_param_.q_vs * x.vs +
                q_mu_k * mu * mu;

  // Real actuator state regularization & throttle-brake complementarity
  cost += cost_param_.r_D * x.D * x.D + cost_param_.r_B * x.B * x.B +
          cost_param_.r_delta * x.delta * x.delta +
          cost_param_.r_vs * x.vs * x.vs;
  if (cost_param_.r_DB > 0.0) {
    cost += cost_param_.r_DB * std::max(x.D, 0.0) * std::max(x.B, 0.0);
  }

  // Control rate regularization (only for k < N)
  if (k < N) {
    cost += cost_param_.r_dD * u.dD * u.dD + cost_param_.r_dB * u.dB * u.dB +
            cost_param_.r_dDelta * u.dDelta * u.dDelta +
            cost_param_.r_dVs * u.dVs * u.dVs;
  }

  // Slip-angle costs
  const double vx = std::max(x.vx, param_.vx_zero);
  if (cost_param_.q_beta > 0.0) {
    const double beta = std::atan(x.vy / vx);
    if (cost_param_.beta_kin_cost == 1) {
      const double rel_center = param_.lr / (param_.lf + param_.lr);
      const double beta_err =
          std::atan(std::tan(x.delta) * rel_center) - beta;
      cost += cost_param_.q_beta * beta_err * beta_err;
    } else {
      cost += cost_param_.q_beta * beta * beta;
    }
  }
  if (cost_param_.q_alpha_r > 0.0) {
    const double alpha_r = std::atan((x.vy - x.r * param_.lr) / vx);
    cost += cost_param_.q_alpha_r * alpha_r * alpha_r;
  }

  return cost;
}

double Cost::evalSoftConstraintCost(const d_MPC &violations) const {
  const double vt = violations(si_index.con_track);
  const double vf = violations(si_index.con_tire_f);
  const double vr = violations(si_index.con_tire_r);
  return cost_param_.sc_quad_track * vt * vt + cost_param_.sc_lin_track * vt +
         cost_param_.sc_quad_tire_f * vf * vf + cost_param_.sc_lin_tire_f * vf +
         cost_param_.sc_quad_tire_r * vr * vr + cost_param_.sc_lin_tire_r * vr;
}
}  // namespace mpcc
