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

#ifndef MPCC_MPC_H
#define MPCC_MPC_H

#include <array>
#include <chrono>  // NOLINT(build/c++11)
#include <ctime>
#include <memory>

#include "Config/config.h"
#include "Config/params.h"
#include "Config/types.h"
#include "Constraints/bounds.h"
#include "Constraints/constraints.h"
#include "Cost/cost.h"
#include "Interfaces/hpipm_interface.h"
#include "Interfaces/solver_interface.h"
#include "Model/integrator.h"
#include "Model/model.h"
#include "Spline/boost_splines.h"

namespace mpcc {

struct OptVariables {
  State xk;
  Input uk;
};

struct Stage {
  LinModelMatrix lin_model;
  CostMatrix cost_mat;
  ConstrainsMatrix constrains_mat;

  Bounds_x u_bounds_x;
  Bounds_x l_bounds_x;

  Bounds_u u_bounds_u;
  Bounds_u l_bounds_u;

  Bounds_s u_bounds_s;
  Bounds_s l_bounds_s;

  // nx    -> number of states
  // nu    -> number of inputs
  // ng    -> number of polytopic constraints
  // ns    -> number of soft constraints
  int nx, nu, ng, ns;
};

struct LineSearchOptions {
  bool enabled = true;
  double armijo_eta = 1e-4;
  double backtrack_factor = 0.5;
  int max_iter = 4;
  double alpha_min = 0.25;
  double merit_mu_init = 10.0;
  double merit_mu_max = 1e4;
  double merit_rho = 0.2;
  double filter_defect_tol = 5.0;
};

struct MPCReturn {
  const Input u0;
  const std::array<OptVariables, N + 1> mpc_horizon;
  const double time_total;
  int solver_status = 0;
  int total_qp_iters = 0;
  double max_slack = 0.0;
  double last_step_alpha = 1.0;
  double merit_value = 0.0;
  double dyn_defect = 0.0;
};

class MPC {
 public:
  MPCReturn runMPC(const State &x0);

  void setTrack(const TrackFull &track);
  void setLineSearchOptions(const LineSearchOptions &options) {
    ls_options_ = options;
    merit_mu_ = options.merit_mu_init;
  }
  void setSolverOptions(const SolverOptions &options) {
    solver_interface_->setOptions(options);
  }

  MPC() = delete;
  MPC(int n_sqp, int n_reset, double sqp_mixing, double Ts,
      const PathToJson &path);

 private:
  bool valid_initial_guess_;

  std::array<Stage, N + 1> stages_;

  std::array<OptVariables, N + 1> initial_guess_;
  std::array<OptVariables, N + 1> optimal_solution_;

  void setMPCProblem();

  void setStage(const State &xk, const Input &uk, const State &xk1,
                int time_step);

  CostMatrix normalizeCost(const CostMatrix &cost_mat);
  LinModelMatrix normalizeDynamics(const LinModelMatrix &lin_model);
  ConstrainsMatrix normalizeCon(const ConstrainsMatrix &con_mat);
  std::array<OptVariables, N + 1> deNormalizeSolution(
      const std::array<OptVariables, N + 1> &solution);

  void updateInitialGuess(const State &x0);

  void generateNewInitialGuess(const State &x0);

  void unwrapInitialGuess();

  std::array<OptVariables, N + 1> applyStep(
      const std::array<OptVariables, N + 1> &base,
      const std::array<OptVariables, N + 1> &delta, double alpha) const;

  void evalMeritTerms(const std::array<OptVariables, N + 1> &traj,
                      double *objective, double *dyn_defect,
                      double *con_violation) const;

  double computeDirectionalDerivative(
      const std::array<OptVariables, N + 1> &delta, double *quad_term) const;

  std::array<OptVariables, N + 1> sqpSolutionUpdate(
      const std::array<OptVariables, N + 1> &last_solution,
      const std::array<OptVariables, N + 1> &delta_solution,
      double *alpha_out, double *merit_out, double *defect_out);

  int n_sqp_;
  double sqp_mixing_;
  int n_non_solves_;
  int n_no_solves_sqp_;
  int n_reset_;
  LineSearchOptions ls_options_;
  double merit_mu_;

  const double Ts_;

  Model model_;
  Integrator integrator_;
  Cost cost_;
  Constraints constraints_;
  BoostSplines track_;

  Bounds bounds_;
  NormalizationParam normalization_param_;
  Param param_;

  std::unique_ptr<SolverInterface> solver_interface_;
};

}  // namespace mpcc

#endif  // MPCC_MPC_H
