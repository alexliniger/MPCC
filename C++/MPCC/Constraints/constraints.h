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

#ifndef MPCC_CONSTRAINTS_H
#define MPCC_CONSTRAINTS_H

#include <memory>
#include <vector>

#include <cppad/cg.hpp>

#include "Config/config.h"
#include "Config/params.h"
#include "Config/types.h"
#include "Spline/boost_splines.h"
namespace mpcc {
struct ConstrainsMatrix {
  // dl <= C xk + D uk <= du
  C_MPC C;   // polytopic state constraints
  D_MPC D;   // polytopic input constraints
  d_MPC dl;  // lower bounds
  d_MPC du;  // upper bounds
};

struct OneDConstraint {
  const C_i_MPC C_i;
  const double dl_i;
  const double du_i;
};

class Constraints {
 public:
  ConstrainsMatrix getConstraints(const BoostSplines &track, const State &x,
                                  const Input &u) const;
  // Evaluate non-negative nonlinear constraint violations [track, tire_f,
  // tire_r] for SQP merit-function evaluation.
  d_MPC evalViolations(const BoostSplines &track, const State &x) const;

  Constraints() = delete;
  explicit Constraints(const PathToJson &path);

 private:
  OneDConstraint getTrackConstraints(const BoostSplines &track,
                                     const State &x) const;

  OneDConstraint getTireConstraintRear(const State &x) const;

  OneDConstraint getTireConstraintFront(const State &x) const;

  // Dynamic libraries must outlive the models loaded from them.
  std::unique_ptr<CppAD::cg::LinuxDynamicLib<double>> tire_con_front_lib_;
  std::unique_ptr<CppAD::cg::LinuxDynamicLib<double>> tire_con_rear_lib_;

  Param param_;

 public:
  std::unique_ptr<CppAD::cg::GenericModel<double>> tire_con_front_model_;
  std::unique_ptr<CppAD::cg::GenericModel<double>> tire_con_rear_model_;
};
}  // namespace mpcc

#endif  // MPCC_CONSTRAINTS_H
