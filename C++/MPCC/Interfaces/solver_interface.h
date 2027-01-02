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

#ifndef MPCC_SOLVER_INTERFACE_H
#define MPCC_SOLVER_INTERFACE_H

#include <array>
#include <iostream>

#include "Config/config.h"
#include "Config/types.h"
namespace mpcc {
struct OptVariables;
struct Stage;

struct SolverOptions {
  // 0 = SPEED, 1 = SPEED_ABS, 2 = BALANCE, 3 = ROBUST
  int mode = 0;
  int iter_max = 30;
  double tol_stat = -1.0;
  double tol_eq = -1.0;
  double tol_ineq = -1.0;
  double tol_comp = -1.0;
};

struct SolverStats {
  int status = -1;
  int iter = 0;
  double solve_time = 0.0;
  double max_slack = 0.0;
};

class SolverInterface {
 public:
  virtual std::array<OptVariables, N + 1> solveMPC(
      std::array<Stage, N + 1> *stages, const State &x0, int *status,
      SolverStats *stats = nullptr) = 0;
  virtual void setOptions(const SolverOptions & /*options*/) {}
  virtual ~SolverInterface() = default;
};
}  // namespace mpcc

#endif  // MPCC_SOLVER_INTERFACE_H
