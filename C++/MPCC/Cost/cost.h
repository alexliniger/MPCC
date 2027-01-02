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

#ifndef MPCC_COST_H
#define MPCC_COST_H

#include "Config/config.h"
#include "Config/types.h"
#include "Spline/boost_splines.h"

namespace mpcc {
struct CostMatrix {
  Q_MPC Q;
  R_MPC R;
  S_MPC S;
  q_MPC q;
  r_MPC r;
  Z_MPC Z;
  z_MPC z;
};

struct TrackPoint {
  const double x_ref;
  const double y_ref;
  const double dx_ref;
  const double dy_ref;
  const double theta_ref;
  const double dtheta_ref;
};

struct ErrorInfo {
  const Eigen::Matrix<double, 1, 2> error;
  const Eigen::Matrix<double, 2, NX> d_error;
};

class Cost {
 public:
  CostMatrix getCost(const BoostSplines &track, const State &x, const Input &u,
                     int k) const;
  double evalStageCost(const BoostSplines &track, const State &x,
                       const Input &u, int k) const;
  double evalSoftConstraintCost(const d_MPC &violations) const;

  explicit Cost(const PathToJson &path);
  Cost() = delete;

 private:
  TrackPoint getRefPoint(const BoostSplines &track, const State &x) const;
  ErrorInfo getErrorInfo(const BoostSplines &track, const State &x) const;

  CostMatrix getContouringCost(const BoostSplines &track, const State &x,
                               int k) const;
  CostMatrix getHeadingCost(const BoostSplines &track, const State &x,
                            int k) const;
  CostMatrix getInputCost(const State &x, const Input &u) const;
  CostMatrix getThrottleBrakeCost(const State &x) const;
  CostMatrix getBetaCost(const State &x) const;
  CostMatrix getBetaKinCost(const State &x) const;
  CostMatrix getAlphaRearCost(const State &x) const;
  CostMatrix getSoftConstraintCost() const;

  CostParam cost_param_;
  Param param_;
};
}  // namespace mpcc
#endif  // MPCC_COST_H
