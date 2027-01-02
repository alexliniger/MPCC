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

#ifndef MPCC_BOUNDS_H
#define MPCC_BOUNDS_H

#include "Config/config.h"
#include "Config/params.h"
#include "Config/types.h"

namespace mpcc {
class Bounds {
 public:
  Bounds() = delete;
  Bounds(BoundsParam bounds_param, const PathToJson &path);

  Bounds_x getBoundsLX(const State &x) const;
  Bounds_x getBoundsUX(const State &x) const;
  Bounds_x addVeloUX(const State &x, const Bounds_x &upper_bounds,
                     const double max_velo) const;

  Bounds_u getBoundsLU(const Input &u) const;
  Bounds_u getBoundsUU(const Input &u) const;

  Bounds_s getBoundsLS() const;
  Bounds_s getBoundsUS() const;

 private:
  Bounds_x u_bounds_x_;
  Bounds_x l_bounds_x_;

  Bounds_u u_bounds_u_;
  Bounds_u l_bounds_u_;

  Bounds_s u_bounds_s_;
  Bounds_s l_bounds_s_;

  Param param_;
};
}  // namespace mpcc
#endif  // MPCC_BOUNDS_H
