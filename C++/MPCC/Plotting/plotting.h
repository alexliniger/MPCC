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

#ifndef MPCC_PLOTTING_H
#define MPCC_PLOTTING_H

#include <httplib.h>

#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "Config/config.h"
#include "Config/track.h"
#include "Config/types.h"
#include "MPC/mpc.h"
#include "Spline/boost_splines.h"

namespace mpcc {
class Plotting {
 public:
  void plotRun(const std::vector<MPCReturn> &log, const TrackPos &track_xy,
               int port = 8080, const std::string &viz_html_path = "") const;

  Plotting(const PathToJson &path, const TrackFull &track);

 private:
  nlohmann::json jsonLog(const std::vector<MPCReturn> &log) const;
  nlohmann::json jsonTrack(const TrackPos &track_xy) const;

  BoostSplines track_;
};
}  // namespace mpcc

#endif  // MPCC_PLOTTING_H
