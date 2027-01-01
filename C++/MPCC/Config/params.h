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

#ifndef MPCC_PARAMS_H
#define MPCC_PARAMS_H

#include <cstdint>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "Config/config.h"
#include "Config/types.h"

namespace mpcc {
// used namespace
using json = nlohmann::json;

class Param {
 public:
  double Cm1;
  double Cm2;
  double P_max;
  double v_knee;
  double Cr0;
  double Cr2;
  double CBf;
  double CBr;
  double Cl;
  double rho;
  double S;
  double aero_split_front;

  double Br;
  double Cr;
  double Dr;

  double Bf;
  double Cf;
  double Df;

  double m;
  double Iz;
  double lf;
  double lr;
  double tf;
  double tr;
  double h_cg;

  double car_l;
  double car_w;

  double g;

  double max_dist_proj;

  double e_long;
  double e_eps;

  double max_alpha;

  double initial_velocity;
  double s_trust_region;

  double vx_zero;

  Param() = delete;
  explicit Param(const std::string &file);
};

class CostParam {
 public:
  double q_c;
  double q_l;
  double q_vs;

  double q_mu;
  double q_mu_N_mult;

  double q_r;

  double q_beta;
  int beta_kin_cost;
  double q_alpha_r;

  double r_D;
  double r_B;
  double r_DB;
  double r_delta;
  double r_vs;

  double r_dD;
  double r_dB;
  double r_dDelta;
  double r_dVs;

  double q_c_N_mult;
  double q_r_N_mult;

  double sc_quad_track;
  double sc_quad_tire_r;
  double sc_quad_tire_f;

  double sc_lin_track;
  double sc_lin_tire_r;
  double sc_lin_tire_f;

  CostParam() = delete;
  explicit CostParam(const std::string &file);
};

class BoundsParam {
 public:
  struct LowerStateBounds {
    double X_l;
    double Y_l;
    double phi_l;
    double vx_l;
    double vy_l;
    double r_l;
    double s_l;
    double D_l;
    double B_l;
    double delta_l;
    double vs_l;
  };
  struct UpperStateBounds {
    double X_u;
    double Y_u;
    double phi_u;
    double vx_u;
    double vy_u;
    double r_u;
    double s_u;
    double D_u;
    double B_u;
    double delta_u;
    double vs_u;
  };
  struct LowerInputBounds {
    double dD_l;
    double dB_l;
    double dDelta_l;
    double dVs_l;
  };
  struct UpperInputBounds {
    double dD_u;
    double dB_u;
    double dDelta_u;
    double dVs_u;
  };

  LowerStateBounds lower_state_bounds;
  UpperStateBounds upper_state_bounds;

  LowerInputBounds lower_input_bounds;
  UpperInputBounds upper_input_bounds;

  BoundsParam() = delete;
  explicit BoundsParam(const std::string &file);
};

class NormalizationParam {
 public:
  TX_MPC T_x;
  TX_MPC T_x_inv;

  TU_MPC T_u;
  TU_MPC T_u_inv;

  TS_MPC T_s;
  TS_MPC T_s_inv;

  NormalizationParam() = delete;
  explicit NormalizationParam(const std::string &file);
};

// Load and parse a JSON file with clear error messages if missing or invalid.
json loadJsonFile(const std::string &file);

// Resolve a config-referenced path (e.g. "Params/model.json" or "Generated")
// relative to the project root inferred from config_path, working from any cwd.
std::string resolveProjectPath(const std::string &config_path,
                               const std::string &raw_path);

// Deterministic 64-bit FNV-1a hash of a JSON object.
uint64_t computeJsonHash(const json &j);
// Deterministic hash of only the config.json fields that affect ADCodeGen
// output (Ts, integrator, n_steps), so unrelated runtime edits do not force
// regenerating .so binaries.
uint64_t computeCodegenConfigHash(const json &json_config);
}  // namespace mpcc
#endif  // MPCC_PARAMS_H
