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

#include "Config/params.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace mpcc {

json loadJsonFile(const std::string &file) {
  std::ifstream ifs(file);
  if (!ifs.is_open()) {
    throw std::runtime_error("Could not open JSON file: " + file);
  }
  try {
    json j;
    ifs >> j;
    return j;
  } catch (const json::parse_error &e) {
    throw std::runtime_error("Failed to parse JSON file '" + file +
                             "': " + std::string(e.what()));
  }
}

std::string resolveProjectPath(const std::string &config_path,
                               const std::string &raw_path) {
  if (raw_path.empty()) {
    return raw_path;
  }
  const std::filesystem::path raw(raw_path);
  if (raw.is_absolute() || std::filesystem::exists(raw)) {
    return raw_path;
  }

  // Walk upward from config_path's directory to find the project root (the
  // ancestor containing "Params/" or matching raw_path directly).
  std::filesystem::path dir =
      std::filesystem::absolute(std::filesystem::path(config_path))
          .parent_path();
  std::filesystem::path params_root;
  for (int depth = 0; depth < 6 && !dir.empty(); ++depth) {
    const std::filesystem::path candidate = dir / raw;
    if (std::filesystem::exists(candidate)) {
      return candidate.lexically_normal().string();
    }
    if (params_root.empty() && dir.filename() == "Params") {
      params_root = dir.parent_path();
    }
    const std::filesystem::path parent = dir.parent_path();
    if (parent == dir) break;
    dir = parent;
  }

  // Fallback for paths that do not exist yet (e.g. "Generated" output dir).
  if (!params_root.empty()) {
    return (params_root / raw).lexically_normal().string();
  }
  return (std::filesystem::path(config_path).parent_path() / raw)
      .lexically_normal()
      .string();
}

Param::Param(const std::string &file) {
  /////////////////////////////////////////////////////
  // Loading Model and Constraint Parameters //////////
  /////////////////////////////////////////////////////

  const json jsonModel = loadJsonFile(file);
  // Model Parameters
  Cm1 = jsonModel["Cm1"];
  Cm2 = jsonModel["Cm2"];
  P_max = jsonModel.value("P_max", 0.0);
  v_knee = jsonModel.value("v_knee", 25.0);

  Cr0 = jsonModel["Cr0"];
  Cr2 = jsonModel["Cr2"];
  CBf = jsonModel["CBf"];
  CBr = jsonModel["CBr"];

  Cl = jsonModel["Cl"];
  rho = jsonModel["rho"];
  S = jsonModel["S"];
  aero_split_front = jsonModel["aero_split_front"];

  Br = jsonModel["Br"];
  Cr = jsonModel["Cr"];
  Dr = jsonModel["Dr"];

  Bf = jsonModel["Bf"];
  Cf = jsonModel["Cf"];
  Df = jsonModel["Df"];

  m = jsonModel["m"];
  Iz = jsonModel["Iz"];
  lf = jsonModel["lf"];
  lr = jsonModel["lr"];
  tf = jsonModel["tf"];
  tr = jsonModel["tr"];
  h_cg = jsonModel["h_cg"];

  car_l = jsonModel["car_l"];
  car_w = jsonModel["car_w"];

  g = jsonModel["g"];

  max_dist_proj = jsonModel["max_dist_proj"];

  e_long = jsonModel["E_long"];
  e_eps = jsonModel["E_eps"];

  max_alpha = jsonModel["maxAlpha"];
  // initial warm start and trust region (model dependent)
  initial_velocity = jsonModel["initial_velocity"];
  s_trust_region = jsonModel["s_trust_region"];

  vx_zero = jsonModel["vx_zero"];
}

CostParam::CostParam(const std::string &file) {
  /////////////////////////////////////////////////////
  // Loading Cost Parameters //////////////////////////
  /////////////////////////////////////////////////////
  const json jsonCost = loadJsonFile(file);

  q_c = jsonCost["qC"];
  q_l = jsonCost["qL"];
  q_vs = jsonCost["qVs"];

  q_mu = jsonCost["qMu"];

  q_r = jsonCost["qR"];

  q_beta = jsonCost["qBeta"];
  beta_kin_cost = jsonCost["betaKin"];
  q_alpha_r = jsonCost.value("qAlphaR", 0.0);

  r_D = jsonCost["rD"];
  r_B = jsonCost["rB"];
  r_DB = jsonCost.value("rDB", 0.0);
  r_delta = jsonCost["rDelta"];
  r_vs = jsonCost["rVs"];

  r_dD = jsonCost["rdD"];
  r_dB = jsonCost["rdB"];
  r_dDelta = jsonCost["rdDelta"];
  r_dVs = jsonCost["rdVs"];

  q_c_N_mult = jsonCost["qCNmult"];
  q_r_N_mult = jsonCost["qRNmult"];
  q_mu_N_mult = jsonCost["qMuNmult"];

  sc_quad_track = jsonCost["sc_quad_track"];
  sc_quad_tire_r = jsonCost["sc_quad_tire_r"];
  sc_quad_tire_f = jsonCost["sc_quad_tire_f"];

  sc_lin_track = jsonCost["sc_lin_track"];
  sc_lin_tire_r = jsonCost["sc_lin_tire_r"];
  sc_lin_tire_f = jsonCost["sc_lin_tire_f"];
}

BoundsParam::BoundsParam(const std::string &file) {
  /////////////////////////////////////////////////////
  // Loading Bounds Parameters ////////////////////////
  /////////////////////////////////////////////////////
  const json jsonBounds = loadJsonFile(file);

  lower_state_bounds.X_l = jsonBounds["Xl"];
  lower_state_bounds.Y_l = jsonBounds["Yl"];
  lower_state_bounds.phi_l = jsonBounds["phil"];
  lower_state_bounds.vx_l = jsonBounds["vxl"];
  lower_state_bounds.vy_l = jsonBounds["vyl"];
  lower_state_bounds.r_l = jsonBounds["rl"];
  lower_state_bounds.s_l = jsonBounds["sl"];
  lower_state_bounds.D_l = jsonBounds["Dl"];
  lower_state_bounds.B_l = jsonBounds["Bl"];
  lower_state_bounds.delta_l = jsonBounds["deltal"];
  lower_state_bounds.vs_l = jsonBounds["vsl"];

  upper_state_bounds.X_u = jsonBounds["Xu"];
  upper_state_bounds.Y_u = jsonBounds["Yu"];
  upper_state_bounds.phi_u = jsonBounds["phiu"];
  upper_state_bounds.vx_u = jsonBounds["vxu"];
  upper_state_bounds.vy_u = jsonBounds["vyu"];
  upper_state_bounds.r_u = jsonBounds["ru"];
  upper_state_bounds.s_u = jsonBounds["su"];
  upper_state_bounds.D_u = jsonBounds["Du"];
  upper_state_bounds.B_u = jsonBounds["Bu"];
  upper_state_bounds.delta_u = jsonBounds["deltau"];
  upper_state_bounds.vs_u = jsonBounds["vsu"];

  lower_input_bounds.dD_l = jsonBounds["dDl"];
  lower_input_bounds.dB_l = jsonBounds["dBl"];
  lower_input_bounds.dDelta_l = jsonBounds["dDeltal"];
  lower_input_bounds.dVs_l = jsonBounds["dVsl"];

  upper_input_bounds.dD_u = jsonBounds["dDu"];
  upper_input_bounds.dB_u = jsonBounds["dBu"];
  upper_input_bounds.dDelta_u = jsonBounds["dDeltau"];
  upper_input_bounds.dVs_u = jsonBounds["dVsu"];
}

NormalizationParam::NormalizationParam(const std::string &file) {
  /////////////////////////////////////////////////////
  // Loading Normalization Parameters /////////////////
  /////////////////////////////////////////////////////
  const json jsonNorm = loadJsonFile(file);

  T_x.setIdentity();
  T_x(si_index.X, si_index.X) = jsonNorm["X"];
  T_x(si_index.Y, si_index.Y) = jsonNorm["Y"];
  T_x(si_index.phi, si_index.phi) = jsonNorm["phi"];
  T_x(si_index.vx, si_index.vx) = jsonNorm["vx"];
  T_x(si_index.vy, si_index.vy) = jsonNorm["vy"];
  T_x(si_index.r, si_index.r) = jsonNorm["r"];
  T_x(si_index.s, si_index.s) = jsonNorm["s"];
  T_x(si_index.D, si_index.D) = jsonNorm["D"];
  T_x(si_index.B, si_index.B) = jsonNorm["B"];
  T_x(si_index.delta, si_index.delta) = jsonNorm["delta"];
  T_x(si_index.vs, si_index.vs) = jsonNorm["vs"];

  T_x_inv.setIdentity();
  for (int i = 0; i < NX; i++) {
    T_x_inv(i, i) = 1.0 / T_x(i, i);
  }

  T_u.setIdentity();
  T_u(si_index.dD, si_index.dD) = jsonNorm["dD"];
  T_u(si_index.dB, si_index.dB) = jsonNorm["dB"];
  T_u(si_index.dDelta, si_index.dDelta) = jsonNorm["dDelta"];
  T_u(si_index.dVs, si_index.dVs) = jsonNorm["dVs"];

  T_u_inv.setIdentity();
  for (int i = 0; i < NU; i++) {
    T_u_inv(i, i) = 1.0 / T_u(i, i);
  }

  T_s.setIdentity();
  T_s_inv.setIdentity();
}

uint64_t computeJsonHash(const json &j) {
  const std::string serialized = j.dump();
  uint64_t hash = 14695981039346656037ULL;
  for (unsigned char c : serialized) {
    hash ^= static_cast<uint64_t>(c);
    hash *= 1099511628211ULL;
  }
  return hash;
}

uint64_t computeCodegenConfigHash(const json &json_config) {
  json codegen_subset;
  if (json_config.contains("Ts")) {
    codegen_subset["Ts"] = json_config["Ts"];
  }
  codegen_subset["integrator"] =
      json_config.value("integrator", std::string("RK4"));
  codegen_subset["n_steps"] = json_config.value("n_steps", 1);
  return computeJsonHash(codegen_subset);
}

}  // namespace mpcc
