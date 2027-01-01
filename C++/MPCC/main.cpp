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

#include <algorithm>
#include <cmath>
#include <deque>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <list>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "Config/track.h"
#include "MPC/mpc.h"
#include "Model/sim_model.h"
#include "Plotting/plotting.h"
#include "Spline/boost_splines.h"

using json = nlohmann::json;

namespace {

std::string resolveConfigRelativePath(const std::string& go_to_path,
                                      const std::string& raw_path) {
  if (raw_path.empty() || raw_path[0] == '/' || raw_path[0] == '.') {
    return raw_path;
  }
  return go_to_path + raw_path;
}

void printUsage() {
  std::cout << "Usage: MPCC [options]\n"
            << "Options:\n"
            << "  --config PATH   Path to config.json (default: ../Params/config.json)\n"
            << "  --headless      Skip blocking web plotting server after simulation\n"
            << "  --output PATH   Export telemetry trace JSON to PATH\n"
            << "  --n-sim N       Override n_sim steps from config.json\n"
            << "  --quiet         Suppress per-step progress logs\n"
            << "  --help          Show this help message\n";
}

}  // namespace

int main(int argc, char** argv) {
  const std::string go_to_path = "../";
  std::string config_path = go_to_path + "Params/config.json";
  std::string output_path = "";
  bool headless = false;
  bool quiet = false;
  int n_sim_override = -1;

  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--config" && i + 1 < argc) {
      config_path = argv[++i];
    } else if (arg == "--output" && i + 1 < argc) {
      output_path = argv[++i];
    } else if (arg == "--n-sim" && i + 1 < argc) {
      n_sim_override = std::stoi(argv[++i]);
    } else if (arg == "--headless") {
      headless = true;
    } else if (arg == "--quiet") {
      quiet = true;
    } else if (arg == "--help") {
      printUsage();
      return 0;
    } else {
      std::cerr << "Unknown argument: " << arg << std::endl;
      printUsage();
      return 1;
    }
  }

  std::ifstream iConfig(config_path);
  if (!iConfig.is_open()) {
    std::cerr << "Error: Could not open config file: " << config_path
              << std::endl;
    return 1;
  }
  json jsonConfig;
  iConfig >> jsonConfig;

  const int n_sim =
      (n_sim_override > 0) ? n_sim_override : static_cast<int>(jsonConfig["n_sim"]);
  const double Ts = jsonConfig["Ts"];

  mpcc::PathToJson json_paths{
      resolveConfigRelativePath(go_to_path, jsonConfig["model_path"]),
      resolveConfigRelativePath(go_to_path, jsonConfig["cost_path"]),
      resolveConfigRelativePath(go_to_path, jsonConfig["bounds_path"]),
      resolveConfigRelativePath(go_to_path, jsonConfig["track_path"]),
      resolveConfigRelativePath(go_to_path, jsonConfig["normalization_path"]),
      resolveConfigRelativePath(go_to_path, jsonConfig["adcodegen_path"]),
      config_path};

  mpcc::Track track(json_paths.track_path);
  mpcc::TrackPos track_xy = track.getTrack();
  mpcc::TrackFull track_full = track.getTrackFull();
  const double track_length = track_full.s(track_full.s.size() - 1);

  mpcc::Plotting plotter(json_paths, track_full);

  std::list<mpcc::MPCReturn> log;
  mpcc::MPC mpc(jsonConfig["n_sqp"], jsonConfig["n_reset"],
                jsonConfig["sqp_mixing"], Ts, json_paths);
  std::cout << "MPC initialized (" << config_path << ")" << std::endl;
  mpc.setTrack(track_full);

  const double phi_0 =
      std::atan2(track_xy.Y(1) - track_xy.Y(0), track_xy.X(1) - track_xy.X(0));
  mpcc::State x0 = {
      track_xy.X(0), track_xy.Y(0), phi_0, jsonConfig["v0"], 0.0, 0.0, 0.0,
      0.0,           0.0,           0.0,   jsonConfig["v0"]};
  mpcc::BoostSplines track_spline(json_paths);
  track_spline.genSplines(track_full);

  std::unique_ptr<mpcc::BaseSimModel> sim_plant;
  if (jsonConfig.contains("sim_model_type") &&
      jsonConfig["sim_model_type"] == "four_wheel") {
    const mpcc::Param sim_param(json_paths.param_path);

    // Select tire model
    std::unique_ptr<mpcc::ITireModel> tire_model;
    const std::string tire_type =
        jsonConfig.value("tire_model_type", std::string("pacejka"));
    if (tire_type == "mf52") {
      const std::string mf52_path = resolveConfigRelativePath(
          go_to_path,
          jsonConfig.value("mf52_tire_path",
                           std::string("Params/mf52_tire.json")));
      tire_model = std::make_unique<mpcc::MF52Tire>(
          mpcc::MF52Params::fromJson(mf52_path));
    } else {
      tire_model = std::make_unique<mpcc::SimplePacejkaTire>(sim_param);
    }

    // Select powertrain model
    std::unique_ptr<mpcc::IPowertrainModel> powertrain_model;
    const std::string pt_type =
        jsonConfig.value("powertrain_type", std::string("electric"));
    if (pt_type == "ice" || pt_type == "ice_gearbox") {
      const std::string ice_path = resolveConfigRelativePath(
          go_to_path,
          jsonConfig.value("ice_gearbox_path",
                           std::string("Params/vehicles/gt3/ice_gearbox.json")));
      powertrain_model = std::make_unique<mpcc::ICEGearboxModel>(
          sim_param, mpcc::ICEGearboxParams::fromJson(ice_path));
    } else {
      powertrain_model = std::make_unique<mpcc::ElectricMotorModel>(sim_param);
    }

    // Select differential model
    std::unique_ptr<mpcc::IDifferentialModel> diff_model;
    const std::string diff_type =
        jsonConfig.value("differential_type", std::string("open"));
    if (diff_type == "lsd") {
      mpcc::LSDParams lsd_p;
      if (jsonConfig.contains("lsd_params")) {
        const auto& lj = jsonConfig["lsd_params"];
        lsd_p.locking_drive = lj.value("locking_drive", lsd_p.locking_drive);
        lsd_p.locking_coast = lj.value("locking_coast", lsd_p.locking_coast);
        lsd_p.preload_force = lj.value("preload_force", lsd_p.preload_force);
        lsd_p.viscous_gain = lj.value("viscous_gain", lsd_p.viscous_gain);
      }
      diff_model = std::make_unique<mpcc::LimitedSlipDifferential>(lsd_p);
    } else {
      diff_model = std::make_unique<mpcc::OpenDifferential>();
    }

    auto fw_sim = std::make_unique<mpcc::FourWheelSimModel>(
        Ts, json_paths.param_path, std::move(tire_model),
        std::move(powertrain_model), std::move(diff_model));

    // Optional wheel-speed / longitudinal-slip dynamics + ABS / TC
    if (jsonConfig.contains("wheel_dynamics")) {
      const auto& wj = jsonConfig["wheel_dynamics"];
      mpcc::WheelDynamicsParams wd;
      wd.enabled = wj.value("enabled", wd.enabled);
      wd.wheel_inertia = wj.value("wheel_inertia", wd.wheel_inertia);
      wd.wheel_radius = wj.value("wheel_radius", wd.wheel_radius);
      wd.enable_abs = wj.value("enable_abs", wd.enable_abs);
      wd.abs_kappa_thresh = wj.value("abs_kappa_thresh", wd.abs_kappa_thresh);
      wd.enable_tc = wj.value("enable_tc", wd.enable_tc);
      wd.tc_kappa_thresh = wj.value("tc_kappa_thresh", wd.tc_kappa_thresh);
      fw_sim->setWheelDynamics(wd);
    }

    std::cout << "FourWheelSimModel (tire=" << tire_type
              << ", powertrain=" << pt_type << ", diff=" << diff_type
              << ") initialized" << std::endl;
    sim_plant = std::move(fw_sim);
  } else {
    sim_plant = std::make_unique<mpcc::BicycleSimModel>(Ts,
                                                        json_paths.param_path);
    std::cout << "BicycleSimModel initialized" << std::endl;
  }

  const mpcc::BoundsParam bounds_param(json_paths.bounds_path);
  sim_plant->setActuatorBounds(
      {bounds_param.lower_state_bounds.D_l, bounds_param.upper_state_bounds.D_u,
       bounds_param.lower_state_bounds.B_l, bounds_param.upper_state_bounds.B_u,
       bounds_param.lower_state_bounds.delta_l,
       bounds_param.upper_state_bounds.delta_u});

  if (jsonConfig.contains("actuator_lag")) {
    const auto& aj = jsonConfig["actuator_lag"];
    sim_plant->setActuatorLag({aj.value("tau_delta", 0.0),
                               aj.value("tau_D", 0.0),
                               aj.value("tau_B", 0.0)});
  }

  sim_plant->initialize(x0);

  // Optional sensor noise & computation delay simulation
  double sigma_pos = 0.0;
  double sigma_phi = 0.0;
  double sigma_vx = 0.0;
  double sigma_vy = 0.0;
  double sigma_r = 0.0;
  unsigned int noise_seed = 42;
  if (jsonConfig.contains("sim_noise")) {
    const auto& nj = jsonConfig["sim_noise"];
    sigma_pos = nj.value("sigma_pos", 0.0);
    sigma_phi = nj.value("sigma_phi", 0.0);
    sigma_vx = nj.value("sigma_vx", 0.0);
    sigma_vy = nj.value("sigma_vy", 0.0);
    sigma_r = nj.value("sigma_r", 0.0);
    noise_seed = nj.value("seed", 42U);
  }
  const bool use_noise = (sigma_pos > 0.0 || sigma_phi > 0.0 ||
                          sigma_vx > 0.0 || sigma_vy > 0.0 || sigma_r > 0.0);
  std::mt19937 rng(noise_seed);
  std::normal_distribution<double> std_normal(0.0, 1.0);

  const int delay_steps = std::max(0, jsonConfig.value("sim_delay_steps", 0));
  std::deque<mpcc::Input> delay_queue;
  mpcc::Input zero_input;
  zero_input.setZero();
  for (int d = 0; d < delay_steps; ++d) {
    delay_queue.push_back(zero_input);
  }

  // Telemetry accumulators for run summary & optional JSON export
  std::vector<double> t_x, t_y, t_phi, t_vx, t_vy, t_r, t_s, t_D, t_B, t_delta,
      t_vs;
  t_x.reserve(n_sim);
  t_y.reserve(n_sim);
  t_phi.reserve(n_sim);
  t_vx.reserve(n_sim);
  t_vy.reserve(n_sim);
  t_r.reserve(n_sim);
  t_s.reserve(n_sim);
  t_D.reserve(n_sim);
  t_B.reserve(n_sim);
  t_delta.reserve(n_sim);
  t_vs.reserve(n_sim);

  std::vector<double> lap_times;
  double last_lap_cross_time = 0.0;

  for (int i = 0; i < n_sim; i++) {
    if (!quiet) {
      std::cout << "Running MPC step " << i << std::endl;
    }

    mpcc::State x_meas = x0;
    if (use_noise) {
      x_meas.X += sigma_pos * std_normal(rng);
      x_meas.Y += sigma_pos * std_normal(rng);
      x_meas.phi += sigma_phi * std_normal(rng);
      x_meas.vx = std::max(0.5, x_meas.vx + sigma_vx * std_normal(rng));
      x_meas.vy += sigma_vy * std_normal(rng);
      x_meas.r += sigma_r * std_normal(rng);
    }

    mpcc::MPCReturn mpc_sol = mpc.runMPC(x_meas);

    mpcc::Input u_apply = mpc_sol.u0;
    if (delay_steps > 0) {
      delay_queue.push_back(mpc_sol.u0);
      u_apply = delay_queue.front();
      delay_queue.pop_front();
    }

    t_x.push_back(x0.X);
    t_y.push_back(x0.Y);
    t_phi.push_back(x0.phi);
    t_vx.push_back(x0.vx);
    t_vy.push_back(x0.vy);
    t_r.push_back(x0.r);
    t_s.push_back(x0.s);
    t_D.push_back(x0.D);
    t_B.push_back(x0.B);
    t_delta.push_back(x0.delta);
    t_vs.push_back(x0.vs);

    const double s_prev = x0.s;
    if (jsonConfig["use_sim_model"]) {
      sim_plant->step(u_apply, Ts);
      mpcc::State x_temp_proj = x0;
      x_temp_proj.X = sim_plant->getX();
      x_temp_proj.Y = sim_plant->getY();
      const double s_proj = track_spline.projectOnSpline(x_temp_proj);
      const double vs_new = x0.vs + u_apply.dVs * Ts;
      x0 = sim_plant->getMPCCState(s_proj, vs_new);
    } else {
      x0 = mpc_sol.mpc_horizon[1].xk;
    }

    x0.unwrap(track_length);
    if (s_prev - x0.s > 0.5 * track_length) {
      const double denom = std::max((track_length - s_prev) + x0.s, 1e-6);
      const double frac = (track_length - s_prev) / denom;
      const double t_cross = (static_cast<double>(i) + frac) * Ts;
      lap_times.push_back(t_cross - last_lap_cross_time);
      last_lap_cross_time = t_cross;
    }

    log.push_back(mpc_sol);
  }

  // Compute & print telemetry summary
  double mean_time = 0.0;
  double max_time = 0.0;
  for (const mpcc::MPCReturn& log_i : log) {
    mean_time += log_i.time_total;
    if (log_i.time_total > max_time) max_time = log_i.time_total;
  }
  mean_time /= static_cast<double>(n_sim);

  double vx_min = t_vx.front();
  double vx_max = t_vx.front();
  double vx_sum = 0.0;
  double max_abs_vy = 0.0;
  double max_abs_beta_deg = 0.0;
  double max_db = 0.0;
  for (size_t k = 0; k < t_vx.size(); ++k) {
    vx_min = std::min(vx_min, t_vx[k]);
    vx_max = std::max(vx_max, t_vx[k]);
    vx_sum += t_vx[k];
    max_abs_vy = std::max(max_abs_vy, std::abs(t_vy[k]));
    const double beta_deg =
        std::abs(std::atan2(t_vy[k], std::max(t_vx[k], 1.0))) * 180.0 /
        mpcc::PI;
    max_abs_beta_deg = std::max(max_abs_beta_deg, beta_deg);
    max_db = std::max(max_db, t_D[k] * t_B[k]);
  }
  const double vx_mean = vx_sum / static_cast<double>(t_vx.size());

  std::cout << std::fixed << std::setprecision(4);
  std::cout << "mean nmpc time " << mean_time << std::endl;
  std::cout << "max nmpc time " << max_time << std::endl;
  std::cout << std::setprecision(2);
  std::cout << "=== Run Summary (" << n_sim << " steps, Ts=" << Ts
            << "s) ===" << std::endl;
  if (lap_times.empty()) {
    std::cout << "  Laps completed: 0 (max s="
              << *std::max_element(t_s.begin(), t_s.end()) << " m)"
              << std::endl;
  } else {
    for (size_t li = 0; li < lap_times.size(); ++li) {
      std::cout << "  Lap " << (li + 1) << ": " << lap_times[li] << " s"
                << std::endl;
    }
  }
  std::cout << "  Speed vx (min/mean/max): " << vx_min << " / " << vx_mean
            << " / " << vx_max << " m/s (" << (vx_max * 3.6) << " km/h)"
            << std::endl;
  std::cout << "  Peak |vy|: " << max_abs_vy
            << " m/s | Peak |beta|: " << max_abs_beta_deg
            << " deg | Peak D*B: " << std::setprecision(3) << max_db
            << std::endl;

  if (!output_path.empty()) {
    json out_json = {{"x", t_x},         {"y", t_y},       {"phi", t_phi},
                     {"vx", t_vx},       {"vy", t_vy},     {"r", t_r},
                     {"s", t_s},         {"D", t_D},       {"B", t_B},
                     {"delta", t_delta}, {"vs", t_vs},     {"lap_times", lap_times},
                     {"mean_nmpc_s", mean_time},           {"max_nmpc_s", max_time}};
    std::ofstream ofs(output_path);
    if (!ofs.is_open()) {
      std::cerr << "Error: Could not write output JSON to " << output_path
                << std::endl;
      return 1;
    }
    ofs << out_json.dump();
    std::cout << "Telemetry saved to " << output_path << std::endl;
  }

  if (!headless) {
    plotter.plotRun(log, track_xy);
  }

  return 0;
}
