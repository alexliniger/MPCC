// Copyright 2019 Alexander Liniger
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#include "Model/sim_components.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>

namespace mpcc {

// -----------------------------------------------------------------------------
// SimplePacejkaTire
// -----------------------------------------------------------------------------

SimplePacejkaTire::SimplePacejkaTire(const Param& param,
                                     bool enforce_friction_ellipse)
    : param_(param), enforce_friction_ellipse_(enforce_friction_ellipse) {}

TireOutput SimplePacejkaTire::computeForces(double alpha, double Fx_cmd,
                                            double F_N, bool is_front) const {
  const double F_N_clamped = std::max(F_N, 0.0);
  if (F_N_clamped <= 1e-9) {
    return {0.0, 0.0};
  }

  const double B = is_front ? param_.Bf : param_.Br;
  const double C = is_front ? param_.Cf : param_.Cr;
  const double D = is_front ? param_.Df : param_.Dr;

  double Fy = F_N_clamped * D * std::sin(C * std::atan(B * alpha));
  double Fx = Fx_cmd;

  if (enforce_friction_ellipse_) {
    // Combined-slip friction ellipse: (E_long * Fx)^2 + Fy^2 <= (D * F_N)^2
    const double F_max = D * F_N_clamped;
    const double Fx_scaled = param_.e_long * Fx;
    const double F_comb = std::hypot(Fx_scaled, Fy);
    if (F_comb > F_max && F_comb > 1e-9) {
      const double scale = F_max / F_comb;
      Fx *= scale;
      Fy *= scale;
    }
  }

  return {Fx, Fy};
}

// -----------------------------------------------------------------------------
// MF52Params & MF52Tire (Pacejka Magic Formula 5.2)
// -----------------------------------------------------------------------------

MF52Params MF52Params::fromJson(const std::string& file) {
  std::ifstream ifs(file);
  if (!ifs.is_open()) {
    throw std::runtime_error("Could not open MF52 tire file: " + file);
  }
  json j;
  ifs >> j;

  MF52Params p;
  p.Fz0 = j.value("Fz0", p.Fz0);
  p.pCy1 = j.value("pCy1", p.pCy1);
  p.pDy1 = j.value("pDy1", p.pDy1);
  p.pDy2 = j.value("pDy2", p.pDy2);
  p.pDy3 = j.value("pDy3", p.pDy3);
  p.pEy1 = j.value("pEy1", p.pEy1);
  p.pEy2 = j.value("pEy2", p.pEy2);
  p.pEy3 = j.value("pEy3", p.pEy3);
  p.pEy4 = j.value("pEy4", p.pEy4);
  p.pKy1 = j.value("pKy1", p.pKy1);
  p.pKy2 = j.value("pKy2", p.pKy2);
  p.pKy3 = j.value("pKy3", p.pKy3);

  p.pCx1 = j.value("pCx1", p.pCx1);
  p.pDx1 = j.value("pDx1", p.pDx1);
  p.pDx2 = j.value("pDx2", p.pDx2);
  p.pEx1 = j.value("pEx1", p.pEx1);
  p.pEx2 = j.value("pEx2", p.pEx2);
  p.pEx3 = j.value("pEx3", p.pEx3);
  p.pKx1 = j.value("pKx1", p.pKx1);
  p.pKx2 = j.value("pKx2", p.pKx2);
  p.pKx3 = j.value("pKx3", p.pKx3);

  p.rBy1 = j.value("rBy1", p.rBy1);
  p.rBy2 = j.value("rBy2", p.rBy2);
  p.rBy3 = j.value("rBy3", p.rBy3);
  p.rCy1 = j.value("rCy1", p.rCy1);

  p.rBx1 = j.value("rBx1", p.rBx1);
  p.rBx2 = j.value("rBx2", p.rBx2);
  p.rCx1 = j.value("rCx1", p.rCx1);

  p.gamma_front = j.value("gamma_front", p.gamma_front);
  p.gamma_rear = j.value("gamma_rear", p.gamma_rear);
  return p;
}

MF52Tire::MF52Tire(const MF52Params& front_params)
    : front_params_(front_params), rear_params_(front_params) {}

MF52Tire::MF52Tire(const MF52Params& front_params,
                   const MF52Params& rear_params)
    : front_params_(front_params), rear_params_(rear_params) {}

double MF52Tire::pureFy(const MF52Params& p, double alpha, double Fz,
                        double gamma) {
  const double dfz = (Fz - p.Fz0) / p.Fz0;
  const double mu_y =
      std::max((p.pDy1 + p.pDy2 * dfz) * (1.0 - p.pDy3 * gamma * gamma), 0.1);
  const double Dy = mu_y * Fz;
  const double Cy = p.pCy1;
  const double Ky =
      p.pKy1 * p.Fz0 * std::sin(2.0 * std::atan(Fz / (p.pKy2 * p.Fz0))) *
      (1.0 - p.pKy3 * std::abs(gamma));
  const double By = Ky / (Cy * Dy + 1e-6);

  const double sgn_a = (alpha >= 0.0) ? 1.0 : -1.0;
  const double Ey =
      std::min((p.pEy1 + p.pEy2 * dfz) *
                   (1.0 - (p.pEy3 + p.pEy4 * gamma) * sgn_a),
               1.0);
  const double By_a = By * alpha;
  // Leading minus sign matches repo ISO/SAE convention: positive alpha yields
  // restoring negative Fy.
  return -Dy * std::sin(Cy * std::atan(By_a - Ey * (By_a - std::atan(By_a))));
}

double MF52Tire::pureFx(const MF52Params& p, double kappa, double Fz,
                        double* Dx_out, double* Kx_out) {
  const double dfz = (Fz - p.Fz0) / p.Fz0;
  const double mu_x = std::max(p.pDx1 + p.pDx2 * dfz, 0.1);
  const double Dx = mu_x * Fz;
  const double Cx = p.pCx1;
  const double Kx =
      Fz * (p.pKx1 + p.pKx2 * dfz) * std::exp(p.pKx3 * dfz);
  const double Bx = Kx / (Cx * Dx + 1e-6);
  const double Ex =
      std::min(p.pEx1 + p.pEx2 * dfz + p.pEx3 * dfz * dfz, 1.0);

  if (Dx_out != nullptr) *Dx_out = Dx;
  if (Kx_out != nullptr) *Kx_out = Kx;

  const double Bx_k = Bx * kappa;
  return Dx * std::sin(Cx * std::atan(Bx_k - Ex * (Bx_k - std::atan(Bx_k))));
}

double MF52Tire::combinedGyk(const MF52Params& p, double kappa, double alpha) {
  const double Byk =
      p.rBy1 * std::cos(std::atan(p.rBy2 * (alpha - p.rBy3)));
  return std::max(std::cos(p.rCy1 * std::atan(Byk * kappa)), 0.0);
}

double MF52Tire::combinedGxa(const MF52Params& p, double alpha, double kappa) {
  const double Bxa = p.rBx1 * std::cos(std::atan(p.rBx2 * kappa));
  return std::max(std::cos(p.rCx1 * std::atan(Bxa * alpha)), 0.0);
}

TireOutput MF52Tire::computeForcesWithSlip(double alpha, double kappa,
                                           double F_N, double gamma,
                                           bool is_front) const {
  const double Fz = std::max(F_N, 0.0);
  if (Fz <= 1e-9) {
    return {0.0, 0.0};
  }
  const MF52Params& p = is_front ? front_params_ : rear_params_;
  const double Fx0 = pureFx(p, kappa, Fz);
  const double Fy0 = pureFy(p, alpha, Fz, gamma);
  const double Gxa = combinedGxa(p, alpha, kappa);
  const double Gyk = combinedGyk(p, kappa, alpha);
  return {Gxa * Fx0, Gyk * Fy0};
}

TireOutput MF52Tire::computeForces(double alpha, double Fx_cmd, double F_N,
                                   bool is_front) const {
  const double Fz = std::max(F_N, 0.0);
  if (Fz <= 1e-9) {
    return {0.0, 0.0};
  }
  const MF52Params& p = is_front ? front_params_ : rear_params_;
  const double gamma = is_front ? p.gamma_front : p.gamma_rear;

  // Compute longitudinal peak force Dx and stiffness Kx at current load Fz
  double Dx = 0.0;
  double Kx = 0.0;
  pureFx(p, 0.0, Fz, &Dx, &Kx);

  // Clamp commanded Fx to combined-slip longitudinal capacity
  const double Fx_max = Dx * combinedGxa(p, alpha, 0.0);
  const double Fx = std::clamp(Fx_cmd, -Fx_max, Fx_max);

  // Effective longitudinal slip ratio kappa_eff corresponding to Fx
  const double ratio = std::clamp(Fx / (Dx + 1e-6), -0.99, 0.99);
  const double kappa_eff =
      (Dx / (Kx + 1e-6)) * std::tan(std::asin(ratio) / p.pCx1);

  const double Fy0 = pureFy(p, alpha, Fz, gamma);
  const double Fy = combinedGyk(p, kappa_eff, alpha) * Fy0;
  return {Fx, Fy};
}

TireOutput MF52Tire::computeForcesFromSlip(double alpha, double kappa,
                                           double F_N, bool is_front) const {
  const MF52Params& p = is_front ? front_params_ : rear_params_;
  const double gamma = is_front ? p.gamma_front : p.gamma_rear;
  return computeForcesWithSlip(alpha, kappa, F_N, gamma, is_front);
}

// -----------------------------------------------------------------------------
// ElectricMotorModel
// -----------------------------------------------------------------------------

ElectricMotorModel::ElectricMotorModel(const Param& param) : param_(param) {}

PowertrainOutput ElectricMotorModel::computeForces(double vx, double D,
                                                   double B) const {
  const double D_clamped = std::clamp(D, 0.0, 1.0);
  const double B_clamped = std::clamp(B, 0.0, 1.0);

  // Smooth low-speed sign guard so braking and rolling resistance vanish at
  // vx == 0 and never accelerate the car backwards.
  const double v_sign = std::tanh(std::max(vx, 0.0) / 0.2);

  PowertrainOutput out;
  out.F_drive_total =
      std::max(param_.Cm1 * D_clamped - param_.Cm2 * D_clamped * vx, 0.0);
  out.F_brake_front = -param_.CBf * B_clamped * v_sign;
  out.F_brake_rear = -param_.CBr * B_clamped * v_sign;
  out.F_rolling_res = -param_.Cr0 * v_sign;
  return out;
}

// -----------------------------------------------------------------------------
// ICEGearboxParams & ICEGearboxModel
// -----------------------------------------------------------------------------

ICEGearboxParams ICEGearboxParams::fromJson(const std::string& file) {
  std::ifstream ifs(file);
  if (!ifs.is_open()) {
    throw std::runtime_error("Could not open ICE gearbox file: " + file);
  }
  json j;
  ifs >> j;

  ICEGearboxParams p;
  if (j.contains("rpm_grid")) p.rpm_grid = j["rpm_grid"].get<std::vector<double>>();
  if (j.contains("torque_nm")) p.torque_nm = j["torque_nm"].get<std::vector<double>>();
  p.engine_brake_nm = j.value("engine_brake_nm", p.engine_brake_nm);
  p.rpm_idle = j.value("rpm_idle", p.rpm_idle);
  p.rpm_redline = j.value("rpm_redline", p.rpm_redline);
  p.rpm_upshift = j.value("rpm_upshift", p.rpm_upshift);
  p.rpm_downshift = j.value("rpm_downshift", p.rpm_downshift);
  if (j.contains("gear_ratios")) {
    p.gear_ratios = j["gear_ratios"].get<std::vector<double>>();
  }
  p.final_drive = j.value("final_drive", p.final_drive);
  p.wheel_radius = j.value("wheel_radius", p.wheel_radius);
  p.drivetrain_eff = j.value("drivetrain_eff", p.drivetrain_eff);
  return p;
}

ICEGearboxModel::ICEGearboxModel(const Param& param,
                                 const ICEGearboxParams& ice_params)
    : param_(param), ice_(ice_params) {}

double ICEGearboxModel::interpolateMaxTorque(double rpm) const {
  if (ice_.rpm_grid.empty() || ice_.torque_nm.empty()) {
    return 0.0;
  }
  if (rpm <= ice_.rpm_grid.front()) {
    return ice_.torque_nm.front();
  }
  if (rpm >= ice_.rpm_grid.back()) {
    return ice_.torque_nm.back();
  }
  for (size_t i = 1; i < ice_.rpm_grid.size(); ++i) {
    if (rpm <= ice_.rpm_grid[i]) {
      const double t =
          (rpm - ice_.rpm_grid[i - 1]) / (ice_.rpm_grid[i] - ice_.rpm_grid[i - 1]);
      return ice_.torque_nm[i - 1] + t * (ice_.torque_nm[i] - ice_.torque_nm[i - 1]);
    }
  }
  return ice_.torque_nm.back();
}

std::pair<int, double> ICEGearboxModel::getGearAndRpm(double vx) const {
  const double v_pos = std::max(vx, 0.0);
  const double wheel_rpm = (v_pos / ice_.wheel_radius) * (30.0 / PI);
  const int n_gears = static_cast<int>(ice_.gear_ratios.size());

  int gear_idx = 0;
  for (int g = 0; g < n_gears - 1; ++g) {
    const double rpm_g = wheel_rpm * ice_.gear_ratios[g] * ice_.final_drive;
    if (rpm_g > ice_.rpm_upshift) {
      gear_idx = g + 1;
    } else {
      break;
    }
  }

  const double raw_rpm =
      wheel_rpm * ice_.gear_ratios[gear_idx] * ice_.final_drive;
  return {gear_idx + 1, std::max(raw_rpm, ice_.rpm_idle)};
}

PowertrainOutput ICEGearboxModel::computeForces(double vx, double D,
                                                double B) const {
  const double D_clamped = std::clamp(D, 0.0, 1.0);
  const double B_clamped = std::clamp(B, 0.0, 1.0);
  const double v_sign = std::tanh(std::max(vx, 0.0) / 0.2);

  const auto [gear, rpm] = getGearAndRpm(vx);
  const double ratio = ice_.gear_ratios[gear - 1] * ice_.final_drive;

  // Smooth rev-limiter cutoff above rpm_redline
  const double rev_cut =
      1.0 - std::clamp((rpm - ice_.rpm_redline) / 250.0, 0.0, 1.0);
  const double T_pos = D_clamped * interpolateMaxTorque(rpm) * rev_cut;

  // Engine braking scales with RPM above idle when lifting off throttle
  const double rpm_frac =
      std::clamp((rpm - ice_.rpm_idle) / (ice_.rpm_redline - ice_.rpm_idle),
                 0.0, 1.0);
  const double T_eng_brake =
      -(1.0 - D_clamped) * ice_.engine_brake_nm * rpm_frac * v_sign;

  const double T_wheel = (T_pos + T_eng_brake) * ratio * ice_.drivetrain_eff;

  PowertrainOutput out;
  out.F_drive_total = T_wheel / ice_.wheel_radius;
  out.F_brake_front = -param_.CBf * B_clamped * v_sign;
  out.F_brake_rear = -param_.CBr * B_clamped * v_sign;
  out.F_rolling_res = -param_.Cr0 * v_sign;
  return out;
}

// -----------------------------------------------------------------------------
// OpenDifferential
// -----------------------------------------------------------------------------

AxleSplit OpenDifferential::splitDriveForce(double F_drive_total,
                                            double /*F_N_left*/,
                                            double /*F_N_right*/,
                                            double /*yaw_rate*/) const {
  return {0.5 * F_drive_total, 0.5 * F_drive_total};
}

// -----------------------------------------------------------------------------
// LimitedSlipDifferential
// -----------------------------------------------------------------------------

LimitedSlipDifferential::LimitedSlipDifferential(const LSDParams& params)
    : lsd_(params) {}

AxleSplit LimitedSlipDifferential::splitDriveForce(double F_drive_total,
                                                   double F_N_left,
                                                   double F_N_right,
                                                   double yaw_rate) const {
  const double F_N_sum = std::max(F_N_left + F_N_right, 1.0);
  const double load_bias =
      std::clamp((F_N_left - F_N_right) / F_N_sum, -1.0, 1.0);
  const double lock =
      (F_drive_total >= 0.0) ? lsd_.locking_drive : lsd_.locking_coast;

  // Torque-biasing ramp shifts drive toward the more heavily loaded wheel
  const double dF_load = 0.5 * lock * F_drive_total * load_bias;

  // Smooth viscous/preload locking opposes differential wheel speed (yaw_rate)
  const double dF_visc =
      (lsd_.preload_force > 0.0)
          ? lsd_.preload_force *
                std::tanh(lsd_.viscous_gain * yaw_rate / lsd_.preload_force)
          : 0.0;

  const double dF = dF_load + dF_visc;
  return {0.5 * F_drive_total + dF, 0.5 * F_drive_total - dF};
}

}  // namespace mpcc
