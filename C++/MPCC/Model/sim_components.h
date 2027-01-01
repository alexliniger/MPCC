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

#ifndef MPCC_SIM_COMPONENTS_H
#define MPCC_SIM_COMPONENTS_H

#include <string>
#include <utility>
#include <vector>

#include "Config/params.h"

namespace mpcc {

// -----------------------------------------------------------------------------
// Tire Model Interface & Default Pacejka Implementation
// -----------------------------------------------------------------------------

struct TireOutput {
  double Fx;
  double Fy;
};

class ITireModel {
 public:
  virtual ~ITireModel() = default;

  // Compute wheel-frame longitudinal and lateral tire forces given slip angle
  // alpha [rad], commanded longitudinal force Fx_cmd [N], normal load F_N [N],
  // and axle flag.
  virtual TireOutput computeForces(double alpha, double Fx_cmd, double F_N,
                                   bool is_front) const = 0;

  // Optional direct slip-ratio interface for wheel-speed dynamics.
  // Default falls back to computeForces with Fx_cmd = 0.
  virtual TireOutput computeForcesFromSlip(double alpha, double kappa,
                                           double F_N, bool is_front) const {
    (void)kappa;
    return computeForces(alpha, 0.0, F_N, is_front);
  }
};

class SimplePacejkaTire : public ITireModel {
 public:
  explicit SimplePacejkaTire(const Param& param, bool enforce_friction_ellipse = true);

  TireOutput computeForces(double alpha, double Fx_cmd, double F_N,
                           bool is_front) const override;

 private:
  Param param_;
  bool enforce_friction_ellipse_;
};

// Pacejka Magic Formula 5.2 tire parameters (pure + combined slip, load
// sensitivity, and camber).
struct MF52Params {
  double Fz0 = 500.0;  // Nominal vertical load [N]

  // Pure lateral coefficients
  double pCy1 = 1.38;
  double pDy1 = 1.65;
  double pDy2 = -0.18;  // Load sensitivity (negative = mu drops with load)
  double pDy3 = 1.5;    // Camber sensitivity on peak mu
  double pEy1 = -0.5;
  double pEy2 = 0.0;
  double pEy3 = 0.0;
  double pEy4 = 0.0;
  double pKy1 = 14.0;   // Cornering stiffness scaling
  double pKy2 = 1.8;    // Load at which cornering stiffness peaks (x Fz0)
  double pKy3 = 0.2;    // Camber sensitivity on cornering stiffness

  // Pure longitudinal coefficients
  double pCx1 = 1.55;
  double pDx1 = 1.55;
  double pDx2 = -0.15;
  double pEx1 = -0.2;
  double pEx2 = 0.0;
  double pEx3 = 0.0;
  double pKx1 = 18.0;
  double pKx2 = 0.0;
  double pKx3 = 0.0;

  // Combined slip weighting coefficients (Fy under longitudinal slip kappa)
  double rBy1 = 8.0;
  double rBy2 = 6.0;
  double rBy3 = 0.0;
  double rCy1 = 1.05;

  // Combined slip weighting coefficients (Fx under lateral slip alpha)
  double rBx1 = 9.0;
  double rBx2 = 7.0;
  double rCx1 = 1.05;

  // Static camber angle [rad] (negative = top of tire tilted inward)
  double gamma_front = -0.026;  // -1.5 deg
  double gamma_rear = -0.026;

  static MF52Params fromJson(const std::string& file);
};

class MF52Tire : public ITireModel {
 public:
  explicit MF52Tire(const MF52Params& front_params);
  MF52Tire(const MF52Params& front_params, const MF52Params& rear_params);

  // Full MF 5.2 pure + combined slip evaluation given slip angle alpha [rad],
  // longitudinal slip ratio kappa [-], normal load F_N [N], and camber [rad].
  TireOutput computeForcesWithSlip(double alpha, double kappa, double F_N,
                                   double gamma, bool is_front) const;

  // ITireModel interface: maps commanded Fx_cmd to an effective slip ratio
  // kappa_eff and applies MF 5.2 combined-slip weighting G_yk(kappa, alpha).
  TireOutput computeForces(double alpha, double Fx_cmd, double F_N,
                           bool is_front) const override;

  TireOutput computeForcesFromSlip(double alpha, double kappa, double F_N,
                                   bool is_front) const override;

 private:
  static double pureFy(const MF52Params& p, double alpha, double Fz,
                       double gamma);
  static double pureFx(const MF52Params& p, double kappa, double Fz,
                       double* Dx_out = nullptr, double* Kx_out = nullptr);
  static double combinedGyk(const MF52Params& p, double kappa, double alpha);
  static double combinedGxa(const MF52Params& p, double alpha, double kappa);

  MF52Params front_params_;
  MF52Params rear_params_;
};

// -----------------------------------------------------------------------------
// Powertrain Model Interface & Default Electric Motor Implementation
// -----------------------------------------------------------------------------

struct PowertrainOutput {
  double F_drive_total;  // Total drive force at driven axle [N] (>= 0)
  double F_brake_front;  // Total front axle braking force [N] (<= 0)
  double F_brake_rear;   // Total rear axle braking force [N] (<= 0)
  double F_rolling_res;  // Total rolling resistance [N] (<= 0)
};

class IPowertrainModel {
 public:
  virtual ~IPowertrainModel() = default;

  // Compute longitudinal powertrain and braking forces at longitudinal speed
  // vx [m/s], throttle D in [0, 1], and brake B in [0, 1].
  virtual PowertrainOutput computeForces(double vx, double D,
                                         double B) const = 0;
};

class ElectricMotorModel : public IPowertrainModel {
 public:
  explicit ElectricMotorModel(const Param& param);

  PowertrainOutput computeForces(double vx, double D, double B) const override;

 private:
  Param param_;
};

// Internal Combustion Engine + sequential gearbox parameters (e.g. GT3 car).
struct ICEGearboxParams {
  std::vector<double> rpm_grid = {1500.0, 3000.0, 4500.0, 6000.0, 7500.0,
                                  8500.0};
  std::vector<double> torque_nm = {280.0, 410.0, 470.0, 505.0, 490.0, 445.0};
  double engine_brake_nm = 65.0;  // Engine braking torque at redline when D == 0
  double rpm_idle = 1500.0;
  double rpm_redline = 8500.0;
  double rpm_upshift = 8200.0;
  double rpm_downshift = 5200.0;

  std::vector<double> gear_ratios = {2.95, 2.15, 1.68, 1.36, 1.13, 0.96};
  double final_drive = 3.85;
  double wheel_radius = 0.335;   // Effective tire rolling radius [m]
  double drivetrain_eff = 0.90;  // Mechanical efficiency

  static ICEGearboxParams fromJson(const std::string& file);
};

class ICEGearboxModel : public IPowertrainModel {
 public:
  ICEGearboxModel(const Param& param, const ICEGearboxParams& ice_params);

  PowertrainOutput computeForces(double vx, double D, double B) const override;

  // Returns active 1-indexed gear and engine RPM for a given vehicle speed vx.
  std::pair<int, double> getGearAndRpm(double vx) const;

 private:
  double interpolateMaxTorque(double rpm) const;

  Param param_;
  ICEGearboxParams ice_;
};

// -----------------------------------------------------------------------------
// Differential Model Interface & Default Open Differential
// -----------------------------------------------------------------------------

struct AxleSplit {
  double left;
  double right;
};

class IDifferentialModel {
 public:
  virtual ~IDifferentialModel() = default;

  // Split total driven-axle longitudinal force between left and right wheels.
  virtual AxleSplit splitDriveForce(double F_drive_total, double F_N_left,
                                    double F_N_right,
                                    double yaw_rate) const = 0;
};

class OpenDifferential : public IDifferentialModel {
 public:
  AxleSplit splitDriveForce(double F_drive_total, double F_N_left,
                            double F_N_right, double yaw_rate) const override;
};

// Mechanical + viscous Limited-Slip Differential (LSD) for RWD/GT3 traction.
struct LSDParams {
  double locking_drive = 0.45;    // Load-sensitive bias under drive [0, 1]
  double locking_coast = 0.25;    // Load-sensitive bias under coast [0, 1]
  double preload_force = 250.0;   // Max yaw-damping lock force at wheel [N]
  double viscous_gain = 400.0;    // Viscous locking slope [N / (rad/s)]
};

class LimitedSlipDifferential : public IDifferentialModel {
 public:
  explicit LimitedSlipDifferential(const LSDParams& params = LSDParams{});

  AxleSplit splitDriveForce(double F_drive_total, double F_N_left,
                            double F_N_right, double yaw_rate) const override;

 private:
  LSDParams lsd_;
};

}  // namespace mpcc

#endif  // MPCC_SIM_COMPONENTS_H
