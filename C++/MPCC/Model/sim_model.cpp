// Copyright 2019 Alexander Liniger
// Licensed under the Apache License, Version 2.0

#include "Model/sim_model.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <utility>

namespace mpcc {

// -----------------------------------------------------------------------------
// BaseSimModel Implementation
// -----------------------------------------------------------------------------

BaseSimModel::BaseSimModel(double Ts, const std::string& param_path)
    : param_(param_path), Ts_(Ts) {}

void BaseSimModel::initialize(const State& x) {
  x_sim_.X = x.X;
  x_sim_.Y = x.Y;
  x_sim_.psi = x.phi;
  x_sim_.vx = x.vx;
  x_sim_.vy = x.vy;
  x_sim_.r = x.r;
  x_sim_.delta = x.delta;
  x_sim_.D = x.D;
  x_sim_.B = x.B;
  x_sim_.delta_cmd = x.delta;
  x_sim_.D_cmd = x.D;
  x_sim_.B_cmd = x.B;
  x_sim_.omega_fl = 0.0;
  x_sim_.omega_fr = 0.0;
  x_sim_.omega_rl = 0.0;
  x_sim_.omega_rr = 0.0;
  clampState(&x_sim_);
}

void BaseSimModel::applyActuatorDerivatives(const SimState& s, const Input& u,
                                            SimState* ds) const {
  ds->delta_cmd = u.dDelta;
  ds->D_cmd = u.dD;
  ds->B_cmd = u.dB;

  ds->delta = (actuator_lag_.tau_delta > 0.0)
                  ? (s.delta_cmd - s.delta) / actuator_lag_.tau_delta
                  : u.dDelta;
  ds->D = (actuator_lag_.tau_D > 0.0) ? (s.D_cmd - s.D) / actuator_lag_.tau_D
                                      : u.dD;
  ds->B = (actuator_lag_.tau_B > 0.0) ? (s.B_cmd - s.B) / actuator_lag_.tau_B
                                      : u.dB;
}

void BaseSimModel::clampState(SimState* s) const {
  s->D = std::clamp(s->D, actuator_bounds_.D_min, actuator_bounds_.D_max);
  s->B = std::clamp(s->B, actuator_bounds_.B_min, actuator_bounds_.B_max);
  s->delta = std::clamp(s->delta, actuator_bounds_.delta_min,
                        actuator_bounds_.delta_max);
  s->D_cmd =
      std::clamp(s->D_cmd, actuator_bounds_.D_min, actuator_bounds_.D_max);
  s->B_cmd =
      std::clamp(s->B_cmd, actuator_bounds_.B_min, actuator_bounds_.B_max);
  s->delta_cmd = std::clamp(s->delta_cmd, actuator_bounds_.delta_min,
                            actuator_bounds_.delta_max);
  if (s->vx < 0.0) {
    s->vx = 0.0;
  }
  s->omega_fl = std::max(s->omega_fl, 0.0);
  s->omega_fr = std::max(s->omega_fr, 0.0);
  s->omega_rl = std::max(s->omega_rl, 0.0);
  s->omega_rr = std::max(s->omega_rr, 0.0);
}

void BaseSimModel::step(const Input& input, double dt) {
  const int n_sub = getSubsteps();
  const double h = dt / static_cast<double>(n_sub);

  auto add_scaled_derivative = [this](const SimState& s, const SimState& ds,
                                      double scale) {
    SimState res = s;
    res.X += ds.X * scale;
    res.Y += ds.Y * scale;
    res.psi += ds.psi * scale;
    res.vx += ds.vx * scale;
    res.vy += ds.vy * scale;
    res.r += ds.r * scale;
    res.delta += ds.delta * scale;
    res.D += ds.D * scale;
    res.B += ds.B * scale;
    res.delta_cmd += ds.delta_cmd * scale;
    res.D_cmd += ds.D_cmd * scale;
    res.B_cmd += ds.B_cmd * scale;
    res.omega_fl += ds.omega_fl * scale;
    res.omega_fr += ds.omega_fr * scale;
    res.omega_rl += ds.omega_rl * scale;
    res.omega_rr += ds.omega_rr * scale;
    clampState(&res);
    return res;
  };

  for (int i = 0; i < n_sub; i++) {
    const SimState k1 = getDerivative(x_sim_, input);
    const SimState k2 =
        getDerivative(add_scaled_derivative(x_sim_, k1, h / 2.0), input);
    const SimState k3 =
        getDerivative(add_scaled_derivative(x_sim_, k2, h / 2.0), input);
    const SimState k4 =
        getDerivative(add_scaled_derivative(x_sim_, k3, h), input);

    x_sim_.X += (h / 6.0) * (k1.X + 2.0 * k2.X + 2.0 * k3.X + k4.X);
    x_sim_.Y += (h / 6.0) * (k1.Y + 2.0 * k2.Y + 2.0 * k3.Y + k4.Y);
    x_sim_.psi += (h / 6.0) * (k1.psi + 2.0 * k2.psi + 2.0 * k3.psi + k4.psi);
    x_sim_.vx += (h / 6.0) * (k1.vx + 2.0 * k2.vx + 2.0 * k3.vx + k4.vx);
    x_sim_.vy += (h / 6.0) * (k1.vy + 2.0 * k2.vy + 2.0 * k3.vy + k4.vy);
    x_sim_.r += (h / 6.0) * (k1.r + 2.0 * k2.r + 2.0 * k3.r + k4.r);
    x_sim_.delta +=
        (h / 6.0) * (k1.delta + 2.0 * k2.delta + 2.0 * k3.delta + k4.delta);
    x_sim_.D += (h / 6.0) * (k1.D + 2.0 * k2.D + 2.0 * k3.D + k4.D);
    x_sim_.B += (h / 6.0) * (k1.B + 2.0 * k2.B + 2.0 * k3.B + k4.B);
    x_sim_.delta_cmd += (h / 6.0) * (k1.delta_cmd + 2.0 * k2.delta_cmd +
                                     2.0 * k3.delta_cmd + k4.delta_cmd);
    x_sim_.D_cmd +=
        (h / 6.0) * (k1.D_cmd + 2.0 * k2.D_cmd + 2.0 * k3.D_cmd + k4.D_cmd);
    x_sim_.B_cmd +=
        (h / 6.0) * (k1.B_cmd + 2.0 * k2.B_cmd + 2.0 * k3.B_cmd + k4.B_cmd);
    x_sim_.omega_fl += (h / 6.0) * (k1.omega_fl + 2.0 * k2.omega_fl +
                                    2.0 * k3.omega_fl + k4.omega_fl);
    x_sim_.omega_fr += (h / 6.0) * (k1.omega_fr + 2.0 * k2.omega_fr +
                                    2.0 * k3.omega_fr + k4.omega_fr);
    x_sim_.omega_rl += (h / 6.0) * (k1.omega_rl + 2.0 * k2.omega_rl +
                                    2.0 * k3.omega_rl + k4.omega_rl);
    x_sim_.omega_rr += (h / 6.0) * (k1.omega_rr + 2.0 * k2.omega_rr +
                                    2.0 * k3.omega_rr + k4.omega_rr);
    clampState(&x_sim_);
  }
}

State BaseSimModel::getMPCCState(double s_approx, double vs) const {
  State x;
  x.X = x_sim_.X;
  x.Y = x_sim_.Y;
  x.phi = x_sim_.psi;
  x.vx = x_sim_.vx;
  x.vy = x_sim_.vy;
  x.r = x_sim_.r;
  x.s = s_approx;
  x.D = x_sim_.D;
  x.B = x_sim_.B;
  x.delta = x_sim_.delta;
  x.vs = vs;
  return x;
}

// -----------------------------------------------------------------------------
// Bicycle Model Implementation
// -----------------------------------------------------------------------------

BicycleSimModel::BicycleSimModel(double Ts, const std::string& param_path)
    : BaseSimModel(Ts, param_path) {}

BicycleSimModel::AeroForces BicycleSimModel::getAeroForces(
    const SimState& state) const {
  AeroForces aero;
  aero.F_downforce =
      0.5 * param_.rho * param_.S * param_.Cl * state.vx * state.vx;
  aero.F_drag = -0.5 * param_.rho * param_.S * param_.Cr2 * state.vx * state.vx;
  return aero;
}

BicycleSimModel::NormalForces BicycleSimModel::getNormalForces(
    const SimState& /*state*/, const AeroForces& aero) const {
  NormalForces F_N;
  F_N.F_N_front = param_.aero_split_front * aero.F_downforce +
                  (param_.lr / (param_.lf + param_.lr)) * param_.m * param_.g;
  F_N.F_N_rear = (1.0 - param_.aero_split_front) * aero.F_downforce +
                 (param_.lf / (param_.lf + param_.lr)) * param_.m * param_.g;
  return F_N;
}

BicycleSimModel::SlipAngles BicycleSimModel::getSlipAngles(
    const SimState& state) const {
  SlipAngles alpha;
  alpha.alpha_f =
      std::atan((state.vy + state.r * param_.lf) / std::max(state.vx, 1.0)) -
      state.delta;
  alpha.alpha_r =
      std::atan((state.vy - state.r * param_.lr) / std::max(state.vx, 1.0));
  return alpha;
}

BicycleSimModel::TireForces BicycleSimModel::getTireForces(
    const SimState& state, const SlipAngles& alpha,
    const NormalForces& F_N) const {
  const double v_sign = std::tanh(std::max(state.vx, 0.0) / 0.2);
  TireForces F_tire;
  F_tire.Fy_f = F_N.F_N_front * param_.Df *
                std::sin(param_.Cf * std::atan(param_.Bf * alpha.alpha_f));
  F_tire.Fy_r = F_N.F_N_rear * param_.Dr *
                std::sin(param_.Cr * std::atan(param_.Br * alpha.alpha_r));

  F_tire.Fx_f = (-param_.CBf * state.B - param_.Cr0 * 0.5) * v_sign;
  F_tire.Fx_r = std::max(param_.Cm1 * state.D - param_.Cm2 * state.D * state.vx,
                         0.0) +
                (-param_.CBr * state.B - param_.Cr0 * 0.5) * v_sign;
  return F_tire;
}

SimState BicycleSimModel::getDerivative(const SimState& s,
                                        const Input& u) const {
  SimState ds;

  AeroForces aero = getAeroForces(s);
  NormalForces F_N = getNormalForces(s, aero);
  SlipAngles alpha = getSlipAngles(s);
  TireForces F_tire = getTireForces(s, alpha, F_N);

  // Dynamics
  ds.X = s.vx * std::cos(s.psi) - s.vy * std::sin(s.psi);
  ds.Y = s.vx * std::sin(s.psi) + s.vy * std::cos(s.psi);
  ds.psi = s.r;
  ds.vx = 1.0 / param_.m *
          (F_tire.Fx_r + aero.F_drag - F_tire.Fy_f * std::sin(s.delta) +
           F_tire.Fx_f * std::cos(s.delta) + param_.m * s.vy * s.r);
  ds.vy = 1.0 / param_.m *
          (F_tire.Fy_r + F_tire.Fx_f * std::sin(s.delta) +
           F_tire.Fy_f * std::cos(s.delta) - param_.m * s.vx * s.r);
  ds.r = 1.0 / param_.Iz *
         (-F_tire.Fy_r * param_.lr +
          (F_tire.Fx_f * std::sin(s.delta) + F_tire.Fy_f * std::cos(s.delta)) *
              param_.lf);

  applyActuatorDerivatives(s, u, &ds);

  return ds;
}

// -----------------------------------------------------------------------------
// Four Wheel Model Implementation
// -----------------------------------------------------------------------------

FourWheelSimModel::FourWheelSimModel(double Ts, const std::string& param_path)
    : BaseSimModel(Ts, param_path),
      tire_model_(std::make_unique<SimplePacejkaTire>(param_)),
      powertrain_model_(std::make_unique<ElectricMotorModel>(param_)),
      diff_model_(std::make_unique<OpenDifferential>()) {}

FourWheelSimModel::FourWheelSimModel(
    double Ts, const std::string& param_path,
    std::unique_ptr<ITireModel> tire_model,
    std::unique_ptr<IPowertrainModel> powertrain_model,
    std::unique_ptr<IDifferentialModel> diff_model)
    : BaseSimModel(Ts, param_path),
      tire_model_(std::move(tire_model)),
      powertrain_model_(std::move(powertrain_model)),
      diff_model_(std::move(diff_model)) {}

void FourWheelSimModel::initialize(const State& x) {
  BaseSimModel::initialize(x);
  if (wheel_dyn_.enabled && wheel_dyn_.wheel_radius > 0.0) {
    const double omega0 = std::max(x_sim_.vx, 0.0) / wheel_dyn_.wheel_radius;
    x_sim_.omega_fl = omega0;
    x_sim_.omega_fr = omega0;
    x_sim_.omega_rl = omega0;
    x_sim_.omega_rr = omega0;
  }
}

void FourWheelSimModel::setWheelDynamics(const WheelDynamicsParams& wd) {
  wheel_dyn_ = wd;
  if (wheel_dyn_.enabled && wheel_dyn_.wheel_radius > 0.0) {
    const double omega0 = std::max(x_sim_.vx, 0.0) / wheel_dyn_.wheel_radius;
    x_sim_.omega_fl = omega0;
    x_sim_.omega_fr = omega0;
    x_sim_.omega_rl = omega0;
    x_sim_.omega_rr = omega0;
  }
}

std::array<double, 4> FourWheelSimModel::getWheelSlipRatios() const {
  if (!wheel_dyn_.enabled || wheel_dyn_.wheel_radius <= 0.0) {
    return {0.0, 0.0, 0.0, 0.0};
  }
  const double Rw = wheel_dyn_.wheel_radius;
  auto slip = [Rw](double omega, double vx_w) {
    const double denom = std::max(std::abs(vx_w), 1.0);
    return std::clamp((omega * Rw - vx_w) / denom, -0.5, 0.5);
  };
  return {
      slip(x_sim_.omega_fl, std::max(x_sim_.vx - param_.tf * x_sim_.r, 0.5)),
      slip(x_sim_.omega_fr, std::max(x_sim_.vx + param_.tf * x_sim_.r, 0.5)),
      slip(x_sim_.omega_rl, std::max(x_sim_.vx - param_.tr * x_sim_.r, 0.5)),
      slip(x_sim_.omega_rr, std::max(x_sim_.vx + param_.tr * x_sim_.r, 0.5))};
}

FourWheelSimModel::AeroForces FourWheelSimModel::getAeroForces(
    const SimState& state) const {
  AeroForces aero;
  const double F_aero =
      0.5 * param_.rho * param_.S * param_.Cl * state.vx * state.vx;
  aero.F_downforce_f = F_aero * param_.aero_split_front * 0.5;
  aero.F_downforce_r = F_aero * (1.0 - param_.aero_split_front) * 0.5;
  aero.F_drag = -0.5 * param_.rho * param_.S * param_.Cr2 * state.vx * state.vx;
  return aero;
}

FourWheelSimModel::NormalForces FourWheelSimModel::getNormalForces(
    const SimState& /*state*/, const AeroForces& aero, double ax,
    double ay) const {
  NormalForces F_N;
  const double L = param_.lf + param_.lr;
  const double TW_f = 2.0 * param_.tf;
  const double TW_r = 2.0 * param_.tr;

  const double F_Nf_s = param_.m * param_.g * (param_.lr / L);
  const double F_Nr_s = param_.m * param_.g * (param_.lf / L);

  const double dF_long = (0.5 * param_.h_cg / L) * param_.m * ax;
  const double dF_lat_f = (0.5 * param_.h_cg / TW_f) * param_.m * ay;
  const double dF_lat_r = (0.5 * param_.h_cg / TW_r) * param_.m * ay;

  F_N.F_N_fl = std::max(aero.F_downforce_f + 0.5 * F_Nf_s - dF_long - dF_lat_f,
                        0.0);
  F_N.F_N_fr = std::max(aero.F_downforce_f + 0.5 * F_Nf_s - dF_long + dF_lat_f,
                        0.0);
  F_N.F_N_rl = std::max(aero.F_downforce_r + 0.5 * F_Nr_s + dF_long - dF_lat_r,
                        0.0);
  F_N.F_N_rr = std::max(aero.F_downforce_r + 0.5 * F_Nr_s + dF_long + dF_lat_r,
                        0.0);

  return F_N;
}

FourWheelSimModel::SteeringAngles FourWheelSimModel::getAckermannAngles(
    double delta) const {
  const double L = param_.lf + param_.lr;
  const double TW_f = 2.0 * param_.tf;
  const double ackermann_term = (TW_f / (2.0 * L)) * delta * delta;
  return {delta + ackermann_term, delta - ackermann_term};
}

FourWheelSimModel::SlipAngles FourWheelSimModel::getSlipAngles(
    const SimState& state, const SteeringAngles& steer) const {
  SlipAngles alpha;
  alpha.alpha_fl = std::atan((state.vy + param_.lf * state.r) /
                             std::max(state.vx - param_.tf * state.r, 1e-6)) -
                   steer.delta_l;
  alpha.alpha_fr = std::atan((state.vy + param_.lf * state.r) /
                             std::max(state.vx + param_.tf * state.r, 1e-6)) -
                   steer.delta_r;
  alpha.alpha_rl = std::atan((state.vy - param_.lr * state.r) /
                             std::max(state.vx - param_.tr * state.r, 1e-6));
  alpha.alpha_rr = std::atan((state.vy - param_.lr * state.r) /
                             std::max(state.vx + param_.tr * state.r, 1e-6));
  return alpha;
}

SimState FourWheelSimModel::getDerivative(const SimState& s,
                                          const Input& u) const {
  SimState ds;

  const AeroForces aero = getAeroForces(s);
  const PowertrainOutput pt = powertrain_model_->computeForces(s.vx, s.D, s.B);

  // Approximate accelerations for quasi-static load transfer
  const double ax = (pt.F_drive_total + pt.F_brake_front + pt.F_brake_rear +
                     pt.F_rolling_res + aero.F_drag) /
                    param_.m;
  const double ay = s.vx * s.r;

  const NormalForces F_N = getNormalForces(s, aero, ax, ay);
  const SteeringAngles steer = getAckermannAngles(s.delta);
  const SlipAngles alpha = getSlipAngles(s, steer);

  // Commanded wheel longitudinal forces
  const AxleSplit rear_drive =
      diff_model_->splitDriveForce(pt.F_drive_total, F_N.F_N_rl, F_N.F_N_rr, s.r);
  double Fx_cmd_fl = 0.5 * pt.F_brake_front + 0.25 * pt.F_rolling_res;
  double Fx_cmd_fr = 0.5 * pt.F_brake_front + 0.25 * pt.F_rolling_res;
  double Fx_cmd_rl =
      rear_drive.left + 0.5 * pt.F_brake_rear + 0.25 * pt.F_rolling_res;
  double Fx_cmd_rr =
      rear_drive.right + 0.5 * pt.F_brake_rear + 0.25 * pt.F_rolling_res;

  TireOutput F_fl, F_fr, F_rl, F_rr;
  if (wheel_dyn_.enabled && wheel_dyn_.wheel_radius > 0.0 &&
      wheel_dyn_.wheel_inertia > 0.0) {
    const double Rw = wheel_dyn_.wheel_radius;
    const double Iw = wheel_dyn_.wheel_inertia;
    auto eval_wheel = [&](double alpha_w, double omega_w, double vx_w,
                          double F_N_w, double Fx_cmd_w, bool is_front,
                          double* d_omega_out) -> TireOutput {
      const double denom = std::max(std::abs(vx_w), 1.0);
      const double kappa = std::clamp((omega_w * Rw - vx_w) / denom, -0.5, 0.5);

      double Fx_mod = Fx_cmd_w;
      // ABS: modulate braking torque when wheel slip exceeds lockup threshold
      if (wheel_dyn_.enable_abs && Fx_mod < 0.0 &&
          kappa < wheel_dyn_.abs_kappa_thresh) {
        const double scale = std::clamp(
            1.0 - (wheel_dyn_.abs_kappa_thresh - kappa) / 0.08, 0.15, 1.0);
        Fx_mod *= scale;
      }
      // TC: modulate positive rear drive torque when wheel spin exceeds limit
      if (wheel_dyn_.enable_tc && !is_front && Fx_mod > 0.0 &&
          kappa > wheel_dyn_.tc_kappa_thresh) {
        const double scale = std::clamp(
            1.0 - (kappa - wheel_dyn_.tc_kappa_thresh) / 0.08, 0.15, 1.0);
        Fx_mod *= scale;
      }

      const TireOutput out =
          tire_model_->computeForcesFromSlip(alpha_w, kappa, F_N_w, is_front);
      *d_omega_out = (Fx_mod - out.Fx) * Rw / Iw;
      return out;
    };

    F_fl = eval_wheel(alpha.alpha_fl, s.omega_fl,
                      std::max(s.vx - param_.tf * s.r, 0.5), F_N.F_N_fl,
                      Fx_cmd_fl, true, &ds.omega_fl);
    F_fr = eval_wheel(alpha.alpha_fr, s.omega_fr,
                      std::max(s.vx + param_.tf * s.r, 0.5), F_N.F_N_fr,
                      Fx_cmd_fr, true, &ds.omega_fr);
    F_rl = eval_wheel(alpha.alpha_rl, s.omega_rl,
                      std::max(s.vx - param_.tr * s.r, 0.5), F_N.F_N_rl,
                      Fx_cmd_rl, false, &ds.omega_rl);
    F_rr = eval_wheel(alpha.alpha_rr, s.omega_rr,
                      std::max(s.vx + param_.tr * s.r, 0.5), F_N.F_N_rr,
                      Fx_cmd_rr, false, &ds.omega_rr);
  } else {
    // Per-wheel tire forces (algebraic combined-slip via ITireModel)
    F_fl =
        tire_model_->computeForces(alpha.alpha_fl, Fx_cmd_fl, F_N.F_N_fl, true);
    F_fr =
        tire_model_->computeForces(alpha.alpha_fr, Fx_cmd_fr, F_N.F_N_fr, true);
    F_rl = tire_model_->computeForces(alpha.alpha_rl, Fx_cmd_rl, F_N.F_N_rl,
                                      false);
    F_rr = tire_model_->computeForces(alpha.alpha_rr, Fx_cmd_rr, F_N.F_N_rr,
                                      false);
  }

  // Project front wheel forces into vehicle body frame using individual
  // Ackermann angles
  const double cos_l = std::cos(steer.delta_l);
  const double sin_l = std::sin(steer.delta_l);
  const double cos_r = std::cos(steer.delta_r);
  const double sin_r = std::sin(steer.delta_r);

  const double Fx_body_fl = F_fl.Fx * cos_l - F_fl.Fy * sin_l;
  const double Fy_body_fl = F_fl.Fx * sin_l + F_fl.Fy * cos_l;
  const double Fx_body_fr = F_fr.Fx * cos_r - F_fr.Fy * sin_r;
  const double Fy_body_fr = F_fr.Fx * sin_r + F_fr.Fy * cos_r;

  // Rigid-body kinematics & dynamics
  ds.X = s.vx * std::cos(s.psi) - s.vy * std::sin(s.psi);
  ds.Y = s.vx * std::sin(s.psi) + s.vy * std::cos(s.psi);
  ds.psi = s.r;

  const double Fx_total =
      Fx_body_fl + Fx_body_fr + F_rl.Fx + F_rr.Fx + aero.F_drag;
  const double Fy_total = Fy_body_fl + Fy_body_fr + F_rl.Fy + F_rr.Fy;
  const double Mz_total =
      (Fy_body_fl + Fy_body_fr) * param_.lf -
      (Fx_body_fl - Fx_body_fr) * param_.tf -
      (F_rl.Fy + F_rr.Fy) * param_.lr - (F_rl.Fx - F_rr.Fx) * param_.tr;

  ds.vx = Fx_total / param_.m + s.vy * s.r;
  ds.vy = Fy_total / param_.m - s.vx * s.r;
  ds.r = Mz_total / param_.Iz;

  applyActuatorDerivatives(s, u, &ds);

  return ds;
}

}  // namespace mpcc
