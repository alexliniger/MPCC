// Copyright 2019 Alexander Liniger
// Licensed under the Apache License, Version 2.0

#ifndef MPCC_SIM_MODEL_H
#define MPCC_SIM_MODEL_H

#include <array>
#include <memory>
#include <string>

#include "Config/params.h"
#include "Config/types.h"
#include "Model/sim_components.h"

namespace mpcc {

// Interface for stateful simulation models
class ISimModel {
 public:
  virtual ~ISimModel() = default;

  // Initialize the internal complex state from a simple MPC state
  virtual void initialize(const State& x) = 0;

  // Step the internal complex state forward
  virtual void step(const Input& input, double dt) = 0;

  // Extract the rigid body position for track projection
  virtual double getX() const = 0;
  virtual double getY() const = 0;

  // Extract the simple MPC state from the current internal complex state
  virtual State getMPCCState(double s_approx, double vs) const = 0;
};

struct SimState {
  double X = 0.0;
  double Y = 0.0;
  double psi = 0.0;
  double vx = 0.0;
  double vy = 0.0;
  double r = 0.0;
  // Actual actuator states applied to vehicle
  double delta = 0.0;
  double D = 0.0;
  double B = 0.0;
  // Commanded actuator states (differ from actual when actuator lag > 0)
  double delta_cmd = 0.0;
  double D_cmd = 0.0;
  double B_cmd = 0.0;
  // Wheel angular velocities [rad/s] (used when wheel dynamics are enabled)
  double omega_fl = 0.0;
  double omega_fr = 0.0;
  double omega_rl = 0.0;
  double omega_rr = 0.0;
};

struct ActuatorBounds {
  double D_min = 0.0;
  double D_max = 1.0;
  double B_min = 0.0;
  double B_max = 1.0;
  double delta_min = -0.5;
  double delta_max = 0.5;
};

// First-order actuator lag time constants [s] (0.0 = instantaneous)
struct ActuatorLagParams {
  double tau_delta = 0.0;
  double tau_D = 0.0;
  double tau_B = 0.0;
};

// Optional 4-wheel angular-velocity / longitudinal-slip dynamics + ABS / TC
struct WheelDynamicsParams {
  bool enabled = false;
  double wheel_inertia = 1.2;    // Rotational inertia per wheel [kg m^2]
  double wheel_radius = 0.335;   // Effective rolling radius [m]
  bool enable_abs = false;
  double abs_kappa_thresh = -0.12;  // Slip ratio threshold to trigger ABS
  bool enable_tc = false;
  double tc_kappa_thresh = 0.12;    // Slip ratio threshold to trigger TC
};

// Shared base class for RK4-integrated vehicle simulation plants
class BaseSimModel : public ISimModel {
 public:
  BaseSimModel(double Ts, const std::string& param_path);

  void initialize(const State& x) override;
  void step(const Input& input, double dt) override;

  void setActuatorBounds(const ActuatorBounds& bounds) {
    actuator_bounds_ = bounds;
  }

  void setActuatorLag(const ActuatorLagParams& lag) { actuator_lag_ = lag; }

  double getX() const override { return x_sim_.X; }
  double getY() const override { return x_sim_.Y; }

  State getMPCCState(double s_approx, double vs) const override;

 protected:
  virtual SimState getDerivative(const SimState& s, const Input& u) const = 0;
  virtual int getSubsteps() const { return 10; }

  void applyActuatorDerivatives(const SimState& s, const Input& u,
                                SimState* ds) const;
  void clampState(SimState* s) const;

  Param param_;
  double Ts_;
  SimState x_sim_;
  ActuatorBounds actuator_bounds_;
  ActuatorLagParams actuator_lag_;
};

// -----------------------------------------------------------------------------
// Bicycle Model Implementation
// -----------------------------------------------------------------------------
class BicycleSimModel : public BaseSimModel {
 public:
  BicycleSimModel(double Ts, const std::string& param_path);

 private:
  struct NormalForces {
    double F_N_front;
    double F_N_rear;
  };

  struct AeroForces {
    double F_downforce;
    double F_drag;
  };

  struct SlipAngles {
    double alpha_f;
    double alpha_r;
  };

  struct TireForces {
    double Fy_f;
    double Fy_r;
    double Fx_f;
    double Fx_r;
  };

  AeroForces getAeroForces(const SimState& state) const;
  NormalForces getNormalForces(const SimState& state,
                               const AeroForces& aero) const;
  SlipAngles getSlipAngles(const SimState& state) const;
  TireForces getTireForces(const SimState& state, const SlipAngles& alpha,
                           const NormalForces& F_N) const;

  SimState getDerivative(const SimState& s, const Input& u) const override;
};

// -----------------------------------------------------------------------------
// Four Wheel Model Implementation (Modular Tire / Powertrain / Differential)
// -----------------------------------------------------------------------------
class FourWheelSimModel : public BaseSimModel {
 public:
  FourWheelSimModel(double Ts, const std::string& param_path);
  FourWheelSimModel(double Ts, const std::string& param_path,
                    std::unique_ptr<ITireModel> tire_model,
                    std::unique_ptr<IPowertrainModel> powertrain_model,
                    std::unique_ptr<IDifferentialModel> diff_model);

  void initialize(const State& x) override;
  void setWheelDynamics(const WheelDynamicsParams& wd);
  std::array<double, 4> getWheelSlipRatios() const;

 private:
  struct NormalForces {
    double F_N_fl;
    double F_N_fr;
    double F_N_rl;
    double F_N_rr;
  };

  struct AeroForces {
    double F_downforce_f;
    double F_downforce_r;
    double F_drag;
  };

  struct SteeringAngles {
    double delta_l;
    double delta_r;
  };

  struct SlipAngles {
    double alpha_fl;
    double alpha_fr;
    double alpha_rl;
    double alpha_rr;
  };

  AeroForces getAeroForces(const SimState& state) const;
  NormalForces getNormalForces(const SimState& state, const AeroForces& aero,
                               double ax, double ay) const;
  SteeringAngles getAckermannAngles(double delta) const;
  SlipAngles getSlipAngles(const SimState& state,
                           const SteeringAngles& steer) const;

  SimState getDerivative(const SimState& s, const Input& u) const override;
  int getSubsteps() const override { return wheel_dyn_.enabled ? 25 : 10; }

  std::unique_ptr<ITireModel> tire_model_;
  std::unique_ptr<IPowertrainModel> powertrain_model_;
  std::unique_ptr<IDifferentialModel> diff_model_;
  WheelDynamicsParams wheel_dyn_;
};

}  // namespace mpcc

#endif  // MPCC_SIM_MODEL_H
