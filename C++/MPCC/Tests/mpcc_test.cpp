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

#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "Config/config.h"
#include "Config/params.h"
#include "Config/track.h"
#include "Config/types.h"
#include "Constraints/bounds.h"
#include "Constraints/constraints.h"
#include "Cost/cost.h"
#include "MPC/mpc.h"
#include "Model/integrator.h"
#include "Model/model.h"
#include "Model/sim_model.h"
#include "Spline/boost_splines.h"

namespace mpcc {
namespace {

using json = nlohmann::json;

PathToJson loadTestPaths(double* ts_out = nullptr) {
  const std::string base = "../";
  std::ifstream iConfig(base + "Params/config.json");
  if (!iConfig.is_open()) {
    throw std::runtime_error("Could not open ../Params/config.json");
  }
  json cfg;
  iConfig >> cfg;
  if (ts_out != nullptr) {
    *ts_out = cfg["Ts"];
  }
  return {base + std::string(cfg["model_path"]),
          base + std::string(cfg["cost_path"]),
          base + std::string(cfg["bounds_path"]),
          base + std::string(cfg["track_path"]),
          base + std::string(cfg["normalization_path"]),
          base + std::string(cfg["adcodegen_path"])};
}

TrackFull makeCircularTrack(double radius, int n_points, double width = 5.0) {
  const double length = 2.0 * PI * radius;
  Eigen::VectorXd s = Eigen::VectorXd::LinSpaced(n_points, 0.0, length);
  Eigen::VectorXd X(n_points), Y(n_points);
  Eigen::VectorXd X_i(n_points), Y_i(n_points);
  Eigen::VectorXd X_o(n_points), Y_o(n_points);
  Eigen::VectorXd n_left = Eigen::VectorXd::Constant(n_points, width);
  Eigen::VectorXd n_right = Eigen::VectorXd::Constant(n_points, -width);
  Eigen::VectorXd v = Eigen::VectorXd::Constant(n_points, 25.0);

  for (int i = 0; i < n_points; ++i) {
    const double theta = s(i) / radius;
    X(i) = radius * std::cos(theta);
    Y(i) = radius * std::sin(theta);
    X_i(i) = (radius - width) * std::cos(theta);
    Y_i(i) = (radius - width) * std::sin(theta);
    X_o(i) = (radius + width) * std::cos(theta);
    Y_o(i) = (radius + width) * std::sin(theta);
  }
  return {X, Y, X_i, Y_i, X_o, Y_o, n_left, n_right, s, v};
}

TEST(BoostSplinesTest, DerivativesAndCurvatureOnCircle) {
  const PathToJson paths = loadTestPaths();
  const double R = 50.0;
  const TrackFull circle = makeCircularTrack(R, 400);

  BoostSplines spline(paths);
  spline.genSplines(circle);

  for (double theta : {0.3, 1.1, 2.4, 4.7}) {
    const double s = R * theta;
    const Eigen::Vector2d pos = spline.getPostion(s);
    const Eigen::Vector2d dpos = spline.getDerivative(s);
    const Eigen::Vector2d ddpos = spline.getSecondDerivative(s);
    const double kappa = spline.getCurvature(s);

    EXPECT_NEAR(pos(0), R * std::cos(theta), 1e-2);
    EXPECT_NEAR(pos(1), R * std::sin(theta), 1e-2);
    EXPECT_NEAR(dpos(0), -std::sin(theta), 1e-2);
    EXPECT_NEAR(dpos(1), std::cos(theta), 1e-2);
    // Verifies ddx and ddy are not swapped.
    EXPECT_NEAR(ddpos(0), -std::cos(theta) / R, 2e-3);
    EXPECT_NEAR(ddpos(1), -std::sin(theta) / R, 2e-3);
    EXPECT_NEAR(kappa, 1.0 / R, 2e-3);
  }
}

TEST(BoostSplinesTest, ProjectOnSplineAcrossWrapBoundary) {
  const PathToJson paths = loadTestPaths();
  const double R = 50.0;
  const TrackFull circle = makeCircularTrack(R, 400);

  BoostSplines spline(paths);
  spline.genSplines(circle);

  const double L = spline.getLength();
  State x;
  x.setZero();
  const double true_theta = 0.05;
  x.X = (R + 1.0) * std::cos(true_theta);
  x.Y = (R + 1.0) * std::sin(true_theta);
  // Start with a negative s_guess to verify unwrapping.
  x.s = -2.0;

  const double s_proj = spline.projectOnSpline(x);
  EXPECT_GE(s_proj, 0.0);
  EXPECT_LT(s_proj, L);
  EXPECT_NEAR(s_proj, R * true_theta, 0.1);
}

TEST(ModelTest, LinearizationMatchesFiniteDifferences) {
  double Ts = 0.05;
  const PathToJson paths = loadTestPaths(&Ts);
  Model model(Ts, paths);
  Integrator integrator(Ts, paths);

  State x;
  x.setZero();
  x.vx = 20.0;
  x.vy = 0.5;
  x.r = 0.2;
  x.D = 0.4;
  x.B = 0.0;
  x.delta = 0.05;
  x.vs = 20.0;

  Input u;
  u.setZero();
  u.dD = 0.5;
  u.dDelta = -0.1;

  // config.json uses n_steps = 2 substeps for ADCodeGen RK4
  State x_next = x;
  const int n_steps = 2;
  for (int i = 0; i < n_steps; ++i) {
    x_next = integrator.RK4(x_next, u, Ts / n_steps);
  }
  const LinModelMatrix lin = model.getLinModel(x, u, x_next);

  // Check g_d is zero when x_next matches multi-step RK4(x, u)
  EXPECT_LT(lin.g.norm(), 1e-10);

  // Finite-difference check on A and B against ForwardZero via getLinModel
  const double eps = 1e-5;
  const StateVector x_vec = stateToVector(x);
  const InputVector u_vec = inputToVector(u);
  for (int j = 0; j < NX; ++j) {
    StateVector xp = x_vec;
    StateVector xm = x_vec;
    xp(j) += eps;
    xm(j) -= eps;
    const StateVector fp = model.getLinModel(vectorToState(xp), u, x_next).g;
    const StateVector fm = model.getLinModel(vectorToState(xm), u, x_next).g;
    const StateVector fd_col = (fp - fm) / (2.0 * eps);
    EXPECT_LT((lin.A.col(j) - fd_col).norm(), 1e-4) << "Mismatch in A col " << j;
  }
  for (int j = 0; j < NU; ++j) {
    InputVector up = u_vec;
    InputVector um = u_vec;
    up(j) += eps;
    um(j) -= eps;
    const StateVector fp = model.getLinModel(x, vectorToInput(up), x_next).g;
    const StateVector fm = model.getLinModel(x, vectorToInput(um), x_next).g;
    const StateVector fd_col = (fp - fm) / (2.0 * eps);
    EXPECT_LT((lin.B.col(j) - fd_col).norm(), 1e-4) << "Mismatch in B col " << j;
  }
}

TEST(ConstraintsTest, TireConstraintLinearizationAndOffset) {
  const PathToJson paths = loadTestPaths();
  const TrackFull circle = makeCircularTrack(50.0, 400);
  BoostSplines spline(paths);
  spline.genSplines(circle);

  Constraints constraints(paths);

  State x;
  x.setZero();
  x.X = 50.0;
  x.Y = 0.0;
  x.phi = PI / 2.0;
  x.vx = 25.0;
  x.vy = 1.0;
  x.r = 0.4;
  x.s = 0.0;
  x.D = 0.5;
  x.B = 0.1;
  x.delta = 0.08;
  x.vs = 25.0;

  Input u;
  u.setZero();

  const ConstrainsMatrix cm = constraints.getConstraints(spline, x, u);

  // Verify delta-state upper bound du == -h(x) (no erroneous -C*x offset).
  const StateVector x_vec = stateToVector(x);
  const std::vector<double> x_std(x_vec.data(), x_vec.data() + x_vec.size());
  const double hf = constraints.tire_con_front_model_->ForwardZero(x_std)[0];
  const double hr = constraints.tire_con_rear_model_->ForwardZero(x_std)[0];

  EXPECT_NEAR(cm.du(si_index.con_tire_f), -hf, 1e-9);
  EXPECT_NEAR(cm.du(si_index.con_tire_r), -hr, 1e-9);

  // Finite-difference check on tire Jacobians
  const double eps = 1e-5;
  for (int j = 0; j < NX; ++j) {
    std::vector<double> xp = x_std;
    std::vector<double> xm = x_std;
    xp[j] += eps;
    xm[j] -= eps;
    const double d_hf =
        (constraints.tire_con_front_model_->ForwardZero(xp)[0] -
         constraints.tire_con_front_model_->ForwardZero(xm)[0]) /
        (2.0 * eps);
    const double d_hr =
        (constraints.tire_con_rear_model_->ForwardZero(xp)[0] -
         constraints.tire_con_rear_model_->ForwardZero(xm)[0]) /
        (2.0 * eps);
    EXPECT_NEAR(cm.C(si_index.con_tire_f, j), d_hf, 1e-4)
        << "Front tire Jacobian mismatch at index " << j;
    EXPECT_NEAR(cm.C(si_index.con_tire_r, j), d_hr, 1e-4)
        << "Rear tire Jacobian mismatch at index " << j;
  }

  // Track constraint: car at center of track should satisfy dl < 0 < du.
  EXPECT_LT(cm.dl(si_index.con_track), 0.0);
  EXPECT_GT(cm.du(si_index.con_track), 0.0);
}

TEST(CostTest, HessianSymmetryAndPositiveDefiniteness) {
  const PathToJson paths = loadTestPaths();
  const TrackFull circle = makeCircularTrack(50.0, 400);
  BoostSplines spline(paths);
  spline.genSplines(circle);

  Cost cost(paths);
  State x;
  x.setZero();
  x.X = 50.0;
  x.Y = 0.0;
  x.phi = PI / 2.0;
  x.vx = 20.0;
  x.s = 0.0;
  x.vs = 20.0;
  Input u;
  u.setZero();

  const CostMatrix cm = cost.getCost(spline, x, u, 1);
  EXPECT_LT((cm.Q - cm.Q.transpose()).norm(), 1e-12);
  EXPECT_LT((cm.R - cm.R.transpose()).norm(), 1e-12);

  Eigen::SelfAdjointEigenSolver<Q_MPC> eig_q(cm.Q);
  EXPECT_GT(eig_q.eigenvalues().minCoeff(), 0.0);
  Eigen::SelfAdjointEigenSolver<R_MPC> eig_r(cm.R);
  EXPECT_GT(eig_r.eigenvalues().minCoeff(), 0.0);
}

TEST(BoundsTest, DeltaBoundsAndTerminalVelocityClamp) {
  const PathToJson paths = loadTestPaths();
  Bounds bounds(BoundsParam(paths.bounds_path), paths);

  State x;
  x.setZero();
  x.vx = 20.0;
  x.s = 100.0;

  const Bounds_x ub = bounds.getBoundsUX(x);
  // Clamping to a lower velocity must tighten the upper bound.
  const Bounds_x ub_tight = bounds.addVeloUX(x, ub, 15.0);
  EXPECT_NEAR(ub_tight(si_index.vx), 15.0 - 20.0, 1e-9);
  // Passing a huge velocity must not relax the global vx_u bound.
  const Bounds_x ub_loose = bounds.addVeloUX(x, ub, 1000.0);
  EXPECT_NEAR(ub_loose(si_index.vx), ub(si_index.vx), 1e-9);
}

TEST(SimModelTest, FourWheelSteeringSymmetry) {
  double Ts = 0.05;
  const PathToJson paths = loadTestPaths(&Ts);

  FourWheelSimModel sim_left(Ts, paths.param_path);
  FourWheelSimModel sim_right(Ts, paths.param_path);

  State x0;
  x0.setZero();
  x0.vx = 20.0;
  x0.D = 0.3;

  State x_left = x0;
  x_left.delta = 0.1;
  State x_right = x0;
  x_right.delta = -0.1;

  sim_left.initialize(x_left);
  sim_right.initialize(x_right);

  Input u;
  u.setZero();
  for (int i = 0; i < 10; ++i) {
    sim_left.step(u, Ts);
    sim_right.step(u, Ts);
  }

  const State s_l = sim_left.getMPCCState(0.0, 20.0);
  const State s_r = sim_right.getMPCCState(0.0, 20.0);
  EXPECT_NEAR(s_l.vx, s_r.vx, 1e-9);
  EXPECT_NEAR(s_l.vy, -s_r.vy, 1e-9);
  EXPECT_NEAR(s_l.r, -s_r.r, 1e-9);
  EXPECT_NEAR(s_l.Y, -s_r.Y, 1e-9);
  EXPECT_GT(s_l.r, 0.0);
}

TEST(ParamsHashTest, IgnoresNonCodegenConfigFields) {
  json cfg1 = {{"Ts", 0.05},
               {"integrator", "RK4"},
               {"n_steps", 2},
               {"n_sim", 2000},
               {"sim_model_type", "four_wheel"}};
  json cfg2 = {{"Ts", 0.05},
               {"integrator", "RK4"},
               {"n_steps", 2},
               {"n_sim", 500},
               {"sim_model_type", "bicycle"}};
  json cfg3 = {{"Ts", 0.02}, {"integrator", "RK4"}, {"n_steps", 2}};

  EXPECT_EQ(computeCodegenConfigHash(cfg1), computeCodegenConfigHash(cfg2));
  EXPECT_NE(computeCodegenConfigHash(cfg1), computeCodegenConfigHash(cfg3));
}

TEST(CostTest, ZeroVelocityDoesNotProduceNaN) {
  const PathToJson paths = loadTestPaths();
  const TrackFull circle = makeCircularTrack(50.0, 400);
  BoostSplines spline(paths);
  spline.genSplines(circle);

  Cost cost(paths);
  State x;
  x.setZero();
  x.X = 50.0;
  x.vx = 0.0;
  x.vy = 0.0;
  Input u;
  u.setZero();

  const CostMatrix cm = cost.getCost(spline, x, u, 1);
  EXPECT_TRUE(cm.Q.allFinite());
  EXPECT_TRUE(cm.q.allFinite());
}

TEST(CostTest, AlphaRearAndThrottleBrakeRemainSPD) {
  const PathToJson paths = loadTestPaths();
  const TrackFull circle = makeCircularTrack(50.0, 400);
  BoostSplines spline(paths);
  spline.genSplines(circle);

  Cost cost(paths);
  State x;
  x.setZero();
  x.X = 50.0;
  x.phi = PI / 2.0;
  x.vx = 18.0;
  x.vy = 2.0;
  x.r = -1.0;
  x.D = 0.5;
  x.B = 0.4;
  x.vs = 18.0;
  Input u;
  u.setZero();

  const CostMatrix cm = cost.getCost(spline, x, u, 1);
  EXPECT_LT((cm.Q - cm.Q.transpose()).norm(), 1e-12);
  Eigen::SelfAdjointEigenSolver<Q_MPC> eig_q(cm.Q);
  EXPECT_GT(eig_q.eigenvalues().minCoeff(), 0.0);
  // Simultaneous D > 0 and B > 0 must yield positive gradients pushing both down
  EXPECT_GT(cm.q(si_index.D), 0.0);
  EXPECT_GT(cm.q(si_index.B), 0.0);
}

TEST(SimComponentsTest, PacejkaZeroLoadAndCombinedSlip) {
  const PathToJson paths = loadTestPaths();
  const Param param(paths.param_path);
  SimplePacejkaTire tire(param, true);

  // Lifted wheel (F_N <= 0) must produce zero force even with huge Fx_cmd
  const TireOutput lifted = tire.computeForces(0.1, 5000.0, 0.0, false);
  EXPECT_DOUBLE_EQ(lifted.Fx, 0.0);
  EXPECT_DOUBLE_EQ(lifted.Fy, 0.0);

  // Combined-slip ellipse must bound hypot(e_long * Fx, Fy) <= D * F_N
  const double F_N = 800.0;
  const TireOutput sat = tire.computeForces(0.15, 5000.0, F_N, false);
  const double F_comb = std::hypot(param.e_long * sat.Fx, sat.Fy);
  EXPECT_LE(F_comb, param.Dr * F_N + 1e-6);
}

TEST(SimComponentsTest, ElectricMotorLowSpeedBrakeGuard) {
  const PathToJson paths = loadTestPaths();
  const Param param(paths.param_path);
  ElectricMotorModel motor(param);

  // At standstill (vx == 0), braking and rolling resistance must be 0
  const PowertrainOutput stopped = motor.computeForces(0.0, 0.0, 1.0);
  EXPECT_DOUBLE_EQ(stopped.F_drive_total, 0.0);
  EXPECT_DOUBLE_EQ(stopped.F_brake_front, 0.0);
  EXPECT_DOUBLE_EQ(stopped.F_brake_rear, 0.0);
  EXPECT_DOUBLE_EQ(stopped.F_rolling_res, 0.0);
}

TEST(SimModelTest, ActuatorClampingAndNoReverseUnderBraking) {
  double Ts = 0.05;
  const PathToJson paths = loadTestPaths(&Ts);
  FourWheelSimModel sim(Ts, paths.param_path);

  State x0;
  x0.setZero();
  x0.vx = 1.0;
  x0.B = 0.5;
  sim.initialize(x0);

  Input u;
  u.setZero();
  u.dB = 50.0;      // Try to push B far past 1.0
  u.dD = -50.0;     // Try to push D far below 0.0
  u.dDelta = 50.0;  // Try to push delta far past 0.5
  for (int i = 0; i < 20; ++i) {
    sim.step(u, Ts);
  }

  const State s = sim.getMPCCState(0.0, 0.0);
  EXPECT_LE(s.B, 1.0);
  EXPECT_GE(s.D, 0.0);
  EXPECT_LE(s.delta, 0.5);
  EXPECT_GE(s.vx, 0.0);
}

TEST(MF52TireTest, LoadSensitivityReducesGripPerNewton) {
  const MF52Params p = MF52Params::fromJson("../Params/mf52_tire.json");
  const MF52Tire tire(p);

  const double alpha = 0.12;
  const TireOutput low_load =
      tire.computeForcesWithSlip(alpha, 0.0, p.Fz0, 0.0, true);
  const TireOutput high_load =
      tire.computeForcesWithSlip(alpha, 0.0, 2.0 * p.Fz0, 0.0, true);

  // Effective friction mu = |Fy| / Fz must decrease as Fz increases (pDy2 < 0)
  const double mu_low = std::abs(low_load.Fy) / p.Fz0;
  const double mu_high = std::abs(high_load.Fy) / (2.0 * p.Fz0);
  EXPECT_GT(mu_low, mu_high);
  // Positive slip angle must produce restoring negative Fy
  EXPECT_LT(low_load.Fy, 0.0);
}

TEST(MF52TireTest, CombinedSlipReducesLateralForce) {
  const MF52Params p = MF52Params::fromJson("../Params/mf52_tire.json");
  const MF52Tire tire(p);

  const double alpha = 0.10;
  const TireOutput pure_lat =
      tire.computeForcesWithSlip(alpha, 0.0, p.Fz0, 0.0, false);
  const TireOutput combined =
      tire.computeForcesWithSlip(alpha, 0.12, p.Fz0, 0.0, false);

  EXPECT_LT(std::abs(combined.Fy), std::abs(pure_lat.Fy));
  EXPECT_GT(combined.Fx, 0.0);

  // Also test ITireModel::computeForces with commanded Fx
  const TireOutput cmd_zero = tire.computeForces(alpha, 0.0, p.Fz0, false);
  const TireOutput cmd_drive = tire.computeForces(alpha, 600.0, p.Fz0, false);
  EXPECT_LT(std::abs(cmd_drive.Fy), std::abs(cmd_zero.Fy));
}

TEST(MF52TireTest, SymmetryAndZeroLoad) {
  const MF52Params p = MF52Params::fromJson("../Params/mf52_tire.json");
  const MF52Tire tire(p);

  const TireOutput zero_load = tire.computeForces(0.1, 1000.0, 0.0, true);
  EXPECT_DOUBLE_EQ(zero_load.Fx, 0.0);
  EXPECT_DOUBLE_EQ(zero_load.Fy, 0.0);

  const TireOutput pos = tire.computeForces(0.1, 300.0, p.Fz0, true);
  const TireOutput neg = tire.computeForces(-0.1, 300.0, p.Fz0, true);
  EXPECT_NEAR(pos.Fy, -neg.Fy, 1e-9);
  EXPECT_NEAR(pos.Fx, neg.Fx, 1e-9);
}

TEST(MF52TireTest, FourWheelSteeringSymmetryWithMF52) {
  double Ts = 0.05;
  const PathToJson paths = loadTestPaths(&Ts);
  const Param param(paths.param_path);
  const MF52Params mf52 = MF52Params::fromJson("../Params/mf52_tire.json");

  FourWheelSimModel sim_left(Ts, paths.param_path,
                             std::make_unique<MF52Tire>(mf52),
                             std::make_unique<ElectricMotorModel>(param),
                             std::make_unique<OpenDifferential>());
  FourWheelSimModel sim_right(Ts, paths.param_path,
                              std::make_unique<MF52Tire>(mf52),
                              std::make_unique<ElectricMotorModel>(param),
                              std::make_unique<OpenDifferential>());

  State x0;
  x0.setZero();
  x0.vx = 20.0;
  x0.D = 0.3;

  State x_left = x0;
  x_left.delta = 0.1;
  State x_right = x0;
  x_right.delta = -0.1;

  sim_left.initialize(x_left);
  sim_right.initialize(x_right);

  Input u;
  u.setZero();
  for (int i = 0; i < 10; ++i) {
    sim_left.step(u, Ts);
    sim_right.step(u, Ts);
  }

  const State s_l = sim_left.getMPCCState(0.0, 20.0);
  const State s_r = sim_right.getMPCCState(0.0, 20.0);
  EXPECT_NEAR(s_l.vx, s_r.vx, 1e-9);
  EXPECT_NEAR(s_l.vy, -s_r.vy, 1e-9);
  EXPECT_NEAR(s_l.r, -s_r.r, 1e-9);
  EXPECT_NEAR(s_l.Y, -s_r.Y, 1e-9);
  EXPECT_GT(s_l.r, 0.0);
}

TEST(ICEGearboxTest, GearSelectionAndUpshiftProgression) {
  const Param gt3_param("../Params/vehicles/gt3/model.json");
  const ICEGearboxParams ice_params =
      ICEGearboxParams::fromJson("../Params/vehicles/gt3/ice_gearbox.json");
  const ICEGearboxModel ice(gt3_param, ice_params);

  const auto [g_low, rpm_low] = ice.getGearAndRpm(10.0);
  const auto [g_mid, rpm_mid] = ice.getGearAndRpm(40.0);
  const auto [g_high, rpm_high] = ice.getGearAndRpm(70.0);

  EXPECT_EQ(g_low, 1);
  EXPECT_GT(g_mid, g_low);
  EXPECT_EQ(g_high, 6);
  EXPECT_GE(rpm_low, ice_params.rpm_idle);
  EXPECT_LE(rpm_mid, ice_params.rpm_upshift + 1e-6);
  EXPECT_GT(rpm_high, ice_params.rpm_downshift);
}

TEST(ICEGearboxTest, EngineBrakingAndRevLimiter) {
  const Param gt3_param("../Params/vehicles/gt3/model.json");
  const ICEGearboxParams ice_params =
      ICEGearboxParams::fromJson("../Params/vehicles/gt3/ice_gearbox.json");
  const ICEGearboxModel ice(gt3_param, ice_params);

  // At standstill, braking & engine braking must vanish
  const PowertrainOutput stopped = ice.computeForces(0.0, 0.0, 1.0);
  EXPECT_DOUBLE_EQ(stopped.F_brake_front, 0.0);
  EXPECT_DOUBLE_EQ(stopped.F_brake_rear, 0.0);
  EXPECT_DOUBLE_EQ(stopped.F_drive_total, 0.0);

  // Lift-off at speed produces negative engine braking
  const PowertrainOutput coast = ice.computeForces(50.0, 0.0, 0.0);
  EXPECT_LT(coast.F_drive_total, 0.0);

  // Full throttle at 40 m/s produces strong positive drive force
  const PowertrainOutput wot = ice.computeForces(40.0, 1.0, 0.0);
  EXPECT_GT(wot.F_drive_total, 5000.0);

  // Far above 6th-gear redline (~90 m/s), rev limiter cuts positive torque
  const PowertrainOutput overrev = ice.computeForces(95.0, 1.0, 0.0);
  EXPECT_DOUBLE_EQ(overrev.F_drive_total, 0.0);
}

TEST(ICEGearboxTest, GT3PresetAccelerationAndSymmetry) {
  const std::string gt3_model_path = "../Params/vehicles/gt3/model.json";
  const Param gt3_param(gt3_model_path);
  const MF52Params gt3_tire =
      MF52Params::fromJson("../Params/vehicles/gt3/mf52_tire.json");
  const ICEGearboxParams gt3_ice =
      ICEGearboxParams::fromJson("../Params/vehicles/gt3/ice_gearbox.json");

  FourWheelSimModel sim(0.05, gt3_model_path,
                        std::make_unique<MF52Tire>(gt3_tire),
                        std::make_unique<ICEGearboxModel>(gt3_param, gt3_ice),
                        std::make_unique<OpenDifferential>());

  State x0;
  x0.setZero();
  x0.vx = 15.0;
  x0.D = 1.0;
  sim.initialize(x0);

  Input u;
  u.setZero();
  // Accelerate full throttle for 4 seconds (80 steps * 0.05s)
  for (int i = 0; i < 80; ++i) {
    sim.step(u, 0.05);
  }
  const State s = sim.getMPCCState(0.0, 0.0);
  // A 1300 kg, 400 kW GT3 car accelerating 4s from 15 m/s should exceed 40 m/s
  EXPECT_GT(s.vx, 40.0);
  EXPECT_LT(s.vx, 70.0);
}

TEST(ICEGearboxTest, MonotonicSpeedToGearAndRpmBounds) {
  const Param gt3_param("../Params/vehicles/gt3/model.json");
  const ICEGearboxParams ice_params =
      ICEGearboxParams::fromJson("../Params/vehicles/gt3/ice_gearbox.json");
  const ICEGearboxModel ice(gt3_param, ice_params);

  int prev_gear = 1;
  for (double vx = 5.0; vx <= 78.0; vx += 1.0) {
    const auto [gear, rpm] = ice.getGearAndRpm(vx);
    EXPECT_GE(gear, prev_gear);
    EXPECT_LE(gear, static_cast<int>(ice_params.gear_ratios.size()));
    EXPECT_GE(rpm, ice_params.rpm_idle - 1e-6);
    EXPECT_LE(rpm, ice_params.rpm_redline + 1e-6);
    const PowertrainOutput out = ice.computeForces(vx, 1.0, 0.0);
    EXPECT_TRUE(std::isfinite(out.F_drive_total));
    EXPECT_GT(out.F_drive_total, 0.0);
    prev_gear = gear;
  }
}

TEST(SimModelTest, BicycleSimModelSteeringSymmetryAndBounds) {
  double Ts = 0.05;
  const PathToJson paths = loadTestPaths(&Ts);

  BicycleSimModel sim_left(Ts, paths.param_path);
  BicycleSimModel sim_right(Ts, paths.param_path);

  State x0;
  x0.setZero();
  x0.vx = 20.0;
  x0.D = 0.3;

  State x_left = x0;
  x_left.delta = 0.1;
  State x_right = x0;
  x_right.delta = -0.1;

  sim_left.initialize(x_left);
  sim_right.initialize(x_right);

  Input u;
  u.setZero();
  for (int i = 0; i < 10; ++i) {
    sim_left.step(u, Ts);
    sim_right.step(u, Ts);
  }

  const State s_l = sim_left.getMPCCState(0.0, 20.0);
  const State s_r = sim_right.getMPCCState(0.0, 20.0);
  EXPECT_NEAR(s_l.vx, s_r.vx, 1e-9);
  EXPECT_NEAR(s_l.vy, -s_r.vy, 1e-9);
  EXPECT_NEAR(s_l.r, -s_r.r, 1e-9);
  EXPECT_NEAR(s_l.Y, -s_r.Y, 1e-9);
  EXPECT_GT(s_l.r, 0.0);

  // Actuator clamping and non-negative vx under hard braking
  u.dB = 50.0;
  u.dD = -50.0;
  for (int i = 0; i < 40; ++i) {
    sim_left.step(u, Ts);
  }
  const State s_stop = sim_left.getMPCCState(0.0, 0.0);
  EXPECT_LE(s_stop.B, 1.0);
  EXPECT_GE(s_stop.D, 0.0);
  EXPECT_GE(s_stop.vx, 0.0);
}

TEST(ConstraintsTest, TrackConstraintJacobianAndFootprintMargin) {
  const PathToJson paths = loadTestPaths();
  const Param param(paths.param_path);
  const double R = 50.0;
  const TrackFull circle = makeCircularTrack(R, 400);
  BoostSplines spline(paths);
  spline.genSplines(circle);

  Constraints constraints(paths);
  Input u;
  u.setZero();

  // Check track constraint tightening when car yaws by mu = 0.3 rad
  State x_aligned;
  x_aligned.setZero();
  x_aligned.X = R;
  x_aligned.Y = 0.0;
  x_aligned.phi = PI / 2.0;
  x_aligned.vx = 20.0;
  x_aligned.s = 0.0;

  State x_yawed = x_aligned;
  x_yawed.phi = PI / 2.0 + 0.3;

  const ConstrainsMatrix cm_aligned =
      constraints.getConstraints(spline, x_aligned, u);
  const ConstrainsMatrix cm_yawed =
      constraints.getConstraints(spline, x_yawed, u);

  const double width_aligned =
      cm_aligned.du(si_index.con_track) - cm_aligned.dl(si_index.con_track);
  const double width_yawed =
      cm_yawed.du(si_index.con_track) - cm_yawed.dl(si_index.con_track);
  // Yawing increases projected width by roughly car_l * |sin(0.3)|
  EXPECT_LT(width_yawed, width_aligned - 0.5 * param.car_l * std::sin(0.3));

  // Finite-difference check on track Jacobian (X, Y, phi) near outer wall
  // with non-zero heading error across both positive and negative mu
  for (double mu : {0.25, -0.25}) {
    State x = x_aligned;
    x.X = R - 2.0;  // Closer to outer/left wall (normal points inward)
    x.phi = PI / 2.0 + mu;
    const ConstrainsMatrix cm = constraints.getConstraints(spline, x, u);

    const double eps = 1e-5;
    // Check X and Y Jacobian against upper bound: du = normal.dot(pos_outer - pos)
    // so d(du)/dX = -C_X, d(du)/dY = -C_Y
    for (int idx : {si_index.X, si_index.Y}) {
      StateVector xp = stateToVector(x);
      StateVector xm = stateToVector(x);
      xp(idx) += eps;
      xm(idx) -= eps;
      const double dup =
          constraints.getConstraints(spline, vectorToState(xp), u)
              .du(si_index.con_track);
      const double dum =
          constraints.getConstraints(spline, vectorToState(xm), u)
              .du(si_index.con_track);
      const double fd_du = (dup - dum) / (2.0 * eps);
      EXPECT_NEAR(cm.C(si_index.con_track, idx), -fd_du, 1e-4);
    }

    // Check phi Jacobian against the closer bound (dl if |dl| < |du|, else du)
    State xp_phi = x;
    State xm_phi = x;
    xp_phi.phi += eps;
    xm_phi.phi -= eps;
    const ConstrainsMatrix cmp = constraints.getConstraints(spline, xp_phi, u);
    const ConstrainsMatrix cmm = constraints.getConstraints(spline, xm_phi, u);
    const bool lower_closer = std::fabs(cm.dl(si_index.con_track)) <
                              std::fabs(cm.du(si_index.con_track));
    const double fd_bound =
        lower_closer
            ? (cmp.dl(si_index.con_track) - cmm.dl(si_index.con_track)) /
                  (2.0 * eps)
            : (cmp.du(si_index.con_track) - cmm.du(si_index.con_track)) /
                  (2.0 * eps);
    EXPECT_NEAR(cm.C(si_index.con_track, si_index.phi), -fd_bound, 1e-4);
  }
}

TEST(CostTest, ContouringLagProgressGradientsAndTerminalMultipliers) {
  const PathToJson paths = loadTestPaths();
  const double R = 50.0;
  const TrackFull circle = makeCircularTrack(R, 400);
  BoostSplines spline(paths);
  spline.genSplines(circle);

  Cost cost(paths);
  Input u;
  u.setZero();

  // Displace car radially outward (X = R + 1.0) at s = 0
  State x;
  x.setZero();
  x.X = R + 1.0;
  x.Y = 0.0;
  x.phi = PI / 2.0;
  x.vx = 20.0;
  x.s = 0.0;
  x.vs = 20.0;

  const CostMatrix cm_stage = cost.getCost(spline, x, u, 1);
  const CostMatrix cm_term = cost.getCost(spline, x, u, N);

  // Positive X displacement must yield positive gradient q(X) pushing X back
  EXPECT_GT(cm_stage.q(si_index.X), 0.0);
  // Progress reward -qVs * vs must yield negative gradient q(vs) pushing vs up
  EXPECT_LT(cm_stage.q(si_index.vs), 0.0);
  // Terminal stage k == N applies qCNmult / qRNmult / qMuNmult
  EXPECT_GT(cm_term.Q.trace(), cm_stage.Q.trace());
}

TEST(MPCTest, ClosedLoopSmokeOnCircularTrack) {
  double Ts = 0.05;
  const PathToJson paths = loadTestPaths(&Ts);
  const double R = 60.0;
  const TrackFull circle = makeCircularTrack(R, 400);

  MPC mpc(2, 2, 0.9, Ts, paths);
  mpc.setTrack(circle);

  BoostSplines spline(paths);
  spline.genSplines(circle);

  FourWheelSimModel sim(Ts, paths.param_path);
  State x;
  x.setZero();
  x.X = R;
  x.Y = 0.0;
  x.phi = PI / 2.0;
  x.vx = 15.0;
  x.s = 0.0;
  x.vs = 15.0;
  sim.initialize(x);

  for (int k = 0; k < 25; ++k) {
    const MPCReturn sol = mpc.runMPC(x);
    EXPECT_TRUE(inputToVector(sol.u0).allFinite());
    sim.step(sol.u0, Ts);
    const double s_new = spline.projectOnSpline(
        sim.getMPCCState(x.s, x.vs));
    x = sim.getMPCCState(s_new, x.vs + sol.u0.dVs * Ts);
    const double radius = std::hypot(x.X, x.Y);
    EXPECT_NEAR(radius, R, 4.5) << "Left circular track at step " << k;
  }
  EXPECT_GT(x.s, 15.0);
  EXPECT_GT(x.vx, 10.0);
}

TEST(MPCTest, LapBoundaryWrapAround) {
  double Ts = 0.05;
  const PathToJson paths = loadTestPaths(&Ts);
  const double R = 60.0;
  const TrackFull circle = makeCircularTrack(R, 400);

  MPC mpc(2, 2, 0.9, Ts, paths);
  mpc.setTrack(circle);

  BoostSplines spline(paths);
  spline.genSplines(circle);
  const double L = spline.getLength();

  // Start 20 m before the s = L -> 0 wrap boundary so the horizon spans the wrap
  const double s0 = L - 20.0;
  const double theta0 = s0 / R;

  FourWheelSimModel sim(Ts, paths.param_path);
  State x;
  x.setZero();
  x.X = R * std::cos(theta0);
  x.Y = R * std::sin(theta0);
  x.phi = theta0 + PI / 2.0;
  x.vx = 18.0;
  x.s = s0;
  x.vs = 18.0;
  sim.initialize(x);

  bool wrapped = false;
  for (int k = 0; k < 35; ++k) {
    const double s_prev = x.s;
    const MPCReturn sol = mpc.runMPC(x);
    EXPECT_TRUE(inputToVector(sol.u0).allFinite());
    sim.step(sol.u0, Ts);
    const double s_new = spline.projectOnSpline(sim.getMPCCState(x.s, x.vs));
    if (s_prev > 0.8 * L && s_new < 0.2 * L) {
      wrapped = true;
    }
    x = sim.getMPCCState(s_new, x.vs + sol.u0.dVs * Ts);
    const double radius = std::hypot(x.X, x.Y);
    EXPECT_NEAR(radius, R, 4.5) << "Left circular track during wrap at step " << k;
  }
  EXPECT_TRUE(wrapped);
}

TEST(MPCTest, NormalizationInvariance) {
  double Ts = 0.05;
  const PathToJson paths_unit = loadTestPaths(&Ts);
  const double R = 60.0;
  const TrackFull circle = makeCircularTrack(R, 400);

  // Create a non-unit normalization JSON file in /tmp
  const std::string norm_tmp = "/tmp/mpcc_test_norm.json";
  {
    json norm = {{"X", 10.0},      {"Y", 10.0},     {"phi", 1.0},
                 {"vx", 20.0},     {"vy", 2.0},     {"r", 1.0},
                 {"s", 10.0},      {"D", 1.0},      {"B", 1.0},
                 {"delta", 0.5},   {"vs", 20.0},    {"dD", 5.0},
                 {"dB", 5.0},      {"dDelta", 2.0}, {"dVs", 10.0}};
    std::ofstream out(norm_tmp);
    out << norm.dump(2);
  }

  const PathToJson paths_scaled{
      paths_unit.param_path,     paths_unit.cost_path,
      paths_unit.bounds_path,    paths_unit.track_path,
      norm_tmp,                  paths_unit.adcodegen_path,
      paths_unit.config_path};

  MPC mpc_unit(2, 2, 0.9, Ts, paths_unit);
  MPC mpc_scaled(2, 2, 0.9, Ts, paths_scaled);
  mpc_unit.setTrack(circle);
  mpc_scaled.setTrack(circle);

  State x;
  x.setZero();
  x.X = R;
  x.Y = 0.0;
  x.phi = PI / 2.0;
  x.vx = 15.0;
  x.s = 0.0;
  x.vs = 15.0;

  const MPCReturn sol_unit = mpc_unit.runMPC(x);
  const MPCReturn sol_scaled = mpc_scaled.runMPC(x);
  const InputVector u_unit = inputToVector(sol_unit.u0);
  const InputVector u_scaled = inputToVector(sol_scaled.u0);

  EXPECT_TRUE(u_unit.allFinite());
  EXPECT_TRUE(u_scaled.allFinite());
  EXPECT_LT((u_unit - u_scaled).norm(), 1e-2)
      << "u_unit=" << u_unit.transpose()
      << " u_scaled=" << u_scaled.transpose();
}

TEST(PresetsTest, AllShippedPresetsAndTracksLoadValidly) {
  struct PresetPaths {
    std::string model;
    std::string cost;
    std::string bounds;
    std::string norm;
    std::string mf52;
    std::string track;
  };
  const std::vector<PresetPaths> presets = {
      {"../Params/model.json", "../Params/cost.json", "../Params/bounds.json",
       "../Params/normalization.json", "../Params/mf52_tire.json",
       "../Params/track_lto.json"},
      {"../Params/vehicles/gt3/model.json", "../Params/vehicles/gt3/cost.json",
       "../Params/vehicles/gt3/bounds.json",
       "../Params/vehicles/gt3/normalization.json",
       "../Params/vehicles/gt3/mf52_tire.json",
       "../Params/vehicles/gt3/track_lto.json"},
  };

  for (const auto& p : presets) {
    const Param param(p.model);
    EXPECT_GT(param.m, 0.0);
    EXPECT_GT(param.Iz, 0.0);
    EXPECT_GT(param.lf + param.lr, 0.0);

    const CostParam cost(p.cost);
    EXPECT_GE(cost.q_c, 0.0);
    EXPECT_GT(cost.q_l, 0.0);
    EXPECT_GT(cost.q_vs, 0.0);

    const BoundsParam bp(p.bounds);
    EXPECT_LT(bp.lower_state_bounds.X_l, bp.upper_state_bounds.X_u);
    EXPECT_LT(bp.lower_state_bounds.vx_l, bp.upper_state_bounds.vx_u);
    EXPECT_LT(bp.lower_state_bounds.vy_l, bp.upper_state_bounds.vy_u);
    EXPECT_LT(bp.lower_state_bounds.D_l, bp.upper_state_bounds.D_u);
    EXPECT_LT(bp.lower_state_bounds.B_l, bp.upper_state_bounds.B_u);
    EXPECT_LT(bp.lower_state_bounds.delta_l, bp.upper_state_bounds.delta_u);
    EXPECT_LT(bp.lower_input_bounds.dD_l, bp.upper_input_bounds.dD_u);
    EXPECT_LT(bp.lower_input_bounds.dDelta_l, bp.upper_input_bounds.dDelta_u);

    const NormalizationParam norm(p.norm);
    EXPECT_GT(norm.T_x.diagonal().minCoeff(), 0.0);
    EXPECT_GT(norm.T_u.diagonal().minCoeff(), 0.0);

    const MF52Params mf = MF52Params::fromJson(p.mf52);
    EXPECT_GT(mf.Fz0, 0.0);
    EXPECT_GT(mf.pDy1, 0.0);

    const Track track(p.track);
    const TrackFull tf = track.getTrackFull();
    EXPECT_GT(tf.X.size(), 100);
    EXPECT_GT(tf.s(tf.s.size() - 1), 100.0);
    EXPECT_GT(tf.n_left.minCoeff(), 0.0);
    EXPECT_LT(tf.n_right.maxCoeff(), 0.0);
    EXPECT_GT(tf.v.minCoeff(), 0.0);
  }

  // Verify GT3 top-level config.json parses cleanly
  std::ifstream gt3_cfg_file("../Params/vehicles/gt3/config.json");
  ASSERT_TRUE(gt3_cfg_file.is_open());
  json gt3_cfg;
  gt3_cfg_file >> gt3_cfg;
  EXPECT_EQ(gt3_cfg["powertrain_type"], "ice");
  EXPECT_EQ(gt3_cfg["differential_type"], "lsd");
}

TEST(SimComponentsTest, LimitedSlipDifferentialBiasAndSymmetry) {
  LSDParams lsd_p;
  lsd_p.locking_drive = 0.5;
  lsd_p.locking_coast = 0.25;
  lsd_p.preload_force = 200.0;
  lsd_p.viscous_gain = 300.0;
  const LimitedSlipDifferential lsd(lsd_p);

  // Under drive in a left turn (right wheel heavier, r > 0, zero viscous):
  LSDParams pure_ramp = lsd_p;
  pure_ramp.preload_force = 0.0;
  const LimitedSlipDifferential lsd_ramp(pure_ramp);
  const AxleSplit split_drive = lsd_ramp.splitDriveForce(4000.0, 2000.0, 6000.0, 0.5);
  EXPECT_NEAR(split_drive.left + split_drive.right, 4000.0, 1e-9);
  EXPECT_GT(split_drive.right, split_drive.left);  // Heavier wheel gets more torque

  // Exact mirror symmetry when swapping left/right loads and flipping yaw rate
  const AxleSplit s_left = lsd.splitDriveForce(3000.0, 2500.0, 5500.0, 0.6);
  const AxleSplit s_right = lsd.splitDriveForce(3000.0, 5500.0, 2500.0, -0.6);
  EXPECT_NEAR(s_left.left + s_left.right, 3000.0, 1e-9);
  EXPECT_NEAR(s_left.left, s_right.right, 1e-9);
  EXPECT_NEAR(s_left.right, s_right.left, 1e-9);
}

TEST(SimModelTest, ActuatorLagTracksCommandedInput) {
  double Ts = 0.05;
  const PathToJson paths = loadTestPaths(&Ts);
  FourWheelSimModel sim_fast(Ts, paths.param_path);
  FourWheelSimModel sim_lag(Ts, paths.param_path);
  sim_lag.setActuatorLag({0.06, 0.06, 0.06});

  State x0;
  x0.setZero();
  x0.vx = 20.0;
  sim_fast.initialize(x0);
  sim_lag.initialize(x0);

  Input u;
  u.setZero();
  u.dDelta = 4.0;
  u.dD = 4.0;
  sim_fast.step(u, Ts);
  sim_lag.step(u, Ts);

  const State s_fast = sim_fast.getMPCCState(0.0, 20.0);
  const State s_lag1 = sim_lag.getMPCCState(0.0, 20.0);
  // Lagged actuator must trail instantaneous actuator after 1 step
  EXPECT_LT(s_lag1.delta, s_fast.delta);
  EXPECT_LT(s_lag1.D, s_fast.D);
  EXPECT_GT(s_lag1.delta, 0.0);

  // Hold command constant (dDelta = 0) and verify lagged delta converges toward cmd
  Input u_hold;
  u_hold.setZero();
  for (int i = 0; i < 10; ++i) {
    sim_lag.step(u_hold, Ts);
  }
  const State s_lag_settled = sim_lag.getMPCCState(0.0, 20.0);
  EXPECT_NEAR(s_lag_settled.delta, s_fast.delta, 1e-2);
}

TEST(SimModelTest, WheelDynamicsWithABSAndTC) {
  const std::string gt3_model = "../Params/vehicles/gt3/model.json";
  const Param gt3_param(gt3_model);
  const MF52Params gt3_tire =
      MF52Params::fromJson("../Params/vehicles/gt3/mf52_tire.json");
  const ICEGearboxParams gt3_ice =
      ICEGearboxParams::fromJson("../Params/vehicles/gt3/ice_gearbox.json");

  auto make_gt3 = [&](bool abs_on, bool tc_on) {
    FourWheelSimModel sim(
        0.05, gt3_model, std::make_unique<MF52Tire>(gt3_tire),
        std::make_unique<ICEGearboxModel>(gt3_param, gt3_ice),
        std::make_unique<LimitedSlipDifferential>());
    WheelDynamicsParams wd;
    wd.enabled = true;
    wd.wheel_inertia = 1.2;
    wd.wheel_radius = 0.335;
    wd.enable_abs = abs_on;
    wd.enable_tc = tc_on;
    sim.setWheelDynamics(wd);
    return sim;
  };

  // Hard braking test: ABS should prevent deep negative wheel-lock slip
  FourWheelSimModel sim_no_abs = make_gt3(false, false);
  FourWheelSimModel sim_abs = make_gt3(true, false);
  State x_brake;
  x_brake.setZero();
  x_brake.vx = 40.0;
  x_brake.B = 1.0;
  sim_no_abs.initialize(x_brake);
  sim_abs.initialize(x_brake);

  Input u_zero;
  u_zero.setZero();
  for (int i = 0; i < 6; ++i) {
    sim_no_abs.step(u_zero, 0.05);
    sim_abs.step(u_zero, 0.05);
  }
  const auto slips_no_abs = sim_no_abs.getWheelSlipRatios();
  const auto slips_abs = sim_abs.getWheelSlipRatios();
  // Unloaded rear wheel locks up under full braking; ABS prevents deep lockup
  EXPECT_LT(slips_no_abs[2], -0.15);
  EXPECT_GT(slips_abs[2], slips_no_abs[2]);
  EXPECT_LT(sim_abs.getMPCCState(0, 0).vx, 40.0);

  // Full-throttle 1st-gear launch test: TC should curb excessive rear wheel spin
  FourWheelSimModel sim_no_tc = make_gt3(false, false);
  FourWheelSimModel sim_tc = make_gt3(false, true);
  State x_launch;
  x_launch.setZero();
  x_launch.vx = 10.0;
  x_launch.D = 1.0;
  sim_no_tc.initialize(x_launch);
  sim_tc.initialize(x_launch);

  for (int i = 0; i < 6; ++i) {
    sim_no_tc.step(u_zero, 0.05);
    sim_tc.step(u_zero, 0.05);
  }
  const auto slips_no_tc = sim_no_tc.getWheelSlipRatios();
  const auto slips_tc = sim_tc.getWheelSlipRatios();
  EXPECT_GT(slips_no_tc[2], 0.05);
  EXPECT_LE(slips_tc[2], slips_no_tc[2] + 1e-6);
  EXPECT_GT(sim_tc.getMPCCState(0, 0).vx, 10.0);
}

TEST(ConfigTest, MissingJsonThrowsClearErrorAndPathsResolve) {
  EXPECT_THROW(loadJsonFile("/nonexistent/path/to/missing.json"),
               std::runtime_error);
  EXPECT_THROW(Param("/nonexistent/path/to/model.json"), std::runtime_error);

  const std::string resolved =
      resolveProjectPath("../Params/config.json", "Params/model.json");
  EXPECT_TRUE(std::ifstream(resolved).good()) << "Resolved: " << resolved;

  const std::string gt3_resolved = resolveProjectPath(
      "../Params/vehicles/gt3/config.json", "Params/vehicles/gt3/model.json");
  EXPECT_TRUE(std::ifstream(gt3_resolved).good())
      << "Resolved: " << gt3_resolved;

  // Default-constructed State and Input must be zero-initialized
  State s_default;
  Input u_default;
  EXPECT_DOUBLE_EQ(s_default.vx, 0.0);
  EXPECT_DOUBLE_EQ(s_default.X, 0.0);
  EXPECT_DOUBLE_EQ(u_default.dDelta, 0.0);
}

TEST(CostTest, DeltaGradientMatchesNonlinearEvalStageCost) {
  const PathToJson paths = loadTestPaths();
  const double R = 50.0;
  const TrackFull circle = makeCircularTrack(R, 400);
  BoostSplines spline(paths);
  spline.genSplines(circle);

  Cost cost(paths);
  State x;
  x.X = R + 0.8;
  x.Y = 0.5;
  x.phi = PI / 2.0 + 0.1;
  x.vx = 20.0;
  x.vy = 0.7;
  x.r = 0.3;
  x.s = 0.5;
  x.D = 0.4;
  x.B = 0.1;
  x.delta = 0.06;
  x.vs = 19.5;

  Input u;
  u.dD = 0.2;
  u.dB = -0.1;
  u.dDelta = 0.05;
  u.dVs = 1.0;

  const CostMatrix cm = cost.getCost(spline, x, u, 5);
  const double eps = 1e-6;
  const StateVector xv = stateToVector(x);
  const InputVector uv = inputToVector(u);

  for (int j = 0; j < NX; ++j) {
    StateVector xp = xv;
    StateVector xm = xv;
    xp(j) += eps;
    xm(j) -= eps;
    const double fd =
        (cost.evalStageCost(spline, vectorToState(xp), u, 5) -
         cost.evalStageCost(spline, vectorToState(xm), u, 5)) /
        (2.0 * eps);
    // getHeadingCost freezes theta_ref(s) at the linearization point (omitting
    // -2*q_mu*(phi - theta_ref)*kappa from q(s)), so allow a small tolerance
    // specifically on index s.
    const double tol = (j == si_index.s) ? 1e-2 : 1e-4;
    EXPECT_NEAR(cm.q(j), fd, tol) << "State gradient mismatch at idx " << j;
  }
  for (int j = 0; j < NU; ++j) {
    InputVector up = uv;
    InputVector um = uv;
    up(j) += eps;
    um(j) -= eps;
    const double fd =
        (cost.evalStageCost(spline, x, vectorToInput(up), 5) -
         cost.evalStageCost(spline, x, vectorToInput(um), 5)) /
        (2.0 * eps);
    EXPECT_NEAR(cm.r(j), fd, 1e-4) << "Input gradient mismatch at idx " << j;
  }
}

TEST(MPCTest, MeritLineSearchAndDiagnostics) {
  double Ts = 0.05;
  const PathToJson paths = loadTestPaths(&Ts);
  const double R = 50.0;
  const TrackFull circle = makeCircularTrack(R, 400);

  MPC mpc_ls(3, 2, 0.9, Ts, paths);
  mpc_ls.setTrack(circle);
  LineSearchOptions ls_opt;
  ls_opt.enabled = true;
  mpc_ls.setLineSearchOptions(ls_opt);

  SolverOptions s_opt;
  s_opt.mode = 0;
  s_opt.iter_max = 30;
  mpc_ls.setSolverOptions(s_opt);

  State x;
  x.X = R;
  x.Y = 0.0;
  x.phi = PI / 2.0;
  x.vx = 15.0;
  x.vs = 15.0;

  for (int step = 0; step < 10; ++step) {
    const MPCReturn ret = mpc_ls.runMPC(x);
    EXPECT_EQ(ret.solver_status, 0);
    EXPECT_GT(ret.total_qp_iters, 0);
    EXPECT_GT(ret.last_step_alpha, 0.0);
    EXPECT_LE(ret.last_step_alpha, 1.0);
    EXPECT_TRUE(std::isfinite(ret.merit_value));
    EXPECT_GE(ret.dyn_defect, 0.0);
    EXPECT_GE(ret.max_slack, 0.0);
    x = ret.mpc_horizon[1].xk;
  }
  EXPECT_GT(x.s, 5.0);
}

}  // namespace
}  // namespace mpcc
