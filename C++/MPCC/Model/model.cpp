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

#include "Model/model.h"

#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
namespace mpcc {
Model::Model(double Ts, const PathToJson &path)
    : param_(Param(path.param_path)), Ts_(Ts) {
  // Check if codegen-relevant parameters have changed
  std::filesystem::path config_path = path.config_path;
  if (!std::filesystem::exists(config_path)) {
    config_path =
        std::filesystem::path(path.param_path).parent_path() / "config.json";
  }
  const json jsonConfig = loadJsonFile(config_path.string());
  const uint64_t current_config_hash = computeCodegenConfigHash(jsonConfig);

  std::string integrator_name = "RK4";
  if (jsonConfig.contains("integrator")) {
    std::string int_str = jsonConfig["integrator"];
    if (int_str == "Euler" || int_str == "ForwardEuler") {
      integrator_name = "Euler";
    }
  }

  const json jsonModel = loadJsonFile(path.param_path);
  const uint64_t current_model_hash = computeJsonHash(jsonModel);

  std::ifstream hashFile(path.adcodegen_path + "/params_hash.txt");
  if (!hashFile.is_open()) {
    throw std::runtime_error(
        "Could not open params_hash.txt. Please run ADCodeGen.");
  }
  uint64_t stored_config_hash = 0;
  uint64_t stored_model_hash = 0;
  hashFile >> stored_config_hash >> stored_model_hash;

  if (current_config_hash != stored_config_hash ||
      current_model_hash != stored_model_hash) {
    throw std::runtime_error(
        "Parameters have changed since last binary "
        "generation. Please re-run ADCodeGen.");
  }

  integrator_lib_ = (std::make_unique<CppAD::cg::LinuxDynamicLib<double>>(
      path.adcodegen_path + "/cppad_cg_" + integrator_name + ".so"));
  f_dyn_lib_ = (std::make_unique<CppAD::cg::LinuxDynamicLib<double>>(
      path.adcodegen_path + "/cppad_cg_f_dyn.so"));
  integrator_model_ = integrator_lib_->model(integrator_name);
  f_dyn_model_ = f_dyn_lib_->model("f_dyn");
}

StateVector Model::getF(const State &x, const Input &u) const {
  std::array<double, NX + NU> z{};
  stateInputToArray(x, u, &z);
  StateVector f;
  f_dyn_model_->ForwardZero(
      CppAD::cg::ArrayView<const double>(z.data(), z.size()),
      CppAD::cg::ArrayView<double>(f.data(), NX));
  return f;
}

StateVector Model::evalIntegrator(const State &x, const Input &u) const {
  std::array<double, NX + NU> z{};
  stateInputToArray(x, u, &z);
  StateVector x_next;
  integrator_model_->ForwardZero(
      CppAD::cg::ArrayView<const double>(z.data(), z.size()),
      CppAD::cg::ArrayView<double>(x_next.data(), NX));
  return x_next;
}

LinModelMatrix Model::discretizeModel(const State &x, const Input &u,
                                      const State &x_next) const {
  std::array<double, NX + NU> z{};
  stateInputToArray(x, u, &z);
  const CppAD::cg::ArrayView<const double> z_view(z.data(), z.size());

  // CppADCodeGen outputs the Jacobian in row-major order (NX rows x (NX+NU)
  // cols). Reading directly into a fixed-size RowMajor Eigen matrix avoids
  // heap allocation and transpose overhead.
  Eigen::Matrix<double, NX, NX + NU, Eigen::RowMajor> jac;
  integrator_model_->Jacobian(
      z_view, CppAD::cg::ArrayView<double>(jac.data(), jac.size()));

  const A_MPC A_d = jac.block<NX, NX>(0, 0);
  const B_MPC B_d = jac.block<NX, NU>(0, NX);

  StateVector x_integrator;
  integrator_model_->ForwardZero(
      z_view, CppAD::cg::ArrayView<double>(x_integrator.data(), NX));
  const g_MPC g_d = -stateToVector(x_next) + x_integrator;
  return {A_d, B_d, g_d};
}

LinModelMatrix Model::getLinModel(const State &x, const Input &u,
                                  const State &x_next) const {
  // discretize the system
  return discretizeModel(x, u, x_next);
}
}  // namespace mpcc
