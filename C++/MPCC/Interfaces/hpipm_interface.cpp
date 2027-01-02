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

#include "Interfaces/hpipm_interface.h"

#include <algorithm>
#include <cstring>

#include "MPC/mpc.h"

namespace mpcc {
void HpipmInterface::setDynamics(std::array<Stage, N + 1> *stages,
                                 const State &x0) {
  b0_ =
      ((*stages)[0].lin_model.A * stateToVector(x0) + (*stages)[0].lin_model.g);
  for (int i = 0; i < N; i++) {
    if (i == 0) {
      hA_[i] = nullptr;
      hB_[i] = (*stages)[i].lin_model.B.data();
      hb_[i] = b0_.data();

      nx_[i] = 0;
      nu_[i] = NU;
    } else {
      hA_[i] = (*stages)[i].lin_model.A.data();
      hB_[i] = (*stages)[i].lin_model.B.data();
      hb_[i] = (*stages)[i].lin_model.g.data();

      nx_[i] = NX;
      nu_[i] = NU;
    }
  }
  nx_[N] = NX;
  nu_[N] = 0;
}

void HpipmInterface::setCost(std::array<Stage, N + 1> *stages) {
  for (int i = 0; i <= N; i++) {
    hQ_[i] = (*stages)[i].cost_mat.Q.data();
    hR_[i] = (*stages)[i].cost_mat.R.data();
    hS_[i] = (*stages)[i].cost_mat.S.data();

    hq_[i] = (*stages)[i].cost_mat.q.data();
    hr_[i] = (*stages)[i].cost_mat.r.data();

    if ((*stages)[i].ns != 0) {
      hZl_[i] = (*stages)[i].cost_mat.Z.data();
      hZu_[i] = (*stages)[i].cost_mat.Z.data();
      hzl_[i] = (*stages)[i].cost_mat.z.data();
      hzu_[i] = (*stages)[i].cost_mat.z.data();
    } else {
      hZl_[i] = nullptr;
      hZu_[i] = nullptr;
      hzl_[i] = nullptr;
      hzu_[i] = nullptr;
    }
  }
}

void HpipmInterface::ensureBuffer(void **buf, size_t *cap, size_t required) {
  if (required > *cap) {
    std::free(*buf);
    *buf = std::malloc(required);
    *cap = required;
  }
}

void HpipmInterface::setBounds(std::array<Stage, N + 1> *stages) {
  nbu_[0] = 0;
  hpipm_bounds_[0].idx_u.resize(0);
  hpipm_bounds_[0].lower_bounds_u.resize(0);
  hpipm_bounds_[0].upper_bounds_u.resize(0);
  for (int j = 0; j < NU; j++) {
    if ((*stages)[0].l_bounds_u(j) > -INF || (*stages)[0].u_bounds_u(j) < INF) {
      nbu_[0]++;
      hpipm_bounds_[0].idx_u.push_back(j);
      hpipm_bounds_[0].lower_bounds_u.push_back((*stages)[0].l_bounds_u(j));
      hpipm_bounds_[0].upper_bounds_u.push_back((*stages)[0].u_bounds_u(j));
    }
  }
  nbx_[0] = 0;
  hidxbx_[0] = nullptr;
  hidxbu_[0] = nbu_[0] > 0 ? hpipm_bounds_[0].idx_u.data() : nullptr;

  hlbx_[0] = nullptr;
  hubx_[0] = nullptr;
  hlbu_[0] = nbu_[0] > 0 ? hpipm_bounds_[0].lower_bounds_u.data() : nullptr;
  hubu_[0] = nbu_[0] > 0 ? hpipm_bounds_[0].upper_bounds_u.data() : nullptr;

  for (int i = 1; i <= N; i++) {
    hpipm_bounds_[i].idx_u.resize(0);
    hpipm_bounds_[i].lower_bounds_u.resize(0);
    hpipm_bounds_[i].upper_bounds_u.resize(0);
    nbu_[i] = 0;
    for (int j = 0; j < NU; j++) {
      if ((*stages)[i].l_bounds_u(j) > -INF ||
          (*stages)[i].u_bounds_u(j) < INF) {
        nbu_[i]++;
        hpipm_bounds_[i].idx_u.push_back(j);
        hpipm_bounds_[i].lower_bounds_u.push_back((*stages)[i].l_bounds_u(j));
        hpipm_bounds_[i].upper_bounds_u.push_back((*stages)[i].u_bounds_u(j));
      }
    }
    hpipm_bounds_[i].idx_x.resize(0);
    hpipm_bounds_[i].lower_bounds_x.resize(0);
    hpipm_bounds_[i].upper_bounds_x.resize(0);
    nbx_[i] = 0;
    for (int j = 0; j < NX; j++) {
      if ((*stages)[i].l_bounds_x(j) > -INF ||
          (*stages)[i].u_bounds_x(j) < INF) {
        nbx_[i]++;
        hpipm_bounds_[i].idx_x.push_back(j);
        hpipm_bounds_[i].lower_bounds_x.push_back((*stages)[i].l_bounds_x(j));
        hpipm_bounds_[i].upper_bounds_x.push_back((*stages)[i].u_bounds_x(j));
      }
    }
    hidxbx_[i] = nbx_[i] > 0 ? hpipm_bounds_[i].idx_x.data() : nullptr;
    hidxbu_[i] = nbu_[i] > 0 ? hpipm_bounds_[i].idx_u.data() : nullptr;
    hlbx_[i] = nbx_[i] > 0 ? hpipm_bounds_[i].lower_bounds_x.data() : nullptr;
    hubx_[i] = nbx_[i] > 0 ? hpipm_bounds_[i].upper_bounds_x.data() : nullptr;
    hlbu_[i] = nbu_[i] > 0 ? hpipm_bounds_[i].lower_bounds_u.data() : nullptr;
    hubu_[i] = nbu_[i] > 0 ? hpipm_bounds_[i].upper_bounds_u.data() : nullptr;
  }

  nbu_[N] = 0;
  hidxbu_[N] = nullptr;
  hlbu_[N] = nullptr;
  hubu_[N] = nullptr;
}

void HpipmInterface::setPolytopicConstraints(std::array<Stage, N + 1> *stages) {
  for (int i = 0; i <= N; i++) {
    ng_[i] = (*stages)[i].ng;
    if ((*stages)[i].ng > 0) {
      hC_[i] = (*stages)[i].constrains_mat.C.data();
      hD_[i] = (*stages)[i].constrains_mat.D.data();

      hlg_[i] = (*stages)[i].constrains_mat.dl.data();
      hug_[i] = (*stages)[i].constrains_mat.du.data();
    } else {
      hC_[i] = nullptr;
      hD_[i] = nullptr;

      hlg_[i] = nullptr;
      hug_[i] = nullptr;
    }
  }
}

void HpipmInterface::setSoftConstraints(std::array<Stage, N + 1> *stages) {
  for (int i = 0; i <= N; i++) {
    hpipm_bounds_[i].idx_s.resize(0);
    if ((*stages)[i].ns != 0) {
      ns_[i] = (*stages)[i].ns;

      for (int j = 0; j < (*stages)[i].ns; j++) {
        hpipm_bounds_[i].idx_s.push_back(j + nbx_[i] + nbu_[i]);
      }

      hidxs_[i] = hpipm_bounds_[i].idx_s.data();
      hlls_[i] = (*stages)[i].l_bounds_s.data();
      hlus_[i] = (*stages)[i].u_bounds_s.data();
    } else {
      ns_[i] = 0;
      hidxs_[i] = nullptr;
      hlls_[i] = nullptr;
      hlus_[i] = nullptr;
    }
  }
}

bool HpipmInterface::dimsChanged() const {
  if (!workspace_initialized_) return true;
  return std::memcmp(nx_, cached_nx_, sizeof(nx_)) != 0 ||
         std::memcmp(nu_, cached_nu_, sizeof(nu_)) != 0 ||
         std::memcmp(nbx_, cached_nbx_, sizeof(nbx_)) != 0 ||
         std::memcmp(nbu_, cached_nbu_, sizeof(nbu_)) != 0 ||
         std::memcmp(ng_, cached_ng_, sizeof(ng_)) != 0 ||
         std::memcmp(ns_, cached_ns_, sizeof(ns_)) != 0;
}

std::array<OptVariables, N + 1> HpipmInterface::solveMPC(
    std::array<Stage, N + 1> *stages, const State &x0, int *status,
    SolverStats *stats) {
  setDynamics(stages, x0);
  setCost(stages);
  setBounds(stages);
  setPolytopicConstraints(stages);
  setSoftConstraints(stages);

  std::array<OptVariables, N + 1> opt_solution = Solve(status, stats);
  opt_solution[0].xk = x0;

  return opt_solution;
}

std::array<OptVariables, N + 1> HpipmInterface::Solve(int *status,
                                                      SolverStats *stats) {
  const bool rebuild = dimsChanged();
  if (rebuild) {
    const hpipm_size_t dim_size = d_ocp_qp_dim_memsize(N);
    ensureBuffer(&dim_mem_, &dim_mem_cap_, dim_size);
    d_ocp_qp_dim_create(N, &dim_, dim_mem_);
    d_ocp_qp_dim_set_all(nx_, nu_, nbx_, nbu_, ng_, ns_, &dim_);

    const hpipm_size_t qp_size = d_ocp_qp_memsize(&dim_);
    ensureBuffer(&qp_mem_, &qp_mem_cap_, qp_size);
    d_ocp_qp_create(&dim_, &qp_, qp_mem_);

    const hpipm_size_t qp_sol_size = d_ocp_qp_sol_memsize(&dim_);
    ensureBuffer(&qp_sol_mem_, &qp_sol_mem_cap_, qp_sol_size);
    d_ocp_qp_sol_create(&dim_, &qp_sol_, qp_sol_mem_);

    const hpipm_size_t ipm_arg_size = d_ocp_qp_ipm_arg_memsize(&dim_);
    ensureBuffer(&ipm_arg_mem_, &ipm_arg_mem_cap_, ipm_arg_size);
    d_ocp_qp_ipm_arg_create(&dim_, &arg_, ipm_arg_mem_);

    std::memcpy(cached_nx_, nx_, sizeof(nx_));
    std::memcpy(cached_nu_, nu_, sizeof(nu_));
    std::memcpy(cached_nbx_, nbx_, sizeof(nbx_));
    std::memcpy(cached_nbu_, nbu_, sizeof(nbu_));
    std::memcpy(cached_ng_, ng_, sizeof(ng_));
    std::memcpy(cached_ns_, ns_, sizeof(ns_));
    options_dirty_ = true;
  }

  if (rebuild || options_dirty_) {
    enum hpipm_mode mode = SPEED;
    if (options_.mode == 1) {
      mode = SPEED_ABS;
    } else if (options_.mode == 2) {
      mode = BALANCE;
    } else if (options_.mode == 3) {
      mode = ROBUST;
    }
    int iter_max = options_.iter_max;
    d_ocp_qp_ipm_arg_set_default(mode, &arg_);
    d_ocp_qp_ipm_arg_set_iter_max(&iter_max, &arg_);
    if (options_.tol_stat > 0.0) {
      double t = options_.tol_stat;
      d_ocp_qp_ipm_arg_set_tol_stat(&t, &arg_);
    }
    if (options_.tol_eq > 0.0) {
      double t = options_.tol_eq;
      d_ocp_qp_ipm_arg_set_tol_eq(&t, &arg_);
    }
    if (options_.tol_ineq > 0.0) {
      double t = options_.tol_ineq;
      d_ocp_qp_ipm_arg_set_tol_ineq(&t, &arg_);
    }
    if (options_.tol_comp > 0.0) {
      double t = options_.tol_comp;
      d_ocp_qp_ipm_arg_set_tol_comp(&t, &arg_);
    }

    const hpipm_size_t ipm_size = d_ocp_qp_ipm_ws_memsize(&dim_, &arg_);
    ensureBuffer(&ipm_mem_, &ipm_mem_cap_, ipm_size);
    d_ocp_qp_ipm_ws_create(&dim_, &arg_, &workspace_, ipm_mem_);

    workspace_initialized_ = true;
    options_dirty_ = false;
  }

  d_ocp_qp_set_all(hA_, hB_, hb_, hQ_, hS_, hR_, hq_, hr_, hidxbx_, hlbx_,
                   hubx_, hidxbu_, hlbu_, hubu_, hC_, hD_, hlg_, hug_, hZl_,
                   hZu_, hzl_, hzu_, hidxs_, nullptr, hlls_, hlus_, &qp_);

  int hpipm_return = -1;  // 0 normal; 1 max iter; 2 linesearch issues

  const auto t0 = std::chrono::steady_clock::now();
  d_ocp_qp_ipm_solve(&qp_, &qp_sol_, &arg_, &workspace_);
  d_ocp_qp_ipm_get_status(&workspace_, &hpipm_return);
  const auto t1 = std::chrono::steady_clock::now();
  const double time_ocp_ipm =
      std::chrono::duration<double>(t1 - t0).count();

  if (hpipm_return != 0) {
    printf("HPIPM warning: exitflag=%d, iter=%d, time=%f s\n", hpipm_return,
           workspace_.iter, time_ocp_ipm);
  }

  std::array<double, NX> x_buf{};
  std::array<double, NU> u_buf{};
  std::array<OptVariables, N + 1> optimal_solution;
  optimal_solution[0].xk.setZero();
  for (int i = 1; i <= N; i++) {
    d_ocp_qp_sol_get_x(i, &qp_sol_, x_buf.data());
    optimal_solution[i].xk = arrayToState(x_buf.data());
  }

  for (int i = 0; i < N; i++) {
    d_ocp_qp_sol_get_u(i, &qp_sol_, u_buf.data());
    optimal_solution[i].uk = arrayToInput(u_buf.data());
  }
  optimal_solution[N].uk.setZero();

  double max_slack = 0.0;
  if (stats != nullptr) {
    std::array<double, NS> sl_buf{};
    std::array<double, NS> su_buf{};
    for (int i = 0; i <= N; ++i) {
      if (ns_[i] > 0) {
        d_ocp_qp_sol_get_sl(i, &qp_sol_, sl_buf.data());
        d_ocp_qp_sol_get_su(i, &qp_sol_, su_buf.data());
        for (int j = 0; j < ns_[i]; ++j) {
          max_slack = std::max(max_slack, std::abs(sl_buf[j]));
          max_slack = std::max(max_slack, std::abs(su_buf[j]));
        }
      }
    }
    stats->status = hpipm_return;
    stats->iter = workspace_.iter;
    stats->solve_time = time_ocp_ipm;
    stats->max_slack = max_slack;
  }

  *status = hpipm_return;

  return optimal_solution;
}

void HpipmInterface::print_data() {
  for (int k = 0; k <= N; k++) {
    if (k != N) {
      std::cout << "A_" << k << " = " << std::endl;
      for (int i = 0; i < NX; i++) {
        for (int j = 0; j < NX; j++) {
          std::cout << hA_[k][i + j * NX] << " ";
        }
        std::cout << std::endl;
      }

      std::cout << "B_" << k << " = " << std::endl;
      for (int i = 0; i < NX; i++) {
        for (int j = 0; j < NU; j++) {
          std::cout << hB_[k][i + j * NX] << " ";
        }
        std::cout << std::endl;
      }

      std::cout << "b_" << k << " = " << std::endl;
      for (int i = 0; i < NX; i++) {
        for (int j = 0; j < 1; j++) {
          std::cout << hb_[k][i + j * NX] << " ";
        }
        std::cout << std::endl;
      }
    }

    std::cout << "Q_" << k << " = " << std::endl;
    for (int i = 0; i < NX; i++) {
      for (int j = 0; j < NX; j++) {
        std::cout << hQ_[k][i + j * NX] << " ";
      }
      std::cout << std::endl;
    }

    std::cout << "R_" << k << " = " << std::endl;
    for (int i = 0; i < NU; i++) {
      for (int j = 0; j < NU; j++) {
        std::cout << hR_[k][i + j * NU] << " ";
      }
      std::cout << std::endl;
    }

    std::cout << "q_" << k << " = " << std::endl;
    for (int i = 0; i < NX; i++) {
      std::cout << hq_[k][i] << " ";
      std::cout << std::endl;
    }

    std::cout << "r_" << k << " = " << std::endl;
    for (int i = 0; i < NU; i++) {
      std::cout << hr_[k][i] << " ";
      std::cout << std::endl;
    }

    std::cout << "sizes" << std::endl;
    std::cout << nx_[k] << std::endl;
    std::cout << nu_[k] << std::endl;
    std::cout << nbx_[k] << std::endl;
    std::cout << nbu_[k] << std::endl;
    std::cout << ng_[k] << std::endl;
  }
}
}  // namespace mpcc
