# AGENTS.md — Development & Docker Guide

This repository contains the C++ MPCC autonomous racing controller (`C++/MPCC/MPCC/`), a CppADCodeGen model generator (`C++/MPCC/ADCodeGen/`), a Python Lap Time Optimization pipeline (`C++/MPCC/LTO/`), and a legacy MATLAB implementation (`Matlab/`).

## Why Docker Is Required

The C++ codebase uses `CppAD::cg::LinuxDynamicLib` and `GccCompiler` to compile and dynamically load `.so` libraries at runtime. On macOS (and for reproducible Ubuntu 24.04 builds), **always build and run C++ targets inside the `mpcc` Docker container**.

## Docker Image Setup

If the `mpcc` image does not exist yet (check with `docker images mpcc`):

```bash
cd C++/MPCC/MPCC
bash docker_build.sh
```

> **Note:** On macOS, ensure Docker Desktop is running before invoking `docker` commands.

## Running Commands Non-Interactively (For Agents)

`C++/MPCC/docker_run.sh` launches an interactive shell (`docker run -it ...`). For automated / non-interactive agent commands, invoke `docker run --rm` directly from the `C++/MPCC/MPCC/` directory:

```bash
docker run --rm \
  -v "$(pwd)/../..:/app/MPCC" \
  -v "$(pwd)/.gitman_cache:/home/devuser/.gitcache" \
  -w /app/MPCC/C++/MPCC/MPCC \
  mpcc bash -c "<command>"
```

To expose the web visualization server on port `8080`, add `-p 8080:8080`.

## Build & Run Workflow (Inside Docker)

### 1. Fetch External Dependencies (First Time Only)

Dependencies (`json`, `CppAD`, `CppADCodeGen`, `blasfeo`, `hpipm`) are managed by `gitman` (`C++/MPCC/gitman.yml`) and installed into `C++/MPCC/External/`:

```bash
if [ ! -f External/json/CMakeLists.txt ]; then
  gitman install --force
fi
```

### 2. Configure & Build

Use a dedicated build directory (`build_docker/` or `build/`) so host and container CMake caches do not collide:

```bash
mkdir -p build_docker && cd build_docker
cmake ..
make -j$(nproc)
```

### 3. Generate Dynamics & Constraint Libraries (`ADCodeGen`)

Must be run from the build directory whenever `Params/model.json`, `Params/config.json`, or `ADCodeGen/` changes:

```bash
cd build_docker
./ADCodeGen/ADCodeGen
```

This writes `cppad_cg_RK4.so`, `cppad_cg_Euler.so`, `cppad_cg_f_dyn.so`, `cppad_cg_TCF.so`, `cppad_cg_TCR.so`, and `params_hash.txt` into `C++/MPCC/Generated/`.

### 4. Run the MPCC Simulation

`./MPCC` reads `../Params/config.json` (so it **must** be executed from inside `build_docker/` or `build/`):

```bash
cd build_docker
./MPCC
```

> **Important for Agents:** After finishing the simulation loop and printing `mean nmpc time` / `max nmpc time`, `./MPCC` starts a blocking HTTP plotting server (`http://localhost:8080`) that waits indefinitely for `Ctrl+C`. When running `./MPCC` for verification, run it with a timeout or stop it once `Starting Web Plotting Server...` is printed.

## Code Quality & Formatting

Pre-commit configuration is in `C++/MPCC/.pre-commit-config.yaml`:
- **C++**: `clang-format` (Google style, `C++/MPCC/.clang-format`) and `cpplint` (`--linelength=120`)
- **Python**: `black` (`--line-length=88`) and `flake8`

## Key Directories

- `C++/MPCC/Config/` — compile-time constants (`config.h`), state/input types (`types.*`), JSON parameter & track loaders (`params.*`, `track.*`)
- `C++/MPCC/ADCodeGen/` — CppADCodeGen symbolic dynamics & tire constraints generator
- `C++/MPCC/Model/` — `Model` (`.so` wrapper), `Integrator`, and `ISimModel` (`BicycleSimModel`, `FourWheelSimModel`)
- `C++/MPCC/MPC/` — SQP loop (`mpc.*`)
- `C++/MPCC/Cost/`, `C++/MPCC/Constraints/`, `C++/MPCC/Interfaces/` — stage cost, bounds/constraints, HPIPM QP interface
- `C++/MPCC/Spline/` — `BoostSplines` (active) and legacy `ArcLengthSpline`/`CubicSpline`
- `C++/MPCC/Params/` — JSON configuration (`config.json`, `model.json`, `cost.json`, `bounds.json`, `normalization.json`, `track*.json`)
- `C++/MPCC/LTO/` — Python CasADi Lap Time Optimizer & track preprocessing scripts
