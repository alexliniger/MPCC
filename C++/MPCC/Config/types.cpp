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

#include "Config/types.h"

#include <vector>
namespace mpcc {

StateVector stateToVector(const State &x) {
  StateVector xk;
  xk(si_index.X) = x.X;
  xk(si_index.Y) = x.Y;
  xk(si_index.phi) = x.phi;
  xk(si_index.vx) = x.vx;
  xk(si_index.vy) = x.vy;
  xk(si_index.r) = x.r;
  xk(si_index.s) = x.s;
  xk(si_index.D) = x.D;
  xk(si_index.B) = x.B;
  xk(si_index.delta) = x.delta;
  xk(si_index.vs) = x.vs;
  return xk;
}

InputVector inputToVector(const Input &u) {
  InputVector uk = {u.dD, u.dB, u.dDelta, u.dVs};
  return uk;
}

State vectorToState(const StateVector &xk) {
  State x;
  x.X = xk(si_index.X);
  x.Y = xk(si_index.Y);
  x.phi = xk(si_index.phi);
  x.vx = xk(si_index.vx);
  x.vy = xk(si_index.vy);
  x.r = xk(si_index.r);
  x.s = xk(si_index.s);
  x.D = xk(si_index.D);
  x.B = xk(si_index.B);
  x.delta = xk(si_index.delta);
  x.vs = xk(si_index.vs);

  return x;
}

Input vectorToInput(const InputVector &uk) {
  Input u;
  u.dD = uk(si_index.dD);
  u.dB = uk(si_index.dB);
  u.dDelta = uk(si_index.dDelta);
  u.dVs = uk(si_index.dVs);

  return u;
}

State arrayToState(double *xk) {
  State x;
  x.X = xk[si_index.X];
  x.Y = xk[si_index.Y];
  x.phi = xk[si_index.phi];
  x.vx = xk[si_index.vx];
  x.vy = xk[si_index.vy];
  x.r = xk[si_index.r];
  x.s = xk[si_index.s];
  x.D = xk[si_index.D];
  x.B = xk[si_index.B];
  x.delta = xk[si_index.delta];
  x.vs = xk[si_index.vs];

  return x;
}

Input arrayToInput(double *uk) {
  Input u;
  u.dD = uk[si_index.dD];
  u.dB = uk[si_index.dB];
  u.dDelta = uk[si_index.dDelta];
  u.dVs = uk[si_index.dVs];

  return u;
}

std::vector<double> stateInputToVector(const State &x, const Input &u) {
  std::array<double, NX + NU> arr{};
  stateInputToArray(x, u, &arr);
  return std::vector<double>(arr.begin(), arr.end());
}

void stateToArray(const State &x, std::array<double, NX> *out) {
  auto &a = *out;
  a[si_index.X] = x.X;
  a[si_index.Y] = x.Y;
  a[si_index.phi] = x.phi;
  a[si_index.vx] = x.vx;
  a[si_index.vy] = x.vy;
  a[si_index.r] = x.r;
  a[si_index.s] = x.s;
  a[si_index.D] = x.D;
  a[si_index.B] = x.B;
  a[si_index.delta] = x.delta;
  a[si_index.vs] = x.vs;
}

void stateInputToArray(const State &x, const Input &u,
                       std::array<double, NX + NU> *out) {
  auto &a = *out;
  a[si_index.X] = x.X;
  a[si_index.Y] = x.Y;
  a[si_index.phi] = x.phi;
  a[si_index.vx] = x.vx;
  a[si_index.vy] = x.vy;
  a[si_index.r] = x.r;
  a[si_index.s] = x.s;
  a[si_index.D] = x.D;
  a[si_index.B] = x.B;
  a[si_index.delta] = x.delta;
  a[si_index.vs] = x.vs;
  a[NX + si_index.dD] = u.dD;
  a[NX + si_index.dB] = u.dB;
  a[NX + si_index.dDelta] = u.dDelta;
  a[NX + si_index.dVs] = u.dVs;
}

}  // namespace mpcc
