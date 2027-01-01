---
name: race-engineer
description: >-
  Acts as a motorsport and autonomous-racing race engineer to audit data traces
  from the C++ MPCC controller or Python CasADi Lap Time Optimizer (LTO). Use
  this skill whenever analyzing driven trajectories, velocity profiles, solver
  logs, cornering speed, grip utilization, understeer/oversteer balance,
  braking/throttle inputs, or tuning MPCC/LTO parameters.
---

# Race Engineer — MPCC & LTO Telemetry Audit

Analyze every MPCC or LTO run like a trackside race engineer: work from
**distance-aligned** traces (`s [m]`, not time), separate **solver/feasibility**
issues from **vehicle-dynamics** limits, and tie every recommendation to a
specific quantitative channel.

## Quick Start

1. **Run the automated telemetry audit** on an MPCC `/data` JSON dump or LTO
   track JSON:
   ```bash
   python3 .agents/skills/race-engineer/scripts/audit_trace.py \
     --trace <path/to/trace.json> \
     --model C++/Params/model.json \
     --track C++/Params/track_lto.json
   ```
2. **Walk the 6-Phase Audit Checklist** below.
3. **Map symptoms to parameter or model fixes** using the
   [Diagnostic Playbook](./references/diagnostic-playbook.md).

---

## 6-Phase Telemetry Audit Checklist

### Phase 1 — Solver Health & Data Integrity (Gatekeeper)
Never tune vehicle balance on top of a broken or infeasible solve.
- **MPCC (HPIPM / SQP):**
  - Check `exitflag == 0` rate (target `100%`; `exitflag 1` = max iter,
    `exitflag 2` = linesearch failure).
  - Check `mean` and `max` NMPC solve time against `Ts` (must stay well below
    `Ts = 50 ms`).
  - Check for `dist too large` projection warnings or `s` wrap discontinuities
    at the start/finish line.
- **LTO (IPOPT):**
  - Confirm `EXIT: Optimal Solution Found.` (never trust `debug.value` from a
    failed or max-iter solve).
  - Verify runtime budget (`< 30 s` for `N = 500`) and periodic boundary closure
    (`X[:, 0] == X[:, -1]`, `U[:, 0] == U[:, -1]`).

### Phase 2 — Track Boundaries & Racing Line Geometry
- Always inspect traces plotted against **arc length `s [m]`** (not time), so
  braking points, apexes, and exits align across runs.
- **Border clearance:** Check signed lateral offset `n(s)` against `n_left(s)`
  and `n_right(s)` accounting for car half-width (`±0.5 * car_w`). Target
  `0.00 m` border violation.
- **Track usage:** On optimal corners the car should kiss the outer entry edge,
  clip the inner apex (`≈ ±0.5 * car_w`), and track out to the outer exit edge.
  Unused track width at entry/apex/exit means left-over radius and lost speed.

### Phase 3 — Speed Profile & Corner-Phase Breakdown
Overlay `vx(s)` against the LTO benchmark (or prior baseline) and split each
corner into four phases:
1. **Braking point:** Compare where `B` initiates and how fast it ramps up. A
   slow brake ramp or early lift indicates overly heavy `rdB` / `rB` or timid
   `qVs`.
2. **Entry / Trail-braking:** Look for a **coast gap** (`D ≈ 0` and `B ≈ 0`
   simultaneously before turn-in) — coasting means braking too early.
3. **Apex ($V_{\min}$):** Compare $V_{\min}$ against LTO. Large gaps (`> 2 m/s`)
   usually indicate either excessive sideslip/drifting (`|β| > 10°`), front
   understeer, or conservative tire margins.
4. **Exit:** Check throttle pickup point and whether `vx` reaches straight-line
   saturation (`~40.5 m/s`) before the next braking zone.

### Phase 4 — Input Traces (Braking, Throttle, Steering)
- **Simultaneous throttle & brake (`D · B`):** Must be near zero (`max(D * B)
  < 0.05`). Overlap (`D > 0.2` and `B > 0.2`) wastes energy, induces drift, and
  signals missing or weak `rDB`.
- **Throttle smoothness:** Sawtooth/stuttering `D` on exit indicates rear
  traction loss or over-aggressive `qVs` vs. `sc_quad_tire_r`.
- **Steering trace (`delta`):** Look for rapid direction reversals
  (counter-steer spikes = oversteer catch) or excessive lock with little yaw
  response (understeer). Check whether `rdDelta` is damping turn-in.
- **Differential split (`diff_split`, 4W LTO):** Check if `U[3]` saturates at
  its bounds while the inside rear wheel hits `100%` friction usage — if so,
  the inside wheel is bottlenecking the entire rear axle.

### Phase 5 — Grip Envelope, G-G Diagram & Tire Physics
- **G-G diagram (`a_lat` vs `a_long`):**
  - Check whether points reach the theoretical aero-augmented friction ellipse
    (shrunken envelope = under-driving or over-regularization).
  - Check combined-G quadrants: smooth arc in braking+cornering (trail braking)
    and accel+cornering (exit traction) rather than a "diamond" shape.
  - Check left/right symmetry (asymmetry reveals Ackermann, yaw-moment, or
    cross-weight bugs).
- **Slip angles (`α_f`, `α_r`) & sideslip (`β`):**
  - Compute Pacejka peak slip angle from `model.json` (`B`, `C` → typically
    `6–9°`).
  - **Critical rule for Pacejka tires:** Past the peak slip angle, `|Fy|`
    *decreases*, so a force-based friction ellipse (`Fx² + Fy² <= F_max²`)
    **remains feasible during a `25–30°` drift**! Always check `|α_r|` and
    `|β|` directly, not just friction-ellipse slack.
  - **Understeer:** `|α_f| > |α_r|`, high `|δ|` with low yaw rate `r`.
  - **Oversteer:** `|α_r| > |α_f|`, large `|vy|`, counter-steer spikes.

### Phase 6 — Normal Loads, Load Transfer & Model Mismatch
- **Wheel lift / rollover check (4W models):** Inspect `F_N` on all four
  corners (`fl, fr, rl, rr`). If an inside wheel drops near `0 N` (or hits the
  LTO `50 N` floor) in fast sweepers, check `h_cg`, track width `tf + tr`, and
  `diff_split` bounds.
- **Bicycle MPC vs. 4W plant mismatch:** The bicycle MPC does not model
  longitudinal/lateral load transfer. If `BicycleSimModel` is clean (`exitflag
  0`) while `FourWheelSimModel` spins at tight hairpins, the mismatch is load
  transfer — adjust `E_eps`, `qBeta`, `qAlphaR`, or `h_cg`.
- **Cost-balance check (LTO):** Compare `time_c` against each term in `reg_c`.
  Any single regularization term exceeding `~2–3%` of `time_c` is distorting
  the optimal lap time.

---

## Reporting Format

When reporting a telemetry audit to the user, always include:
1. **Executive Metrics Table:** Lap time (and flying-lap delta vs. LTO),
   `vx` (min/mean/max), hairpin/chicane $V_{\min}$, max `|vy|` & `|β|`,
   max `D · B`, max border violation, solver status & timing.
2. **Top 2–3 Bottlenecks** pinpointed by exact `s [m]` location and channel
   evidence.
3. **Concrete Tuning / Code Recommendations** mapped to exact files/keys
   (`Params/cost.json`, `Params/model.json`, `LTO/casadi_lto.py`).
