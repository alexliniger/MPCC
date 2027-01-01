# Race Engineer — Diagnostic Playbook & Reference Formulas

Use this reference to map telemetry symptoms from `MPCC` or `LTO` directly to
physical root causes and repository parameter/code levers.

---

## 1. Key Vehicle-Dynamics Formulas (Repo Conventions)

All state variables follow ISO/SAE body-frame conventions (`X` forward, `Y`
left, `r > 0` CCW left turn) with parameters from `C++/Params/model.json`:

- **Wheelbase & Track Width:** $L = l_f + l_r$, $TW = t_f + t_r$ ($t_f, t_r$ are
  half-track widths).
- **Slip Angles (Bicycle):**
  $$\alpha_f = \arctan\!\left(\frac{v_y + r l_f}{\max(v_x, v_{x,0})}\right) - \delta, \qquad
    \alpha_r = \arctan\!\left(\frac{v_y - r l_r}{\max(v_x, v_{x,0})}\right)$$
- **Body Sideslip Angle:**
  $$\beta_{\text{dyn}} = \arctan\!\left(\frac{v_y}{v_x}\right), \qquad
    \beta_{\text{kin}} = \arctan\!\left(\frac{l_r}{L}\tan\delta\right)$$
- **Pacejka Peak Slip Angle:** For $F_y = F_N D \sin(C \arctan(B \alpha))$
  (with $|C| > 1$), peak $|F_y|$ occurs at:
  $$\alpha_{\text{peak}} = \frac{1}{B}\tan\!\left(\frac{\pi}{2 |C|}\right)$$
  For default `B = 10.0, C = -1.38`: $\alpha_{\text{peak}} \approx 0.218\text{ rad}$
  (`12.5°`), with `95%` of peak grip already reached by `~7–8°`. Beyond
  $\alpha_{\text{peak}}$, cornering stiffness turns negative (unstable drift).
- **Static & Aero Normal Loads:**
  $$F_{\text{aero}} = \tfrac{1}{2}\rho S C_l v_x^2$$
  $$F_{N,f} = \text{aero\_split\_front}\cdot F_{\text{aero}} + \frac{l_r}{L} m g, \qquad
    F_{N,r} = (1 - \text{aero\_split\_front})\cdot F_{\text{aero}} + \frac{l_f}{L} m g$$
- **4-Wheel Load Transfer (per wheel):**
  $$\Delta F_{N,\text{long}} = \frac{0.5\,h_{\text{cg}}}{L} m a_x, \qquad
    \Delta F_{N,\text{lat}} = \frac{0.5\,h_{\text{cg}}}{TW} m a_y$$
- **Friction Ellipse Usage:**
  $$u_{\text{tire}} = \frac{\sqrt{(E_{\text{long}} F_x)^2 + F_y^2}}{E_{\text{eps}}\, F_N\, D_{\text{tire}}}$$
  Values $> 1.0$ indicate tire constraint violation (or active slack in MPCC).

---

## 2. Symptom → Root Cause → Action Table

### MPCC (`C++/Params/cost.json`, `model.json`, `config.json`)

| Telemetry Symptom | Likely Root Cause | Action / Lever |
|---|---|---|
| **Low $V_{\min}$ in tight corners + huge `\|vy\|` (`> 6 m/s`) / `\|β\| > 15°`** | Rear tires sliding past Pacejka peak (friction ellipse stays feasible while drifting). | Increase `qAlphaR` (`50–200`) and `qBeta` (`100–200`, `betaKin = 1`) in `cost.json`. |
| **Simultaneous `D > 0.2` and `B > 0.2` (`D · B > 0.05`)** | Missing or weak throttle-brake complementarity penalty; MPC uses front braking + rear throttle to force yaw. | Increase `rDB` (`5–10`) in `cost.json`. |
| **Early braking, long coast gap, sluggish exit** | `qVs` too small relative to `rB` / `rdB` / `rdD` / `rdDelta`. | Increase `qVs` slightly (`0.15–0.25`) while lowering `rB`, `rdB`, `rdD`, `rdDelta`; raise `sc_quad_tire_*` (`500`) to prevent spins. |
| **Spin / off-track on `FourWheelSimModel`, clean on `BicycleSimModel`** | Plant-model load-transfer mismatch; bicycle MPC asks for `> 100%` of unloaded 4W grip. | Lower `E_eps` in `model.json` (`0.90–0.95` for high `h_cg`, `1.00` for `h_cg = 0.25`), or raise `qAlphaR` / `qBeta`. |
| **HPIPM `exitflag 1` (max iter) or `exitflag 2` (linesearch)** | Aggressive `qVs` overpowering soft constraints, non-convex slip region, or poor warm start. | Check `sc_quad_track`/`sc_quad_tire_*`, reduce `qVs`, verify `sqp_mixing` (`0.8–0.9`), inspect `Cost` Hessian PSD. |
| **Track border violation (`viol > 0`)** | Soft track slack too cheap or reference line closer than `0.5 * car_w` to wall. | Raise `sc_quad_track` / `sc_lin_track`, verify `car_w`/`car_l` in `model.json` and `n_left`/`n_right` in track JSON. |
| **Oscillatory steering (`delta` sawtooth)** | `rdDelta` too low, or non-smooth track constraint derivative. | Increase `rdDelta` (`40–100`) in `cost.json`. |

### LTO (`C++/LTO/casadi_lto.py`, `C++/Params/model.json`)

| Telemetry Symptom | Likely Root Cause | Action / Lever |
|---|---|---|
| **4W LTO lifts off throttle (`D ≈ 0.05`) in fast sweepers while `us_inside = 1.0`, `us_outside < 0.8`** | Inside rear wheel unloaded (`F_N` near `50 N`) + tight `diff_split` bounds forcing torque onto the unloaded wheel. | Widen `diff_split` bounds (e.g. `[-0.75, 0.75]`), lower `r_diff_split`, add `r_Ddiff_split` for smoothness, and verify `h_cg` in `model.json`. |
| **4W LTO hits `F_N = 50 N` floor in medium/high-speed corners** | Unrealistically high `h_cg` relative to `TW` (`h_cg / TW > 0.25`). | Verify `h_cg` (`~0.25–0.30 m` for Formula Student / light prototype). |
| **LTO slip angles stay well below Pacejka peak (`< 5°`)** | Unscaled `q_alpha_r` dominates `time_c` over `N_opt` intervals. | Audit `reg_c` vs `time_c` breakdown; reduce `q_alpha_r` (`1–3`) while keeping `reg_c` purely quadratic (avoid multiplying by `X[0, i]`). |
| **IPOPT hits `max_iter` or takes `> 30 s`** | Unregularized input rates (especially `dU[3]` for `diff_split`), bilinear coupling with `t_inv`, or slip angles crossing into non-convex Pacejka region. | Keep `reg_c` purely quadratic, penalize all 4 `dU` rates (`r_Ddelta`, `r_Dd`, `r_DB`, `r_Ddiff_split`), keep `q_alpha_r >= 2.0`. |
| **Left/right G-G asymmetry on symmetric corners** | Sign bug in Ackermann steering (`delta_l`/`delta_r`) or longitudinal yaw moment (`(Fx_l - Fx_r) * t`). | Run `Tests/mpcc_test.cpp` (`FourWheelSteeringSymmetry`) and audit yaw-moment signs. |
