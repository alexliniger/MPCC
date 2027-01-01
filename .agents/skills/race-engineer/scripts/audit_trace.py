#!/usr/bin/env python3
"""Race Engineer telemetry audit script for MPCC and CasADi LTO traces.

Supports:
  - MPCC compact JSON dumps ({x, y, s, vx, vy, D, B, delta[, r]})
  - MPCC live /data JSON dumps ({track: {...}, log: [...]})
  - LTO exported track JSONs ({X, Y, s, n_left, n_right, velocity})
"""

import argparse
import json
import math
import numpy as np


def load_trace(path):
    raw = json.load(open(path, "r"))
    if "log" in raw:
        log = raw["log"]
        return "mpcc", {
            "x": np.array([s["x"] for s in log]),
            "y": np.array([s["y"] for s in log]),
            "s": np.array([s["s"] for s in log]),
            "vx": np.array([s["vx"] for s in log]),
            "vy": np.array([s["vy"] for s in log]),
            "r": np.array([s.get("r", 0.0) for s in log]),
            "D": np.array([s["D"] for s in log]),
            "B": np.array([s["B"] for s in log]),
            "delta": np.array([s["delta"] for s in log]),
        }
    if "vx" in raw and "x" in raw:
        n = len(raw["vx"])
        return "mpcc", {
            "x": np.array(raw["x"]),
            "y": np.array(raw["y"]),
            "s": np.array(raw["s"]),
            "vx": np.array(raw["vx"]),
            "vy": np.array(raw["vy"]),
            "r": np.array(raw.get("r", [0.0] * n)),
            "D": np.array(raw["D"]),
            "B": np.array(raw["B"]),
            "delta": np.array(raw["delta"]),
        }
    if "velocity" in raw and "X" in raw:
        return "lto", {
            "x": np.array(raw["X"]),
            "y": np.array(raw["Y"]),
            "s": np.array(raw["s"]),
            "vx": np.array(raw["velocity"]),
            "n_left": np.array(raw["n_left"]),
            "n_right": np.array(raw["n_right"]),
        }
    raise ValueError(f"Unrecognized trace format in {path}")


def pacejka_peak_deg(B, C):
    if abs(C) <= 1.0 or B == 0.0:
        return float("nan")
    return math.degrees(math.tan(math.pi / (2.0 * abs(C))) / abs(B))


def audit_lto(d, model):
    s, v = d["s"], d["vx"]
    ds = np.diff(s)
    v_mid = np.maximum(0.5 * (v[:-1] + v[1:]), 1e-3)
    lap_time = float(np.sum(ds / v_mid))
    a_long = np.gradient(v, s) * v

    half_w = 0.5 * model["car_w"]
    nl_min = float(np.min(d["n_left"]))
    nr_max = float(np.max(d["n_right"]))
    viol_l = max(0.0, half_w - nl_min)
    viol_r = max(0.0, half_w + nr_max)

    print("=== RACE ENGINEER AUDIT (LTO) ===")
    print(f"Lap length:       {s[-1]:.1f} m")
    print(f"Optimal lap time: {lap_time:.2f} s")
    print(f"Speed vx [m/s]:   min={v.min():.2f}  mean={v.mean():.2f}  max={v.max():.2f}")
    print(
        f"Long. accel [g]:  min={a_long.min()/9.81:.2f}g  max={a_long.max()/9.81:.2f}g"
    )
    print(
        f"Clearance [m]:    min(n_left)={nl_min:.2f}  max(n_right)={nr_max:.2f}  "
        f"(half-width={half_w:.2f} m)"
    )
    if viol_l > 0.05 or viol_r > 0.05:
        print(f"  [WARN] Clearance below half-width: left={viol_l:.2f}m, right={viol_r:.2f}m")
    else:
        print("  [OK]   Clearance respects car half-width.")


def audit_mpcc(d, model, track_path, ts):
    s = d["s"]
    vx, vy = d["vx"], d["vy"]
    D, B, delta = d["D"], d["B"], d["delta"]
    n_steps = len(vx)

    wraps = np.where(np.diff(s) < -100.0)[0]
    lap1_idx = int(wraps[0] + 1) if len(wraps) else n_steps
    lap1_time = lap1_idx * ts if len(wraps) else float("nan")

    beta_deg = np.degrees(np.arctan2(vy, np.maximum(vx, 0.3)))
    db_prod = np.maximum(D, 0.0) * np.maximum(B, 0.0)
    coast_pct = 100.0 * float(np.mean((D < 0.02) & (B < 0.02)))
    a_long = np.gradient(vx, ts)

    alpha_peak_f = pacejka_peak_deg(model["Bf"], model["Cf"])
    alpha_peak_r = pacejka_peak_deg(model["Br"], model["Cr"])

    print("=== RACE ENGINEER AUDIT (MPCC) ===")
    print(f"Steps:            {n_steps} (Ts={ts}s) | Laps completed: {len(wraps)}")
    if not math.isnan(lap1_time):
        print(f"Lap 1 time:       {lap1_time:.2f} s")
    print(
        f"Speed vx [m/s]:   min={vx.min():.2f}  mean={vx.mean():.2f}  max={vx.max():.2f}"
    )
    print(
        f"Sideslip:         max|vy|={np.max(np.abs(vy)):.2f} m/s  "
        f"max|beta|={np.max(np.abs(beta_deg)):.1f} deg "
        f"(Pacejka peak: f={alpha_peak_f:.1f} deg, r={alpha_peak_r:.1f} deg)"
    )
    print(
        f"Long. accel [g]:  min={a_long.min()/9.81:.2f}g  max={a_long.max()/9.81:.2f}g"
    )
    print(
        f"Inputs:           max(D)={D.max():.2f}  max(B)={B.max():.2f}  "
        f"max|delta|={np.degrees(np.max(np.abs(delta))):.1f} deg"
    )
    print(
        f"Pedal hygiene:    max(D*B)={db_prod.max():.3f}  coast={coast_pct:.1f}% of steps"
    )

    # Track border violation check
    if track_path:
        tr = json.load(open(track_path, "r"))
        tr_s = np.array(tr["s"])
        tr_x = np.array(tr["X"])
        tr_y = np.array(tr["Y"])
        tr_nl = np.array(tr["n_left"])
        tr_nr = np.array(tr["n_right"])
        dtx = np.gradient(tr_x, tr_s)
        dty = np.gradient(tr_y, tr_s)
        norm_len = np.maximum(np.hypot(dtx, dty), 1e-9)
        nx_tr = -dty / norm_len
        ny_tr = dtx / norm_len

        idx = np.clip(np.searchsorted(tr_s, s), 0, len(tr_s) - 1)
        n_car = (d["x"] - tr_x[idx]) * nx_tr[idx] + (d["y"] - tr_y[idx]) * ny_tr[idx]
        viol = np.maximum(0.0, np.maximum(n_car - tr_nl[idx], tr_nr[idx] - n_car))
        print(f"Track violation:  max={viol.max():.3f} m (steps >0.1m: {int(np.sum(viol > 0.1))})")

    # Automated flags
    print("\n--- Automated Flags ---")
    flags = []
    if vx.min() < 5.0:
        flags.append(f"[CRITICAL] Severe stall/spin: vx dropped to {vx.min():.2f} m/s")
    if np.max(np.abs(beta_deg)) > 15.0:
        flags.append(
            f"[WARN] Excessive sideslip ({np.max(np.abs(beta_deg)):.1f} deg) — "
            "car is drifting past Pacejka peak; check qAlphaR / qBeta."
        )
    if db_prod.max() > 0.05:
        flags.append(
            f"[WARN] Simultaneous throttle & brake (max D*B={db_prod.max():.3f}) — "
            "increase rDB in cost.json."
        )
    if coast_pct > 5.0:
        flags.append(
            f"[INFO] Coasting detected on {coast_pct:.1f}% of steps — check braking point / qVs."
        )
    if not flags:
        print("  [OK] No major telemetry anomalies detected.")
    else:
        for f in flags:
            print(" ", f)


def main():
    parser = argparse.ArgumentParser(description="MPCC / LTO Race Engineer Telemetry Audit")
    parser.add_argument("--trace", required=True, help="Path to MPCC or LTO JSON trace")
    parser.add_argument("--model", required=True, help="Path to Params/model.json")
    parser.add_argument("--track", default=None, help="Path to reference track JSON (for MPCC border check)")
    parser.add_argument("--ts", type=float, default=0.05, help="MPCC sampling time Ts [s]")
    args = parser.parse_args()

    model = json.load(open(args.model, "r"))
    kind, data = load_trace(args.trace)
    if kind == "lto":
        audit_lto(data, model)
    else:
        audit_mpcc(data, model, args.track, args.ts)


if __name__ == "__main__":
    main()
