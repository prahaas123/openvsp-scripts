import csv
import os
import uuid
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from scipy.stats import qmc
from utils import vsp_utils as vu
from utils.vsp_utils import planform  # re-exported for vsp_optimization.py

# INPUTS

N_SAMPLES = 64
KEEP_PCTL = (2.0, 98.0)  # percentiles of feasible samples
VELOCITY = 20.0          # [m/s] cruise airspeed

# Each parameter is either:
#   (lo, hi)  -> included in the study (sampled between lo and hi)
#   number    -> held fixed at that value
PARAMS = {
    "root_chord": (0.10, 0.15),   # [m]
    "taper":      (0.5, 1.00),    # taper ratio
    "sweep":      (0.0, 5.0),     # LE sweep [deg]
    "washout":    (-5.0, 0.0),    # [deg]
    "span":       (0.70, 1.0),    # full span [m]
    "alpha":      (2.0, 8.0),     # [deg]
    "dihedral":   2.5,            # [deg]
}

AIRFOIL_FILE = os.path.join("Airfoils", "naca2412.dat")

# Weight Estimate
M_FIXED = 0.265          # [kg]      avionics, battery, propulsion, payload
M_SPAR_PER_M = 0.044     # [kg/m]    spar mass per unit span
M_SKIN_PER_M2 = 0.950    # [kg/m^2]  3D-printed skin + ribs per unit planform area

# Constraint Targets
STATIC_MARGIN = 0.15
CM_TOL = 0.2
AR_MIN = 5.0
AR_MAX = 15.0
TIP_CHORD_MIN = 0.05

# OTHER INPUTS (NO CHANGES REQUIRED)

RHO = vu.RHO
Q_INF = 0.5 * RHO * VELOCITY ** 2
ALPHA_STEP_DEG = 1.0

ALL_NAMES = list(PARAMS)
VAR_NAMES, FIXED, _ = vu.parse_params(PARAMS)
LO = np.array([PARAMS[n][0] for n in VAR_NAMES])
HI = np.array([PARAMS[n][1] for n in VAR_NAMES])
ND = len(VAR_NAMES)

SAMPLE_CSV = "dse_samples.csv"
CONSTRAINTS = ["lift", "trim", "ar_min", "ar_max", "tip_chord"]
DERIVED = ["AR", "S_ref", "MAC", "tip_chord", "CL", "CD", "LD", "drag", "lift",
           "weight", "CM_cg", "CM_alpha_cg", "x_np", "x_cg", "feasible"]
FIELDS = ALL_NAMES + DERIVED + [f"v_{c}" for c in CONSTRAINTS]

def total_weight(span, s_ref):
    return 9.81 * (M_FIXED + M_SPAR_PER_M * span + M_SKIN_PER_M2 * s_ref)

def evaluate(x):
    p = vu.unpack_params(x, VAR_NAMES, FIXED)
    run_id = f"dse_{uuid.uuid4().hex[:8]}"
    try:
        res = vu.evaluate_wing(
            p, run_id, VELOCITY, AIRFOIL_FILE, STATIC_MARGIN,
            alpha_step=ALPHA_STEP_DEG, rho=RHO,
        )
        weight = total_weight(p["span"], res["S_ref"])
        v = {
            "lift":      (weight - res["lift"]) / weight,
            "trim":      (abs(res["CM_cg"]) - CM_TOL) / CM_TOL,
            "ar_min":    (AR_MIN - res["AR"]) / AR_MIN,
            "ar_max":    (res["AR"] - AR_MAX) / AR_MAX,
            "tip_chord": (TIP_CHORD_MIN - res["tip_chord"]) / TIP_CHORD_MIN,
        }
        if not all(np.isfinite(list(v.values()))):
            raise RuntimeError("non-finite constraint margin")

        row = {**p, **res, "weight": weight, "feasible": float(all(val <= 0.0 for val in v.values()))}
        row.update({f"v_{k}": val for k, val in v.items()})
        return row
    except Exception as e:
        print(f"  [{run_id}] FAILED: {e}")
        return None

def append(path, row):
    new = not os.path.isfile(path)
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, extrasaction="ignore")
        if new:
            w.writeheader()
        w.writerow({k: round(v, 8) for k, v in row.items()})

def load(path):
    if not os.path.isfile(path):
        return None
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return None
    return {k: np.array([float(r.get(k, "nan") or "nan") for r in rows]) for k in FIELDS}

def sample():
    existing = load(SAMPLE_CSV)
    done = 0 if existing is None else len(existing["drag"])
    if done >= N_SAMPLES:
        print(f"[sample] {done} samples already on disk; skipping.")
        return
    pts = LO + qmc.Sobol(d=ND, scramble=True, seed=1).random(N_SAMPLES) * (HI - LO)
    print(f"[sample] varying {VAR_NAMES}, fixed {FIXED}")
    print(f"[sample] writing to {SAMPLE_CSV}, resuming at {done}/{N_SAMPLES}")
    with vu.make_pool() as pool:
        for i, row in zip(range(done, N_SAMPLES), pool.imap(evaluate, pts[done:])):
            if row is None:
                continue
            append(SAMPLE_CSV, row)
            tag = "FEASIBLE" if row["feasible"] else "infeasible"
            print(f"  [{i + 1}/{N_SAMPLES}] {tag:10s} D={row['drag']:.4f} N  "
                  f"L/D={row['LD']:.2f}  AR={row['AR']:.2f}")

def tighten(d):
    m = d["feasible"] > 0.5
    if m.sum() < 10:
        return {name: [float(LO[j]), float(HI[j])] for j, name in enumerate(VAR_NAMES)}
    out = {}
    for j, name in enumerate(VAR_NAMES):
        lo, hi = np.percentile(d[name][m], KEEP_PCTL)
        out[name] = [float(max(LO[j], lo)), float(min(HI[j], hi))]
    return out

def plot_pairs(d, box):
    if ND < 2:
        print("[plot] need at least 2 varied parameters for pair plots; skipping.")
        return
    m = d["feasible"] > 0.5
    size = max(2.2 * (ND - 1), 4)
    fig, ax = plt.subplots(ND - 1, ND - 1, figsize=(size, size), squeeze=False)
    norm = plt.Normalize(*np.percentile(d["drag"][m], [5, 95])) if m.sum() else None
    sc = None
    for r in range(1, ND):
        for c in range(ND - 1):
            a = ax[r - 1, c]
            if c >= r:
                a.axis("off")
                continue
            xn, yn = VAR_NAMES[c], VAR_NAMES[r]
            a.scatter(d[xn][~m], d[yn][~m], s=4, c="0.85", lw=0)
            sc = a.scatter(d[xn][m], d[yn][m], s=8, c=d["drag"][m], cmap="viridis", norm=norm, lw=0)
            a.add_patch(Rectangle((box[xn][0], box[yn][0]),
                                  box[xn][1] - box[xn][0], box[yn][1] - box[yn][0],
                                  fill=False, ec="crimson", lw=1.2))
            a.set_xlim(LO[c], HI[c])
            a.set_ylim(LO[r], HI[r])
            a.tick_params(labelsize=6)
            if r == ND - 1:
                a.set_xlabel(xn, fontsize=8)
            else:
                a.set_xticklabels([])
            if c == 0:
                a.set_ylabel(yn, fontsize=8)
            else:
                a.set_yticklabels([])
    if m.sum() and sc is not None:
        fig.colorbar(sc, ax=ax, shrink=0.5, label="drag [N]")
    fig.suptitle("Feasible region and tightened bounds (red)", fontsize=11)

def summarize(d, box):
    m = d["feasible"] > 0.5
    in_b = np.ones(len(d["drag"]), dtype=bool)
    for name in VAR_NAMES:
        in_b &= (d[name] >= box[name][0]) & (d[name] <= box[name][1])
    kept = in_b & m

    print("\n--- FEASIBILITY ---")
    print(f"samples            : {len(d['drag'])}")
    print(f"feasible fraction  : {m.mean() * 100:.1f}%")
    print(f"after tightening   : {kept.sum() / max(in_b.sum(), 1) * 100:.1f}% "
          f"({kept.sum() / max(m.sum(), 1) * 100:.0f}% of feasible designs retained)")

    print("\n--- TIGHTENED BOUNDS ---")
    for i, n in enumerate(VAR_NAMES):
        print(f"{n:12s}: [{LO[i]:7.3f}, {HI[i]:7.3f}] -> [{box[n][0]:7.3f}, {box[n][1]:7.3f}]")
    for n, v in FIXED.items():
        print(f"{n:12s}: fixed at {v:g}")
    print()

def main():
    sample()
    d = load(SAMPLE_CSV)
    if d is None:
        print("No samples were logged.")
        return
    box = tighten(d)
    summarize(d, box)
    plot_pairs(d, box)
    plt.show()

if __name__ == "__main__":
    main()