import contextlib
import csv
import multiprocessing
import os
import signal
import time
import uuid
import numpy as np
from scipy.optimize import NonlinearConstraint, differential_evolution

from utils import vsp_utils as vu
from vsp_design_space_explore import (
    AIRFOIL_FILE, ALPHA_STEP_DEG, AR_MAX, AR_MIN, CM_TOL,
    Q_INF, RHO, STATIC_MARGIN, TIP_CHORD_MIN, VELOCITY,
    planform, total_weight,
)

# INPUTS

POPSIZE = 10                     # DE population = POPSIZE * number of design variables
MAXITER = 30                     # DE generations
N_WORKERS = os.cpu_count() or 1  # parallel VSPAERO cases

# Each parameter is either:
#   (lo, hi)  -> optimized between lo and hi (paste the tightened DSE bounds here)
#   number    -> held fixed at that value
PARAMS = {
    "root_chord": (0.10, 0.15),   # [m]
    "taper":      (0.5, 1.00),    # taper ratio
    "sweep":      (0.0, 5.0),     # LE sweep [deg]
    "washout":    0.0,            # [deg]
    "span":       (0.70, 1.0),    # full span [m]
    "alpha":      (2.0, 8.0),     # [deg]
    "dihedral":   2.5,            # [deg]
}

# OTHER INPUTS (NO CHANGES REQUIRED)

ALL_NAMES = ["root_chord", "taper", "sweep", "washout", "span", "alpha", "dihedral"]
VAR_NAMES, FIXED, BOUNDS = vu.parse_params(PARAMS, ALL_NAMES)

PENALTY_WEIGHT = 20.0
FAILED_RUN_OBJECTIVE = 1.0e6
PROFILE_DRAG_MODEL = "strip"  # "strip": NeuralFoil cd(cl, Re) on each VSPAERO strip, "flat_plate": estimate_cd0

WING_SPAN_RES = 10
WING_CHORD_RES = 25
WAKE_NUM_ITER = 5
NCPU = 1

LOG_CSV = f"optimization_results_{time.strftime('%Y%m%d_%H%M%S')}.csv"
LOG_FIELDS = [
    "run_id", "objective",
    *ALL_NAMES,
    "AR", "S_ref", "MAC", "tip_chord", "mass_kg", "weight", "lift", "lift_margin",
    "CL", "CD", "LD", "drag_N",
    "CM_cg", "CM_alpha_cg", "x_np", "x_cg", "x_np_est",
]
_LOG_LOCK = None

def _init_worker(lock, log_csv):
    global _LOG_LOCK, LOG_CSV
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    _LOG_LOCK, LOG_CSV = lock, log_csv

def append_log(row):
    with _LOG_LOCK or contextlib.nullcontext():
        with open(LOG_CSV, "a", newline="") as f:
            csv.DictWriter(f, fieldnames=LOG_FIELDS, extrasaction="ignore").writerow(row)

def lookup_best():
    if not os.path.isfile(LOG_CSV):
        return None
    best = None
    with open(LOG_CSV, newline="") as f:
        for row in csv.DictReader(f):
            try:
                obj = float(row["objective"])
            except (KeyError, ValueError):
                continue
            if best is None or obj < float(best["objective"]):
                best = row
    return best

def evaluate_geometry(x):
    p = vu.unpack_params(x, VAR_NAMES, FIXED)
    g = planform(p["root_chord"], p["taper"], p["span"])
    return np.array([g["ar"], g["tip_chord"]])

def _quad_pen(violation, scale):
    return 0.0 if violation <= 0.0 else PENALTY_WEIGHT * (violation / max(abs(scale), 1e-9)) ** 2

def evaluate_aero_objective(x):
    p = vu.unpack_params(x, VAR_NAMES, FIXED)
    run_id = f"wing_{uuid.uuid4().hex[:8]}"
    try:
        res = vu.evaluate_wing(
            p, run_id, VELOCITY, AIRFOIL_FILE, STATIC_MARGIN,
            alpha_step=ALPHA_STEP_DEG, rho=RHO,
            profile_drag_model=PROFILE_DRAG_MODEL,
            span_res=WING_SPAN_RES, chord_res=WING_CHORD_RES,
            wake_iter=WAKE_NUM_ITER, ncpu=NCPU, warn_np=True,
        )
        weight = total_weight(p["span"], res["S_ref"])
        penalty = (
            _quad_pen(weight - res["lift"], weight)
            + _quad_pen(abs(res["CM_cg"]) - CM_TOL, max(CM_TOL, 1e-3))
        )
        feasible = penalty <= 0.0
        objective = res["drag"] + penalty

        if feasible:
            append_log({
                "run_id": run_id,
                "objective": round(objective, 6),
                **{n: round(v, 6) for n, v in p.items()},
                **{k: round(res[k], 6) for k in (
                    "AR", "S_ref", "MAC", "tip_chord", "lift",
                    "CL", "CD", "LD", "CM_cg", "CM_alpha_cg", "x_np", "x_cg", "x_np_est",
                )},
                "weight": round(weight, 6),
                "mass_kg": round(weight / 9.81, 6),
                "lift_margin": round(res["lift"] - weight, 6),
                "drag_N": round(res["drag"], 6),
            })

        tag = "FEASIBLE" if feasible else "infeasible"
        print(f"  [{run_id}] {tag:10s} D={res['drag']:.4f} N  obj={objective:.4f}  "
              f"L/D={res['LD']:.2f}  L-W={res['lift'] - weight:+.3f} N  "
              f"CMcg={res['CM_cg']:+.4f}  m={weight / 9.81:.3f} kg  AR={res['AR']:.2f}")
        return float(objective)
    except Exception as e:
        print(f"  [{run_id}] FAILED: {e}")
        return FAILED_RUN_OBJECTIVE

def visualize_stl(stl_path):
    try:
        import pyvista as pv  # type: ignore
    except ImportError:
        print("[info] pyvista not available; skipping visualization.")
        return
    if not os.path.exists(stl_path):
        print("Error: STL not found.")
        return
    plotter = pv.Plotter(title="Optimized Wing")
    plotter.add_mesh(pv.read(stl_path), color="lightblue", show_edges=True, smooth_shading=True)
    plotter.add_axes()
    plotter.add_floor(face="-z", i_resolution=10, j_resolution=10, color="gray", opacity=0.2)
    print("Opening PyVista window...")
    plotter.show()

def main():
    with open(LOG_CSV, "w", newline="") as f:
        csv.DictWriter(f, fieldnames=LOG_FIELDS).writeheader()

    tc_max, x_tc_max = vu.airfoil_thickness(AIRFOIL_FILE)
    print(f"[setup] airfoil t/c = {tc_max:.4f} at x/c = {x_tc_max:.3f}")
    print(f"[setup] q_inf = {Q_INF:.2f} Pa at V = {VELOCITY:.1f} m/s")
    print(f"[setup] profile drag: {PROFILE_DRAG_MODEL}, {N_WORKERS} parallel VSPAERO cases")
    print(f"[setup] varying {VAR_NAMES}, fixed {FIXED}")
    if not VAR_NAMES:
        raise ValueError("every parameter in PARAMS is fixed; give at least one a (lo, hi) range")
    print("Starting SciPy DE optimization...\n")

    geom_constraint = NonlinearConstraint(evaluate_geometry, lb=[AR_MIN, TIP_CHORD_MIN], ub=[AR_MAX, np.inf])
    result = None
    pool = vu.make_pool(N_WORKERS, initializer=_init_worker, initargs=(multiprocessing.Lock(), LOG_CSV))
    try:
        result = differential_evolution(
            evaluate_aero_objective,
            bounds=BOUNDS,
            constraints=(geom_constraint,),
            strategy="rand1bin",
            recombination=0.9,
            mutation=(0.5, 1.0),
            popsize=POPSIZE,
            maxiter=MAXITER,
            tol=1e-3,
            init="latinhypercube",
            polish=False,
            seed=1,
            disp=True,
            workers=pool.map,
            updating="deferred",
        )
        print("\nOptimization finished.")
    except KeyboardInterrupt:
        print("\n\nInterrupted. Reporting the best feasible logged design.")
    finally:
        pool.terminate()
        pool.join()

    row = lookup_best()
    if row is None:
        print("No feasible designs were logged.")
        if result is not None:
            print(f"DE returned x = {result.x}, f = {result.fun}")
        return

    p = {k: float(row[k]) for k in ALL_NAMES}
    print("\n--- OPTIMAL WING ---\n\n--- PARAMETERS ---")
    for k, v in p.items():
        print(f"{k:12s}: {v:.4f}" + ("  (fixed)" if k in FIXED else ""))
    print("\n--- GEOMETRY ---")
    for k in ("S_ref", "AR", "MAC", "tip_chord"):
        print(f"{k:12s}: {float(row[k]):.4f}")
    print(f"{'x_np':12s}: {float(row['x_np']):.4f} m aft of root LE")
    print(f"{'x_np_est':12s}: {float(row['x_np_est']):.4f} m  (quarter-MAC estimate)")
    print(f"{'x_cg':12s}: {float(row['x_cg']):.4f} m  (SM = {STATIC_MARGIN * 100:.2f}% MAC)")
    print("\n--- AERODYNAMICS ---")
    for k in ("CL", "CD", "LD", "drag_N", "CM_cg", "CM_alpha_cg"):
        print(f"{k:12s}: {float(row[k]):.5f}")
    print("\n--- WEIGHT ---")
    print(f"{'mass':12s}: {float(row['mass_kg']):.4f} kg")
    print(f"{'weight':12s}: {float(row['weight']):.4f} N")
    print(f"{'lift':12s}: {float(row['lift']):.4f} N")
    print(f"{'margin':12s}: {float(row['lift_margin']):+.4f} N")
    print(f"\nAll designs logged to: {LOG_CSV}\n")

    vu.generate_wing(
        "Optimized_Wing", p["span"], p["root_chord"], p["taper"],
        p["sweep"], p["dihedral"], p["washout"], AIRFOIL_FILE,
        span_res=WING_SPAN_RES, chord_res=WING_CHORD_RES, export_stl=True,
    )
    visualize_stl("Optimized_Wing.stl")

if __name__ == "__main__":
    main()