import contextlib
import csv
import math
import multiprocessing
import os
import signal
import sys
import time
import uuid
import numpy as np
from scipy.optimize import minimize
from scipy.stats import qmc

from utils import vsp_utils as vu

# INPUTS

# "conventional": applies tail volume proxies, relaxes wing-only CM_cg
# "tailless"    : zeroes tail proxies, enforces |CM_cg| <= CM_TOL
AIRCRAFT_TYPE = "conventional"

VELOCITY = 15                                       # [m/s] cruise airspeed (15-20 m/s)
V_STALL_MAX = 9.0                                   # [m/s] max allowable stall speed
AIRFOIL_FILE = os.path.join("Airfoils", "goe322.dat")
STATIC_MARGIN = 0.15                                  # target static margin (fraction of MAC)
CM_TOL = 0.005                                        # |CM_cg| tolerance (tailless mode only)
STRIP_CL_FRAC_MAX = 0.85                              # max cruise strip Cl / cl_max

# (lo, hi) -> optimized, single number -> fixed
PARAMS = {
    "S_ref":    (0.01, 1.00),   # [m^2] wing planform area
    "AR":       (3.5, 16.0),    # [-]   aspect ratio
    "taper":    (0.25, 1.00),   # [-]   taper ratio (c_tip / c_root)
    "sweep":    (10.0, 35.0),   # [deg] LE sweep (tuple for tailless)
    "washout":  (-8.0, 0.0),    # [deg] tip washout (tuple for tailless)
    "dihedral": 2.5,            # [deg] dihedral
}

# Weight & Fixed Carbon-Tube Spar
M_FIXED = 1.05              # [kg]     non-wing mass (~1.3 kg AUW at S_ref ~ 0.18-0.22 m^2)
MASS_MAX = 1.30             # [kg]     strict max total AUW (None to disable)
M_SPAR_PER_M = 0.044        # [kg/m]   fixed spar tube mass per unit span
M_SKIN_PER_M2 = 0.950       # [kg/m^2] 3D-printed skin + ribs per unit planform area
SPAR_OD = 0.010             # [m]      carbon tube outer diameter
SPAR_ID = 0.008             # [m]      carbon tube inner diameter
SPAR_E = 120.0e9            # [Pa]     carbon tube Young's modulus
N_DEFLECTION = 3.0          # [g]      load factor for tip deflection check
DEFLECTION_MAX_FRAC = 0.05  # [-]      max tip deflection as fraction of semispan (b/2)
SPAR_THICK_FRAC = 0.75      # [-]      usable fraction of airfoil t/c for spar OD
SPAR_FIT_SPAN_FRAC = 0.0    # [-]      span fraction where OD must fit (0.0 = root)

# Geometry Limits & Tail Volume Proxy Penalties (conventional mode only)
SPAN_MAX = 2.50             # [m]      max full wingspan
TIP_CHORD_MIN = 0.05        # [m]      min manufacturable tip chord
TAIL_H_WEIGHT = 1.0         # [N/m^3]  penalizes S_ref * MAC
TAIL_V_WEIGHT = 0.1         # [N/m^3]  penalizes S_ref * span

# Optimizer Controls
N_SOBOL_AERO = 128                      # buildable Sobol samples sent to VSPAERO
N_STARTS = min(os.cpu_count() or 1, 6)  # parallel multi-start COBYLA runs
MIN_SEED_DIST = 0.20                    # min normalized [0, 1]^d spacing between seeds
COBYLA_RHOBEG = 0.15                    # initial COBYLA trust-region radius in [0, 1]^d
COBYLA_TOL = 1e-3                       # COBYLA stopping radius in [0, 1]^d
COBYLA_MAXITER = 80                     # max function evaluations per COBYLA start
N_WORKERS = os.cpu_count() or 1
EXPLORE_ONLY = False                    # True -> stop after Sobol survey + pair plot
PLOT_DESIGN_SPACE = True
SEED = 1

# DERIVED CONSTANTS & SOLVER SETTINGS

if AIRCRAFT_TYPE not in ("conventional", "tailless"):
    raise ValueError(f"AIRCRAFT_TYPE must be 'conventional' or 'tailless', got {AIRCRAFT_TYPE!r}")
if not (SPAR_OD > SPAR_ID >= 0.0) or min(SPAN_MAX, TIP_CHORD_MIN, DEFLECTION_MAX_FRAC, V_STALL_MAX, STRIP_CL_FRAC_MAX) <= 0.0:
    raise ValueError("Spar diameters and constraint limits must be positive (with SPAR_OD > SPAR_ID).")
if MASS_MAX is not None and MASS_MAX <= M_FIXED:
    raise ValueError(f"MASS_MAX ({MASS_MAX} kg) must exceed M_FIXED ({M_FIXED} kg).")

ALL_NAMES = ["S_ref", "AR", "taper", "sweep", "washout", "dihedral"]
VAR_NAMES, FIXED, BOUNDS = vu.parse_params(PARAMS, ALL_NAMES)
LO = np.array([b[0] for b in BOUNDS], dtype=float)
HI = np.array([b[1] for b in BOUNDS], dtype=float)

RHO = vu.RHO
Q_INF = 0.5 * RHO * VELOCITY ** 2
I_SPAR = (math.pi / 64.0) * (SPAR_OD ** 4 - SPAR_ID ** 4)
K_DELTA_ELLIP = 1.0 / 8.0 - 4.0 / (45.0 * math.pi)
CHECK_CM = AIRCRAFT_TYPE == "tailless" and CM_TOL is not None

PROFILE_DRAG_MODEL = "strip"   # "strip" (NeuralFoil) or "flat_plate" (estimate_cd0)
ALPHA_SWEEP = (0.0, 5.0)
WING_SPAN_RES, WING_CHORD_RES, WAKE_NUM_ITER, NCPU = 10, 25, 5, 1
FEAS_TOL, FAILED_OBJECTIVE = 1e-3, 1.0e6

STRICT_CONS = ("mass_max",) if MASS_MAX is not None else ()
GEOM_CON_NAMES = ["span_max", "tip_chord_min", "spar_fit", "tip_deflection"] + list(STRICT_CONS)
AERO_CON_NAMES = ["v_stall", "strip_margin"] + (["cm_pos", "cm_neg"] if CHECK_CM else [])
ACTIVE_CON_NAMES = GEOM_CON_NAMES + AERO_CON_NAMES

LOG_CSV = f"optimization_results_{time.strftime('%Y%m%d_%H%M%S')}.csv"
LOG_FIELDS = [
    "run_id", "stage", "feasible", "score", "objective", "max_viol", *ALL_NAMES,
    "span", "root_chord", "tip_chord", "MAC", "mass_kg", "weight", "lift_margin",
    "alpha_cruise", "alpha_stall", "CL_max", "V_stall", "y_stall_frac", "max_strip_cl_frac",
    "CL", "CD", "CDi", "CD0", "LD", "lift", "CM_cg", "CM_alpha_cg", "x_np", "x_cg", "x_np_est",
    "drag_N", "tail_penalty", "defl_frac", "spar_clearance_mm",
    *[f"g_{k}" for k in ACTIVE_CON_NAMES],
]

_LOG_LOCK = None
_TC_MAX = None

def _init_worker(lock, log_csv, tc_max):
    global _LOG_LOCK, LOG_CSV, _TC_MAX
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    _LOG_LOCK, LOG_CSV, _TC_MAX = lock, log_csv, tc_max

def _clip(u):
    return np.clip(np.asarray(u, dtype=float), 0.0, 1.0)

def append_log(row):
    with _LOG_LOCK or contextlib.nullcontext():
        with open(LOG_CSV, "a", newline="") as f:
            csv.DictWriter(f, fieldnames=LOG_FIELDS, extrasaction="ignore").writerow(row)

def evaluate_geometry_and_spar(p, tc_max):
    g = vu.planform_from_s_ar(p["S_ref"], p["AR"], p["taper"])
    span, s_ref, mac = g["span"], g["s_ref"], g["mac"]
    mass_kg = M_FIXED + M_SPAR_PER_M * span + M_SKIN_PER_M2 * s_ref
    h_avail = SPAR_THICK_FRAC * tc_max * g["root_chord"] * (1.0 - (1.0 - p["taper"]) * SPAR_FIT_SPAN_FRAC)
    defl_frac = K_DELTA_ELLIP * N_DEFLECTION * (9.81 * M_FIXED) * (span ** 2) / (8.0 * SPAR_E * I_SPAR)

    geom_cons = {
        "span_max":       (SPAN_MAX - span) / SPAN_MAX,
        "tip_chord_min":  (g["tip_chord"] - TIP_CHORD_MIN) / TIP_CHORD_MIN,
        "spar_fit":       (h_avail - SPAR_OD) / SPAR_OD,
        "tip_deflection": (DEFLECTION_MAX_FRAC - defl_frac) / DEFLECTION_MAX_FRAC,
    }
    if MASS_MAX is not None:
        geom_cons["mass_max"] = (MASS_MAX - mass_kg) / MASS_MAX
    tail_penalty = (
        TAIL_H_WEIGHT * (s_ref * mac) + TAIL_V_WEIGHT * (s_ref * span)
        if AIRCRAFT_TYPE == "conventional" else 0.0
    )
    return dict(
        **g, MAC=mac, weight=9.81 * mass_kg, mass_kg=mass_kg,
        spar_clearance_mm=(h_avail - SPAR_OD) * 1000.0,
        defl_frac=defl_frac, tail_penalty=tail_penalty, geom_cons=geom_cons,
    )

def _format_row(run_id, stage, p, geom, res, all_cons, objective, feasible, score, max_viol):
    raw = {
        **p, **geom, **(res or {}),
        "run_id": run_id, "stage": stage, "feasible": int(feasible),
        "score": score, "objective": objective, "max_viol": max_viol,
        **{f"g_{k}": all_cons.get(k, float("nan")) for k in ACTIVE_CON_NAMES},
    }
    if res is not None:
        raw["drag_N"] = res["drag"]
        raw["lift_margin"] = res["lift"] - geom["weight"]
    return {
        k: (round(float(v), 6) if np.isfinite(v) else "")
        if isinstance(v, (float, np.floating)) else v
        for k, v in raw.items() if k in LOG_FIELDS
    }

def evaluate_candidate(u, stage, tc_max):
    u_arr = _clip(u)
    p = vu.unpack_params(LO + u_arr * (HI - LO), VAR_NAMES, FIXED)
    geom = evaluate_geometry_and_spar(p, tc_max)
    run_id = f"wing_{uuid.uuid4().hex[:8]}"

    try:
        res = vu.evaluate_wing_cruise(
            p, geom["weight"], run_id, VELOCITY, V_STALL_MAX, AIRFOIL_FILE, STATIC_MARGIN,
            alpha_sweep=ALPHA_SWEEP, rho=RHO, profile_drag_model=PROFILE_DRAG_MODEL,
            span_res=WING_SPAN_RES, chord_res=WING_CHORD_RES, wake_iter=WAKE_NUM_ITER, ncpu=NCPU,
        )
        all_cons = {
            **geom["geom_cons"],
            "v_stall":      (V_STALL_MAX - res["V_stall"]) / V_STALL_MAX,
            "strip_margin": (STRIP_CL_FRAC_MAX - res["max_strip_cl_frac"]) / STRIP_CL_FRAC_MAX,
        }
        if CHECK_CM:
            tol = max(CM_TOL, 1e-6)
            all_cons["cm_pos"] = (CM_TOL - res["CM_cg"]) / tol
            all_cons["cm_neg"] = (CM_TOL + res["CM_cg"]) / tol

        objective = float(res["drag"] + geom["tail_penalty"])
        feasible, score, max_viol = vu.feasibility_score(objective, all_cons, feas_tol=FEAS_TOL, strict=STRICT_CONS)
        append_log(_format_row(run_id, stage, p, geom, res, all_cons, objective, feasible, score, max_viol))

        cm_str = f" CMcg={res['CM_cg']:+.4f}" if AIRCRAFT_TYPE == "tailless" else ""
        print(
            f"  [{stage:9s}] {'FEASIBLE' if feasible else 'infeasible':10s} "
            f"J={objective:.4f} (D={res['drag']:.4f} N)  L/D={res['LD']:.1f}  "
            f"a={res['alpha_cruise']:+.2f}°  Vs={res['V_stall']:.2f}  "
            f"cl%={res['max_strip_cl_frac'] * 100:.0f}%{cm_str}  "
            f"S={p['S_ref']:.3f} AR={p['AR']:.2f} lam={p['taper']:.2f}",
            flush=True,
        )
        return dict(u=u_arr, p=p, res=res, all_cons=all_cons, objective=objective, feasible=feasible, score=score)
    except Exception as e:
        print(f"  [{stage:9s}] FAILED ({run_id}): {e}", flush=True)
        return dict(
            u=u_arr, p=p, res=None,
            all_cons={k: geom["geom_cons"].get(k, -10.0) for k in ACTIVE_CON_NAMES},
            objective=FAILED_OBJECTIVE, feasible=False, score=FAILED_OBJECTIVE,
        )

def _eval_sobol_worker(u):
    return evaluate_candidate(u, "sobol", _TC_MAX)

def _run_cobyla_worker(args):
    start_idx, u0, rhobeg, tol, maxiter = args
    stage = f"cobyla_s{start_idx}"
    cache, best, n_vsp = {"key": None, "data": None}, {"data": None}, [0]

    def eval_cached(u):
        u_arr = _clip(u)
        key = tuple(float(v) for v in u_arr)
        if cache["key"] != key:
            data = evaluate_candidate(u_arr, stage, _TC_MAX)
            n_vsp[0] += 1
            cache["key"], cache["data"] = key, data
            if best["data"] is None or data["score"] < best["data"]["score"]:
                best["data"] = data
        return cache["data"]

    cons = [
        {"type": "ineq", "fun": (lambda u, k=k: eval_cached(u)["all_cons"][k] - (FEAS_TOL if k in STRICT_CONS else 0.0))}
        for k in ACTIVE_CON_NAMES
    ]
    minimize(
        lambda u: eval_cached(u)["objective"], np.asarray(u0, dtype=float),
        method="COBYLA", bounds=[(0.0, 1.0)] * len(VAR_NAMES), constraints=cons,
        tol=tol, options={"rhobeg": rhobeg, "maxiter": maxiter, "catol": FEAS_TOL},
    )
    return dict(start_idx=start_idx, nfev=n_vsp[0], best=best["data"])

def generate_sobol_candidates(tc_max):
    max_draws = max(256, 10 * N_SOBOL_AERO)
    draws = qmc.Sobol(d=len(VAR_NAMES), scramble=True, seed=SEED).random_base2(math.ceil(math.log2(max_draws)))[:max_draws]

    buildable, reject_counts = [], {k: 0 for k in GEOM_CON_NAMES}
    n_pre = total = 0
    max_log_pre = max(256, 2 * N_SOBOL_AERO)

    for u in draws:
        total += 1
        p = vu.unpack_params(LO + u * (HI - LO), VAR_NAMES, FIXED)
        geom = evaluate_geometry_and_spar(p, tc_max)
        gcons = geom["geom_cons"]
        if all(v >= (0.0 if k in STRICT_CONS else -FEAS_TOL) for k, v in gcons.items()):
            buildable.append(u)
            if len(buildable) >= N_SOBOL_AERO:
                break
        else:
            n_pre += 1
            for k, v in gcons.items():
                if v < (0.0 if k in STRICT_CONS else -FEAS_TOL):
                    reject_counts[k] += 1
            if n_pre <= max_log_pre:
                _, score, max_viol = vu.feasibility_score(FAILED_OBJECTIVE, gcons, feas_tol=FEAS_TOL, strict=STRICT_CONS)
                append_log(_format_row(
                    f"pre_{uuid.uuid4().hex[:8]}", "sobol_pre", p, geom, None,
                    gcons, float("nan"), False, score, max_viol,
                ))
    return buildable, total, n_pre, reject_counts

def lookup_best(rows):
    valid = [r for r in rows if r.get("score", "") != ""]
    feas = [r for r in valid if int(float(r["feasible"])) == 1]
    key = lambda r: float(r["score"])
    return (min(feas, key=key) if feas else None), (min(valid, key=key) if valid else None)

def print_sobol_summary(total, n_pre, reject_counts, results):
    valid = [r for r in results if r["res"] is not None]
    feas = [r for r in valid if r["feasible"]]
    print(f"\n--- STAGE 1: SOBOL SUMMARY ---")
    print(f"Sobol draws checked : {total}  (pre-rejected: {n_pre}, {reject_counts})")
    print(f"Sent to VSPAERO     : {len(results)}  ({len(valid)} succeeded, {len(feas)} feasible)")
    if valid:
        rates = ", ".join(f"{k}={sum(r['all_cons'][k] >= -FEAS_TOL for r in valid) / len(valid) * 100:.0f}%" for k in AERO_CON_NAMES)
        print(f"Aero pass rates     : {rates}")
    if feas:
        b = min(feas, key=lambda r: r["score"])
        print(f"Best Sobol feasible : J={b['objective']:.4f} (D={b['res']['drag']:.4f} N, L/D={b['res']['LD']:.2f})")

def print_convergence_table(summaries):
    if not summaries:
        return
    hdr = f"{'Start':>5s}  {'Feas':>4s}  {'Evals':>5s}  {'J':>8s}  {'Drag N':>8s}  " + "  ".join(f"{n:>8s}" for n in VAR_NAMES)
    print(f"\n--- STAGE 2: MULTI-START COBYLA CONVERGENCE ---\n{hdr}\n" + "-" * len(hdr))
    for s in sorted(summaries, key=lambda item: item["best"]["score"]):
        b = s["best"]
        drag_str = f"{b['res']['drag']:8.4f}" if b["res"] is not None else f"{'FAIL':>8s}"
        print(f"{s['start_idx']:5d}  {'YES' if b['feasible'] else 'no':>4s}  {s['nfev']:5d}  {b['objective']:8.4f}  {drag_str}  " +
              "  ".join(f"{b['p'][n]:8.4f}" for n in VAR_NAMES))

def print_optimal_report(row):
    f = lambda k: float(row[k]) if row.get(k, "") != "" else float("nan")
    status = "FEASIBLE" if int(float(row["feasible"])) == 1 else "BEST INFEASIBLE"
    print(f"\n=== OPTIMAL WING ({status}, stage={row['stage']}) ===\n\n--- PARAMETERS ---")
    for k in ALL_NAMES:
        v = f(k)
        if k in FIXED:
            tag = "  (fixed)"
        else:
            lo, hi = PARAMS[k]
            tag = "  [AT LOWER BOUND]" if v <= lo + 0.01 * (hi - lo) else ("  [AT UPPER BOUND]" if v >= hi - 0.01 * (hi - lo) else "  (interior)")
        print(f"{k:16s}: {v:.5f}{tag}")

    print("\n--- GEOMETRY & STRUCTURE ---")
    print(f"{'span / c_r / c_t':16s}: {f('span'):.4f} m / {f('root_chord'):.4f} m / {f('tip_chord'):.4f} m  (MAC = {f('MAC'):.4f} m)")
    print(f"{'spar_clearance':16s}: {f('spar_clearance_mm'):.2f} mm  |  tip_deflection = {f('defl_frac') * 100:.2f}% of b/2")
    print(f"{'x_np / x_cg':16s}: {f('x_np'):.4f} m (est {f('x_np_est'):.4f} m) / {f('x_cg'):.4f} m  (SM = {STATIC_MARGIN * 100:.1f}%)")

    print("\n--- AERODYNAMICS, STALL & WEIGHT ---")
    print(f"{'alpha_cr / stall':16s}: {f('alpha_cruise'):+.3f}° / {f('alpha_stall'):+.2f}°  (y_stall = {f('y_stall_frac'):.2f})")
    print(f"{'CL / CL_max':16s}: {f('CL'):.4f} / {f('CL_max'):.4f}  |  V_stall = {f('V_stall'):.2f} m/s  |  strip_cl = {f('max_strip_cl_frac') * 100:.1f}%")
    print(f"{'CD (CDi / CD0)':16s}: {f('CD'):.5f}  ({f('CDi'):.5f} / {f('CD0'):.5f})  |  L/D = {f('LD'):.2f}")
    print(f"{'drag / tail / J':16s}: {f('drag_N'):.4f} N / {f('tail_penalty'):.4f} N / {f('objective'):.4f} N")
    print(f"{'CM_cg / CM_alpha':16s}: {f('CM_cg'):+.5f} / {f('CM_alpha_cg'):+.4f} /rad")
    print(f"{'mass / L - W':16s}: {f('mass_kg'):.4f} kg (W = {f('weight'):.4f} N, L = {f('lift'):.4f} N, L-W = {f('lift_margin'):+.4f} N)")

    print("\n--- CONSTRAINTS (g >= 0 feasible) ---")
    for k in ACTIVE_CON_NAMES:
        gv = f(f"g_{k}")
        tol = 0.0 if k in STRICT_CONS else FEAS_TOL
        tag = "[VIOLATED]" if gv < -tol else ("[ACTIVE]" if gv <= 0.015 else "")
        print(f"  {k:16s}: {gv:+.4f}  {tag}")
    print(f"\nAll evaluations logged to: {LOG_CSV}\n")

def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(line_buffering=True)
    if not VAR_NAMES:
        raise ValueError("every parameter in PARAMS is fixed; give at least one a (lo, hi) range")

    log_csv = os.path.abspath(LOG_CSV)
    with open(log_csv, "w", newline="") as f:
        csv.DictWriter(f, fieldnames=LOG_FIELDS).writeheader()

    tc_max, x_tc_max = vu.airfoil_thickness(AIRFOIL_FILE)
    print(f"[setup] mode={AIRCRAFT_TYPE}, airfoil={AIRFOIL_FILE} (t/c={tc_max:.4f} @ x/c={x_tc_max:.3f})")
    mass_str = f", mass<={MASS_MAX:.2f} kg (strict)" if MASS_MAX is not None else ""
    print(f"[setup] V={VELOCITY:.1f} m/s (q={Q_INF:.1f} Pa), V_stall<={V_STALL_MAX:.1f} m/s{mass_str}, "
          f"spar {SPAR_OD*1e3:.1f}/{SPAR_ID*1e3:.1f} mm ({DEFLECTION_MAX_FRAC*100:.1f}% @ {N_DEFLECTION:.1f}g)")
    print(f"[setup] varying {VAR_NAMES}, fixed {FIXED}, {N_WORKERS} workers\n")

    buildable_u, total, n_pre, reject_counts = generate_sobol_candidates(tc_max)
    if not buildable_u:
        print(f"ERROR: 0 buildable wings in {total} Sobol draws (rejects: {reject_counts}).")
        return
    print(f"Stage 1: {len(buildable_u)} buildable Sobol designs from {total} draws ({n_pre} pre-rejected). Running VSPAERO...\n")

    sobol_results, cobyla_summaries = [], []
    manager = multiprocessing.Manager()
    lock = manager.Lock()
    new_pool = lambda: vu.make_pool(N_WORKERS, initializer=_init_worker, initargs=(lock, log_csv, tc_max))
    pool = new_pool()

    try:
        sobol_results, timed_out = vu.collect_pool(
            pool.imap_unordered(_eval_sobol_worker, buildable_u), len(buildable_u), idle_timeout=120
        )
        print_sobol_summary(total, n_pre, reject_counts, sobol_results)

        if not EXPLORE_ONLY:
            if timed_out:
                pool.terminate()
                pool.join()
                pool = new_pool()
            ranked = sorted((r for r in sobol_results if r["res"] is not None), key=lambda r: r["score"])
            seeds = vu.select_diverse_seeds(ranked, N_STARTS, MIN_SEED_DIST)
            if seeds:
                print(f"\nStage 2: Launching {len(seeds)} parallel COBYLA starts "
                      f"(rhobeg={COBYLA_RHOBEG}, tol={COBYLA_TOL}, maxiter={COBYLA_MAXITER})...\n")
                tasks = [(i + 1, u0, COBYLA_RHOBEG, COBYLA_TOL, COBYLA_MAXITER) for i, u0 in enumerate(seeds)]
                cobyla_summaries, _ = vu.collect_pool(
                    pool.imap_unordered(_run_cobyla_worker, tasks), len(tasks), idle_timeout=max(300, COBYLA_MAXITER * 20)
                )
                print_convergence_table(cobyla_summaries)
    except KeyboardInterrupt:
        print("\n\nInterrupted. Reporting the best feasible design logged so far.")
    finally:
        pool.terminate()
        pool.join()
        manager.shutdown()

    with open(log_csv, newline="") as f:
        rows = list(csv.DictReader(f))
    best_feas, best_any = lookup_best(rows)
    best_row = best_feas or best_any
    if best_row is None or best_row.get("drag_N", "") == "":
        print("No valid aerodynamic evaluations were logged.")
        return

    print_optimal_report(best_row)
    if PLOT_DESIGN_SPACE:
        vu.plot_design_space(
            rows, VAR_NAMES, LO, HI, cobyla_summaries, best_row,
            f"Design Space ({AIRCRAFT_TYPE}) — Sobol + Multi-Start COBYLA (red ★ = best)",
        )

    p_best = {k: float(best_row[k]) for k in ALL_NAMES}
    g_best = vu.planform_from_s_ar(p_best["S_ref"], p_best["AR"], p_best["taper"])
    vu.generate_wing(
        "Optimized_Wing", g_best["span"], g_best["root_chord"], p_best["taper"],
        p_best["sweep"], p_best["dihedral"], p_best["washout"], AIRFOIL_FILE,
        span_res=WING_SPAN_RES, chord_res=WING_CHORD_RES, export_stl=True,
    )
    vu.visualize_stl("Optimized_Wing.stl")

if __name__ == "__main__":
    main()
