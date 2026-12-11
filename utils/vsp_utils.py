import atexit
import csv
import functools
import glob
import math
import multiprocessing
import os
import shutil
import signal
import tempfile
import uuid

_POOL_TMP = os.environ.pop("VSP_POOL_TMP", None)
if _POOL_TMP:
    os.environ["TEMP"] = os.environ["TMP"] = tempfile.mkdtemp(prefix="worker_", dir=_POOL_TMP)

import numpy as np
import openvsp as vsp  # type: ignore

RHO = 1.225
MU = 1.81e-5
A_SOUND = 343.0

_KULFAN_CACHE = {}


def cleanup(*patterns):
    for pat in patterns:
        for path in glob.glob(pat):
            try:
                os.remove(path)
            except OSError:
                pass


def _ignore_sigint():
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def make_pool(n_workers=None, initializer=None, initargs=()):
    pool_tmp = tempfile.mkdtemp(prefix="vsp_pool_")
    atexit.register(shutil.rmtree, pool_tmp, True)
    os.environ["VSP_POOL_TMP"] = pool_tmp
    try:
        return multiprocessing.Pool(
            n_workers or os.cpu_count() or 1,
            initializer=initializer or _ignore_sigint,
            initargs=initargs,
        )
    finally:
        os.environ.pop("VSP_POOL_TMP", None)


def planform(root_chord, taper, span):
    tip_chord = root_chord * taper
    s_ref = 0.5 * (root_chord + tip_chord) * span
    ar = span ** 2 / max(s_ref, 1e-12)
    mac = (2.0 / 3.0) * root_chord * (1.0 + taper + taper ** 2) / (1.0 + taper)
    y_mac = (span / 2.0) * (1.0 + 2.0 * taper) / (3.0 * (1.0 + taper))
    return dict(tip_chord=tip_chord, s_ref=s_ref, ar=ar, mac=mac, y_mac=y_mac)


def planform_from_s_ar(s_ref, ar, taper):
    span = math.sqrt(max(ar * s_ref, 1e-12))
    c_avg = s_ref / max(span, 1e-12)
    root_chord = 2.0 * c_avg / (1.0 + taper)
    g = planform(root_chord, taper, span)
    return dict(span=span, root_chord=root_chord, **g)


def wing_ac_x(root_chord, taper, span, sweep_deg):
    g = planform(root_chord, taper, span)
    return g["y_mac"] * math.tan(math.radians(sweep_deg)) + 0.25 * g["mac"]


def parse_params(params, expected_names=None):
    if expected_names is not None and set(params) != set(expected_names):
        raise ValueError(f"PARAMS must define exactly {list(expected_names)}")
    var_names = [n for n, v in params.items() if isinstance(v, (tuple, list))]
    fixed = {n: float(v) for n, v in params.items() if n not in var_names}
    for n in var_names:
        if not params[n][0] < params[n][1]:
            raise ValueError(f"bad bounds for {n}: {params[n]}")
    bounds = [tuple(params[n]) for n in var_names]
    return var_names, fixed, bounds


def unpack_params(x, var_names, fixed):
    p = dict(fixed)
    p.update(zip(var_names, (float(v) for v in x)))
    return p


def add_wing(
    name, span, root_chord, tip_chord, *,
    sweep=0.0, dihedral=0.0, twist=0.0, twist_loc=None,
    alpha=0.0, x_loc=0.0, x_rot=0.0, sym=None,
    span_res=None, chord_res=None, airfoil_file=None, naca=None,
):
    wid = vsp.AddGeom("WING", "")
    vsp.SetGeomName(wid, name)
    if sym is not None:
        vsp.SetParmVal(wid, "Sym_Planar_Flag", "Sym", float(sym))
    vsp.SetParmVal(wid, "TotalSpan", "WingGeom", float(span))
    vsp.SetParmVal(wid, "Root_Chord", "XSec_1", float(root_chord))
    vsp.SetParmVal(wid, "Tip_Chord", "XSec_1", float(tip_chord))
    vsp.SetParmVal(wid, "Sweep", "XSec_1", float(sweep))
    vsp.SetParmVal(wid, "Dihedral", "XSec_1", float(dihedral))
    vsp.SetParmVal(wid, "Twist", "XSec_1", float(twist))
    if twist_loc is not None:
        vsp.SetParmVal(wid, "Twist_Location", "XSec_1", float(twist_loc))
    if x_loc:
        vsp.SetParmVal(wid, "X_Rel_Location", "XForm", float(x_loc))
    if x_rot:
        vsp.SetParmVal(wid, "X_Rel_Rotation", "XForm", float(x_rot))
    if alpha:
        vsp.SetParmVal(wid, "Y_Rel_Rotation", "XForm", float(alpha))
    if span_res is not None:
        vsp.SetParmVal(wid, "SectTess_U", "XSec_1", float(span_res))
    if chord_res is not None:
        vsp.SetParmVal(wid, "Tess_W", "Shape", float(chord_res))

    if airfoil_file is not None:
        surf = vsp.GetXSecSurf(wid, 0)
        for i in (0, 1):
            vsp.ChangeXSecShape(surf, i, vsp.XS_FILE_AIRFOIL)
            vsp.ReadFileAirfoil(vsp.GetXSec(surf, i), airfoil_file)
    if naca is not None:
        camber = int(naca[0]) / 100.0
        cam_loc = int(naca[1]) / 10.0
        thick = int(naca[2:]) / 100.0
        for i in (0, 1):
            vsp.SetParmVal(wid, "Camber", f"XSecCurve_{i}", camber)
            vsp.SetParmVal(wid, "CamberLoc", f"XSecCurve_{i}", cam_loc)
            vsp.SetParmVal(wid, "ThickChord", f"XSecCurve_{i}", thick)

    vsp.SetSetFlag(wid, 1, True)
    return wid


def generate_wing(
    name, span, root_chord, taper, sweep, dihedral, washout, airfoil_file,
    *, span_res=10, chord_res=25, alpha=0.0, geom_name="Wing", export_stl=False,
):
    vsp.VSPCheckSetup()
    vsp.ClearVSPModel()
    add_wing(
        geom_name, span, root_chord, root_chord * taper,
        sweep=sweep, dihedral=dihedral, twist=washout, twist_loc=1.0,
        alpha=alpha, span_res=span_res, chord_res=chord_res, airfoil_file=airfoil_file,
    )
    vsp.Update()
    vsp3_path = f"{name}.vsp3"
    vsp.WriteVSPFile(vsp3_path)
    if export_stl:
        vsp.ExportFile(f"{name}.stl", 0, vsp.EXPORT_STL)
    return vsp3_path


def generate_conventional(
    name, wing, htail, vtail, airfoil_file,
    *, span_res=10, chord_res=25, tail_span_res=10, tail_chord_res=25, twist_loc=None,
):
    vsp.VSPCheckSetup()
    vsp.ClearVSPModel()
    add_wing(
        "MainWing", wing["span"], wing["root_chord"], wing["root_chord"] * wing["taper"],
        sweep=wing["sweep"], dihedral=wing["dihedral"], twist=wing["twist"],
        twist_loc=twist_loc, alpha=wing["alpha"],
        span_res=span_res, chord_res=chord_res, airfoil_file=airfoil_file,
    )
    x_le = htail.get("x_le", htail.get("l_H", 0.0))
    add_wing(
        "HorizontalTail", htail["span"], htail["chord"], htail["chord"],
        x_loc=x_le, alpha=htail["alpha"],
        span_res=tail_span_res, chord_res=tail_chord_res, naca=htail["airfoil"],
    )
    add_wing(
        "VerticalTail", vtail["span"], vtail["chord"], vtail["chord"] * vtail.get("taper", 1.0),
        sweep=vtail.get("sweep", 0.0), x_loc=x_le, x_rot=90.0, sym=0.0,
        span_res=tail_span_res, chord_res=tail_chord_res, naca=vtail["airfoil"],
    )
    vsp.Update()
    vsp3_path = f"{name}.vsp3"
    vsp.WriteVSPFile(vsp3_path)
    return vsp3_path


def run_vspaero(
    vsp3_path, s_ref, b_ref, c_ref, x_cg, velocity,
    alpha_start, alpha_end, alpha_npts,
    *, wake_iter=6, ncpu=None, thin_set=None,
    set_re=False, set_rho=False, symmetry=None, unsteady_type=None,
    fixed_wake=None,
):
    vsp.ClearVSPModel()
    vsp.ReadVSPFile(vsp3_path)

    geom = "VSPAEROComputeGeometry"
    vsp.SetAnalysisInputDefaults(geom)
    vsp.SetIntAnalysisInput(geom, "GeomSet", [vsp.SET_NONE])
    vsp.SetIntAnalysisInput(geom, "ThinGeomSet", [vsp.SET_ALL if thin_set is None else thin_set])
    vsp.ExecAnalysis(geom)

    aero = "VSPAEROSweep"
    vsp.SetAnalysisInputDefaults(aero)
    vsp.SetDoubleAnalysisInput(aero, "Sref", [float(s_ref)])
    vsp.SetDoubleAnalysisInput(aero, "bref", [float(b_ref)])
    vsp.SetDoubleAnalysisInput(aero, "cref", [float(c_ref)])
    vsp.SetDoubleAnalysisInput(aero, "Xcg", [float(x_cg)])
    vsp.SetDoubleAnalysisInput(aero, "AlphaStart", [float(alpha_start)])
    vsp.SetDoubleAnalysisInput(aero, "AlphaEnd", [float(alpha_end)])
    vsp.SetIntAnalysisInput(aero, "AlphaNpts", [int(alpha_npts)])
    vsp.SetDoubleAnalysisInput(aero, "MachStart", [velocity / A_SOUND])
    vsp.SetIntAnalysisInput(aero, "MachNpts", [1])
    vsp.SetDoubleAnalysisInput(aero, "Vinf", [float(velocity)])
    vsp.SetIntAnalysisInput(aero, "WakeNumIter", [int(wake_iter)])
    vsp.SetStringAnalysisInput(aero, "RedirectFile", [f"{vsp3_path}_log.txt"])

    if set_re:
        vsp.SetDoubleAnalysisInput(aero, "ReCref", [RHO * velocity * c_ref / MU])
    if set_rho:
        vsp.SetDoubleAnalysisInput(aero, "Rho", [RHO])
    if symmetry is not None:
        vsp.SetIntAnalysisInput(aero, "Symmetry", [int(symmetry)])
    if unsteady_type is not None:
        vsp.SetIntAnalysisInput(aero, "UnsteadyType", [int(unsteady_type)])
    if fixed_wake is not None:
        vsp.SetIntAnalysisInput(aero, "FixedWakeFlag", [int(fixed_wake)])
    if ncpu is not None:
        vsp.SetIntAnalysisInput(aero, "NCPU", [int(ncpu)])

    vsp.ExecAnalysis(aero)
    if unsteady_type is not None:
        return None

    res_id = vsp.FindLatestResultsID("VSPAERO_Polar")
    return {
        out_key: np.asarray(vsp.GetDoubleResults(res_id, vsp_key), dtype=float)
        for out_key, vsp_key in (
            ("Alpha", "Alpha"),
            ("CL", "CLtot"),
            ("CD", "CDtot"),
            ("CDi", "CDi"),
            ("CMy", "CMytot"),
        )
    }


@functools.lru_cache(maxsize=None)
def airfoil_thickness(path, tc_default=0.10, xtc_default=0.30):
    try:
        pts = []
        with open(path, "r") as f:
            for line in f:
                parts = line.replace(",", " ").split()
                if len(parts) < 2:
                    continue
                try:
                    x, y = float(parts[0]), float(parts[1])
                except ValueError:
                    continue
                if -0.05 <= x <= 1.05 and abs(y) <= 0.6:
                    pts.append((x, y))
        if len(pts) < 20:
            raise ValueError("too few coordinate pairs")

        pts = np.array(pts)
        i_le = int(np.argmin(pts[:, 0]))
        upper, lower = pts[: i_le + 1][::-1], pts[i_le:]
        if len(upper) < 5 or len(lower) < 5:
            raise ValueError("could not split surfaces")
        if np.mean(upper[:, 1]) < np.mean(lower[:, 1]):
            upper, lower = lower, upper

        xq = np.linspace(0.0, 1.0, 200)
        iu, il = np.argsort(upper[:, 0]), np.argsort(lower[:, 0])
        thick = np.interp(xq, upper[iu, 0], upper[iu, 1]) - np.interp(xq, lower[il, 0], lower[il, 1])
        i_max = int(np.argmax(thick))
        tc, xtc = float(thick[i_max]), float(xq[i_max])
        if not (0.02 < tc < 0.4):
            raise ValueError(f"implausible t/c = {tc}")
        return tc, xtc
    except Exception as e:
        print(f"[warn] airfoil thickness parse failed ({e}); using t/c={tc_default}")
        return tc_default, xtc_default


def estimate_cd0(mac, s_ref, sweep_deg, velocity, airfoil_file, *, rho=RHO, laminar_frac=0.40, ff_mach_min=0.30):
    tc_max, x_tc_max = airfoil_thickness(airfoil_file)
    re = max(rho * velocity * mac / MU, 1.0e4)
    mach = velocity / A_SOUND
    cf_lam = 1.328 / math.sqrt(re)
    cf_turb = 0.455 / (math.log10(re) ** 2.58) / ((1.0 + 0.144 * mach ** 2) ** 0.65)
    cf = laminar_frac * cf_lam + (1.0 - laminar_frac) * cf_turb
    ff = 1.0 + (0.6 / max(x_tc_max, 0.05)) * tc_max + 100.0 * tc_max ** 4
    if mach >= ff_mach_min:
        ff *= max(1.0, 1.34 * (mach ** 0.18) * (math.cos(math.radians(sweep_deg)) ** 0.28))
    s_wet = 2.0 * s_ref * (1.0 + 1.2 * tc_max)
    return float(cf * ff * s_wet / max(s_ref, 1e-12))


def _read_lod(lod_path):
    blocks, alpha, cols = {}, None, None
    with open(lod_path, "r") as f:
        for line in f:
            t = line.split()
            if not t:
                continue
            if t[0] == "AoA_":
                alpha, cols = float(t[1]), None
            elif t[0] == "Iter":
                cols = t
                blocks[alpha] = (cols, [])
            elif cols is not None and len(t) == len(cols) and t[0].isdigit():
                blocks[alpha][1].append([float(v) for v in t])
            else:
                cols = None
    return {
        a: {n: np.array([r[i] for r in rows]) for i, n in enumerate(header)}
        for a, (header, rows) in blocks.items() if rows
    }


def _kulfan_params(airfoil_file):
    if airfoil_file not in _KULFAN_CACHE:
        import aerosandbox as asb
        _KULFAN_CACHE[airfoil_file] = asb.Airfoil(
            name="wing", coordinates=airfoil_file
        ).to_kulfan_airfoil().kulfan_parameters
    return _KULFAN_CACHE[airfoil_file]


def _pick_lod_block(blocks, alpha_target):
    if not blocks:
        raise RuntimeError("empty .lod file")
    if alpha_target is None:
        return next(iter(blocks.values()))
    key = min(blocks, key=lambda a: abs(a - alpha_target))
    return blocks[key]


def _nf_polar_grid(airfoil_file, a_grid, re, *, n_crit=9.0, model_size="large"):
    import neuralfoil as nf
    aa, rr = np.meshgrid(a_grid, re)
    r = nf.get_aero_from_kulfan_parameters(
        _kulfan_params(airfoil_file), alpha=aa.ravel(), Re=rr.ravel(),
        n_crit=n_crit, model_size=model_size,
    )
    return r["CL"].reshape(aa.shape), r["CD"].reshape(aa.shape)


def strip_cd0_and_margin(
    lod_path, s_ref, velocity, airfoil_file, *, alpha_target=None, rho=RHO, n_crit=9.0, model_size="large"
):
    s = _pick_lod_block(_read_lod(lod_path), alpha_target)
    re = np.maximum(rho * velocity * s["V/Vref"] * s["Chord"] / MU, 1.0e4)
    cl_grid, cd_grid = _nf_polar_grid(airfoil_file, np.linspace(-8.0, 20.0, 57), re, n_crit=n_crit, model_size=model_size)

    cd = np.empty(len(re), dtype=float)
    stall_frac = np.empty(len(re), dtype=float)
    for i, (cl_row, cd_row) in enumerate(zip(cl_grid, cd_grid)):
        i_max = int(np.argmax(cl_row))
        i_min = int(np.argmin(cl_row[: i_max + 1]))
        cl_max_i, cl_min_i, cl_i = float(cl_row[i_max]), float(cl_row[i_min]), float(s["Cl"][i])

        frac_neg = (cl_i / cl_min_i) if (cl_i < 0.0 and cl_min_i < -1e-6) else 0.0
        stall_frac[i] = max(cl_i / max(cl_max_i, 1e-6), frac_neg)

        if cl_i > cl_max_i:
            cd[i] = float(cd_row[i_max]) + 0.5 * (cl_i - cl_max_i) ** 2
        elif cl_i < cl_min_i:
            cd[i] = float(cd_row[i_min]) + 0.5 * (cl_min_i - cl_i) ** 2
        else:
            branch_cl, branch_cd = cl_row[i_min : i_max + 1], cd_row[i_min : i_max + 1]
            order = np.argsort(branch_cl)
            cd[i] = float(np.interp(cl_i, branch_cl[order], branch_cd[order]))

    return float(np.sum(cd * s["dArea"]) / max(s_ref, 1e-12)), float(np.max(stall_frac))


def critical_section_stall(
    lod_blocks, alpha_lo, alpha_hi, cl_lo, cl_hi, weight, s_ref, span,
    v_stall_max, airfoil_file, *, rho=RHO, n_crit=9.0, model_size="large",
):
    s_lo = _pick_lod_block(lod_blocks, alpha_lo)
    s_hi = _pick_lod_block(lod_blocks, alpha_hi)
    if len(s_lo["Cl"]) != len(s_hi["Cl"]) or len(s_lo["Cl"]) == 0:
        raise RuntimeError("inconsistent .lod strip count for stall check")

    d_alpha = alpha_hi - alpha_lo
    cl_alpha_strip = (s_hi["Cl"] - s_lo["Cl"]) / d_alpha
    re_stall = np.maximum(rho * v_stall_max * s_lo["Chord"] / MU, 1.0e4)
    cl_grid, _ = _nf_polar_grid(airfoil_file, np.linspace(0.0, 22.0, 45), re_stall, n_crit=n_crit, model_size=model_size)
    cl_max_strip = np.max(cl_grid, axis=1)

    valid = cl_alpha_strip > 1e-4
    if not np.any(valid):
        raise RuntimeError("degenerate strip CL_alpha in stall check")

    alpha_stall_strip = np.where(valid, alpha_lo + (cl_max_strip - s_lo["Cl"]) / np.where(valid, cl_alpha_strip, 1.0), np.inf)
    i_crit = int(np.argmin(alpha_stall_strip))
    alpha_stall = float(alpha_stall_strip[i_crit])
    cl_max_wing = float(cl_lo + ((cl_hi - cl_lo) / d_alpha) * (alpha_stall - alpha_lo))
    v_stall = math.sqrt(2.0 * weight / (rho * max(s_ref, 1e-12) * max(cl_max_wing, 0.05)))
    y_stall_frac = float(abs(s_lo["Yavg"][i_crit]) / (0.5 * span)) if ("Yavg" in s_lo and span > 1e-9) else float("nan")
    return dict(alpha_stall=alpha_stall, CL_max=cl_max_wing, V_stall=v_stall, y_stall_frac=y_stall_frac)


def pick(values, coord, target):
    coord = np.asarray(coord, dtype=float)
    n = min(len(coord), len(values))
    if n == 0:
        return float("nan")
    return float(np.asarray(values, dtype=float)[:n][int(np.argmin(np.abs(coord[:n] - target)))])


def evaluate_wing_cruise(
    p, weight, run_id, velocity, v_stall_max, airfoil_file, static_margin,
    *, alpha_sweep=(0.0, 5.0), rho=RHO, profile_drag_model="strip",
    span_res=10, chord_res=25, wake_iter=5, ncpu=1, alpha_bounds=(-15.0, 25.0),
):
    s_ref, ar, taper = p["S_ref"], p["AR"], p["taper"]
    sweep, washout, dihedral = p["sweep"], p["washout"], p["dihedral"]
    g = planform_from_s_ar(s_ref, ar, taper)
    span, root_chord, mac = g["span"], g["root_chord"], g["mac"]
    q_inf = 0.5 * rho * velocity ** 2
    alpha_lo, alpha_hi = float(alpha_sweep[0]), float(alpha_sweep[1])

    airfoil_abs = os.path.abspath(airfoil_file)
    orig_cwd = os.getcwd()
    workdir = tempfile.mkdtemp(prefix=f"{run_id}_")

    try:
        os.chdir(workdir)
        vsp3_path = generate_wing(
            run_id, span, root_chord, taper, sweep, dihedral, washout,
            airfoil_abs, span_res=span_res, chord_res=chord_res,
        )

        r_lin = run_vspaero(
            vsp3_path, s_ref, span, mac, x_cg=0.0, velocity=velocity,
            alpha_start=alpha_lo, alpha_end=alpha_hi, alpha_npts=2,
            wake_iter=wake_iter, ncpu=ncpu, set_rho=True, symmetry=0,
        )
        a_lin = r_lin["Alpha"]
        cl_lo, cl_hi = pick(r_lin["CL"], a_lin, alpha_lo), pick(r_lin["CL"], a_lin, alpha_hi)
        cm_lo, cm_hi = pick(r_lin["CMy"], a_lin, alpha_lo), pick(r_lin["CMy"], a_lin, alpha_hi)

        d_alpha_deg = alpha_hi - alpha_lo
        cl_alpha_deg = (cl_hi - cl_lo) / d_alpha_deg
        cl_alpha_rad = cl_alpha_deg * (180.0 / math.pi)
        cm_alpha_rad = (cm_hi - cm_lo) / math.radians(d_alpha_deg)
        if not np.isfinite(cl_alpha_rad) or cl_alpha_rad < 1e-4:
            raise RuntimeError("degenerate CL_alpha")

        x_np = -mac * (cm_alpha_rad / cl_alpha_rad)
        x_cg = x_np - static_margin * mac
        stall = critical_section_stall(
            _read_lod(f"{run_id}.lod"), alpha_lo, alpha_hi, cl_lo, cl_hi,
            weight, s_ref, span, v_stall_max, airfoil_abs, rho=rho,
        )

        alpha_run = float(np.clip(alpha_lo + (weight / (q_inf * s_ref) - cl_lo) / cl_alpha_deg, *alpha_bounds))
        cleanup(f"{run_id}.lod", f"{run_id}.polar")
        r_cr = run_vspaero(
            vsp3_path, s_ref, span, mac, x_cg=0.0, velocity=velocity,
            alpha_start=alpha_run, alpha_end=alpha_run, alpha_npts=1,
            wake_iter=wake_iter, ncpu=ncpu, set_rho=True, symmetry=0,
        )
        a_cr = r_cr["Alpha"]
        cl_0, cdi_0, cm_0 = (pick(r_cr[k], a_cr, alpha_run) for k in ("CL", "CDi", "CMy"))

        cd0_strip, max_strip_cl_frac = strip_cd0_and_margin(
            f"{run_id}.lod", s_ref, velocity, airfoil_abs, alpha_target=alpha_run, rho=rho
        )
        cd0 = cd0_strip if profile_drag_model == "strip" else estimate_cd0(mac, s_ref, sweep, velocity, airfoil_abs, rho=rho)
        cd_0 = cdi_0 + cd0

        return dict(
            span=span, root_chord=root_chord, tip_chord=g["tip_chord"], AR=ar, S_ref=s_ref, MAC=mac,
            alpha_cruise=alpha_run, max_strip_cl_frac=max_strip_cl_frac, **stall,
            CL=cl_0, CD=cd_0, CDi=cdi_0, CD0=cd0, LD=(cl_0 / cd_0 if cd_0 > 1e-9 else float("nan")),
            drag=q_inf * s_ref * cd_0, lift=q_inf * s_ref * cl_0,
            CM_cg=cm_0 + cl_0 * x_cg / mac, CM_alpha_cg=cm_alpha_rad + cl_alpha_rad * x_cg / mac,
            x_np=x_np, x_cg=x_cg, x_np_est=wing_ac_x(root_chord, taper, span, sweep),
        )
    finally:
        os.chdir(orig_cwd)
        shutil.rmtree(workdir, ignore_errors=True)


def oswald_from_polar(CL, CDi, Sref, bref):
    AR = bref ** 2 / Sref
    CL, CDi = np.asarray(CL, dtype=float), np.asarray(CDi, dtype=float)
    mask = np.isfinite(CL) & np.isfinite(CDi)
    if mask.sum() < 2:
        return float("nan")
    k, _ = np.polyfit(CL[mask] ** 2, CDi[mask], 1)
    if not np.isfinite(k) or k <= 1e-9:
        return float("nan")
    return float(1.0 / (np.pi * AR * k))


def read_stability(stab_path):
    cols, rows = None, {}
    with open(stab_path, "r") as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            tokens = stripped.split()
            if tokens[0] == "Coef" and cols is None:
                cols = {name: i for i, name in enumerate(tokens)}
                continue
            if cols is not None and tokens[0] in ("CL", "CS", "CMl", "CMm", "CMn"):
                rows[tokens[0]] = tokens

    col_map = {
        "alpha": "Alpha", "beta": "Beta", "p": "p", "q": "q", "r": "r",
        "aileron": "ConGrp_1", "elevator": "ConGrp_2",
    }

    def get(coef, key):
        col = cols.get(col_map[key]) if cols else None
        if coef in rows and col is not None:
            try:
                return float(rows[coef][col])
            except (ValueError, IndexError):
                pass
        return float("nan")

    cm_alpha = get("CMm", "alpha")
    cl_alpha = get("CL", "alpha")
    sm = float(-cm_alpha / cl_alpha) if (np.isfinite(cl_alpha) and cl_alpha != 0.0) else float("nan")

    spec = [
        ("CL_de", "CL", "elevator"),
        ("CY_beta", "CS", "beta"), ("CY_p", "CS", "p"), ("CY_r", "CS", "r"),
        ("Cl_beta", "CMl", "beta"), ("Cl_p", "CMl", "p"), ("Cl_r", "CMl", "r"),
        ("Cl_da", "CMl", "aileron"),
        ("Cm_q", "CMm", "q"), ("Cm_de", "CMm", "elevator"),
        ("Cn_beta", "CMn", "beta"), ("Cn_p", "CMn", "p"), ("Cn_r", "CMn", "r"),
        ("Cn_da", "CMn", "aileron"),
    ]
    out = {"Cm_alpha": cm_alpha, "CL_alpha": cl_alpha, "Static_Margin": sm}
    out.update({name: get(coef, col_key) for name, coef, col_key in spec})
    return out


DELTA_TARGETS = {
    "Cm_alpha":      {"sign": -1, "text": "< 0"},
    "CL_alpha":      {"sign":  1, "text": "> 0 (~4\u20136 /rad)"},
    "Static_Margin": {"sign":  1, "text": "0.05 \u2013 0.15", "card": "target 0.05\u20130.15"},
    "CY_beta":       {"sign": -1, "text": "< 0"},
    "CY_p":          {"sign": None, "text": "\u2248 0 (small)"},
    "CY_r":          {"sign":  1, "text": "> 0"},
    "Cl_beta":       {"sign": -1, "text": "< 0 (mild)", "card": "target < 0"},
    "Cl_p":          {"sign": -1, "text": "< 0"},
    "Cl_r":          {"sign":  1, "text": "> 0"},
    "Cm_q":          {"sign": -1, "text": "< 0 (strong)", "card": "target < 0"},
    "Cn_beta":       {"sign":  1, "text": "> 0"},
    "Cn_p":          {"sign": None, "text": "\u2248 0 (small)"},
    "Cn_r":          {"sign": -1, "text": "< 0"},
}


def grade_stability(key, val, targets):
    t = targets.get(key)
    if t is None or not np.isfinite(val):
        return None
    if "sign" in t:
        if t["sign"] is None:
            return None
        return "pass" if val * t["sign"] > 0 else "fail"
    good, limit = t["good"], t.get("limit")
    if val * np.sign(good) <= 0:
        return "fail"
    if abs(val) < abs(good) or (limit is not None and abs(val) > abs(limit)):
        return "warn"
    return "pass"


def target_text(key, targets, for_card=False):
    t = targets.get(key)
    if t is None:
        return {"CY_p": "\u2248 0 (small)", "Cn_p": "\u2248 0 (small)"}.get(key, "\u2014")
    if "text" in t:
        return t["card"] if for_card and "card" in t else (f"target {t['text']}" if for_card else t["text"])
    good, limit = t["good"], t.get("limit")
    if limit is not None:
        lo, hi = sorted((good, limit))
        txt = f"{lo:g} to {hi:g}"
    else:
        txt = f"\u2265 {good:g}" if good > 0 else f"\u2264 {good:g}"
    return f"target {txt}" if for_card else txt


def plot_dashboard(sweep_csv, stab_csv, title, targets=None):
    import pandas as pd
    import plotly.graph_objects as go
    import plotly.io as pio
    from plotly.subplots import make_subplots

    if targets is None:
        targets = DELTA_TARGETS
    pio.renderers.default = "browser"

    df = pd.read_csv(sweep_csv)
    df["L_D"] = df["CL"] / df["CD"]
    stab = pd.read_csv(stab_csv).iloc[0].to_dict()

    velocities_sorted = sorted(df["Velocity"].unique())
    n = max(len(velocities_sorted) - 1, 1)
    vel_colors = {
        v: f"hsl({int(210 + 130 * i / n)},70%,60%)"
        for i, v in enumerate(velocities_sorted)
    }

    specs = [
        [{"type": "xy"}] * 4,
        [{"type": "xy"}] * 4,
        [{"type": "xy", "colspan": 4}, None, None, None],
        [{"type": "table", "colspan": 4}, None, None, None],
    ]
    aero_plots = [
        ("Alpha_deg", "CL",   1, 1, "CL vs \u03b1",             "\u03b1 (deg)", "CL"),
        ("Alpha_deg", "CD",   1, 2, "CD vs \u03b1",             "\u03b1 (deg)", "CD"),
        ("Alpha_deg", "Cm",   1, 3, "Cm vs \u03b1",             "\u03b1 (deg)", "Cm"),
        ("CD",        "CL",   1, 4, "Drag polar (CL vs CD)",    "CD",           "CL"),
        ("Alpha_deg", "L_D",  2, 1, "L/D vs \u03b1",            "\u03b1 (deg)", "L/D"),
        ("Alpha_deg", "Lift", 2, 2, "Lift vs \u03b1 (N)",       "\u03b1 (deg)", "Lift (N)"),
        ("Alpha_deg", "Drag", 2, 3, "Drag vs \u03b1 (N)",       "\u03b1 (deg)", "Drag (N)"),
    ]
    alpha_stab = float(stab.get("Alpha_deg", 0.0))
    titles = [p[4] for p in aero_plots] + [
        "Oswald e vs velocity",
        f"Cruise stability check (\u03b1 = {alpha_stab:.2f}\u00b0)",
        "Stability derivatives",
    ]
    fig = make_subplots(
        rows=4, cols=4, specs=specs, subplot_titles=titles,
        row_heights=[0.20, 0.20, 0.24, 0.36],
        vertical_spacing=0.06, horizontal_spacing=0.06,
    )

    for idx, (xcol, ycol, row, col, _, xlab, ylab) in enumerate(aero_plots):
        for v in velocities_sorted:
            sub = df[df["Velocity"] == v].sort_values("Alpha_deg")
            fig.add_trace(go.Scatter(
                x=sub[xcol], y=sub[ycol], mode="lines+markers",
                name=f"{v:.0f} m/s", legendgroup=f"{v}", showlegend=(idx == 0),
                line=dict(color=vel_colors[v], width=2), marker=dict(size=4),
            ), row=row, col=col)
        fig.update_xaxes(title_text=xlab, row=row, col=col)
        fig.update_yaxes(title_text=ylab, row=row, col=col)

    e_by_v = df.groupby("Velocity")["Oswald_efficiency"].first().sort_index()
    fig.add_trace(go.Scatter(
        x=e_by_v.index, y=e_by_v.values, mode="lines+markers",
        line=dict(color="#F1C40F", width=2), marker=dict(size=6), showlegend=False,
        hovertemplate="V=%{x} m/s<br>e=%{y:.3f}<extra></extra>",
    ), row=2, col=4)
    fig.update_xaxes(title_text="V (m/s)", row=2, col=4)
    fig.update_yaxes(title_text="e", row=2, col=4)

    fig.add_trace(go.Scatter(
        x=[df["Alpha_deg"].min(), df["Alpha_deg"].max()], y=[0, 0],
        mode="lines", hoverinfo="skip", showlegend=False,
        line=dict(color="#888", dash="dot", width=1),
    ), row=1, col=3)

    card_style = {
        "pass": ("#2ECC71", "rgba(46,204,113,0.10)"),
        "warn": ("#F1C40F", "rgba(241,196,15,0.10)"),
        "fail": ("#E74C3C", "rgba(231,76,60,0.10)"),
        None:   ("#7F8C8D", "rgba(127,140,141,0.08)"),
    }
    cards = [
        ("Cm_alpha", "Cm_\u03b1"), ("Static_Margin", "Static Margin"),
        ("Cn_beta",  "Cn_\u03b2"), ("Cl_beta",       "Cl_\u03b2"),
        ("Cm_q",     "Cm_q"),      ("Cl_p",          "Cl_p"),
        ("Cn_r",     "Cn_r"),      ("CY_beta",       "CY_\u03b2"),
    ]
    fig.add_trace(go.Scatter(
        x=[0, 4], y=[0, 2], mode="markers",
        marker=dict(opacity=0), hoverinfo="skip", showlegend=False,
    ), row=3, col=1)
    fig.update_xaxes(visible=False, range=[0, 4], row=3, col=1)
    fig.update_yaxes(visible=False, range=[0, 2], row=3, col=1)
    for idx, (key, label) in enumerate(cards):
        cx, top_band = idx % 4, 2 - (idx // 4)
        x0, x1 = cx + 0.04, cx + 0.96
        y0, y1 = (top_band - 1) + 0.10, top_band - 0.10
        xc = (x0 + x1) / 2.0
        val = float(stab.get(key, float("nan")))
        edge, fillc = card_style[grade_stability(key, val, targets)]
        valtxt = f"{val:.3f}" if np.isfinite(val) else "N/A"
        fig.add_shape(
            type="rect", x0=x0, y0=y0, x1=x1, y1=y1,
            line=dict(color=edge, width=2), fillcolor=fillc, layer="below", row=3, col=1,
        )
        for y_pos, text, size, col_txt in (
            (y1 - 0.16, label, 15, "#CCC"),
            ((y0 + y1) / 2.0 - 0.02, valtxt, 26, edge),
            (y0 + 0.14, target_text(key, targets, for_card=True), 11, "#888"),
        ):
            fig.add_annotation(
                x=xc, y=y_pos, text=text, showarrow=False,
                font=dict(size=size, color=col_txt), row=3, col=1,
            )

    order = [
        "Cm_alpha", "CL_alpha", "Static_Margin", "CY_beta", "CY_p", "CY_r",
        "Cl_beta", "Cl_p", "Cl_r", "Cm_q", "Cn_beta", "Cn_p", "Cn_r",
        "CL_de", "Cm_de", "Cl_da", "Cn_da",
    ]
    neutral, na_bg = "#242424", "#333"
    cell_bg = {"pass": "#183a28", "warn": "#3a3418", "fail": "#3a1e1e", None: neutral}
    vals, recs, valcol = [], [], []
    for key in order:
        v = float(stab.get(key, float("nan")))
        recs.append(target_text(key, targets))
        if not np.isfinite(v):
            vals.append("N/A")
            valcol.append(na_bg)
        else:
            vals.append(f"{v:.4f}")
            valcol.append(cell_bg[grade_stability(key, v, targets)])
    colcol = [neutral] * len(order)
    fig.add_trace(go.Table(
        columnwidth=[1.0, 1.0, 1.4],
        header=dict(values=["Derivative", "Value", "Recommended"],
                    fill_color="#444", font=dict(color="white", size=13), align="left"),
        cells=dict(values=[order, vals, recs], fill_color=[colcol, valcol, colcol],
                   font=dict(color="#EEE", size=12), align="left", height=24),
    ), row=4, col=1)

    v_cruise = stab.get("Velocity", "?")
    fig.update_layout(
        template="plotly_dark",
        title=dict(text=f"{title} (stability @ {v_cruise} m/s, \u03b1 = {alpha_stab:.2f}\u00b0)", x=0.5, font=dict(size=22)),
        height=1900, width=1500, paper_bgcolor="#111", plot_bgcolor="#1b1b1b",
        legend=dict(title="Velocity", orientation="v", x=1.01, y=1.0),
        margin=dict(l=60, r=60, t=90, b=40),
    )
    fig.show()
    return fig


def _solve_pitch_trim_alpha(sweep_csv, velocity):
    import pandas as pd
    from scipy.interpolate import RegularGridInterpolator

    df = pd.read_csv(sweep_csv)
    piv = df.pivot(index="Velocity", columns="Alpha_deg", values="Cm").sort_index().sort_index(axis=1)
    vel_grid = piv.index.to_numpy(dtype=float)
    alpha_grid = piv.columns.to_numpy(dtype=float)
    cm_vals = piv.to_numpy(dtype=float)
    if len(alpha_grid) < 2:
        return 0.0

    if len(vel_grid) == 1:
        cm_curve = cm_vals[0]
    else:
        f_cm = RegularGridInterpolator((vel_grid, alpha_grid), cm_vals, method="linear",
                                       bounds_error=False, fill_value=None)
        cm_curve = np.array([float(f_cm([[float(velocity), float(a)]])[0]) for a in alpha_grid])

    roots = []
    for i in range(len(alpha_grid) - 1):
        c0, c1 = cm_curve[i], cm_curve[i + 1]
        if c0 == 0.0:
            roots.append(float(alpha_grid[i]))
        elif c0 * c1 < 0.0:
            a0, a1 = alpha_grid[i], alpha_grid[i + 1]
            roots.append(float(a0 - c0 * (a1 - a0) / (c1 - c0)))
    if cm_curve[-1] == 0.0:
        roots.append(float(alpha_grid[-1]))
    return min(roots, key=abs) if roots else 0.0


def _static_longitudinal_from_sweep(sweep_csv, velocity, alpha_deg, delta_deg=1.0):
    import pandas as pd
    from scipy.interpolate import RegularGridInterpolator, interp1d

    df = pd.read_csv(sweep_csv)
    piv_cl = df.pivot(index="Velocity", columns="Alpha_deg", values="CL").sort_index().sort_index(axis=1)
    piv_cm = df.pivot(index="Velocity", columns="Alpha_deg", values="Cm").sort_index().sort_index(axis=1)
    vel_grid = piv_cl.index.to_numpy(dtype=float)
    alpha_grid = piv_cl.columns.to_numpy(dtype=float)
    if len(alpha_grid) < 2:
        return None

    def eval_at(vals, a):
        if len(vel_grid) == 1:
            return float(interp1d(alpha_grid, vals[0], kind="linear", fill_value="extrapolate")(a))
        f = RegularGridInterpolator((vel_grid, alpha_grid), vals, method="linear",
                                    bounds_error=False, fill_value=None)
        return float(f([[float(velocity), float(a)]])[0])

    cl_vals = piv_cl.to_numpy(dtype=float)
    cm_vals = piv_cm.to_numpy(dtype=float)
    d_alpha = np.deg2rad(2.0 * delta_deg)
    cl_alpha = (eval_at(cl_vals, alpha_deg + delta_deg) - eval_at(cl_vals, alpha_deg - delta_deg)) / d_alpha
    cm_alpha = (eval_at(cm_vals, alpha_deg + delta_deg) - eval_at(cm_vals, alpha_deg - delta_deg)) / d_alpha
    sm = -cm_alpha / cl_alpha if (np.isfinite(cl_alpha) and abs(cl_alpha) > 1e-9) else float("nan")
    return {"CL_alpha": float(cl_alpha), "Cm_alpha": float(cm_alpha), "Static_Margin": float(sm)}


def run_single_design(
    prefix, build_fn, wing_params, velocities, alphas,
    stability_velocity, x_cg, title, stability_targets=None, stability_alpha=None,
):
    g = planform(wing_params["root_chord"], wing_params["taper"], wing_params["span"])
    s_ref, b_ref, c_ref = g["s_ref"], wing_params["span"], g["mac"]

    run_id = f"{prefix}_{uuid.uuid4().hex[:8]}"
    case = f"{run_id}_plane"
    plane_vsp3 = build_fn(run_id)
    cleanup("aero_full.csv", "stability.csv")

    try:
        aero_headers = ["Velocity", "Alpha_deg", "CL", "CD", "Cm", "Lift", "Drag", "Oswald_efficiency"]
        with open("aero_full.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(aero_headers)
            for v in velocities:
                print(f"\n=== Running VSP Aero Sweep at {v} m/s ===")
                vsp3_path = shutil.copy(plane_vsp3, f"{case}.vsp3")
                res = run_vspaero(
                    vsp3_path, s_ref, b_ref, c_ref, x_cg, v,
                    alphas[0], alphas[-1], len(alphas),
                    ncpu=8, thin_set=vsp.SET_SHOWN, set_re=True, set_rho=True,
                )
                e_fit = oswald_from_polar(res["CL"], res["CDi"], s_ref, b_ref)
                q = 0.5 * RHO * (v ** 2) * s_ref
                writer.writerows(
                    [v, alpha, res["CL"][i], res["CD"][i], res["CMy"][i],
                     q * res["CL"][i], q * res["CD"][i], e_fit]
                    for i, alpha in enumerate(alphas)
                )
                f.flush()
                cleanup(f"{case}*")

        v = stability_velocity
        alpha_stab = float(_solve_pitch_trim_alpha("aero_full.csv", v)) if stability_alpha is None else float(stability_alpha)
        print(f"\n=== Running VSP Stability at {v} m/s, alpha = {alpha_stab:.2f} deg ===")
        vsp3_path = shutil.copy(plane_vsp3, f"{case}.vsp3")
        run_vspaero(
            vsp3_path, s_ref, b_ref, c_ref, x_cg, v,
            alpha_stab, alpha_stab, 1, ncpu=8, thin_set=vsp.SET_SHOWN, set_re=True, set_rho=True,
            unsteady_type=1, fixed_wake=1,
        )
        stab_dict = read_stability(f"{case}.stab")
        sweep_static = _static_longitudinal_from_sweep("aero_full.csv", v, alpha_stab)
        if sweep_static is not None:
            stab_dict.update(sweep_static)
        with open("stability.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["Velocity", "Alpha_deg", "Sref", "cref", "bref"] + list(stab_dict.keys()))
            writer.writerow([v, alpha_stab, s_ref, c_ref, b_ref] + list(stab_dict.values()))
    finally:
        cleanup(f"{run_id}*")

    try:
        plot_dashboard("aero_full.csv", "stability.csv", title, targets=stability_targets)
    except Exception as exc:
        print(f"[dashboard] skipped: {exc}")


def feasibility_score(objective, cons, *, feas_tol=1e-3, offset=100.0, l1=50.0, l2=200.0):
    viols = [max(0.0, -float(v)) for v in cons.values()]
    max_viol = max(viols, default=0.0)
    if max_viol <= feas_tol:
        return True, float(objective), max_viol
    return False, float(offset + l1 * sum(viols) + l2 * sum(v * v for v in viols)), max_viol


def select_diverse_seeds(candidates, n_starts, min_dist):
    chosen, chosen_ids, thresh = [], set(), float(min_dist)
    target = min(n_starts, len(candidates))
    while len(chosen) < target:
        picked = False
        for c in candidates:
            if id(c) in chosen_ids:
                continue
            if not chosen or min(float(np.linalg.norm(c["u"] - s["u"])) for s in chosen) >= thresh:
                chosen.append(c)
                chosen_ids.add(id(c))
                picked = True
                if len(chosen) >= target:
                    break
        if not picked:
            thresh = 0.0 if thresh < 1e-4 else thresh * 0.5
    return [c["u"] for c in chosen]


def plot_design_space(rows, var_names, lo, hi, cobyla_summaries, best_row, title, out_path="design_space.png"):
    nd = len(var_names)
    if nd < 2 or not rows:
        return
    import matplotlib.pyplot as plt

    vals = {n: np.array([float(r[n]) for r in rows]) for n in var_names}
    feas = np.array([int(float(r["feasible"])) == 1 for r in rows])
    objs = np.array([float(r["objective"]) if r.get("objective", "") != "" else np.nan for r in rows])
    valid_feas = feas & np.isfinite(objs)

    size = max(2.6 * (nd - 1), 5.0)
    fig, ax = plt.subplots(nd - 1, nd - 1, figsize=(size, size), squeeze=False)
    norm = plt.Normalize(*np.percentile(objs[valid_feas], [2, 95])) if valid_feas.sum() >= 2 else None
    sc = None
    for r_i in range(1, nd):
        for c_i in range(nd - 1):
            a = ax[r_i - 1, c_i]
            if c_i >= r_i:
                a.axis("off")
                continue
            xn, yn = var_names[c_i], var_names[r_i]
            a.scatter(vals[xn][~feas], vals[yn][~feas], s=8, c="0.82", lw=0)
            if valid_feas.any():
                sc = a.scatter(vals[xn][valid_feas], vals[yn][valid_feas], s=16, c=objs[valid_feas], cmap="viridis", norm=norm, lw=0)
            for s in cobyla_summaries:
                a.scatter(s["best"]["p"][xn], s["best"]["p"][yn], marker="*", s=90, c="orange", edgecolors="black", linewidths=0.6, zorder=5)
            if best_row is not None:
                a.scatter(float(best_row[xn]), float(best_row[yn]), marker="*", s=160, c="crimson", edgecolors="black", linewidths=0.8, zorder=6)
            a.set(xlim=(lo[c_i], hi[c_i]), ylim=(lo[r_i], hi[r_i]))
            a.tick_params(labelsize=7)
            a.set_xlabel(xn, fontsize=9) if r_i == nd - 1 else a.set_xticklabels([])
            a.set_ylabel(yn, fontsize=9) if c_i == 0 else a.set_yticklabels([])

    if sc is not None:
        fig.colorbar(sc, ax=ax, shrink=0.55, label="Objective J [N]")
    fig.suptitle(title, fontsize=11)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"[plot] Saved {out_path}")
    plt.show()


def visualize_stl(stl_path, title="Optimized Wing"):
    try:
        import pyvista as pv  # type: ignore
    except ImportError:
        print("[info] pyvista not available; skipping visualization.")
        return
    if not os.path.exists(stl_path):
        print("Error: STL not found.")
        return
    plotter = pv.Plotter(title=title)
    plotter.add_mesh(pv.read(stl_path), color="lightblue", show_edges=True, smooth_shading=True)
    plotter.add_axes()
    plotter.add_floor(face="-z", i_resolution=10, j_resolution=10, color="gray", opacity=0.2)
    print("Opening PyVista window...")
    plotter.show()
