import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator, interp1d
from scipy.optimize import root

# Environment
RHO = 1.225  # kg/m^3
G = 9.81     # m/s^2

# Representative mass & body-axis inertia buildup for the conventional UAV
# (b = 1.18 m, c = 0.36 m, S = 0.4248 m^2, l_H = 0.61 m, x_cg = 0.065 m).
# NED body axes: +x forward, +y right, +z down; I_xz = +integral(x*z dm).
MASS = 1.30    # kg
I_X = 0.052    # kg*m^2 (k_x ~ 0.20 m)
I_Y = 0.114    # kg*m^2 (k_y ~ 0.30 m)
I_Z = 0.163    # kg*m^2 (k_z ~ 0.35 m)
I_XZ = 0.0055  # kg*m^2 (vertical tail above & aft of CG)

# Assumed quasi-steady lift-due-to-pitch-rate derivative (per rad)
CL_Q = 6.0

# Propulsion model: linear dynamic thrust lapse from static thrust to pitch speed
T_STATIC_MAX = 12.0     # N, max static thrust at full throttle
V_PITCH = 35.0          # m/s, zero-thrust propeller pitch speed
THRUST_ANGLE_DEG = 0.0  # deg, thrust line incidence wrt body x-axis (+nose up)
Z_THRUST = 0.0          # m, thrust line z-offset below CG (+down -> nose-up moment)

def dynamic_thrust(V, throttle, t_static_max=T_STATIC_MAX, v_pitch=V_PITCH):
    return float(throttle * t_static_max * max(0.0, 1.0 - V / v_pitch))

def load_aero_grid(csv_path="aero_full.csv"):
    df = pd.read_csv(csv_path)
    interps = {}
    vel_grid = alpha_grid = None
    for col in ("CL", "CD", "Cm"):
        piv = df.pivot(index="Velocity", columns="Alpha_deg", values=col).sort_index().sort_index(axis=1)
        vals = piv.to_numpy(dtype=float)
        if np.isnan(vals).any():
            raise ValueError(f"{csv_path} contains missing/NaN entries in '{col}' grid.")
        vel_grid = piv.index.to_numpy(dtype=float)
        alpha_grid = piv.columns.to_numpy(dtype=float)
        interps[f"f_{col}"] = RegularGridInterpolator(
            (vel_grid, alpha_grid), vals, method="linear", bounds_error=False, fill_value=None
        )
    return {
        **interps,
        "df": df,
        "vel_grid": vel_grid,
        "alpha_grid": alpha_grid,
        "V_min": float(vel_grid[0]),
        "V_max": float(vel_grid[-1]),
        "alpha_min": float(alpha_grid[0]),
        "alpha_max": float(alpha_grid[-1]),
    }

def make_deriv_lookup(df_stab, col):
    if col not in df_stab.columns:
        raise KeyError(f"Column '{col}' not found in stability.csv.")
    vals = df_stab[col].to_numpy(dtype=float)
    if np.isnan(vals).any():
        raise ValueError(f"stability.csv contains NaN in required column '{col}'.")
    if len(df_stab) == 1:
        val = float(vals[0])
        return lambda _V, v=val: v
    vel = df_stab["Velocity"].to_numpy(dtype=float)
    f = interp1d(vel, vals, kind="linear", fill_value="extrapolate")
    return lambda V, fn=f: float(fn(V))

def load_stability_csv(csv_path="stability.csv"):
    df = pd.read_csv(csv_path).sort_values("Velocity").reset_index(drop=True)
    return df, float(df["Sref"].iloc[0]), float(df["cref"].iloc[0]), float(df["bref"].iloc[0])

def solve_longitudinal_trim(
    aero,
    S_wing,
    c_bar,
    mass=MASS,
    rho=RHO,
    g=G,
    thrust_angle_deg=THRUST_ANGLE_DEG,
    z_thrust=Z_THRUST,
    t_static_max=T_STATIC_MAX,
    v_pitch=V_PITCH,
):
    """Solve continuous level-flight longitudinal trim (gamma=0, q=0) with body-fixed thrust."""
    df = aero["df"]
    f_CL, f_CD, f_Cm = aero["f_CL"], aero["f_CD"], aero["f_Cm"]
    alpha_t_rad = np.deg2rad(thrust_angle_deg)
    cos_at = float(np.cos(alpha_t_rad))

    q_all = 0.5 * rho * df["Velocity"].to_numpy(dtype=float) ** 2
    idx0 = int(np.argmin(
        np.abs(q_all * S_wing * df["CL"].to_numpy(dtype=float) - mass * g) / (mass * g)
        + np.abs(df["Cm"].to_numpy(dtype=float))
    ))
    guess = [float(df["Velocity"].iloc[idx0]), float(df["Alpha_deg"].iloc[idx0])]

    def residual(z):
        V, alpha_deg = float(z[0]), float(z[1])
        pt = [[V, alpha_deg]]
        CL = float(f_CL(pt)[0])
        CD = float(f_CD(pt)[0])
        Cm = float(f_Cm(pt)[0])
        Q = 0.5 * rho * V ** 2
        a_total = np.deg2rad(alpha_deg) + alpha_t_rad
        T_req = Q * S_wing * CD / np.cos(a_total)
        Fz_res = Q * S_wing * CL + T_req * np.sin(a_total) - mass * g
        M_res = Q * S_wing * c_bar * Cm + T_req * z_thrust * cos_at
        return [Fz_res, M_res]

    sol = root(residual, guess, method="hybr", tol=1e-10)
    if not sol.success or float(np.max(np.abs(sol.fun))) > 1e-6:
        raise RuntimeError(f"Longitudinal trim failed to converge: {sol.message} (res={sol.fun})")

    V_trim, alpha_trim_deg = float(sol.x[0]), float(sol.x[1])
    if V_trim >= v_pitch:
        raise ValueError(f"V_trim={V_trim:.2f} m/s >= V_PITCH={v_pitch:.2f} m/s; cannot achieve positive thrust.")

    pt = [[V_trim, alpha_trim_deg]]
    CL_trim = float(f_CL(pt)[0])
    CD_trim = float(f_CD(pt)[0])
    Cm_trim = float(f_Cm(pt)[0])
    Q_trim = 0.5 * rho * V_trim ** 2
    a_total = np.deg2rad(alpha_trim_deg) + alpha_t_rad
    T_trim = float(Q_trim * S_wing * CD_trim / np.cos(a_total))
    throttle = float(T_trim / (t_static_max * (1.0 - V_trim / v_pitch)))
    T_static_trim = float(throttle * t_static_max)

    return {
        "V_trim": V_trim,
        "alpha_trim_deg": alpha_trim_deg,
        "T_trim": T_trim,
        "T_static_trim": T_static_trim,
        "throttle": throttle,
        "CL_trim": CL_trim,
        "CD_trim": CD_trim,
        "Cm_trim": Cm_trim,
    }

def format_eigenvalue(z):
    z = complex(z)
    sigma, omega = z.real, abs(z.imag)
    time_txt = f"T_half={np.log(2) / (-sigma):.2f}s" if sigma < -1e-9 else (
        f"T_dbl={np.log(2) / sigma:.2f}s" if sigma > 1e-9 else "neutral"
    )
    if omega < 1e-6:
        return f"{sigma:+.4f} ({time_txt})"
    wn = abs(z)
    zeta = -sigma / wn
    return f"{sigma:+.4f} +/- {omega:.4f}j  (wn={wn:.3f} rad/s, zeta={zeta:+.3f}, {time_txt})"