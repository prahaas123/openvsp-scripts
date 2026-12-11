import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from utils.aircraft_config import (
    G,
    I_X,
    I_XZ,
    I_Z,
    MASS,
    RHO,
    load_stability_csv,
    make_deriv_lookup,
)

# Trim & disturbance inputs (V_trim left independent from longitudinal trim)
V_trim = 20.0          # m/s
alpha_trim_deg = 0.0   # deg, body-axis trim AoA (matches stability.csv run)
gamma_trim_deg = 0.0   # deg, trim flight path angle

beta0_deg = 5.0        # deg
p0_deg = 10.0          # deg/s
r0_deg = 0.0           # deg/s
phi0_deg = 0.0         # deg
psi0_deg = 0.0         # deg

t_end = 20.0           # s
n_pts = 3000
beta_limit_deg = 30.0  # linear-regime validity limit
phi_limit_deg = 45.0   # linear-regime validity limit


def main():
    if I_X * I_Z <= I_XZ ** 2:
        raise ValueError(f"Inertia matrix must be positive definite (Ix*Iz={I_X * I_Z:.4g} <= Ixz^2={I_XZ ** 2:.4g}).")

    df_stab, S_wing, _, b_span = load_stability_csv("stability.csv")
    CY_beta, CY_p, CY_r = (make_deriv_lookup(df_stab, c)(V_trim) for c in ("CY_beta", "CY_p", "CY_r"))
    Cl_beta, Cl_p, Cl_r = (make_deriv_lookup(df_stab, c)(V_trim) for c in ("Cl_beta", "Cl_p", "Cl_r"))
    Cn_beta, Cn_p, Cn_r = (make_deriv_lookup(df_stab, c)(V_trim) for c in ("Cn_beta", "Cn_p", "Cn_r"))

    Q_trim = 0.5 * RHO * V_trim ** 2
    alpha_trim = np.deg2rad(alpha_trim_deg)
    theta_trim = np.deg2rad(alpha_trim_deg + gamma_trim_deg)
    u0 = V_trim * np.cos(alpha_trim)
    w0 = V_trim * np.sin(alpha_trim)

    Inertia_inv = np.linalg.inv(np.array([[I_X, -I_XZ], [-I_XZ, I_Z]]))

    # Consistent linearized body-axis 3-DOF lateral-directional state-space: x = [v, p, r, phi, psi]
    Yv = Q_trim * S_wing * CY_beta / (MASS * V_trim)
    Yp = Q_trim * S_wing * b_span * CY_p / (2.0 * MASS * V_trim) + w0
    Yr = Q_trim * S_wing * b_span * CY_r / (2.0 * MASS * V_trim) - u0
    Yphi = G * np.cos(theta_trim)

    M_aero = Q_trim * S_wing * b_span * np.array([
        [Cl_beta / V_trim, Cl_p * b_span / (2.0 * V_trim), Cl_r * b_span / (2.0 * V_trim)],
        [Cn_beta / V_trim, Cn_p * b_span / (2.0 * V_trim), Cn_r * b_span / (2.0 * V_trim)],
    ])
    PR = Inertia_inv @ M_aero

    A5 = np.array([
        [Yv,       Yp,       Yr,                 Yphi, 0.0],
        [PR[0, 0], PR[0, 1], PR[0, 2],           0.0,  0.0],
        [PR[1, 0], PR[1, 1], PR[1, 2],           0.0,  0.0],
        [0.0,      1.0,      np.tan(theta_trim), 0.0,  0.0],
        [0.0,      0.0,      1.0 / np.cos(theta_trim), 0.0, 0.0],
    ])

    def ev_beta_limit(_t, x):
        return np.deg2rad(beta_limit_deg) - abs(x[0] / V_trim)
    ev_beta_limit.terminal = True
    ev_beta_limit.direction = -1

    def ev_phi_limit(_t, x):
        return np.deg2rad(phi_limit_deg) - abs(x[3])
    ev_phi_limit.terminal = True
    ev_phi_limit.direction = -1

    x0 = np.array([
        V_trim * np.deg2rad(beta0_deg),
        np.deg2rad(p0_deg),
        np.deg2rad(r0_deg),
        np.deg2rad(phi0_deg),
        np.deg2rad(psi0_deg),
    ])

    sol = solve_ivp(
        lambda _t, x: A5 @ x,
        [0.0, t_end],
        x0,
        method="RK45",
        t_eval=np.linspace(0.0, t_end, n_pts),
        events=[ev_beta_limit, ev_phi_limit],
        rtol=1e-8,
        atol=1e-10,
    )

    t = sol.t
    beta = np.rad2deg(sol.y[0] / V_trim)
    p, r, phi, psi = (np.rad2deg(sol.y[i]) for i in range(1, 5))

    tail_start = max(0, int(0.8 * len(t)))
    tail_beta = float(np.max(np.abs(beta[tail_start:])))
    tail_p = float(np.max(np.abs(p[tail_start:])))
    tail_r = float(np.max(np.abs(r[tail_start:])))
    tail_phi = float(np.max(np.abs(phi[tail_start:])))

    event_marker = None
    if sol.status == 1:
        if len(sol.t_events[0]) > 0:
            t_ev = sol.t_events[0][0]
            status_txt = f"STOPPED at t={t_ev:.2f}s (|beta| > {beta_limit_deg:.0f} deg linear limit)"
            event_marker = (0, "|beta| limit")
        else:
            t_ev = sol.t_events[1][0]
            status_txt = f"STOPPED at t={t_ev:.2f}s (|phi| > {phi_limit_deg:.0f} deg linear limit)"
            event_marker = (3, "|phi| limit")
    elif not sol.success:
        status_txt = "INTEGRATION FAILED"
    elif max(tail_beta, tail_p, tail_r, tail_phi) < 0.5:
        status_txt = "DAMPED TO TRIM"
    elif max(tail_beta, tail_p) < 2.5 and tail_phi > 2.0:
        status_txt = f"SPIRAL DRIFT (end |phi|={abs(phi[-1]):.1f} deg)"
    else:
        status_txt = f"WEAKLY DAMPED / DIVERGING (tail max |beta|={tail_beta:.2f} deg, |phi|={tail_phi:.1f} deg)"

    note_txt = ""
    if not (df_stab["Velocity"].min() <= V_trim <= df_stab["Velocity"].max()):
        kind = "constant" if len(df_stab) == 1 else "extrapolated"
        note_txt = f" [{kind} stability.csv derivs]"

    fig, axes = plt.subplots(5, 1, figsize=(11, 11.5), sharex=True)
    series = [
        (beta, "Beta (deg)"),
        (p,    "Roll Rate p (deg/s)"),
        (r,    "Yaw Rate r (deg/s)"),
        (phi,  "Roll Angle φ (deg)"),
        (psi,  "Heading ψ (deg)"),
    ]
    for ax, (vals, ylab) in zip(axes, series):
        ax.plot(t, vals, lw=1.6)
        ax.axhline(0.0, color="0.4", ls="--", lw=1.0)
        ax.set_ylabel(ylab)
        ax.grid(True, alpha=0.4)

    if event_marker is not None:
        ax_idx, label = event_marker
        y_series = series[ax_idx][0]
        axes[ax_idx].plot(t[-1], y_series[-1], "ro", ms=6)
        axes[ax_idx].annotate(
            label,
            xy=(t[-1], y_series[-1]),
            xytext=(-12, 10),
            textcoords="offset points",
            ha="right",
            color="crimson",
            fontsize=9,
            fontweight="bold",
        )

    axes[0].set_title(
        f"Lateral-Directional 3-DOF — V_trim={V_trim:.1f} m/s, alpha_trim={alpha_trim_deg:.1f} deg\n"
        f"{status_txt}{note_txt}"
    )
    axes[-1].set_xlabel("Time (s)")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
