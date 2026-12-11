import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from utils.aircraft_config import (
    CL_Q,
    G,
    I_Y,
    MASS,
    RHO,
    THRUST_ANGLE_DEG,
    Z_THRUST,
    dynamic_thrust,
    load_aero_grid,
    load_stability_csv,
    make_deriv_lookup,
    solve_longitudinal_trim,
)

# Initial disturbance from trim condition
d_V0 = 0.0          # m/s
d_alpha0_deg = 3.0  # deg
d_q0_deg = 5.0      # deg/s
d_gamma0_deg = 0.0  # deg

t_end = 30.0        # s
n_pts = 3000


def main():
    aero = load_aero_grid("aero_full.csv")
    df_stab, S_wing, c_bar, _ = load_stability_csv("stability.csv")
    f_Cmq = make_deriv_lookup(df_stab, "Cm_q")

    trim = solve_longitudinal_trim(aero, S_wing, c_bar)
    V_trim = trim["V_trim"]
    alpha_trim_deg = trim["alpha_trim_deg"]
    T_trim = trim["T_trim"]
    throttle = trim["throttle"]
    T_static_trim = trim["T_static_trim"]

    alpha_t_offset = np.deg2rad(THRUST_ANGLE_DEG)
    cos_at = float(np.cos(alpha_t_offset))
    f_CL, f_CD, f_Cm = aero["f_CL"], aero["f_CD"], aero["f_Cm"]

    def longitudinal_dynamics(_t, x):
        V, alpha, q, theta = x
        V_safe = max(V, 0.5)
        alpha_deg = np.rad2deg(alpha)
        pt = [[V_safe, alpha_deg]]
        CL0 = float(f_CL(pt)[0])
        CD = float(f_CD(pt)[0])
        Cm0 = float(f_Cm(pt)[0])

        q_hat = q * c_bar / (2.0 * V_safe)
        CL = CL0 + CL_Q * q_hat
        Cm = Cm0 + float(f_Cmq(V_safe)) * q_hat

        T = dynamic_thrust(V_safe, throttle)
        Q = 0.5 * RHO * V_safe ** 2
        gamma = theta - alpha
        alpha_total = alpha + alpha_t_offset

        V_dot = (T * np.cos(alpha_total) - Q * S_wing * CD) / MASS - G * np.sin(gamma)
        alpha_dot = q - (Q * S_wing * CL + T * np.sin(alpha_total) - MASS * G * np.cos(gamma)) / (MASS * V_safe)
        q_dot = (Q * S_wing * c_bar * Cm + T * Z_THRUST * cos_at) / I_Y
        return [V_dot, alpha_dot, q_dot, q]

    def ev_stall(_t, x):
        return x[0] - aero["V_min"]
    ev_stall.terminal = True
    ev_stall.direction = -1

    def ev_v_high(_t, x):
        return aero["V_max"] - x[0]
    ev_v_high.terminal = True
    ev_v_high.direction = -1

    def ev_alpha_low(_t, x):
        return np.rad2deg(x[1]) - aero["alpha_min"]
    ev_alpha_low.terminal = True
    ev_alpha_low.direction = -1

    def ev_alpha_high(_t, x):
        return aero["alpha_max"] - np.rad2deg(x[1])
    ev_alpha_high.terminal = True
    ev_alpha_high.direction = -1

    alpha0 = np.deg2rad(alpha_trim_deg + d_alpha0_deg)
    theta0 = alpha0 + np.deg2rad(d_gamma0_deg)
    x0 = [V_trim + d_V0, alpha0, np.deg2rad(d_q0_deg), theta0]

    sol = solve_ivp(
        longitudinal_dynamics,
        [0.0, t_end],
        x0,
        method="RK45",
        t_eval=np.linspace(0.0, t_end, n_pts),
        events=[ev_stall, ev_v_high, ev_alpha_low, ev_alpha_high],
        rtol=1e-7,
        atol=1e-9,
    )

    t, V = sol.t, sol.y[0]
    alpha, q, theta = (np.rad2deg(sol.y[i]) for i in range(1, 4))
    gamma = theta - alpha

    tail_start = max(0, int(0.8 * len(t)))
    tail_V_err = float(np.max(np.abs(V[tail_start:] - V_trim)))
    tail_a_err = float(np.max(np.abs(alpha[tail_start:] - alpha_trim_deg)))
    tail_q_err = float(np.max(np.abs(q[tail_start:])))
    tail_g_err = float(np.max(np.abs(gamma[tail_start:])))

    event_marker = None
    if sol.status == 1:
        if len(sol.t_events[0]) > 0:
            t_ev = sol.t_events[0][0]
            status_txt = f"STALLED at t={t_ev:.2f}s (V < {aero['V_min']:.0f} m/s)"
            event_marker = (0, "Plane stalled")
        elif len(sol.t_events[1]) > 0:
            t_ev = sol.t_events[1][0]
            status_txt = f"STOPPED at t={t_ev:.2f}s (V > {aero['V_max']:.0f} m/s)"
            event_marker = (0, "V > V_max")
        elif len(sol.t_events[2]) > 0:
            t_ev = sol.t_events[2][0]
            status_txt = f"STOPPED at t={t_ev:.2f}s (alpha < {aero['alpha_min']:.0f} deg)"
            event_marker = (1, "alpha < alpha_min")
        else:
            t_ev = sol.t_events[3][0]
            status_txt = f"STOPPED at t={t_ev:.2f}s (alpha > {aero['alpha_max']:.0f} deg)"
            event_marker = (1, "alpha > alpha_max")
    elif not sol.success:
        status_txt = "INTEGRATION FAILED"
    elif tail_V_err < 0.25 and tail_a_err < 0.5 and tail_q_err < 0.5 and tail_g_err < 1.0:
        status_txt = "CONVERGED TO TRIM"
    else:
        status_txt = f"WEAKLY DAMPED / DIVERGING (tail max |dV|={tail_V_err:.2f} m/s, |da|={tail_a_err:.2f} deg)"

    notes = []
    if not (aero["V_min"] <= V_trim <= aero["V_max"]):
        notes.append(f"V_trim outside DB ({aero['V_min']:.0f}..{aero['V_max']:.0f} m/s)")
    if throttle > 1.0:
        notes.append(f"throttle {throttle * 100.0:.0f}% > 100%")
    note_txt = f" [{' | '.join(notes)}]" if notes else ""

    fig, axes = plt.subplots(4, 1, figsize=(11, 9.5), sharex=True)
    panels = [
        (V, "Velocity (m/s)", V_trim, "V_trim"),
        (alpha, "Alpha (deg)", alpha_trim_deg, "alpha_trim"),
        (q, "Pitch Rate q (deg/s)", 0.0, "0 deg/s"),
    ]
    for ax, (vals, ylab, ref, ref_lbl) in zip(axes[:3], panels):
        ax.plot(t, vals, lw=1.6)
        ax.axhline(ref, color="0.4", ls="--", lw=1.0, label=f"{ref_lbl} ({ref:.2f})")
        ax.set_ylabel(ylab)
        ax.grid(True, alpha=0.4)
        ax.legend(loc="upper right", fontsize=9)

    if V.min() < aero["V_min"] + 1.0:
        axes[0].axhline(aero["V_min"], color="crimson", ls=":", lw=1.1, label=f"V_min ({aero['V_min']:.0f} m/s)")
        axes[0].axhspan(0.0, aero["V_min"], color="crimson", alpha=0.07)
        axes[0].set_ylim(bottom=min(V.min(), aero["V_min"]) - 0.5)
        axes[0].legend(loc="upper right", fontsize=9)

    axes[3].plot(t, theta, lw=1.6, label="Theta")
    axes[3].plot(t, gamma, lw=1.6, label="Gamma")
    axes[3].axhline(alpha_trim_deg, color="0.4", ls="--", lw=1.0, label=f"Theta_trim ({alpha_trim_deg:.2f} deg)")
    axes[3].axhline(0.0, color="0.6", ls=":", lw=1.0)
    axes[3].set(xlabel="Time (s)", ylabel="Angle (deg)")
    axes[3].grid(True, alpha=0.4)
    axes[3].legend(loc="upper right", fontsize=9)

    if event_marker is not None:
        ax_idx, label = event_marker
        y_series = (V, alpha)[ax_idx]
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
        f"Longitudinal 3-DOF — V_trim={V_trim:.2f} m/s, alpha_trim={alpha_trim_deg:.2f} deg, "
        f"T_trim={T_trim:.2f} N (static eq {T_static_trim:.2f} N, {throttle * 100.0:.1f}%)\n"
        f"{status_txt}{note_txt}"
    )
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
