import matplotlib.pyplot as plt
import numpy as np

from utils.aircraft_config import (
    CL_Q,
    G,
    I_X,
    I_XZ,
    I_Y,
    I_Z,
    MASS,
    RHO,
    T_STATIC_MAX,
    THRUST_ANGLE_DEG,
    V_PITCH,
    Z_THRUST,
    format_eigenvalue,
    load_aero_grid,
    load_stability_csv,
    make_deriv_lookup,
    solve_longitudinal_trim,
)

plt.rcParams.update({"font.size": 11})

def classify_longitudinal_modes(eigs):
    pairs = []
    used = set()
    for i, z in enumerate(eigs):
        if i in used:
            continue
        if abs(z.imag) > 1e-6:
            conj = min(
                (j for j in range(len(eigs)) if j != i and j not in used),
                key=lambda j: abs(eigs[j] - np.conj(z)),
            )
            used.update((i, conj))
            pairs.append((abs(z), [z, eigs[conj]]))
        else:
            used.add(i)
            pairs.append((abs(z), [z]))
    pairs.sort(key=lambda item: item[0], reverse=True)
    short_period = pairs[0][1] if pairs else []
    phugoid = [z for _, grp in pairs[1:] for z in grp]
    return short_period, phugoid

def classify_lateral_modes(eigs):
    complex_eigs = [z for z in eigs if abs(z.imag) > 1e-6]
    real_eigs = sorted((z for z in eigs if abs(z.imag) <= 1e-6), key=lambda z: z.real)
    dutch_roll = complex_eigs if complex_eigs else None
    roll = real_eigs[0] if len(real_eigs) >= 1 else None
    spiral = real_eigs[-1] if len(real_eigs) >= 2 else None
    return dutch_roll, roll, spiral

def _draw_splane_backdrop(ax, xlim, ylim):
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    if xlim[1] > 0.0:
        ax.axvspan(0.0, xlim[1], color="crimson", alpha=0.06, zorder=0)
    ax.axhline(0.0, color="0.25", lw=1.1, zorder=1)
    ax.axvline(0.0, color="0.25", lw=1.1, zorder=1)
    r_max = 1.5 * max(abs(xlim[0]), abs(ylim[0]), abs(ylim[1]), 1.0)
    for zeta in (0.1, 0.3, 0.5, 0.7):
        s = np.sqrt(max(1.0 - zeta ** 2, 0.0))
        for sgn in (1.0, -1.0):
            ax.plot([0.0, -zeta * r_max], [0.0, sgn * s * r_max],
                    color="0.78", ls=":", lw=0.8, zorder=0)
        if xlim[0] < -0.5:
            ang = np.arccos(zeta)
            rx = -0.75 * abs(xlim[0])
            ry = abs(rx) * np.tan(ang)
            if ry < ylim[1] * 0.92:
                ax.text(rx, ry, f"ζ={zeta}", fontsize=8, color="0.45", ha="center")
    ax.grid(True, ls="--", alpha=0.45)

def main():
    if I_X * I_Z <= I_XZ ** 2:
        raise ValueError(f"Inertia matrix must be positive definite (Ix*Iz={I_X * I_Z:.4g} <= Ixz^2={I_XZ ** 2:.4g}).")

    aero = load_aero_grid("aero_full.csv")
    df_stab, S_ref, c_ref, b_ref = load_stability_csv("stability.csv")
    trim = solve_longitudinal_trim(aero, S_ref, c_ref)

    Vtrim = trim["V_trim"]
    alpha_trim_deg = trim["alpha_trim_deg"]
    throttle = trim["throttle"]
    CL0, CD0 = trim["CL_trim"], trim["CD_trim"]

    eps_a, eps_v = 1e-3, 1e-3
    d_da = lambda fn: (float(fn([[Vtrim, alpha_trim_deg + eps_a]])[0]) - float(fn([[Vtrim, alpha_trim_deg - eps_a]])[0])) / np.deg2rad(2.0 * eps_a)
    d_du = lambda fn: Vtrim * (float(fn([[Vtrim + eps_v, alpha_trim_deg]])[0]) - float(fn([[Vtrim - eps_v, alpha_trim_deg]])[0])) / (2.0 * eps_v)

    CLa, CDa, CMa = d_da(aero["f_CL"]), d_da(aero["f_CD"]), d_da(aero["f_Cm"])
    CLu, CDu, CMu = d_du(aero["f_CL"]), d_du(aero["f_CD"]), d_du(aero["f_Cm"])

    get_deriv = lambda col: make_deriv_lookup(df_stab, col)(Vtrim)
    CMq = get_deriv("Cm_q")
    CYb, CYp, CYr = (get_deriv(c) for c in ("CY_beta", "CY_p", "CY_r"))
    Clb, Clp, Clr = (get_deriv(c) for c in ("Cl_beta", "Cl_p", "Cl_r"))
    Cnb, Cnp, Cnr = (get_deriv(c) for c in ("Cn_beta", "Cn_p", "Cn_r"))

    Q = 0.5 * RHO * Vtrim ** 2
    qS_mV = (Q * S_ref) / (MASS * Vtrim)
    qSc_IyV = (Q * S_ref * c_ref) / (I_Y * Vtrim)

    # Stability-axis longitudinal linearization (level trim gamma0 = 0, body-fixed prop lapse)
    alpha_t_rad = np.deg2rad(THRUST_ANGLE_DEG)
    a_tot = np.deg2rad(alpha_trim_deg) + alpha_t_rad
    dT_dV = -throttle * T_STATIC_MAX / V_PITCH if Vtrim < V_PITCH else 0.0

    XU = -qS_mV * (2.0 * CD0 + CDu) + (dT_dV * np.cos(a_tot)) / MASS
    XW = qS_mV * (CL0 - CDa)
    ZU = -qS_mV * (2.0 * CL0 + CLu) - (dT_dV * np.sin(a_tot)) / MASS
    ZW = -qS_mV * (CLa + CD0)
    ZQ = -qS_mV * c_ref * CL_Q / 2.0
    MU = qSc_IyV * CMu + (Z_THRUST * np.cos(alpha_t_rad) * dT_dV) / I_Y
    MW = qSc_IyV * CMa
    MQ = qSc_IyV * c_ref * CMq / 2.0

    ALON = np.array([
        [XU, XW, 0.0,        -G],
        [ZU, ZW, Vtrim + ZQ, 0.0],
        [MU, MW, MQ,         0.0],
        [0., 0., 1.0,        0.0],
    ])

    # Body-axis lateral-directional linearization with inertia cross-coupling
    alpha0 = np.deg2rad(alpha_trim_deg)
    theta0 = alpha0
    u0, w0 = Vtrim * np.cos(alpha0), Vtrim * np.sin(alpha0)

    YV = qS_mV * CYb
    YP = qS_mV * b_ref * CYp / 2.0
    YR = qS_mV * b_ref * CYr / 2.0

    I_inv = np.linalg.inv(np.array([[I_X, -I_XZ], [-I_XZ, I_Z]]))
    M_lat = (Q * S_ref * b_ref) * np.array([
        [Clb / Vtrim, Clp * b_ref / (2.0 * Vtrim), Clr * b_ref / (2.0 * Vtrim)],
        [Cnb / Vtrim, Cnp * b_ref / (2.0 * Vtrim), Cnr * b_ref / (2.0 * Vtrim)],
    ])
    (Lv, Lp, Lr), (Nv, Np, Nr) = I_inv @ M_lat

    ALAT = np.array([
        [YV, YP + w0, G * np.cos(theta0), YR - u0],
        [Lv, Lp,      0.0,                Lr],
        [0., 1.0,     0.0,                np.tan(theta0)],
        [Nv, Np,      0.0,                Nr],
    ])

    sp_modes, ph_modes = classify_longitudinal_modes(np.linalg.eigvals(ALON))
    dr_modes, roll_mode, spiral_mode = classify_lateral_modes(np.linalg.eigvals(ALAT))

    modes = [
        ("Short Period", sp_modes,                                        "bx", True),
        ("Phugoid",      ph_modes,                                        "gx", True),
        ("Roll",         [roll_mode] if roll_mode is not None else [],     "ro", False),
        ("Dutch Roll",   dr_modes or [],                                  "bo", False),
        ("Spiral",       [spiral_mode] if spiral_mode is not None else [], "mo", False),
    ]

    hover_points = [
        (float(np.real(z)), float(np.imag(z)), f"{name}: {format_eigenvalue(z)}")
        for name, vals, _, _ in modes
        for z in vals
    ]

    fig, ax = plt.subplots(figsize=(10.5, 6))

    all_eigs = np.concatenate([np.asarray(vals, dtype=complex).ravel() for _, vals, _, _ in modes if len(vals)])
    x_min = min(-1.0, float(np.min(all_eigs.real)))
    x_max = max(0.5, float(np.max(all_eigs.real)))
    y_max = max(1.0, float(np.max(np.abs(all_eigs.imag))))
    pad_x = max(0.8, 0.1 * (x_max - x_min))
    pad_y = max(0.8, 0.12 * y_max)
    _draw_splane_backdrop(ax, (x_min - pad_x, x_max + pad_x), (-y_max - pad_y, y_max + pad_y))

    for name, vals, style, is_x in modes:
        kw = dict(markersize=8, markeredgewidth=2) if is_x else dict(markersize=7, alpha=0.9)
        for i, z in enumerate(vals):
            ax.plot(np.real(z), np.imag(z), style, label=(name if i == 0 else None), **kw)

    ax.set(xlabel="Real Axis (1/s)", ylabel="Imaginary Axis (rad/s)", title="Aircraft Dynamic Modes Root Locus")
    ax.legend(bbox_to_anchor=(1.02, 1.0), loc="upper left", borderaxespad=0.0, fontsize=9, framealpha=0.92)
    fig.text(0.5, 0.015, f"Trim: V = {Vtrim:.2f} m/s, α = {alpha_trim_deg:.2f}°",
             ha="center", va="bottom", fontsize=11)

    annot = ax.annotate(
        "",
        xy=(0.0, 0.0),
        xytext=(12, 12),
        textcoords="offset points",
        fontsize=9,
        bbox=dict(boxstyle="round,pad=0.35", fc="#fffbe6", ec="0.3", alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="0.35", lw=0.9),
        zorder=10,
    )
    annot.set_visible(False)

    last_state = [None]

    def on_hover(event):
        if event.inaxes != ax or event.x is None or event.y is None:
            if annot.get_visible():
                annot.set_visible(False)
                last_state[0] = None
                fig.canvas.draw_idle()
            return

        pts_disp = ax.transData.transform([(x, y) for x, y, _ in hover_points])
        dists = np.hypot(pts_disp[:, 0] - event.x, pts_disp[:, 1] - event.y)
        hits = sorted((i for i, d in enumerate(dists) if d <= 12.0), key=lambda i: dists[i])

        if not hits:
            if annot.get_visible():
                annot.set_visible(False)
                last_state[0] = None
                fig.canvas.draw_idle()
            return

        x0, y0, _ = hover_points[hits[0]]
        text = "\n".join(hover_points[i][2] for i in hits)
        bbox = ax.bbox
        dx = -12 if event.x > bbox.x0 + 0.65 * bbox.width else 12
        dy = -14 if event.y > bbox.y0 + 0.75 * bbox.height else 12
        state = (x0, y0, dx, dy, text)
        if state == last_state[0] and annot.get_visible():
            return

        last_state[0] = state
        annot.xy = (x0, y0)
        annot.xyann = (dx, dy)
        annot.set_ha("right" if dx < 0 else "left")
        annot.set_va("top" if dy < 0 else "bottom")
        annot.set_text(text)
        annot.set_visible(True)
        fig.canvas.draw_idle()

    fig.canvas.mpl_connect("motion_notify_event", on_hover)
    fig.tight_layout(rect=[0.0, 0.05, 1.0, 1.0])
    plt.show()

if __name__ == "__main__":
    main()