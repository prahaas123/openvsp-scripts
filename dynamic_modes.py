import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.size": 14})

# Aircraft mass & inertia properties
mass = 1.35            # kg
Ix = 0.15              # kg*m^2
Iy = 0.35              # kg*m^2
Iz = 0.45              # kg*m^2
Ixz = 0.00             # kg*m^2

# Assumed stability derivative (per rad)
CLq = 6.000

g0 = 9.81              # m/s^2
density = 1.225        # kg/m^3

df_stab = pd.read_csv("stability.csv")
df_aero = pd.read_csv("aero_full.csv")
S_ref, c_ref, b_ref = (df_stab[k].iloc[0] for k in ("Sref", "cref", "bref"))

CL_grid, CD_grid, CM_grid = (df_aero.pivot(index="Velocity", columns="Alpha_deg", values=k) for k in ("CL", "CD", "Cm"))
vel_grid = CL_grid.index.values.astype(float)
alpha_grid = CL_grid.columns.values.astype(float)


def polar_at(grid, V):
    return np.array([np.interp(V, vel_grid, grid[a].values) for a in alpha_grid])

def interp_extrap(x, xp, fp):
    if x < xp[0]:
        return fp[0] + (fp[1] - fp[0]) / (xp[1] - xp[0]) * (x - xp[0])
    if x > xp[-1]:
        return fp[-1] + (fp[-1] - fp[-2]) / (xp[-1] - xp[-2]) * (x - xp[-1])
    return np.interp(x, xp, fp)

Vtrim = float(df_stab["Velocity"].iloc[0])
for _ in range(50):
    CL_polar = polar_at(CL_grid, Vtrim)
    CM_polar = polar_at(CM_grid, Vtrim)
    alpha_trim_deg = float(interp_extrap(0.0, CM_polar[::-1], alpha_grid[::-1]))
    CL0 = float(interp_extrap(alpha_trim_deg, alpha_grid, CL_polar))
    V_new = np.sqrt(2.0 * mass * g0 / (density * S_ref * CL0))
    if abs(V_new - Vtrim) < 1e-6:
        Vtrim = V_new
        break
    Vtrim = V_new

Q = 0.5 * density * Vtrim ** 2
theta0 = np.deg2rad(alpha_trim_deg)
if not (vel_grid[0] <= Vtrim <= vel_grid[-1]):
    print(f"WARNING: trim speed {Vtrim:.2f} m/s is outside the aero_full.csv velocity range "
          f"({vel_grid[0]:.0f} to {vel_grid[-1]:.0f} m/s)")

CD_polar = polar_at(CD_grid, Vtrim)
CM_polar = polar_at(CM_grid, Vtrim)
CD0 = float(interp_extrap(alpha_trim_deg, alpha_grid, CD_polar))
CM0 = float(interp_extrap(alpha_trim_deg, alpha_grid, CM_polar))

stab_vel = df_stab["Velocity"].values
get_deriv = lambda col: float(np.interp(Vtrim, stab_vel, df_stab[col].values))

def speed_deriv(grid):
    c_vs_v = np.array([interp_extrap(alpha_trim_deg, alpha_grid, grid.loc[v].values) for v in vel_grid])
    return Vtrim * float(np.interp(Vtrim, vel_grid, np.gradient(c_vs_v, vel_grid)))

CLa, CMa, CMq = get_deriv("CL_alpha"), get_deriv("Cm_alpha"), get_deriv("Cm_q")
CDa = float(interp_extrap(alpha_trim_deg, alpha_grid, np.gradient(CD_polar, np.deg2rad(alpha_grid))))
CLu, CDu, CMu = speed_deriv(CL_grid), speed_deriv(CD_grid), speed_deriv(CM_grid)

print(f"Trim: V = {Vtrim:.2f} m/s, alpha = {alpha_trim_deg:.2f} deg")
print(f"CL0 = {CL0:.4f}, CD0 = {CD0:.4f}, CM0 = {CM0:.4f}")
print(f"CLa = {CLa:.4f}, CDa = {CDa:.4f}, CMa = {CMa:.4f} (per rad)")
print(f"CLu = {CLu:.4f}, CDu = {CDu:.4f}, CMu = {CMu:.4f}")

CYb, Clb, Cnb = (get_deriv(c) for c in ("CY_beta", "Cl_beta", "Cn_beta"))
CYp, Clp, Cnp = (get_deriv(c) for c in ("CY_p", "Cl_p", "Cn_p"))
CYr, Clr, Cnr = (get_deriv(c) for c in ("CY_r", "Cl_r", "Cn_r"))

qS_mV = (Q * S_ref) / (mass * Vtrim)
qSc_IyV = (Q * S_ref * c_ref) / (Iy * Vtrim)
qSb_IxV = (Q * S_ref * b_ref) / (Ix * Vtrim)
qSb_IzV = (Q * S_ref * b_ref) / (Iz * Vtrim)

XU, XW = -qS_mV * (2.0 * CD0 + CDu), qS_mV * (CL0 - CDa)
ZU, ZW, ZQ = -qS_mV * (2.0 * CL0 + CLu), -qS_mV * (CLa + CD0), -qS_mV * c_ref * CLq / 2.0
MU, MW, MQ = qSc_IyV * CMu, qSc_IyV * CMa, qSc_IyV * c_ref * CMq / 2.0

YV, YP, YR = qS_mV * CYb, qS_mV * b_ref * CYp / 2.0, qS_mV * b_ref * CYr / 2.0
LV, LP, LR = qSb_IxV * Clb, qSb_IxV * b_ref * Clp / 2.0, qSb_IxV * b_ref * Clr / 2.0
NV, NP, NR = qSb_IzV * Cnb, qSb_IzV * b_ref * Cnp / 2.0, qSb_IzV * b_ref * Cnr / 2.0

ALON = [
    [XU, XW, 0.0,   -g0 * np.cos(theta0)],
    [ZU, ZW, Vtrim, -g0 * np.sin(theta0)],
    [MU, MW, MQ,    0.0],
    [0., 0., 1.,    0.],
]
Aph = [[XU, -g0], [-ZU / Vtrim, 0.0]]
Asp = [[ZW, Vtrim + ZQ], [MW, MQ]]
ALAT = [
    [YV, YP, g0 * np.cos(theta0), YR - Vtrim],
    [LV, LP, 0.0, LR],
    [0., 1., 0.,  0.],
    [NV, NP, 0.0, NR],
]

b_dr = -((LP * NR + Vtrim * NV - LR * NP) / (LP + NR) + Vtrim * (LV * NP - LP * NV) / (LP + NR) ** 2)
c_dr = Vtrim * (LP * NV - LV * NP) / (LP + NR)
dutch_roll = np.roots([1.0, b_dr, c_dr])

ix, iz = Ixz / Ix, Ixz / Iz
roll_mode = (LP + ix * NP) / (1.0 - ix * iz)
spiral_mode = NR - LR * NV / LV

def fmt(z):
    z = complex(z)
    if z.imag == 0:
        return f"{z.real:.2f}"
    return f"{z.real:.2f} {'+' if z.imag > 0 else '-'} {abs(z.imag):.2f}j"

modes = [
    ("Longitudinal Modes",  np.linalg.eigvals(ALON), "bx", True),
    ("Short Period Approx", np.linalg.eigvals(Asp),  "rx", True),
    ("Phugoid Approx",      np.linalg.eigvals(Aph),  "gx", True),
    ("Lateral Modes",       np.linalg.eigvals(ALAT), "bo", False),
    ("Dutch Roll Approx",   dutch_roll,              "ro", False),
    ("Roll Mode Approx",    [roll_mode],             "go", False),
    ("Spiral Mode Approx",  [spiral_mode],           "mo", False),
]

fig, ax = plt.subplots(figsize=(10, 6))
ax.axhline(0, color="black", linewidth=1.2, alpha=0.8)
ax.axvline(0, color="black", linewidth=1.2, alpha=0.8)
ax.grid(True, linestyle="--", alpha=0.6)
ax.set(xlabel="Real Axis", ylabel="Imaginary Axis", title="Aircraft Dynamic Modes Root Locus")

for name, vals, style, is_x in modes:
    print(f"{name}:")
    kw = dict(markersize=8, markeredgewidth=2) if is_x else dict(markersize=8)
    for i, z in enumerate(vals):
        print(fmt(z))
        ax.plot(np.real(z), np.imag(z), style, label=(name.replace(" Mode", "") if i == 0 else None), **kw)

ax.legend(bbox_to_anchor=(1.04, 1), loc="upper left", borderaxespad=0.0)
fig.tight_layout()
plt.show()