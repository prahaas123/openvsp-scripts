import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d

# Aircraft inputs
mass = 1.35                  # kg
I_x = 0.15                   # Roll inertia (kg*m^2)
I_z = 0.45                   # Yaw inertia (kg*m^2)
I_xz = 0.0                   # Cross inertia

# Initial disturbance from trim condition
beta0_deg = 5.0
beta0 = np.deg2rad(beta0_deg)
p0 = np.deg2rad(10.0)        # roll rate disturbance
r0 = 0.0                     # yaw rate disturbance
phi0 = 0.0                   # roll angle
psi0 = 0.0                   # heading angle

rho = 1.225                  # kg/m^3
g = 9.81                     # m/s^2
V_trim = 20.0

df = pd.read_csv("stability.csv")
S_wing = df["Sref"].iloc[0]
b_span = df["bref"].iloc[0]

def eval_at_vtrim(col):
    if len(df) == 1:
        return float(df[col].iloc[0])
    return float(interp1d(df["Velocity"], df[col], fill_value="extrapolate")(V_trim))

CY_beta, CY_p, CY_r = (eval_at_vtrim(c) for c in ("CY_beta", "CY_p", "CY_r"))
Cl_beta, Cl_p, Cl_r = (eval_at_vtrim(c) for c in ("Cl_beta", "Cl_p", "Cl_r"))
Cn_beta, Cn_p, Cn_r = (eval_at_vtrim(c) for c in ("Cn_beta", "Cn_p", "Cn_r"))

Q_trim = 0.5 * rho * V_trim ** 2
x0 = [V_trim * np.sin(beta0), p0, r0, phi0, psi0]
Inertia = np.array([[I_x, -I_xz], [-I_xz, I_z]])
print(f"Simulation velocity: {V_trim:.2f} m/s")

def lateral_dynamics(t, x):
    v, p, r, phi, _ = x
    beta = np.arcsin(np.clip(v / V_trim, -0.99, 0.99))
    p_hat = p * b_span / (2 * V_trim)
    r_hat = r * b_span / (2 * V_trim)

    CY = CY_beta * beta + CY_p * p_hat + CY_r * r_hat
    Cl = Cl_beta * beta + Cl_p * p_hat + Cl_r * r_hat
    Cn = Cn_beta * beta + Cn_p * p_hat + Cn_r * r_hat

    v_dot = Q_trim * S_wing * CY / mass - r * V_trim + g * phi
    p_dot, r_dot = np.linalg.solve(Inertia, Q_trim * S_wing * b_span * np.array([Cl, Cn]))
    return [v_dot, p_dot, r_dot, p, r]

print("Running lateral-directional simulation...")
sol = solve_ivp(lateral_dynamics, [0, 20], x0, method="RK45",
                t_eval=np.linspace(0, 20, 3000), rtol=1e-7, atol=1e-9)

t = sol.t
beta = np.rad2deg(np.arcsin(np.clip(sol.y[0] / V_trim, -0.99, 0.99)))
p, r, phi, psi = (np.rad2deg(sol.y[i]) for i in range(1, 5))

fig, axes = plt.subplots(5, 1, figsize=(12, 12), sharex=True)
series = [
    (beta, "Beta (deg)"),
    (p,    "Roll Rate p (deg/s)"),
    (r,    "Yaw Rate r (deg/s)"),
    (phi,  "Roll Angle φ (deg)"),
    (psi,  "Heading ψ (deg)"),
]
for ax, (vals, ylab) in zip(axes, series):
    ax.plot(t, vals)
    ax.set_ylabel(ylab)
    ax.grid(True)
axes[0].set_title("Lateral-Directional Stability Response")
axes[-1].set_xlabel("Time (s)")
fig.tight_layout()
plt.show()

final_beta, final_p, final_r = beta[-1], p[-1], r[-1]
print("\n===================================")
print("LATERAL-DIRECTIONAL STABILITY")
print("===================================")
print(f"Final beta: {final_beta:.3f} deg")
print(f"Final roll rate: {final_p:.3f} deg/s")
print(f"Final yaw rate: {final_r:.3f} deg/s")
if max(abs(final_beta), abs(final_p), abs(final_r)) < 0.5:
    print("Aircraft appears laterally stable.")
else:
    print("Aircraft may be weakly damped or unstable.")

print("\n===================================")
print("DERIVATIVE CHECK")
print("===================================")
print(f"Cl_beta = {Cl_beta:.3f}")
print(f"Cn_beta = {Cn_beta:.3f}")
print(f"Cl_p    = {Cl_p:.3f}")
print(f"Cn_r    = {Cn_r:.3f}")
print("\nExpected stable signs:")
print("Cl_beta < 0  -> Dihedral roll stability")
print("Cn_beta > 0  -> Directional weathercock stability")
print("Cl_p    < 0  -> Roll damping")
print("Cn_r    < 0  -> Yaw damping")