import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import LinearNDInterpolator, interp1d

# Aircraft constants
mass = 1.35                  # kg
I_y = 0.35                   # kg*m^2

rho = 1.225                  # kg/m^3
g = 9.81                     # m/s^2

df = pd.read_csv("aero_full.csv")
points = np.column_stack((df["Velocity"], df["Alpha_deg"]))
f_CL = LinearNDInterpolator(points, df["CL"])
f_CD = LinearNDInterpolator(points, df["CD"])
f_Cm = LinearNDInterpolator(points, df["Cm"])
V_min_db, V_max_db = df["Velocity"].min(), df["Velocity"].max()
alpha_min_db, alpha_max_db = df["Alpha_deg"].min(), df["Alpha_deg"].max()

df_stab = pd.read_csv("stability.csv")
S_wing = df_stab["Sref"].iloc[0]
c_bar = df_stab["cref"].iloc[0]
f_Cmq = (
    (lambda V, val=float(df_stab["Cm_q"].iloc[0]): val)
    if len(df_stab) == 1
    else interp1d(df_stab["Velocity"], df_stab["Cm_q"], kind="linear", fill_value="extrapolate")
)

print("Searching for approximate trim condition...")
q_all = 0.5 * rho * df["Velocity"].to_numpy() ** 2
trim_index = int(np.argmin(np.abs(q_all * S_wing * df["CL"].to_numpy() - mass * g) + 10.0 * np.abs(df["Cm"].to_numpy())))

V_trim = df["Velocity"].iloc[trim_index]
alpha_trim_deg = df["Alpha_deg"].iloc[trim_index]
T_trim = 0.5 * rho * V_trim ** 2 * S_wing * df["CD"].iloc[trim_index]

print(f"Trim velocity: {V_trim:.2f} m/s")
print(f"Trim alpha: {alpha_trim_deg:.2f} deg")

alpha0 = np.deg2rad(alpha_trim_deg) + np.deg2rad(3.0)
x0 = [V_trim, alpha0, np.deg2rad(5.0), alpha0]

def longitudinal_dynamics(t, x):
    V, alpha, q, theta = x
    V = max(V, 1.0)
    alpha_deg = np.rad2deg(alpha)
    V_lookup = np.clip(V, V_min_db, V_max_db)
    CL, CD, Cm = f_CL(V_lookup, alpha_deg), f_CD(V_lookup, alpha_deg), f_Cm(V_lookup, alpha_deg)
    if np.isnan(CL) or np.isnan(CD) or np.isnan(Cm):
        print(f"\nWARNING:\nState outside aerodynamic database at t = {t:.2f}s\n"
              f"V = {V:.2f} m/s\nalpha = {alpha_deg:.2f} deg")
        return [0, 0, 0, 0]

    Q = 0.5 * rho * V ** 2
    gamma = theta - alpha
    Cm_total = Cm + f_Cmq(V) * (q * c_bar / (2 * V))
    return [
        (T_trim - Q * S_wing * CD) / mass - g * np.sin(gamma),
        q - ((Q * S_wing * CL - mass * g * np.cos(gamma)) / (mass * V)),
        Q * S_wing * c_bar * Cm_total / I_y,
        q,
    ]

def out_of_database(t, x):
    alpha_deg = np.rad2deg(x[1])
    return min(alpha_deg - alpha_min_db, alpha_max_db - alpha_deg)
out_of_database.terminal = True

print("Running simulation...")
sol = solve_ivp(longitudinal_dynamics, [0, 30], x0, method="RK45",
                t_eval=np.linspace(0, 30, 3000), events=out_of_database, rtol=1e-6, atol=1e-8)

if sol.status == 1:
    print(f"\nWARNING: alpha left the aerodynamic database "
          f"({alpha_min_db}..{alpha_max_db} deg) at t = {sol.t_events[0][0]:.2f}s; simulation stopped.")

t, V = sol.t, sol.y[0]
alpha, q, theta = (np.rad2deg(sol.y[i]) for i in range(1, 4))
gamma = theta - alpha

fig, axes = plt.subplots(4, 1, figsize=(12, 10), sharex=True)
for ax, vals, ylab in zip(axes[:3], (V, alpha, q), ("Velocity (m/s)", "Alpha (deg)", "Pitch Rate (deg/s)")):
    ax.plot(t, vals)
    ax.set_ylabel(ylab)
    ax.grid(True)
axes[0].set_title("Longitudinal Stability Response")
axes[3].plot(t, theta, label="Theta")
axes[3].plot(t, gamma, label="Gamma")
axes[3].set(xlabel="Time (s)", ylabel="Angle (deg)")
axes[3].grid(True)
axes[3].legend()
fig.tight_layout()
plt.show()

final_alpha, final_q = alpha[-1], q[-1]
print("\n==============================\nSTABILITY SUMMARY\n==============================")
print(f"Final alpha: {final_alpha:.3f} deg")
print(f"Final pitch rate: {final_q:.3f} deg/s")
if abs(final_q) < 0.5 and abs(final_alpha - alpha_trim_deg) < 1.0:
    print("Aircraft appears dynamically stable.")
else:
    print("Aircraft may be unstable or weakly damped.")