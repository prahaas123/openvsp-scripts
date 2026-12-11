import matplotlib.pyplot as plt
import numpy as np

# Design Requirements
V_cruise = 10.0          # Target cruise velocity (m/s)
s_to = 5.0               # Maximum allowable takeoff ground roll (m)
V_stall_max = 8.0        # Maximum allowable stall speed (m/s)

# Parameters
g = 9.81
rho = 1.225
mu = 0.05                # Rolling friction coefficient (~0.04 pavement, ~0.08 grass)
C_Lmax = 1.5
C_L_ground = 0.3         # Lift coefficient at ground-roll attitude
C_D0 = 0.04              # Parasitic drag coefficient, whole aircraft
AR = 5.0
e = 0.8                  # Oswald efficiency factor
K = 1 / (np.pi * e * AR)
k_LO = 1.2               # Liftoff speed / stall speed

W_S = np.linspace(1, 100, 500)
TW_plot_max = 2.0

CD_ground = C_D0 + K * C_L_ground ** 2
q_to = 0.49 * k_LO ** 2 / C_Lmax
TW_takeoff = (k_LO ** 2 * W_S) / (rho * g * C_Lmax * s_to) + mu + (CD_ground - mu * C_L_ground) * q_to
WS_stall_max = 0.5 * rho * V_stall_max ** 2 * C_Lmax
q = 0.5 * rho * V_cruise ** 2
TW_cruise = (q * C_D0) / W_S + (K / q) * W_S

fig, ax = plt.subplots(figsize=(10, 6))
ax.plot(W_S, TW_takeoff, label="Takeoff Constraint", color="blue", linewidth=2)
ax.plot(W_S, TW_cruise, label="Cruise Constraint", color="orange", linewidth=2)
ax.axvline(x=WS_stall_max, color="black", linestyle="--", label="Stall Speed Constraint", linewidth=2)

valid = W_S <= WS_stall_max
bottom = np.maximum(TW_takeoff[valid], TW_cruise[valid])
ax.fill_between(W_S[valid], bottom, TW_plot_max, where=bottom <= TW_plot_max, color="green", alpha=0.2, label="Feasible Design Space")
ax.set(title="Constraint Analysis Diagram (T/W vs W/S)", xlabel="Wing Loading, W/S (N/m²)", ylabel="Thrust-to-Weight Ratio, T/W", xlim=(0, W_S.max()), ylim=(0, TW_plot_max))
ax.grid(True, linestyle=":", alpha=0.7)
ax.legend(loc="upper left", framealpha=1)
fig.tight_layout()
plt.show()