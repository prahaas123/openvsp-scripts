import os
from utils import vsp_utils as vu

velocities = list(range(10, 50, 5))  # m/s
alphas = list(range(-5, 15))         # degrees AoA
stability_velocity = 30.0  # m/s
airfoil_file = os.path.join("Airfoils", "goe332.dat")
x_cg = 0.065
wing_span_res = 10
wing_chord_res = 25

wing_params = {
    "span": 1.18,         # [m]
    "root_chord": 0.36,   # [m]
    "taper": 1.0,         # [Ratio]
    "sweep": 0.0,         # [deg] Leading Edge Sweep
    "dihedral": 0.0,      # [deg]
    "twist": 0.0,         # [deg] Washout at tip
    "alpha": 3.0,         # [deg]
}

htail_params = {
    "chord": 0.20,
    "l_H": 0.61,          # [m] Tail LE position aft of wing root LE
    "airfoil": "0012",
    "span": 0.51,
    "alpha": -3.5,
}

vtail_params = {
    "chord": 0.20,
    "airfoil": "0012",
    "span": 0.25,
    "taper": 1.0,
    "sweep": 0.0,         # [deg] Leading Edge Sweep
}

stability_targets = {
    "Cm_alpha":      {"good": -0.4},
    "CL_alpha":      {"good": 4.0},
    "Static_Margin": {"good": 0.08,  "limit": 0.15},
    "CY_beta":       {"good": -0.2},
    "CY_r":          {"good": 0.1},
    "Cl_beta":       {"good": -0.05, "limit": -0.20},
    "Cl_p":          {"good": -0.35},
    "Cl_r":          {"good": 0.05},
    "Cm_q":          {"good": -8.0},
    "Cn_beta":       {"good": 0.06,  "limit": 0.20},
    "Cn_r":          {"good": -0.1},
}

def main():
    vu.run_single_design(
        "conv",
        lambda run_id: vu.generate_conventional(
            run_id, wing_params, htail_params, vtail_params, airfoil_file,
            span_res=wing_span_res, chord_res=wing_chord_res,
        ),
        wing_params, velocities, alphas, stability_velocity, x_cg,
        "Conventional UAV \u2014 Aero Sweep & Cruise Stability",
        stability_targets=stability_targets, stability_alpha=None,
    )

if __name__ == "__main__":
    main()