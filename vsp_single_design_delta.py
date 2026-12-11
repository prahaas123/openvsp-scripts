import os
from utils import vsp_utils as vu

velocities = list(range(10, 50, 5))  # m/s
alphas = list(range(-5, 15))         # degrees AoA
stability_velocity = 15.0  # m/s
x_cg = 0.05  # m
airfoil_file = os.path.join("Airfoils", "mh61.dat")
wing_span_res = 10
wing_chord_res = 25

wing_params = {
    "root_chord": 0.22,  # m
    "taper": 0.4,
    "sweep": 25.0,       # deg
    "washout": -2,       # deg
    "span": 0.60,        # m
    "dihedral": 2.5,     # deg
    "alpha": 5,          # deg, design cruise AoA
}

def main():
    vu.run_single_design(
        "delta",
        lambda run_id: vu.generate_wing(
            run_id, wing_params["span"], wing_params["root_chord"], wing_params["taper"],
            wing_params["sweep"], wing_params["dihedral"], wing_params["washout"],
            airfoil_file, span_res=wing_span_res, chord_res=wing_chord_res,
            alpha=wing_params["alpha"], geom_name="DeltaWing",
        ),
        wing_params, velocities, alphas, stability_velocity, x_cg,
        "Delta Flying-Wing UAV \u2014 Aero Sweep & Cruise Stability",
        stability_alpha=None,
    )

if __name__ == "__main__":
    main()