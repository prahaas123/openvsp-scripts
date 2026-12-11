import csv
import itertools
import math
import os
import uuid
from utils import vsp_utils as vu

wing_span_res = 20
wing_chord_res = 50
velocity = 10  # m/s
alpha = 0      # degrees AoA
SM = 0.10      # desired Static Margin

airfoil_file = os.path.join("Airfoils", "goe322.dat")
output_csv = "tail_sizing_options.csv"

moment_tolerance = 0.002
tail_sizing_iterations = 10
np_alpha_step = 1.0  # degrees, +/- around alpha for the VSPAERO neutral point

wing_configs = [
    {
        "name": "baseline",
        "span": 1.02,
        "root_chord": 0.27,
        "taper": 1.0,
        "sweep": 0.0,
        "dihedral": 0.0,
        "twist": 0.0,
        "alpha": 3.0,
    },
    {
        "name": "long_span",
        "span": 1.20,
        "root_chord": 0.25,
        "taper": 1.0,
        "sweep": 0.0,
        "dihedral": 0.0,
        "twist": 0.0,
        "alpha": 3.0,
    },
]

tail_moment_arms = [0.45, 0.52, 0.60]  # l_H [m], wing AC to tail AC
htail_aspect_ratios = [2.5, 3.0, 3.5]

htail_params = {"V_H": 0.6, "airfoil": "0012"}
vtail_params = {"V_V": 0.05, "airfoil": "0012"}

csv_fields = [
    "wing_name", "wing_span", "wing_root_chord", "wing_taper", "wing_sweep",
    "wing_dihedral", "wing_twist", "wing_incidence", "wing_area",
    "l_H", "htail_AR", "htail_span", "htail_chord", "vtail_height",
    "htail_x_le", "x_np", "x_cg", "tail_incidence", "converged",
]

def size_tail(wing, htail):
    g = vu.planform(wing["root_chord"], wing["taper"], wing["span"])
    S_w, MAC = g["s_ref"], g["mac"]

    S_tail = htail["V_H"] * S_w * MAC / htail["l_H"]
    b_tail = math.sqrt(S_tail * htail["aspect_ratio"])
    tail_chord = b_tail / htail["aspect_ratio"]
    vtail_height = (vtail_params["V_V"] * S_w * wing["span"] / htail["l_H"]) / tail_chord
    tail_x_le = vu.wing_ac_x(wing["root_chord"], wing["taper"], wing["span"], wing["sweep"]) + htail["l_H"] - 0.25 * tail_chord

    ht_spec = dict(htail_params, span=b_tail, chord=tail_chord, x_le=tail_x_le)
    vt_spec = dict(vtail_params, span=vtail_height, chord=tail_chord)

    def run_case(x_ref, tail_alpha, alphas_list):
        run_id = f"plane_{uuid.uuid4().hex[:8]}"
        try:
            vsp3 = vu.generate_conventional(
                run_id, wing, dict(ht_spec, alpha=tail_alpha), vt_spec, airfoil_file,
                span_res=wing_span_res, chord_res=wing_chord_res, twist_loc=1.0,
            )
            return vu.run_vspaero(
                vsp3, S_w, wing["span"], MAC, x_ref, velocity,
                alphas_list[0], alphas_list[-1], len(alphas_list), wake_iter=8,
            )
        finally:
            vu.cleanup(f"{run_id}*")

    np_res = run_case(0.0, 0.0, [alpha - np_alpha_step, alpha, alpha + np_alpha_step])
    CL, CM = np_res["CL"], np_res["CMy"]
    d_alpha = 2.0 * math.radians(np_alpha_step)
    x_np = -MAC * ((CM[2] - CM[0]) / d_alpha) / ((CL[2] - CL[0]) / d_alpha)
    x_cg = x_np - SM * MAC
    print(f"NP = {x_np:.4f} m, CG = {x_cg:.4f} m from wing LE (SM = {SM * 100:.0f}% MAC)")

    i_old, m_old = 0.0, float(CM[1] + CL[1] * x_cg / MAC)
    print(f"Iter 0: Tail Alpha = {i_old:.2f} deg -> CMy = {m_old:.6f}")

    success = abs(m_old) < moment_tolerance
    if success:
        print("Aircraft is naturally trimmed!")
        i_new, m_new = i_old, m_old
    else:
        i_new = -2.0
        m_new = float(run_case(x_cg, i_new, [alpha])["CMy"][0])
        print(f"Iter 1: Tail Alpha = {i_new:.2f} deg -> CMy = {m_new:.6f}")
        for iteration in range(2, tail_sizing_iterations + 1):
            if abs(m_new) < moment_tolerance:
                print(f"SUCCESS: Trimmed at Tail Alpha = {i_new:.4f} degrees")
                success = True
                break
            if abs(m_new - m_old) < 1e-9:
                print("Slope is zero! Cannot converge further.")
                break
            i_next = max(min(i_new - m_new * (i_new - i_old) / (m_new - m_old), 15.0), -15.0)
            i_old, m_old, i_new = i_new, m_new, i_next
            m_new = float(run_case(x_cg, i_new, [alpha])["CMy"][0])
            print(f"Iter {iteration}: Tail Alpha = {i_new:.2f} deg -> CMy = {m_new:.6f}")
        else:
            success = abs(m_new) < moment_tolerance
            if not success:
                print("WARNING: Max iterations reached without full convergence.")

    print(f"Tail Alpha: {i_new:.4f} deg, CMy = {m_new:.6f}, "
          f"HTail chord {tail_chord:.3f} m x span {b_tail:.3f} m, CG {x_cg:.3f} m from LE")

    return {
        "htail_span": round(b_tail, 5),
        "htail_chord": round(tail_chord, 5),
        "vtail_height": round(vtail_height, 5),
        "htail_x_le": round(tail_x_le, 5),
        "x_np": round(x_np, 5),
        "x_cg": round(x_cg, 5),
        "tail_incidence": round(i_new, 4),
        "converged": success,
    }

def main():
    with open(output_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=csv_fields)
        writer.writeheader()
        for wing in wing_configs:
            S_w = vu.planform(wing["root_chord"], wing["taper"], wing["span"])["s_ref"]
            for l_H, AR_t in itertools.product(tail_moment_arms, htail_aspect_ratios):
                print(f"\n=== {wing['name']}: l_H = {l_H:.3f} m, tail AR = {AR_t:.2f} ===")
                result = size_tail(wing, dict(htail_params, l_H=l_H, aspect_ratio=AR_t))
                writer.writerow({
                    "wing_name": wing["name"],
                    "wing_span": wing["span"],
                    "wing_root_chord": wing["root_chord"],
                    "wing_taper": wing["taper"],
                    "wing_sweep": wing["sweep"],
                    "wing_dihedral": wing["dihedral"],
                    "wing_twist": wing["twist"],
                    "wing_incidence": wing["alpha"],
                    "wing_area": round(S_w, 5),
                    "l_H": l_H,
                    "htail_AR": AR_t,
                    **result,
                })
                f.flush()
    print(f"\nResults written to {output_csv}")

if __name__ == "__main__":
    main()