# openvsp-scripts

Python scripts to automate aerodynamic analysis and concept design workflows using [OpenVSP](http://openvsp.org/) and VSPAERO.

## Setup

- Install [OpenVSP 3.57.1](http://openvsp.org/)
- Create a venv and install the OpenVSP Python API into it
- `pip install numpy scipy pandas matplotlib plotly neuralfoil aerosandbox dash dash-bootstrap-components opencv-python`

Airfoil `.dat` files (Selig format) go in `Airfoils/`. Each script picks one with `airfoil_file` or `AIRFOIL_FILE` near the top.

## Scripts

### `constraint_analysis.py`

Draws a T/W vs. W/S constraint diagram from cruise, takeoff ground roll and stall speed requirements, and shades the feasible region.

- **Edit:** `V_cruise`, `s_to`, `V_stall_max`, `C_Lmax`, `C_D0`, `AR`, `e`, rolling friction `mu`.

### `airfoil_analyzer.py`

A local Dash web app for comparing airfoils. It computes polars for a filtered set of airfoils and shows Cl, Cd, Cm and L/D vs. alpha, the drag polar, a Cl_max vs. L/D Pareto plot and the airfoil shapes.

- **Edit:** `AIRFOILS` (filter by thickness and camber with `search_airfoils_by_geometry`, or by name with `search_airfoils_by_name`), `REYNOLDS`, `TOP_N`.
- **Run:** run the script, then open the URL it prints.
- **Output:** results stay in the browser. Use it to narrow airfoil choices.

### `airfoil_coords_parser.py`

Traces a 2D cross-section image of a wing or body and writes a Selig-format `.dat` airfoil file. Useful for recreating CAD shapes in OpenVSP.

- **Edit:** `INPUT_IMAGE`, `OUTPUT_NAME`, `NUM_POINTS`, `THRESHOLD`.

### `vsp_optimization.py`

Unified wing design-space exploration and cruise drag optimization using **Internal Sobol screening → Parallel Multi-Start `COBYLA`**. Solves for cruise AoA directly ($L = W$) via a 3-AoA VSPAERO + NeuralFoil evaluation (no free `alpha` design variable), enforcing stall speed, cruise strip stall margin, max wingspan, min tip chord, fixed-tube spar fit & tip deflection, and (in tailless mode) tight pitch trim.

- **Edit:**
  - `AIRCRAFT_TYPE` (`"conventional"` applies tail volume proxies `S_ref * MAC` and `S_ref * span` and relaxes wing-only `CM_cg`; `"tailless"` zeroes tail proxies and enforces `|CM_cg| <= CM_TOL`)
  - `VELOCITY`, `V_STALL_MAX`, `AIRFOIL_FILE`, `STATIC_MARGIN`, `CM_TOL`, `STRIP_CL_FRAC_MAX`
  - `PARAMS`: `S_ref`, `AR`, `taper`, `sweep`, `washout`, `dihedral` — each set to `(lo, hi)` to optimize or a single number to hold fixed
  - weight & fixed carbon-tube spar constants (`M_FIXED`, `MASS_MAX`, `M_SPAR_PER_M`, `M_SKIN_PER_M2`, `SPAR_OD`, `SPAR_ID`, `SPAR_E`, `N_DEFLECTION`, `DEFLECTION_MAX_FRAC`, `SPAR_THICK_FRAC`, `SPAR_FIT_SPAN_FRAC`)
  - geometry limits (`SPAN_MAX`, `TIP_CHORD_MIN`), tail proxy weights (`TAIL_H_WEIGHT`, `TAIL_V_WEIGHT`), and optimizer controls (`N_SOBOL_AERO`, `N_STARTS`, `COBYLA_MAXITER`, `EXPLORE_ONLY`, `PLOT_DESIGN_SPACE`)
- **Output:** all evaluations (Sobol + COBYLA) logged to `optimization_results_<date>_<time>.csv`, per-constraint pass-rate and multi-start convergence tables, active-constraint report, `design_space.png` pair plot, and `Optimized_Wing.stl`.
- **Stop:** `Ctrl+C` stops the run cleanly and still reports the best feasible design logged so far.

### `tail_sizer.py`

Sizes the horizontal and vertical tails for a conventional layout using tail volume coefficients (`V_H`, `V_V`). For every combination of wing config × tail moment arm × horizontal-tail aspect ratio, it places the CG at the target static margin (`SM`) using the VSPAERO neutral point. It then adjusts the tail incidence with a secant search in VSPAERO until the pitching moment is trimmed.

- **Edit:**
  - `wing_configs` (one dict per candidate wing)
  - `tail_moment_arms`, `htail_aspect_ratios`
  - `htail_params`, `vtail_params`
  - `velocity`, `alpha`, `SM`, `airfoil_file`
- **Output:** `tail_sizing_options.csv`

### `vsp_single_design_conventional.py`

Builds one conventional wing + H-tail + V-tail aircraft and analyzes it in full: an alpha sweep at each velocity and a stability derivative run.

- **Edit:**
  - `wing_params`, `htail_params`, `vtail_params`
  - `x_cg`, `airfoil_file`, `stability_velocity`
  - `velocities`, `alphas`, `stability_targets`
- **Output:** `aero_full.csv`, `stability.csv` and an interactive Plotly dashboard that opens in your browser.

### `vsp_single_design_delta.py`

The same full analysis as the conventional script, for a tailless swept/delta flying wing.

- **Edit:** `wing_params` (root chord, taper, sweep, washout, span, dihedral, alpha), plus `x_cg`, `airfoil_file`, `stability_velocity`, `velocities`, `alphas`.
- **Output:** `aero_full.csv`, `stability.csv` and an interactive Plotly dashboard that opens in your browser.

### Stability (no OpenVSP needed)

All three read `aero_full.csv` and `stability.csv` from a single-design script in the same folder, and share mass, inertia, and propulsion parameters in `utils/aircraft_config.py`.

#### `3dof_longitudinal_stability.py`

Solves continuous longitudinal trim, applies a pitch disturbance, and integrates the 3-DOF longitudinal equations with body-fixed dynamic thrust, `CL_Q`, and `Cm_q` from `stability.csv`.

- **Edit:** shared mass/inertia/propulsion constants in `utils/aircraft_config.py`, and initial disturbances in the script.
- **Output:** time history plots with trim, stall/limit, and convergence status shown on the figure.

#### `3dof_lateral_stability.py`

Simulates the linearized body-axis lateral-directional response at `V_trim` by interpolating derivatives from `stability.csv`.

- **Edit:** shared mass/inertia constants in `utils/aircraft_config.py`, and `V_trim`, trim attitude, and initial disturbance in the script.
- **Output:** time history plots with linear-regime limit and damping status shown on the figure.

#### `dynamic_modes.py`

Finds the trim condition, builds the linearized longitudinal and lateral state-space matrices, and computes the coupled mode eigenvalues.

- **Edit:** shared mass/inertia/propulsion constants and `CL_Q` in `utils/aircraft_config.py`.
- **Output:** interactive root-locus plot (hover over modes to inspect values, with trim speed and alpha shown below the plot). Left half-plane means stable.
