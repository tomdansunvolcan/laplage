# Python port of the Mg-in-plagioclase diffusion chronometry core

Python (NumPy) port of the validated MATLAB science functions in `../Matlab version`.
Covers both the batch-fitting workflow and the forward-modeling workflow, mirroring
the two MATLAB GUIs (`laplage_diffusion_gui_batch.m`, `laplage_diffusion_gui_forward.m`)
as closely as possible.

## Files

| File | Role |
|---|---|
| `laplage_diffusion.py` | The port: `compute_partitioning`, `diffusion_core`, `diffusion_forward`, `smooth_an` |
| `laplage_diffusion_batch.py` | Multi-profile batch script (port of the batch-fitting parts of `../Matlab version/laplage_diffusion_gui_batch.m`): loads a cleaned `.xlsx` of many profiles, runs step 1 (N-sample MC per profile), and can optionally chain a step 2 that reuses each profile's step-1 best-fit curve as the initial condition for a new rim melt condition (`RUN_STEP2 = True`) — the outer `rim_pos` nodes are re-equilibrated to the new rim melt while the interior is carried over, exactly mirroring the batch GUI's "Use fits as step-2 initial condition" + rim_pos graft. Step 2 fitting still targets each profile's real EPMA data. Edit the PARAMETERS block, then run; writes `<name>_step1_MC_summary_py.csv`/`_timescales_py.csv` and, if step 2 runs, the `_step2_` equivalents |
| `laplage_diffusion_explorer.ipynb` | Interactive notebook GUI (ipywidgets), mirrors `laplage_diffusion_gui.m` + `laplage_diffusion_gui_batch.m`: open in Jupyter, Run All, load a `.mat` folder or cleaned `.xlsx`, adjust controls, run fits. Has a batch / 2-step (multi-episode) section for spreadsheets of many profiles (Run ALL profiles, Use fits as step-2 init, Load parameters from CSV) with full per-profile parameter memory, mirroring the MATLAB batch GUI. Needs `pip install jupyterlab ipywidgets` (plus numpy/scipy/pandas/matplotlib). Launch with `jupyter lab` |
| `laplage_diffusion_forward_explorer.ipynb` | Interactive notebook GUI (ipywidgets), mirrors `laplage_diffusion_gui_forward.m`: pure forward modeling, no fitting. Load a profile folder (`An.mat`+`x.mat`) or a 5-column test-library spreadsheet (spot / profile / Mg ignored / x / An), set the rim/interior melt values and up to three snapshot times, and integrate forward. Same "Save longest-time profile" / "Load initial Mg profile" multi-episode convention as the other GUIs |
| `make_reference.m` | MATLAB script: runs the reference implementation (`compute_partitioning`, `diffusion_core`, `diffusion_forward`) over 9 fitting configurations + 2 forward-model configurations and writes `reference_values.json`. Self-contained — only depends on `reference_data/` next to it and `../Matlab version` |
| `reference_data/` | The two small profiles `make_reference.m` needs: `profile1/` (24 nodes, general-purpose example) and `mutch_sharpstep/` (450 nodes, exercises the Mutch C1-I$\bar1$ transition and a long timestep count) |
| `reference_values.json` | Generated reference (inputs + outputs) |
| `test_regression.py` | Compares the Python port against the reference (plain `python test_regression.py`, no pytest needed) |

## Quick use

```python
import numpy as np
from laplage_diffusion import compute_partitioning, diffusion_core, diffusion_forward, smooth_an

An = smooth_an(An_raw, 1)          # window 1 = no smoothing (default)

# --- fitting (matches EPMA data) ---
P = compute_partitioning(An, x, Mg_wt, T_K, part_model=1, SiO2_melt_new=65,
                         rim_pos=3, dMg_rim=0.0, dMg_init=0.0, complete=False)
o = diffusion_core(An, x, Mg_wt, P, T_K, duration_s=10*365*24*3600,
                   both_rim=False, upwind=False, sigma_c=0.002, sigma_x=0,
                   core_bc="noflux",     # or "fixed"; ignored when both_rim=True
                   d_model="vanorman2014",   # or "faak2013" / "audetat2026"
                   a_sio2=1.0)               # silica activity; faak2013/audetat2026 only
print(o.best_time_days, o.best_rmsd, o.best_chi2red)
print(o.bc_influence)   # interior-node drift at the best fit, as a fraction of
                        # the initial profile range; <~0.01-0.02 means the
                        # timescale does not depend on the interior boundary

# --- forward modeling (no fitting; snapshots at requested times) ---
fwd = diffusion_forward(An, x, P, T_K, times_s=[0.3, 1.37, 13.7] * np.array(365*24*3600.0),
                        both_rim=False, upwind=False, core_bc="noflux",
                        d_model="vanorman2014", a_sio2=1.0)
print(fwd.t_snap_days, fwd.c_snap.shape)

# --- diffusivity on its own, and a calibration-range check ---
from laplage_diffusion import mg_diffusivity, mg_diffusivity_check
D_um2s = mg_diffusivity(0.01 * An, T_K, "audetat2026", a_sio2=0.6)
print(mg_diffusivity_check("audetat2026", T_K - 273.15, An, 0.6))  # '' if in range
```

Units: x in um, Mg in **wt%** (divide ppm by 1e4), An in mol%, T in kelvin.

## Keeping the two codebases in sync

The MATLAB code is the reference implementation. After any science change on
the MATLAB side:

1. run `make_reference` in MATLAB (regenerates `reference_values.json`),
2. update `laplage_diffusion.py` to match,
3. run `python test_regression.py` — all checks must pass.

The 15 fitting cases cover: all four partitioning models, all three Mg
diffusivity models (Van Orman 2014, Faak 2013, Audétat 2026), the melt offsets,
the complete (rim-to-rim) boundary, the upwind scheme, the weighted
(reduced chi-square) misfit, the sharp-step synthetic Mutch profile
(19,414 timesteps), and the fixed-core interior boundary — including a
deliberately truncated profile (dataset 3) short enough that the no-flux and
fixed-core options give measurably different timescales, which is what pins
that branch cross-language. Plus MATLAB `smoothdata('gaussian', w)` for
w = 2,4,5,8, and the three diffusivity expressions evaluated directly on an
X_An x T x aSiO2 grid.
The 3 forward-model cases cover the default (centered, no-flux core),
upwind + complete (rim-to-rim), and Audétat-diffusivity branches, each with 3
snapshot times.
Partitioning and smoothing agree to ~1e-15 (machine precision); diffusion
outputs (fitting and forward) agree to better than 1e-6.

Note: the step-2 custom-initial-condition graft in `laplage_diffusion_batch.py`
(`compute_P_custom`) and the forward notebook's `make_forward_P` are, like
`computeP`/`makeForwardP` in the MATLAB GUIs, orchestration logic built on top
of the validated `compute_partitioning`/`diffusion_core`/`diffusion_forward` --
not themselves part of `reference_values.json`/`test_regression.py`. They were
checked by an independent recomputation instead (outer `rim_pos` nodes match a
fresh rim-equilibrium value; interior nodes match the carried-over shape
exactly), and exercised end-to-end by headless functional tests of both
notebooks.
