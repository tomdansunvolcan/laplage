# Python batch fitting notebook — walkthrough

This walks through `Python version/laplage_diffusion_explorer.ipynb`, the interactive
notebook counterpart to the MATLAB batch GUI (plus single-profile fitting). It's built
with `ipywidgets`, so it runs as a control panel + plots directly inside Jupyter.

---

## 1. Opening and running

1. `pip install jupyterlab ipywidgets` (plus `numpy scipy pandas matplotlib`, if not
   already installed).
2. From `Python version/`, launch `jupyter lab` and open
   `laplage_diffusion_explorer.ipynb`.
3. Menu **Run ▸ Run All Cells**. This does three things automatically: builds the
   control panel, loads a default example profile, and runs a quick fit on it — so you
   see a working example immediately, before touching anything.

If anything looks stuck or inconsistent partway through your own edits later, **Kernel
▸ Restart Kernel and Run All Cells** is the standard fix for notebooks in general.

---

## 2. Loading data

Unlike the MATLAB GUIs, there's no file-browser dialog here — you type or paste a
path into the **Data path** field, then click **Load data**. Two kinds of path work:

- **A folder** containing `An.mat`, `x.mat`, `Mg_epma.mat` (single profile). An
  optional `Mg_sigma.mat` next to it (same length/units as Mg) adds per-node error
  bars on the Mg-vs-x panels.
- **A cleaned `.xlsx`/`.csv`** with columns `spot, profile, Mg (ppm), x um, An (mol%)`
  (and an optional 6th column of per-spot Mg 1-stdev, ppm) — the multi-profile case.
  Once loaded, the **Profile** dropdown appears next to the checkbox above it.

Tick **Mg in ppm (convert to wt%)** *before* loading if your `.mat`-folder data is in
ppm — for `.xlsx`/`.csv` loads this is ticked automatically (cleaned sheets store ppm).

In the walkthrough example used here, the Mutch2021_profiles.xlsx spreadsheet is used.

![alt text](images/python_batch_walkthrough/load_window.png)

---

## 3. Navigating between profiles

If you loaded a spreadsheet, use the **Profile** dropdown to switch profiles.

**Each profile remembers its own settings** — every control in §5 is stored
per-profile, exactly like the MATLAB batch GUI: switching profiles saves your current
widget values back to the profile you're leaving, then restores the target profile's
own remembered values. A profile you've never visited inherits whatever the previous
profile had, until you change something for it specifically or load parameters for it
via CSV (§4).

---

## 4. Loading parameters from CSV

The **Params CSV** field + **Load parameters from CSV** button work exactly like the
MATLAB batch GUI's equivalent: point it at a prior `*_MC_summary.csv` (this notebook's
own output, or the MATLAB GUI's — same column convention) and it re-populates every
matched profile's settings, matched by profile **name** (case-insensitive, trimmed).
The status line reports how many profiles matched and lists any unmatched names.

As a convenience, this field auto-fills with a guess (`<dataset>_MC_summary_py.csv`
next to whatever you just loaded) the moment you load a spreadsheet — edit it if you
want to point at a different file.


---

## 5. Setting parameters

Same set as the MATLAB batch GUI, laid out in rows:

1. **Partition** — Bindeman 1998 / Mutch 2022 / Custom / Dohmen & Blundy 2014.
2. **Custom A** / **Custom B** — used only when Partition = Custom.
3. **SiO2 melt** / **T mean (C)** / **T sigma (K)** — melt SiO2 (default 65), mean
   temperature (default 970) and its Monte-Carlo spread (default 50).
4. **D_Mg model** / **aSiO2** — the Mg diffusivity law (*Van Orman 2014*, the default;
   *Faak 2013*; *Audétat 2026*) and the silica activity used by the latter two, identical
   to the MATLAB GUI (see its walkthrough §5 for each model's calibration range). The
   status line names the model and warns when it is used outside its calibration; both
   values are saved per profile and in the summary CSV (`D_model`, `aSiO2`).
5. **rim_pos** / **dMg rim** / **dMg init** — the rim-step slider, and manual offsets
   (default 0/0) added on top of the data-derived rim/interior melt equilibrium values
   (same "offset, not absolute value" semantics as the MATLAB batch GUI — see its
   walkthrough §5 if you want the full explanation).
6. **Boundary conditions** — a dropdown with three options, identical to the MATLAB
   GUI. The rim (first node) is always a Dirichlet melt reservoir; this sets the *far*
   end of the traverse: *Core: no-flux (partial)* (the default Neumann boundary, i.e.
   the crystal beyond the traverse is in local partitioning equilibrium with the last
   node), *Core: fixed at initial (partial)* (Dirichlet, pinned at the inferred initial
   core, i.e. an unlimited reservoir), or *Rim-to-rim (complete)* (both ends pinned to
   the rim melt). The two partial options bracket the plausible interior behaviour —
   see the `bc_influence` diagnostic in §7 for when the choice matters.
7. **Upwind advection (vs centered)** / **An smooth** — same meaning as MATLAB: upwind
   trades accuracy for robustness on sharp An steps; An smooth is a Gaussian window
   (1 = none).
8. **Mg sigma** / **sigma_x um** / **Dur. (yr)** / **N samples** — analytical Mg
   uncertainty (defaults 0.0020), spatial uncertainty (default 0, enables the
   effective-variance chi-square misfit if > 0), max trial duration (default 10 yr),
   and Monte Carlo sample count (default 1000).
9. **MC seed** — the random seed for the Monte Carlo. Left blank, every run uses a new
   seed, which is printed with the result ("seed …") and saved in the `seed` column of
   the summary CSV. Typing that number back in (or reloading the CSV with **Load
   parameters from CSV**) reproduces the run exactly. Profiles run with the same seed
   share the same random draws. The Python and MATLAB generators differ, so the same
   seed gives different (but equally valid) draws in the two. In the batch script,
   the same option is `SEED` in the `STEP1`/`STEP2` settings (None = automatic).

The partitioning plot updates live as you change most of these (the exceptions — T
sigma, sigma_x, duration, N, seed — only matter once you actually run a fit).

In the example below, **profile 2/23** is selected (HOR_1_C1_P2), the **Custom** partitioning model is chosen, **SiO2 (wt%)** is set to 50 wt.%, **T mean (C)** is set to 1190, **T sigma (C)** is set to 25, the **rim position** slider is set to node 9, **Boundary conditions** is left at *Core: no-flux (partial)*, and **upwind advection** is chosen to maintain numerical stability for the abrupt step-like change in An of the example profile 2. **Mg sigma** is set to 0.005 (50 ppm), and **Duration** to 1 yr.

![alt text](images/python_batch_walkthrough/window_partitioning_filled.png)

---

## 6. Running a fit

- **Quick fit (1 run)** — one deterministic fit at the current parameters; fast,
  useful for checking parameters before committing to a full run.

For our example profile, the quick fit yields the following results:

![alt text](images/python_batch_walkthrough/quick_fit.png)

- **Full Monte Carlo** — runs `N samples` Monte Carlo realizations for the *currently
  selected* profile, with a progress bar, and prints the median/GSD-range result.



- **Run ALL profiles** (in the "Batch / 2-step" section below the main controls,
  visible only after loading a spreadsheet) — runs Full Monte Carlo for *every*
  profile, each at its own remembered parameters (§3), and writes both output CSVs
  (§9). A profile never explicitly touched uses whatever its remembered defaults (or
  inherited/loaded-from-CSV values) are — it does **not** silently use whatever is
  currently showing in the widgets for a different profile.

Setting duration to 20 yr to ensure that the long timescale tail of the distribution is covered yields the following results window for a Monte Carlo run:

![alt text](images/python_batch_walkthrough/monte_carlo_results.png)

There's also a small **"Demonstration Monte Carlo"** cell further down the notebook
(`run_mc(n_override=200)`) that runs automatically on Run All Cells, just so the
notebook shows a complete worked example without you needing to click anything. For
real work, use the **Full Monte Carlo** button (default 1000 samples) instead.

---

## 7. Reading the plots

Two figures, each a 2×2 grid, redrawn after every run:

**Partitioning** (top): modeled vs EPMA RTlnK; the reconstructed melt Mg profile with
the rim-step marker; initial/final Mg-in-plagioclase; the raw + smoothed An profile.

**Diffusion** (bottom, after a fit): best-fit Mg profile vs the EPMA data (with a red
95% Monte-Carlo band, if a Full MC/Run ALL has completed), the same fit in fictive-melt
space, misfit vs trial time, and the MC timescale histogram (log-spaced, only
populated after a MC run). Both profile panels also carry a light grey *t_max* curve:
the model at the **full duration you entered**, showing how much further it would keep
evolving past the best fit.

Each fit also returns `bc_influence` — how far the last node drifted from its initial
value by the best-fit time, as a fraction of the initial profile range. Below ~1–2 %
the diffusion front never reached the end of the traverse and the timescale is
independent of the interior boundary condition; above that, repeat the run with the
other core option and report the spread rather than a single value. See the notebook's own "Reading the results" section at the
bottom for the statistical interpretation (median vs GSD range, reduced chi-square).

---

## 8. The 2-step (multi-episode) workflow

For this second example, we use **profile 10/23** (SKU_4_C2_P2), which shows complexity beyond simple 1-step diffusion histories. The Mg profile shows a 'shoulder' profile, reverse then normal. We will first run a model through the interior portion before running a second model for the last rim gradient. We set the **rim_pos** slider to node 11, change **dMg rim** to 1.2 to broadly match the higher Fictive melt Mg portion of the profile, and set **Dur. (yr)** to 1:

![alt text](images/python_batch_walkthrough/2step_window_partitioning.png)

Pressing **Quick fit**, the Diffusion figure shows that barely any diffusion is required to explain the narrow gradient in the interior.

![alt text](images/python_batch_walkthrough/2step_quickfit.png)

- **Use fits as step-2 init** — for every profile, computes a quick deterministic fit
  at that profile's own remembered parameters (chaining through any already-active
  step-2 init, so a 3rd episode can build on the 2nd) and stores the result as that
  profile's initial condition. Automatically ticks **"Use these as the initial
  condition (step 2)."** Works regardless of whether you've fit anything yet.

To run a 2-step model: click **Use fits as step-2 init**, adjust parameters for the
new episode (per-profile, or via a fresh **Load parameters from CSV**), then **Quick
fit**, **Full Monte Carlo**, or **Run ALL profiles** again — fitting still targets each
profile's real EPMA data, decoupled from the loaded initial shape.

For our example, we readjust **rim_pos** to the first node, and set **dMg rim** back to 0.

![alt text](images/python_batch_walkthrough/2step_newpartitioning.png)

In the example below, a full Monte Carlo was run. The best fit Mg profile is adequate. In detail, the interior gradient seems now to be sharper than the model fit, implying that the user should enter a duration shorter than the best fit timescale obtained during step 1 to account for added diffusion that happens during step 2.

![alt text](images/python_batch_walkthrough/2step_results_montecarlo.png)
---

## 9. Outputs — what's created, and where

All outputs go to the **Output folder** shown below the Quick fit / Full Monte Carlo
buttons. Left blank (the default), that is the folder of the loaded spreadsheet (or the
`.mat` folder); type another path to write elsewhere (it is created if needed). Every
save prints the full paths of the files it wrote in the status area. File names use the
`_py` suffix to distinguish them from the MATLAB GUI's own output on the same dataset;
for a spreadsheet, `<file>_<profile>` identifies the profile.

| Action | Files written |
|---|---|
| **Save figures** | `<file>_<profile>_partitioning.png/.pdf` and, once the profile has been fitted, `<file>_<profile>_diffusion.png/.pdf` (the figures currently shown, at 300 dpi) |
| **Export CSV** (after a Quick fit or Full Monte Carlo) | `<file>_<profile>_profile_py.csv` — x, An (raw and as used), Mg data and uncertainty, initial, equilibrium and best-fit Mg, the profile at the full duration, the same in fictive-melt space, and the 95% Monte Carlo band if one was run; `<file>_<profile>_summary_py.csv` — one row with the settings and results (same columns as the Run ALL summary, plus `t_bestfit_d`); `<file>_<profile>_MC_timescales_py.csv` — the best-fit time of every realization (Monte Carlo only) |
| **Run ALL profiles** | `<file>_MC_summary_py.csv`, `<file>_MC_timescales_py.csv` — same column convention as the MATLAB batch GUI's CSVs, so either tool can read the other's output back in via §4 |
