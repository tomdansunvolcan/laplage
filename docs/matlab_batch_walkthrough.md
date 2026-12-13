# MATLAB batch fitting — walkthrough

This walks through `Matlab version/laplage_diffusion_gui_batch.m`, the bulk fitting
tool: load a spreadsheet of many profiles, Monte Carlo fit each one's diffusion
timescale against its real EPMA Mg data, one at a time or all at once.

---

## 1. Opening and running

1. Make sure the `Matlab version` folder is on your MATLAB path (it needs
   `compute_partitioning.m`, `diffusion_core.m`, and `laplage_appname.m`, which live
   next to the GUI file).
2. Run:
   ```matlab
   laplage_diffusion_gui_batch
   ```
Or press the play button

![alt text](images/matlab_batch_walkthrough/play_button.png)

3. A window titled **"LAPLAGE-slgm26 -- Batch fitting"** opens: a **Controls** panel on
   the left, and a tabbed plot area on the right (**Partitioning** / **Diffusion
   output**). Everything is greyed out until a dataset is loaded.

![alt text](images/matlab_batch_walkthrough/empty_window.png)
---

## 2. Loading a dataset

Click **"Load dataset (.xlsx)..."** and pick a cleaned spreadsheet with columns
`spot | profile | Mg (ppm) | x um | An (mol%)`. An optional **6th column** of
per-spot Mg 1-stdev (ppm) is supported: if present, it's used for the error bars on
the Mg-in-plagioclase-vs-x panels (blank cells fall back to the **Mg sigma** control);
the fit itself always uses the single global Mg sigma regardless.
![alt text](images/matlab_batch_walkthrough/load_button.png)

Mg is converted ppm → wt% automatically on load; An is used as-is (mol%). Once loaded,
the dataset label updates to e.g. `Mutch2021_profiles.xlsx (23 profiles)`, and the
status line tells you where the two output CSVs (§9) will be written.

![alt text](images/matlab_batch_walkthrough/window_partitioning.png)
---

## 3. Navigating between profiles

Three ways to move between profiles, right under the load buttons:
- **`< Prev`** / **`Next >`** — step one profile at a time.
- **Go to profile #** — jump directly to a profile number.

![alt text](images/matlab_batch_walkthrough/next_previous.png)

**Each profile remembers its own settings.** Every control described in §5 below (and
the MC settings), plus whatever fit results exist for it, are stored per-profile. When
you navigate to a profile you've never visited, it inherits the settings of whichever
profile you were just on — so tweaking a setting and stepping through several profiles
carries that change forward until you deliberately change something else. A profile
that already has a stored fit result re-displays its Diffusion output tab
automatically when you navigate back to it.

---

## 4. Loading parameters from CSV

**"Load parameters from CSV..."** re-populates every matched profile's settings from a
prior `*_MC_summary.csv` — either one this GUI wrote (§9) or the Python port's
equivalent (same column convention). This is for after a large run (say 40 profiles)
where you realize a handful need different settings: point this at the previous
summary CSV, adjust just the profiles that need it, then **Run ALL profiles** (§6)
again instead of starting over.

Matching is by profile **name** (case-insensitive, trimmed) — not by row order or
profile number, so it's robust to the dataset being re-loaded or re-ordered. The
status line reports how many profiles were matched (e.g. *"Loaded parameters for
38/40 profile(s)..."*) and lists any names from the file that weren't found in the
currently-loaded dataset, so you can catch typos or a mismatched file immediately.

A profile whose parameters were just loaded this way is protected from being silently
overwritten by "inherit the previous profile's settings" (§3) — its loaded values
stick until you change them yourself.

> 📸 The status line after a parameters-CSV load, showing the matched count.

---

## 5. Setting parameters

1. **Partition model** — Bindeman 1998, Mutch 2022, Custom, Dohmen & Blundy 2014.
   **Custom** enables **Custom A** / **Custom B** below it (defaults -34100 / -17400).
2. **SiO2 melt (wt%)** — default 65. Used by Mutch and Dohmen & Blundy.
3. **T mean (C)** / **T sigma (C)** — default 970 / 50. The mean temperature and its
   Monte-Carlo spread — every MC sample draws its own T from this normal distribution.
4. **D_Mg model** / **aSiO2 (for D_Mg)** — the Mg diffusivity law. *Van Orman 2014* is
   the default (depends on An and T; calibrated An23–93, 800–1150 °C, in experiments
   buffered near aSiO2 = 1). *Faak 2013* depends on T and aSiO2 but not An (calibrated
   An51–68, 1100–1200 °C, aSiO2 ≈ 0.55–1). *Audétat 2026* is a joint fit to both data
   sets and depends on An, T and aSiO2. **aSiO2** is the silica activity relative to
   quartz (1 = quartz-saturated) and is greyed out for Van Orman. The result line names
   the model used and warns when T, the profile's An range or aSiO2 lies outside that
   model's experimental calibration (values are never clamped).
   Both values are remembered per profile and written to the summary CSV (`D_model`,
   `aSiO2` columns); summary CSVs from earlier versions, which lack these columns, load
   as Van Orman.
5. **rim_pos (nodes)** — slider; how many rim nodes define the initial melt "step,"
   reconstructed from the data (see the top-right Partitioning panel). Range adapts to
   the current profile's node count. Below the slider, a numeric entry box next to the
   live `rim_pos = N` readout lets you type an exact node number directly — useful when
   a profile has hundreds of nodes and fine slider control is impractical.
6. **Rim melt offset (wt%)** / **Interior melt offset (wt%)** — default 0 / 0. Unlike
   the forward tool, this fitting GUI derives its rim/interior melt equilibrium values
   *from the EPMA data itself* — these two fields are manual **offsets** added on top
   of that data-derived value, for cases where you have independent reason to think
   the true melt composition differs slightly from what the rim/interior data implies.
7. **Use fits as step-2 initial condition** / **Use these as the initial condition
   (step 2)** — see §8 (multi-episode workflow) — skip on a first run.
8. **Boundary conditions** — a dropdown with three options. The rim (first node) is
   always a Dirichlet melt reservoir; this sets what happens at the *far* end of the
   traverse.
   - *Core: no-flux (partial)* — the default. A Neumann boundary: the crystal beyond
     the end of the traverse is taken to be in local partitioning equilibrium with the
     last measured node. Exact if the profile ends at the crystal centre.
   - *Core: fixed at initial (partial)* — a Dirichlet boundary pinned at the inferred
     initial core composition, i.e. the unmeasured crystal acts as an unlimited
     reservoir.
   - *Rim-to-rim (complete)* — for a complete crystal cross-section: both ends are
     pinned to the rim melt, with a step at both ends.

   The two partial-profile options are the limiting cases of *no* exchange and
   *unlimited* exchange with the unmeasured part of the crystal, so they bracket the
   plausible range. See the **interior BC influence** diagnostic in §7 for when the
   choice actually matters.
9. **Upwind advection (vs centered)** — off by default (centered). Tick if a sharp An
   step makes the centered scheme oscillate.
10. **An smooth window** — default 1 (no smoothing). Gaussian smoothing on the raw An
    profile; avoid across a sharp Mutch-model transition.
11. **Mg sigma (wt%)** — default 0.0020. The analytical Mg uncertainty: sets both the
    MC noise added to Mg at each sample, and (with sigma_x below) the fit's misfit
    metric.
12. **Spatial sigma_x (um)** — default 0. Positional uncertainty. If > 0, the misfit
    becomes the effective-variance reduced chi-square (down-weights steep gradients by
    the amount sigma_x justifies) instead of plain RMSD.
13. **Duration (yr)** — default 10. Maximum trial time the fit searches over.
14. **N samples** — default 1000. Number of Monte Carlo realizations for **Full Monte
    Carlo** / **Run ALL profiles**.
15. **MC seed (blank = auto)** — the random seed for the Monte Carlo. Left blank, every
    run uses a new seed, which is shown at the end of the result line ("seed …") and
    saved in the `seed` column of the summary CSV. Typing that number back in (or
    reloading the CSV with **Load parameters from CSV**) reproduces the run exactly. A
    fixed seed is remembered per profile like the other settings; profiles run with
    the same seed share the same random draws. MATLAB and Python use different
    generators, so the same seed gives different (but equally valid) draws in the two.

Changing any parameter (except the MC-only ones: T sigma, Mg sigma, sigma_x, duration,
N, seed) immediately redraws the Partitioning tab.

In the example below, **profile 2/23** is selected (HOR_1_C1_P2), the **Custom** partitioning model is chosen, **SiO2 (wt%)** is set to 50 wt.%, **T mean (C)** is set to 1190, **T sigma (C)** is set to 25, the **rim position** slider is set to node 9, **Boundary conditions** is left at *Core: no-flux (partial)*, **upwind advection** is chosen to maintain numerical stability for the abrupt step-like change in An of the example profile 2, **Mg sigma** is taken as 0.005 wt.%. 

![alt text](images/matlab_batch_walkthrough/window_partitioning_filled.png)
---

## 6. Running a fit

Three buttons, increasing in scope:

- **Quick preview (1 fit)** — one deterministic fit (mean T, no noise) at the current
  parameters. Fast; good for checking parameters before committing to a full MC run.
  Does *not* write the CSVs.

In the example, we left the default Duration of 10 yr, which was sufficient. If the misfit vs. time plot has not reached a minimum, this duration needs to be increased. 

![alt text](images/matlab_batch_walkthrough/quick_preview_run.png)

- **Full Monte Carlo (this profile)** — runs the full `N samples` Monte Carlo for the
  *current* profile only, updates both CSVs (§9) with this profile's result, and
  switches to the Diffusion output tab.

In the example, the duration was increased to 20 yr to accomodate the tail end of longer timescales calculated as the script cycles through T and other parameter variations. The number of samples N was left to 1000.

![alt text](images/matlab_batch_walkthrough/monte_carlo_run.png)

- **Run ALL profiles** — runs Full Monte Carlo for *every* profile in the dataset, each
  at its own stored parameters (§3), with a cancelable progress dialog. Any profile
  you never visited/customized uses whatever parameters were active when you clicked
  this button. Writes both CSVs once, at the end, covering every fit that has ever
  completed (including earlier per-profile runs).

The bold result line reports median timescale, the ~68% range (median/GSD to
median×GSD — see the note on geometric SD in the Python README if you want the
statistical reasoning), and the fit quality (reduced chi-square if Mg sigma-weighted,
otherwise RMSD). In this case, a warning appears stating that the temperature selected is outside the D calibration range.

![alt text](images/matlab_batch_walkthrough/outputs.png)
---

## 7. Reading the Diffusion output tab

- **top-left (stack)** — Mg-in-plagioclase vs position: initial, final-equilibrium,
  best-fit curve, and the EPMA data with error bars. A light grey curve labelled
  *t_max* shows the model at the **full duration you entered**, i.e. how much further
  it would keep evolving past the best fit — useful for checking that the duration
  comfortably brackets the minimum. A red shaded band (if a MC run has been done)
  shows the 95% range of MC best-fit profiles.
- **middle (stacked under it)** — the An profile, for reference.
- **bottom of left stack** — the same fit in fictive-melt space.
- **top-right** — misfit (RMSD or reduced chi-square) vs trial time, with the best-fit
  time marked.
- **bottom-right** — the Monte-Carlo timescale distribution histogram (log-spaced
  bins), only populated after a Full MC run.

The results line under the controls also reports the **interior BC influence**: how far
the last node of the profile drifted from its initial value by the best-fit time, as a
percentage of the initial profile range. Below ~1–2 % the diffusion front never reached
the end of the traverse, so the timescale does not depend on which interior boundary
condition was used. Above that the run is flagged, and it is worth repeating it with the
other core option and reporting the spread in timescales rather than a single value.

---

## 8. Saving, exporting, and the 2-step (multi-episode) workflow

For this second example, we use **profile 10/23** (SKU_4_C2_P2), which shows complexity beyond simple 1-step diffusion histories. The Mg profile shows a 'shoulder' profile, reverse then normal. We will first run a model through the interior portion before running a second model for the last rim gradient.

![alt text](images/matlab_batch_walkthrough/2step_load_window.png)

We set the **rim position** to node 11, change the **Rim melt offset (wt%)** to 1.2 to broadly match the higher Fictive melt Mg portion of the profile, set **Duration** to 1 yr, and press **Quick preview**. The Diffusion Output tab shows that barely any diffusion is required to explain the narrow gradient in the interior.

![alt text](images/matlab_batch_walkthrough/2step_quick_preview.png)

- **Export figures (PDF)** — saves the current Partitioning and Diffusion-output tabs
  as two PDFs next to the input spreadsheet (§9).
- **Save best-fit profile...** — after a fit, saves the best-fit curve as a new
  `An.mat` / `x.mat` / `Mg_epma.mat` triplet in a folder you choose.
- **Use fits as step-2 initial condition** — for *every* profile in the dataset,
  computes a quick deterministic fit at that profile's own stored parameters and
  stores its best-fit curve as that profile's initial condition for a second episode
  (works whether or not you've run Full MC/Run ALL for a given profile yet — it only
  needs stored parameters, which every profile has from load time). This
  automatically ticks **"Use these as the initial condition (step 2)"**.

To run an actual 2-step model:
1. Click **Use fits as step-2 initial condition** (does all profiles at once — no
   need to save/reload manually like the forward tool).

2. Adjust parameters for episode 2 — typically the rim melt offset, since that's the
   new condition you're modeling — either per-profile by navigating and editing, or in
   bulk via **Load parameters from CSV** (§4) if you've prepared a CSV with the new
   episode's settings.

For our example, we readjust the **rim position** to the first node, and set the **Rim melt offset (wt%)** back to 0.

![alt text](images/matlab_batch_walkthrough/2step_load_fits.png)

1. Click **Quick preview**, **Full Monte Carlo**, or **Run ALL profiles** again. The
   fit still targets each profile's real EPMA data throughout — only the *initial
   condition* changed, not what's being fit against. The outer rim_pos nodes are
   re-equilibrated to the new rim melt condition; the interior carries over the step-1
   shape.

In the example below, a full Monte Carlo was run. The best fit Mg profile is adequate. In detail, the interior gradient seems now to be sharper than the model fit, implying that the user should enter a duration shorter than the best fit timescale obtained during step 1 to account for added diffusion that happens during step 2.

![alt text](images/matlab_batch_walkthrough/2step_monte_carlo.png)

---

## 9. Outputs — what's created, and where

All outputs are written **next to the loaded spreadsheet**.

| Action | Files written |
|---|---|
| Full Monte Carlo (this profile) / Run ALL profiles | `<file>_MC_summary.csv` (one row per fitted profile: every parameter, including the interior boundary condition and the Monte Carlo seed used, + median/mean/std/geomean/percentiles/GSD/chi2red/RMSD and the interior BC influence) and `<file>_MC_timescales.csv` (columns = profile names, rows = the N raw MC timescales) — both rewritten in full each time either button runs |
| Export figures (PDF) | `<dataset>_<profile>_partitioning.pdf`, `<dataset>_<profile>_diffusion.pdf` |
| Save best-fit profile | `An.mat`, `x.mat`, `Mg_epma.mat` in a folder you choose |

`<file>_MC_summary.csv` is also exactly the format **Load parameters from CSV** (§4)
reads back in — so the natural loop is: Run ALL → review the summary CSV → fix a few
profiles' parameters (by hand in the GUI, or by editing the CSV directly) → Load
parameters from CSV → Run ALL again.
