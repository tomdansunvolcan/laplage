# MATLAB forward model — walkthrough

This walks through `Matlab version/laplage_diffusion_gui_forward.m`, the pure
forward-modeling tool: no EPMA Mg data is fit here — you supply the rim/interior melt
composition directly, and the app integrates the Mg-in-plagioclase diffusion equation
forward in time, showing you snapshots at up to three timescales you choose.

---

## 1. Opening and running

1. In MATLAB, make sure the `Matlab version` folder is on your path (it needs
   `compute_partitioning.m`, `diffusion_forward.m`, and `laplage_appname.m`, which live
   next to the GUI file — `addpath` that folder, or just `cd` into it).
2. Run:
   ```matlab
   laplage_diffusion_gui_forward
   ```
![alt text](images/matlab_forward_walkthrough/play_button.png)

3. A window titled **"LAPLAGE-slgm26 -- Forward model"** opens: a **Controls** panel on
   the left, and a tabbed plot area on the right (**Partitioning** / **Forward model**
   tabs). Nothing is loaded yet — the status line reads *"Load a profile folder or test
   dataset to begin."* and all the run/export controls are greyed out.

![alt text](images/matlab_forward_walkthrough/empty_window.png)

---

## 2. Loading data

There are two ways to load an An/x profile — the two buttons at the very top of the
Controls panel.

### Option A — a single profile folder
Click **"Load profile folder..."** and pick a folder containing `An.mat` and `x.mat`
(the `x` values are node positions in µm; the two files must have the same number of
points). This loads exactly one profile. (Mg is not needed here — this tool doesn't fit
data — but if you separately have `Mg_epma.mat` in that folder, it's simply ignored.)

![alt text](images/matlab_forward_walkthrough/load_profile_button.png)

### Option B — a multi-profile test dataset (.xlsx)
Click **"Load test dataset (.xlsx)..."** and pick a cleaned spreadsheet with columns
`spot | profile | Mg | x um | An (mol%)` (5 columns; the Mg column is ignored — this is
the same cleaned format the fitting GUIs use, e.g. the files in `Example datasets/`).
Every distinct value in the `profile` column becomes a separate profile you can step
through. In this example, the Example `datasets/Synthetic profiles/Synthetic_profiles_forward.xlsx` is used.

![alt text](images/matlab_forward_walkthrough/load_xlsxprofile_button.png)

Either way, once loading succeeds the profile label under the load buttons updates to
something like `1/9:  step_below_30_40  (451 nodes)`, the rim_pos slider's range
adjusts to the number of nodes in that profile, and the **Partitioning** tab draws
automatically. 

![alt text](images/matlab_forward_walkthrough/load_profile_window.png)

---

## 3. Navigating between profiles

If you loaded a multi-profile spreadsheet (Option B), use **`< Prev`** / **`Next >`**
to step through profiles one at a time. Each time you move to a new profile:
- the rim_pos slider's range/ticks are rebuilt for that profile's node count (and reset
  to 3 if the previous rim_pos no longer fits). In the synthetic profile that loads by default, there are 451 x nodes and we can set the rim position to node 150. We can also set **Boundary conditions** to *Rim-to-rim (complete)* since the profile goes from one side of the crystal to the other (see §5.10 below).
- any custom initial profile you'd loaded is cleared (see §5.9 below) — it was built
  for the previous profile's node count and won't generally match the new one,
- the Partitioning tab redraws for the new profile, and the Forward model tab is
  cleared (you'll need to click **Run forward model** again for this profile).

For a single-folder load (Option A) there's only one profile, so Prev/Next have
nothing to do.

---

## 4. The Partitioning tab

This tab always reflects your *current* parameter settings, live — it updates the
moment you change any control, before you've even run the forward model. Four panels:

- **top-left** — the partitioning-model curve (RTlnK vs An) with dotted lines marking
  the current profile's An range,
- **top-right** — the reconstructed melt Mg profile (initial step vs the flat final/rim
  value), with a dashed red line marking where the rim step sits,
- **bottom-left** — the corresponding Mg-in-plagioclase curves (initial vs final
  equilibrium),
- **bottom-right** — the An profile itself (raw + smoothed).

Use this tab to sanity-check your parameters *before* running the actual diffusion —
e.g. does the rim step look like it's where you expect, is the partitioning curve
reasonable for this profile's An range.

![alt text](images/matlab_forward_walkthrough/load_profile_window.png)

---

## 5. Setting parameters

All of these live in the Controls panel, in order top to bottom:

1. **Partition model** — dropdown: Bindeman 1998, Mutch 2022, Custom, Dohmen & Blundy
   2014. Selecting **Custom** enables the two fields below it.
2. **Custom A** / **Custom B** — the linear partitioning coefficients used only when
   Partition model = Custom (they're greyed out otherwise). Defaults: -34100 / -17400.
3. **SiO2 melt (wt%)** — default 60. Used by the Mutch and Dohmen & Blundy models.
4. **T (C)** — default 1000. Temperature used throughout (partitioning and diffusivity).
5. **D_Mg model** / **aSiO2 (for D_Mg)** — the Mg diffusivity law. *Van Orman 2014* is
   the default (depends on An and T; calibrated An23–93, 800–1150 °C, in experiments
   buffered near aSiO2 = 1). *Faak 2013* depends on T and aSiO2 but not An (calibrated
   An51–68, 1100–1200 °C, aSiO2 ≈ 0.55–1). *Audétat 2026* is a joint fit to both data
   sets and depends on An, T and aSiO2. **aSiO2** is the silica activity relative to
   quartz (1 = quartz-saturated) and is greyed out for Van Orman. The result line names
   the model used and warns when T, the profile's An range or aSiO2 lies outside that
   model's experimental calibration (values are never clamped).
6. **rim_pos (nodes)** — slider; how many nodes at the rim make up the initial melt
   "step" (see the top-right Partitioning panel). Its range depends on the loaded
   profile's node count.
7. **Rim melt Mg (wt%)** — default 1.0. The melt composition in equilibrium with the
   rim — this is the *final* state the model diffuses toward, and stays fixed at the
   rim boundary throughout the run.
8. **Interior melt Mg (wt%)** — default 2.0. The melt composition setting the
   *initial* interior plateau (before any diffusion).
9. **Load initial Mg profile...** / **Use loaded profile as initial condition** — see
   §7 below (multi-episode / 2-step workflow) — skip this on a first run.
10. **Boundary conditions** — a dropdown with three options. The rim (first node) is
    always a Dirichlet melt reservoir; this sets what happens at the *far* end of the
    traverse.
    - *Core: no-flux (partial)* — the default. A Neumann boundary: the crystal beyond
      the end of the traverse is taken to be in local partitioning equilibrium with the
      last node. Exact if the profile ends at the crystal centre.
    - *Core: fixed at initial (partial)* — a Dirichlet boundary pinned at the inferred
      initial core composition, i.e. the unmeasured crystal acts as an unlimited
      reservoir.
    - *Rim-to-rim (complete)* — for a *complete* crystal cross-section (rim-to-rim, not
      just rim-to-core): the model pins **both** ends to the rim melt value and puts the
      step at both ends.

    The two partial-profile options bracket the plausible interior behaviour (no
    exchange versus unlimited exchange with the unmeasured part of the crystal).
11. **Upwind advection (vs centered)** — off by default (centered, 2nd-order). Tick
    this if your An profile has a very sharp step and the centered scheme produces
    visible oscillations near it — upwind is more numerically robust but more
    diffusive/dissipative. For many of the synthetic profiles accompanying the codes, abrupt changes in An force us to use upwind.
12. **An smooth window** — default 1 (no smoothing). A Gaussian smoothing window
    applied to the raw An profile before anything else uses it; only useful for noisy
    An data, and best avoided across a sharp Mutch-model transition (it can manufacture
    spurious features).

Every change to any of these (except the three times below) immediately redraws the
Partitioning tab so you can see the effect before running anything.

In the example below, the **Mutch2022** partitioning model is chosen, the **rim position** slider is set to node 150, **Boundary conditions** is set to *Rim-to-rim (complete)*, and **upwind advection** is chosen to maintain numerical stability for the abrupt step-like change in An of the example profile 1. **Rim melt Mg (wt%)** is set to 1.92 wt.% and **Interior melt Mg (wt%)** is set to 2.62 wt.%.

![alt text](images/matlab_forward_walkthrough/window_partitioning_filled.png)

---

## 6. Entering snapshot times and running

Three fields, **Time 1 / 2 / 3 (yr)** (defaults 0.3 / 1.37 / 13.7): the timescales
(in years) at which you want a snapshot of the diffusing profile. Any of the three can
be left at 0 (or a negative value) to skip that slot — you need at least one positive
time. 

Click **Run forward model**. The app:
1. re-draws the Partitioning tab one more time (to guarantee it reflects the exact
   parameters used),
2. integrates the diffusion equation once, from the initial profile up to the
   longest requested time, capturing a snapshot at each requested time (the *nearest*
   simulation step — so the actual snapshot time can differ very slightly from what
   you typed, which is why the result line reports the actual times used),
3. switches you to the **Forward model** tab automatically and displays the result.

The bold result line under the status area reports the actual snapshot times and the
simulation's internal time step, e.g. *"Snapshots at 0.3 yr, 1.37 yr, 13.7 yr (dt =
0.0145 days)"*.

For the example below, we entered 0.1, 0.5, and 1 yr.

![alt text](images/matlab_forward_walkthrough/window_model_run.png)
---

## 7. Reading the Forward model tab

Six panels:
- **top-left** — Mg-in-plagioclase vs position: initial, final-equilibrium, and one
  colored curve per snapshot time (early → late, yellow → orange → dark red).
- **top-middle** (stacked under it) — the An profile, for reference.
- **top-right of the left column** — the same snapshots in "fictive melt" space
  (u = C·e⁻q — the transformed variable the diffusion equation is actually solved in).
- **bottom-left** — cell Péclet number (|V|·dx/D) vs position, with a dashed line at
  the centered-scheme stability limit (2). If your curve goes well above that line and
  you're using centered advection, that's a sign to try **Upwind advection** instead.
- **right column, top** — Mg vs An (initial / snapshots / final), useful for seeing how
  each point is moving relative to the partitioning-model curve.
- **right column, bottom** — An vs apparent RTlnK: points that have reached local
  equilibrium sit on the grey partitioning curve; vertical offset from it indicates
  ongoing disequilibrium.

---

## 8. Saving results

- **Export figures (PDF)** — saves the current Partitioning and Forward-model tabs as
  two PDFs, named `<profile>_forward_partitioning.pdf` and `<profile>_forward.pdf`,
  next to the loaded data (see §10 for exactly where).
- **Save longest-time profile...** — after a run, saves the *longest*-time snapshot as
  a new `An.mat` / `x.mat` / `Mg_epma.mat` triplet in a folder you choose. This is the
  starting point for a second diffusion "episode" — see §9.

---

## 9. Running a 2-step (multi-episode) model

This lets you chain two diffusion episodes: e.g. model an early period at one rim melt
composition, then a later period where the rim melt composition changed.

1. Run the forward model once (§6) — this is "episode 1."
2. Click **Save longest-time profile...** and save it to a new folder (§8). This
   captures episode 1's longest-time result as a full An/x/Mg triplet.
3. Click **Load initial Mg profile...** and select *that same folder*. The app reads
   its `Mg_epma.mat` (checking it has the same number of nodes as the current
   profile), and the **"Use loaded profile as initial condition"** checkbox becomes
   enabled and automatically ticked. The label under it confirms
   *"Custom initial profile loaded (N nodes)"*.
4. With that checkbox ticked, the model no longer reconstructs a rim/interior step
   from **Rim melt Mg** / **Interior melt Mg** — instead it starts *exactly* from the
   loaded profile shape. Change **Rim melt Mg** to the new episode's rim condition (and
   any other parameters you want for episode 2 — T, rim_pos, boundary conditions, upwind, new
   snapshot times), then click **Run forward model** again.
5. The Forward model tab now shows episode 2's evolution starting from episode 1's
   final shape, diffusing on toward the new rim condition.

In the example below, the rim equilibrium Mg concentration **Rim melt Mg (wt%)** was changed to 3.

![alt text](images/matlab_forward_walkthrough/2step_model_partitioning.png)

You can repeat this any number of times (episode 3 from episode 2's saved output, and
so on). Loading a new profile (§2) or navigating to a different profile (§3) always
clears the loaded custom initial condition, since it's tied to a specific node count
and shape.

![alt text](images/matlab_forward_walkthrough/2step_model_results.png)
---

## 10. Outputs — what's created, and where

| Action | Files written | Location |
|---|---|---|
| Export figures (PDF) | `<profile>_forward_partitioning.pdf`, `<profile>_forward.pdf` | Next to the loaded data: the profile folder (Option A) or the folder containing the loaded spreadsheet (Option B) |
| Save longest-time profile | `An.mat`, `x.mat`, `Mg_epma.mat` | A folder you choose in the save dialog (defaults to browsing from the same folder the current data was loaded from) |

Nothing is written automatically — every output requires you to click one of the two
buttons above and (for saving a profile) choose a destination folder.
