# Python forward model notebook — walkthrough

This walks through `Python version/laplage_diffusion_forward_explorer.ipynb`, the
notebook counterpart to the MATLAB forward GUI: pure forward modeling, no fitting.

---

## 1. Opening and running

1. `pip install jupyterlab ipywidgets` (plus `numpy scipy pandas matplotlib`, if not
   already installed).
2. From `Python version/`, launch `jupyter lab` and open
   `laplage_diffusion_forward_explorer.ipynb`.
3. Menu **Run ▸ Run All Cells**. This builds the control panel, loads the default
   example dataset (`Example datasets/Synthetic profiles/Synthetic_profiles_forward.xlsx`),
   and runs a forward model on the first profile automatically — so you see a complete
   working example immediately.

By default the Synthetic_profiles_forward spreadsheet is loaded and the parameter panel should look like this:

![alt text](images/python_forward_walkthrough/panel_load.png)

In the example below, **profile 1/9** is selected (step_below_30_40), the **Mutch2022** partitioning model is chosen, **SiO2 (wt%)** is set to 60 wt.%, **T mean (C)** is set to 1000, the **Rim melt Mg wt.%** is set to 1.92, the **Interior melt Mg wt.%** is set to 2.62, slider is set to node 150, **Boundary conditions** is set to *Rim-to-rim (complete)*, and **upwind advection** is chosen to maintain numerical stability for the abrupt step-like change in An of the example profile. 

Three run times can be selected to see the progression of diffusion, here set to 0.1, 0.5 and 1 yr.

![alt text](images/python_forward_walkthrough/example_panel_load.png)

If anything looks stuck or inconsistent partway through your own edits, **Kernel ▸
Restart Kernel and Run All Cells** is the standard fix.

---

## 2. Loading data

As with the batch notebook, there's no file-browser dialog — type or paste a path into
**Data path** and click **Load data**. Two kinds of path work:

- **A folder** containing `An.mat` + `x.mat` (only the An-x shape is used — no Mg data
  needed, this tool doesn't fit anything).
- **A cleaned 5-column spreadsheet** (`spot | profile | Mg (ignored) | x um | An
  (mol%)`) — e.g. `Example datasets/Synthetic profiles/Synthetic_profiles_forward.xlsx`,
  the default. Once
  loaded, **`< Prev` / `Next >`** and the **Profile** dropdown appear.

---

## 3. Navigating between profiles

Use **`< Prev`** / **`Next >`**, or pick directly from the **Profile** dropdown (both
stay in sync with each other). Each time you move to a different profile:
- the rim_pos slider's range is rebuilt for that profile's node count,
- any loaded custom initial profile (§4) is cleared, since it was built for the
  previous profile's shape and generally won't match the new one,
- the Partitioning figure redraws, and the Forward-model figure is cleared until you
  click **Run forward model** again for the new profile.

Unlike the batch notebook, parameters here are **not** remembered per-profile — they
stay at whatever you last set them to as you navigate (this matches the MATLAB forward
GUI's behavior, which also has no per-profile memory for the forward tool).

---

## 4. Setting parameters

1. **Partition** / **Custom A** / **Custom B** — same four models as the other tools;
   Custom A/B only matter when Partition = Custom.
2. **SiO2 melt** (default 60) / **T (C)** (default 1000) / **rim_pos** (slider, range
   adapts to the loaded profile).
3. **D_Mg model** / **aSiO2** — the Mg diffusivity law (*Van Orman 2014*, the default;
   *Faak 2013*; *Audétat 2026*) and the silica activity used by the latter two, identical
   to the MATLAB forward GUI. The status line names the model and warns when it is used
   outside its calibration.
4. **Rim melt Mg** (default 1.0) / **Interior melt Mg** (default 2.0) — unlike the
   fitting tools, these are **absolute** melt Mg values you supply directly (there's no
   EPMA data here to derive them from): Rim melt Mg is the *final* state the model
   diffuses toward and stays fixed at the rim throughout; Interior melt Mg sets the
   *initial* interior plateau.
5. **Init folder** + **Load initial Mg profile...** / **Use loaded profile as initial
   condition** — load a previously-saved profile as the starting shape instead of
   reconstructing a rim/interior step; see §7 (multi-episode workflow).
6. **Boundary conditions** — a dropdown with three options, identical to the MATLAB
   forward GUI. The rim (first node) is always a Dirichlet melt reservoir; this sets
   the *far* end of the traverse: *Core: no-flux (partial)* (the default Neumann
   boundary), *Core: fixed at initial (partial)* (Dirichlet, pinned at the inferred
   initial core), or *Rim-to-rim (complete)* (both ends pinned to the rim melt). The
   two partial options bracket the plausible interior behaviour.
7. **Upwind advection (vs centered)** / **An smooth** — same meaning as every other
   tool in this project.

Changing any of these except the three times below redraws the Partitioning figure
immediately.

---

## 5. Entering snapshot times and running

**Time 1 / 2 / 3 (yr)** (defaults 0.3 / 1.37 / 13.7) — up to three snapshot times; set
any to 0 to skip that slot (at least one must be positive).
Here, set it to 0.1, 0.5, and 1 yr for the example.

Click **Run forward model**. This re-draws the Partitioning figure once more (to
guarantee it reflects the exact parameters used), integrates the diffusion equation
once up to the longest requested time, captures a snapshot at each requested time (the
*nearest* simulation step), and draws the Forward-model figure. The status line reports
the actual snapshot times used and the simulation's internal time step, e.g.
*"Snapshots at 0.1 yr, 0.5 yr, 1 yr (dt = 0.0145 days)"*.

For the example loaded, running the model yields the following figures:

![alt text](images/python_forward_walkthrough/run_forward_model.png)

---

## 6. Reading the figures

**Partitioning** (2×2): the partitioning-model curve with the profile's An range
marked; the reconstructed (or loaded) melt Mg profile with the rim-step marker; the
initial/final Mg-in-plagioclase curves; the raw + smoothed An profile.

**Forward model** (2×3, appears after a run): Mg-in-plagioclase vs position with one
colored snapshot per requested time (early → late); the An profile; the same snapshots
in fictive-melt space; cell Péclet number vs position (values above the dashed line at
2 with centered advection are a cue to try Upwind advection); Mg vs An for all
snapshots against the partitioning curve; An vs apparent RTlnK, showing how close each
point is to local equilibrium.

---

## 7. Saving results and the 2-step (multi-episode) workflow

**Save folder** + **Save longest-time profile...** — after a run, saves the
*longest*-time snapshot as a new `An.mat` / `x.mat` / `Mg_epma.mat` triplet in the
folder you type into **Save folder**.

To chain a second episode:
1. Run the forward model (§5) — episode 1.
2. Type a destination path into **Save folder** and click **Save longest-time
   profile...**. This writes episode 1's longest-time result as a full triplet.
3. Type *that same folder* into **Init folder** and click **Load initial Mg
   profile...**. The notebook reads its `Mg_epma.mat` (checking the node count
   matches), and **"Use loaded profile as initial condition"** becomes enabled and is
   ticked automatically — the status line confirms *"Custom initial profile loaded and
   enabled."*
4. With that box ticked, the model starts from the loaded shape instead of a fresh
   rim/interior step. Change **Rim melt Mg** to episode 2's new rim condition (and any
   other parameters you want for this episode), then **Run forward model** again.

Repeat for as many episodes as you like. Loading a new profile or navigating to a
different one (§3) always clears the loaded custom initial condition.

For our example, the 1yr step 1 final model is loaded as initial Mg for step 2. We change the Rim melt Mg to 3 wt.%. 

![alt text](images/python_forward_walkthrough/2step_partitioning.png)

We run the diffusion model and obtain the following results panel:

![alt text](images/python_forward_walkthrough/2step_diffusion_result.png)
---

## 8. Outputs — what's created, and where

Nothing is written automatically — only clicking **Save longest-time profile...**
writes anything, to exactly the folder you typed into **Save folder** (created if it
doesn't already exist):

| Action | Files written |
|---|---|
| Save longest-time profile | `An.mat`, `x.mat`, `Mg_epma.mat` in the folder typed into **Save folder** |

Unlike the MATLAB GUI, there's no figure-export button here — right-click a figure in
the output area to save it, or add a `fig.savefig(...)` call if you want this
scripted (`draw_partitioning`/`draw_forward` both hold onto the current figure).
