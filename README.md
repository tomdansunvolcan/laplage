# LAPLAGE

**LAPLAGE** (Mg-in-plagioclase diffusion chronometry) is a MATLAB + Python toolkit for
extracting magma residence/diffusion timescales from Mg-in-plagioclase concentration
profiles, using an apparent-melt formulation of the coupled An-Mg diffusion problem,
with four selectable partitioning models (Bindeman 1998, Mutch et al. 2022, a custom
linear model, and Dohmen & Blundy 2014).

Two workflows, in both languages:
- **Batch fitting** -- load a multi-profile spreadsheet, Monte Carlo fit each
  profile's diffusion timescale against its EPMA Mg data, with an optional 2-step
  (multi-episode) workflow and per-profile parameter memory.
- **Forward modeling** -- no fitting; supply An profile from spreadsheet, rim/interior melt Mg values and integrate the same diffusion physics forward to see what a profile would look like after a
  given time.

## Structure

| Folder | Contents |
|---|---|
| [`Matlab version/`](Matlab%20version/) | The MATLAB GUIs (`laplage_diffusion_gui_batch.m`, `laplage_diffusion_gui_forward.m`), a small start window that opens either one (`laplage_launcher.m`), their shared core functions (`compute_partitioning.m`, `diffusion_core.m`, `diffusion_forward.m`, `mg_diffusivity.m`, `nonuniform_fd.m`), and the script that builds the standalone app (`build_standalone.m`) |
| [`Python version/`](Python%20version/) | A verified Python (NumPy) port of the same core (`laplage_diffusion.py`), matching interactive notebooks (`laplage_diffusion_explorer.ipynb`, `laplage_diffusion_forward_explorer.ipynb`), a batch script, and the MATLAB-vs-Python regression test suite — see its own [README](Python%20version/README.md) for details |
| [`Example datasets/`](Example%20datasets/) | Cleaned multi-profile spreadsheets for trying out both workflows |

## Running LAPLAGE

There are three ways to run the GUIs:

1. **In MATLAB.** Open `Matlab version/` in MATLAB and run `laplage_launcher`, or run
   `laplage_diffusion_gui_batch` / `laplage_diffusion_gui_forward` directly. Only base
   MATLAB is needed (no toolboxes); the GUIs use components introduced in R2020a.
2. **Standalone app, without a MATLAB license.** Download the installer for your
   operating system (Windows or macOS on Apple silicon) from the release page and run it.
   On first install it downloads the free
   [MATLAB Runtime](https://www.mathworks.com/products/compiler/matlab-runtime.html) of the
   matching release, which needs a few GB of disk space and usually administrator rights.
   The app is not signed: on macOS, right-click it and choose **Open** the first time; on
   Windows, choose **More info → Run anyway** if SmartScreen warns. The first launch can take
   up to a minute.
3. **In Python.** Use the Jupyter notebooks in `Python version/`, which have the same
   features as the GUIs (see its [README](Python%20version/README.md)).

To build the standalone app yourself (requires MATLAB Compiler), run `build_standalone`
in `Matlab version/` on each operating system you want to support. MATLAB cannot build
for another operating system. The app and installer are written to `standalone_build/`.

## Method

Anorthite (An) is treated as fixed in time; Mg partitioning between plagioclase and
melt depends on An and T through RTlnK(An, T). After a change of variable to the
"apparent melt" u = C * exp(-q), q = RTlnK/(R*T), the An-coupled Mg diffusion equation
becomes a plain advection-diffusion equation for u, with the An coupling surviving as
a static drift velocity. See the accompanying manuscript for the full derivation.

### Mg diffusivity

The **D_Mg model** dropdown selects the Mg-in-plagioclase diffusivity law
(`mg_diffusivity.m`, or `mg_diffusivity` in the Python port):

| Option | Expression (m²/s) | Experimental calibration |
| --- | --- | --- |
| Van Orman 2014 (default) | ln D = −6.06 − 7.96 X<sub>An</sub> − 287 kJ mol⁻¹ / RT | An23–93, 800–1150 °C, a<sub>SiO2</sub> ≈ 1 |
| Faak 2013 | D = 2.2×10⁻³ exp(−355.1 kJ mol⁻¹ / RT) a<sub>SiO2</sub><sup>2.6</sup> | An51–68, 1100–1200 °C, a<sub>SiO2</sub> ≈ 0.55–1; no An dependence |
| Audétat 2026 | log D = −2.99 X<sub>An</sub> − 4.03 − 262.9 kJ mol⁻¹ / (2.303 RT) − 1.87 (1 − a<sub>SiO2</sub>) | joint fit to both data sets |

a<sub>SiO2</sub> is the silica activity relative to quartz, entered next to the
dropdown; Van Orman 2014 ignores it. Mg diffuses more slowly at low silica activity,
so for basaltic systems (a<sub>SiO2</sub> well below 1) the Faak and Audétat laws give
longer timescales than Van Orman. Every result names the model used and warns when T,
the profile's An range or a<sub>SiO2</sub> is outside that model's experimental
calibration.

References: Van Orman, Cherniak & Kita (2014) *EPSL* 385, 79–88; Faak, Chakraborty &
Coogan (2013) *GCA* 123, 195–217; Audétat, Grocolas & Mutch (2026) *J. Petrology*,
doi:10.1093/petrology/egag078.

### Boundary conditions

The rim (first node) is always a Dirichlet melt reservoir. The far end of the traverse
is set by the **Boundary conditions** dropdown:

| Option | Meaning |
| --- | --- |
| Core: no-flux (partial) | Neumann interior, the default. In apparent-melt space this is du/dx = 0, i.e. the crystal beyond the traverse is in local partitioning equilibrium with the last measured node. Exact if the profile ends at the crystal center. |
| Core: fixed at initial (partial) | Dirichlet interior pinned at the inferred initial core composition, i.e. the unmeasured crystal acts as an unlimited reservoir. |
| Rim-to-rim (complete) | The profile spans the whole crystal, so the far end is a second rim pinned at the rim melt value. |

The two partial-profile options are the limiting cases of no exchange and unlimited
exchange with the unmeasured part of the crystal, so they bracket the plausible range.
Every fit reports `bc_influence`: how far the interior node drifted from its initial
value by the best-fit time, as a fraction of the initial profile range. Below roughly
1–2 % the diffusion front never reached the truncation and the timescale does not
depend on which interior condition was used; above that, run both and report the
spread rather than a single value.

## Citation

If you use this software, please cite it — see [`CITATION.cff`](CITATION.cff) or use
GitHub's "Cite this repository" button. A versioned, DOI-archived release is available
via Zenodo: https://doi.org/10.5281/zenodo.21441514.

## License

MIT — see [`LICENSE`](LICENSE).
