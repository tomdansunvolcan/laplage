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
| [`Matlab version/`](Matlab%20version/) | The MATLAB GUIs (`laplage_diffusion_gui_batch.m`, `laplage_diffusion_gui_forward.m`) and their shared core functions (`compute_partitioning.m`, `diffusion_core.m`, `diffusion_forward.m`) |
| [`Python version/`](Python%20version/) | A verified Python (NumPy) port of the same core (`laplage_diffusion.py`), matching interactive notebooks (`laplage_diffusion_explorer.ipynb`, `laplage_diffusion_forward_explorer.ipynb`), a batch script, and the MATLAB-vs-Python regression test suite — see its own [README](Python%20version/README.md) for details |
| [`Example datasets/`](Example%20datasets/) | Cleaned multi-profile spreadsheets for trying out both workflows |

## Method

Anorthite (An) is treated as fixed in time; Mg partitioning between plagioclase and
melt depends on An and T through RTlnK(An, T). After a change of variable to the
"apparent melt" u = C * exp(-q), q = RTlnK/(R*T), the An-coupled Mg diffusion equation
becomes a plain advection-diffusion equation for u, with the An coupling surviving as
a static drift velocity. See the accompanying manuscript for the full derivation.

## Citation

If you use this software, please cite it — see [`CITATION.cff`](CITATION.cff) or use
GitHub's "Cite this repository" button. A versioned, DOI-archived release is available
via Zenodo: *[DOI badge to be added after the first release]*.

## License

MIT — see [`LICENSE`](LICENSE).
