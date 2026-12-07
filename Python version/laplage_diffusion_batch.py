"""Multi-profile batch Mg-in-plagioclase diffusion chronometry, with an
optional 2-step (multi-episode) workflow.

Python port of the batch-fitting parts of laplage_diffusion_gui_batch.m: loads a
cleaned spreadsheet (columns spot | profile | Mg (ppm) | x um | An (mol%))
holding many profiles, runs an N-sample Monte Carlo fit for every profile
against its real EPMA data (step 1), and optionally chains a second episode
(step 2) that reuses each profile's step-1 best-fit curve (at its own step-1
parameters) as the initial condition for a NEW rim melt condition -- the
outer rim_pos nodes (both ends if COMPLETE) are re-equilibrated to the new
rim melt while the rest of the step-1 shape is carried over as the interior,
exactly mirroring the batch GUI's "Use fits as step-2 initial condition"
button + rim_pos graft (computeP in the MATLAB GUIs). Step 2 fitting still
targets each profile's REAL EPMA data throughout -- decoupled from the loaded
initial condition.

Writes, for step 1 and (if enabled) step 2: <prefix>_MC_summary_py.csv (one
row per profile: inputs + median/mean/std/geomean/percentiles/chi2red) and
<prefix>_MC_timescales_py.csv (columns = profile names, rows = the N MC
times) -- same column convention as the MATLAB batch GUI's writeCSVs.

The numerics live in laplage_diffusion.py (verified against MATLAB by
test_regression.py); this script only orchestrates the batch loop, the
custom-init graft, and CSV export. Edit the PARAMETERS block, then run:
python laplage_diffusion_batch.py
"""

import csv
import re
from pathlib import Path

import numpy as np
import pandas as pd

from laplage_diffusion import (compute_partitioning, diffusion_core, mc_rng,
                               mg_diffusivity_check, read_profile_table, smooth_an)

# ============================ PARAMETERS ====================================
DATA_XLSX = Path(__file__).parent / ".." / "Tests Lubbers 2024" / "Lubbers_plag_profiles_clean.xlsx"
OUT_DIR = DATA_XLSX.resolve().parent
OUT_PREFIX = DATA_XLSX.stem

PART_MODEL = 1           # 1=Bindeman 2=Mutch 3=custom 4=Dohmen
SIO2_MELT = 65.0         # melt SiO2 (wt%), used by Mutch/Dohmen partitioning
RIM_POS = 3              # rim nodes setting the initial melt step
AN_SMOOTH_WINDOW = 1     # Gaussian An smoothing window; 1 = none (default)
COMPLETE = False         # False=rim-core (partial profile); True=rim-to-rim
CORE_BC = "noflux"       # partial profiles only, ignored if COMPLETE:
                         #   'noflux' = Neumann interior (default)
                         #   'fixed'  = Dirichlet pinned at the initial core
                         # the two bracket the plausible interior behaviour
UPWIND = False           # False=centered advection; True=1st-order upwind
D_MODEL = "vanorman2014" # Mg diffusivity: 'vanorman2014' (default), 'faak2013',
                         #   'audetat2026' (see mg_diffusivity in laplage_diffusion.py)
A_SIO2 = 1.0             # silica activity (rel. to quartz), used by faak2013 and
                         #   audetat2026 only; 1 = quartz-saturated
SIGMA_X = 0.0            # spatial uncertainty (um); 0 = concentration-only
DURATION_YR = 10.0       # max run duration (years), both episodes

# SEED (in STEP1/STEP2): Monte Carlo random seed. None = a new seed for every
# profile and run, printed and saved in the summary CSV; give that number to
# reproduce a run exactly. Profiles run with the same seed share the same draws.

# ---- step 1 (initial episode) ----------------------------------------------
STEP1 = dict(T_MEAN_C=970.0, T_SIGMA=50.0, N=1000, SIGMA_MG=0.0020,
             DMG_RIM=0.0, DMG_INIT=0.0, A_CUSTOM=-34100.0, B_CUSTOM=-17400.0, SEED=None)

# ---- step 2 (second episode: new rim melt condition) -----------------------
RUN_STEP2 = False        # set True to chain a second episode after step 1
STEP2 = dict(T_MEAN_C=970.0, T_SIGMA=50.0, N=1000, SIGMA_MG=0.0020,
             DMG_RIM=0.05, DMG_INIT=0.0, A_CUSTOM=-34100.0, B_CUSTOM=-17400.0, SEED=None)
# =============================================================================

R = 8.3144621


def load_profiles(xlsx_path):
    """Group a cleaned spreadsheet into per-profile records, mirroring
    laplage_diffusion_gui_batch.m's onLoad (positional columns, ppm -> wt%,
    name derived by stripping a trailing '-spotN' suffix)."""
    df = read_profile_table(xlsx_path)        # header row optional, as in MATLAB
    spot = df.iloc[:, 0].astype(str)
    pnum = df.iloc[:, 1]
    Mg_ppm = df.iloc[:, 2].to_numpy(float)
    x_um = df.iloc[:, 3].to_numpy(float)
    An_mol = df.iloc[:, 4].to_numpy(float)

    profiles = []
    for pid in pnum.drop_duplicates():          # unique, order of first appearance
        m = (pnum == pid).to_numpy()
        px, pMg, pAn, psp = x_um[m], Mg_ppm[m], An_mol[m], spot[m].to_numpy()
        order = np.argsort(px)
        px, pMg, pAn, psp = px[order], pMg[order], pAn[order], psp[order]
        name = re.sub(r'[-_]*(ready)?spot\d+$', '', str(psp[0]))
        profiles.append(dict(num=pid, name=name, x=px,
                              An_raw=pAn, Mg=pMg / 1e4))     # ppm -> wt%
    return profiles


def compute_P_custom(An, x, Mg, T, part_model, SiO2, rim_pos, opts, custom_mg=None):
    """compute_partitioning + optional custom-initial-condition graft.

    Mirrors computeP in laplage_diffusion_gui.m / laplage_diffusion_gui_batch.m: if
    custom_mg is given, the outer rim_pos nodes (both ends if
    opts['complete']) are re-equilibrated to the CURRENT rim melt
    (P.C_Mg_plg_new), while the rest of custom_mg is kept as the interior
    starting shape carried over from a previous episode. Returns (P,
    used_custom_init).
    """
    P = compute_partitioning(An, x, Mg, T, part_model, SiO2, R, rim_pos, **opts)
    used_custom = custom_mg is not None
    if used_custom:
        n = x.size
        expq = P.C_Mg_plg_new / P.C_Mg_liq_eq_rim
        Cold = np.array(custom_mg, dtype=float, copy=True)
        if opts.get('complete', False):
            rp = max(1, min(round(rim_pos), (n - 1) // 2))
            Cold[:rp] = P.C_Mg_plg_new[:rp]
            Cold[n - rp:] = P.C_Mg_plg_new[n - rp:]
        else:
            rp = max(1, min(round(rim_pos), n - 1))
            Cold[:rp] = P.C_Mg_plg_new[:rp]
        P.C_Mg_plg_old = Cold
        P.C_Mg_liq_initial = Cold / expq
        P.rim_pos = rp
    return P, used_custom


def run_episode(profiles, ep, custom_init=None, label=""):
    """Runs one episode (N-sample MC + a mean-T/no-noise reference fit) for
    every profile. custom_init, if given, is a list parallel to `profiles`
    (None entries fall back to the standard rim-step reconstruction for that
    profile). Returns a list of per-profile result dicts."""
    opts = dict(dMg_rim=ep['DMG_RIM'], dMg_init=ep['DMG_INIT'],
                A_custom=ep['A_CUSTOM'], B_custom=ep['B_CUSTOM'], complete=COMPLETE)
    Tmu = ep['T_MEAN_C'] + 273.15
    dur = DURATION_YR * 365 * 24 * 3600
    results = []
    for i, pr in enumerate(profiles):
        An = smooth_an(pr['An_raw'], AN_SMOOTH_WINDOW)
        nodes = pr['x'].size
        cm = None if custom_init is None else custom_init[i]
        N = int(ep['N'])
        rng, seed_used = mc_rng(ep.get('SEED'))   # fixed seed, or a new recorded one
        Td = Tmu + ep['T_SIGMA'] * rng.standard_normal(N)
        t_all = np.zeros(N)
        cbest = np.zeros((N, nodes))
        for k in range(N):
            Mg = pr['Mg'] + rng.standard_normal(nodes) * ep['SIGMA_MG']
            P, _ = compute_P_custom(An, pr['x'], Mg, Td[k], PART_MODEL, SIO2_MELT, RIM_POS, opts, cm)
            o = diffusion_core(An, pr['x'], Mg, P, Td[k], R, dur, both_rim=COMPLETE,
                               upwind=UPWIND, sigma_c=ep['SIGMA_MG'], sigma_x=SIGMA_X,
                               core_bc=CORE_BC, d_model=D_MODEL, a_sio2=A_SIO2)
            t_all[k] = o.best_time_days
            cbest[k] = o.c_best
        Pref, used_custom = compute_P_custom(An, pr['x'], pr['Mg'], Tmu, PART_MODEL, SIO2_MELT,
                                             RIM_POS, opts, cm)
        oref = diffusion_core(An, pr['x'], pr['Mg'], Pref, Tmu, R, dur, both_rim=COMPLETE,
                              upwind=UPWIND, sigma_c=ep['SIGMA_MG'], sigma_x=SIGMA_X,
                              core_bc=CORE_BC, d_model=D_MODEL, a_sio2=A_SIO2)
        # t_mean/t_std (plain arithmetic) are kept only for CSV compatibility
        # with the MATLAB batch GUI's columns -- they're a poor summary of
        # the right-skewed MC timescale distribution. t_gsd (geometric SD)
        # is the log-normal-appropriate spread: the ~68% range is
        # [t_median/t_gsd, t_median*t_gsd]. t_median and t_geomean coincide
        # for a well-behaved lognormal sample -- a useful diagnostic if they
        # diverge a lot.
        tl = np.log(t_all)
        t_median = float(np.median(t_all))
        t_gsd = float(np.exp(tl.std(ddof=1)))
        results.append(dict(
            name=pr['name'], num=pr['num'], t_all=t_all, cbest=cbest, Pref=Pref, oref=oref,
            used_custom_init=used_custom, seed=seed_used,
            t_median=t_median, t_mean=float(np.mean(t_all)),
            t_std=float(np.std(t_all, ddof=1)), t_geomean=float(np.exp(tl.mean())), t_gsd=t_gsd,
            t_p2_5=float(np.percentile(t_all, 2.5)), t_p97_5=float(np.percentile(t_all, 97.5)),
        ))
        print(f"[{label}] {pr['name']:20s} median={t_median:8.1f} d  "
              f"~68% range {t_median/t_gsd:.1f}-{t_median*t_gsd:.1f} d (GSD={t_gsd:.2f})  "
              f"chi2red={oref.best_chi2red:.3f}  custom_init={used_custom}  seed={seed_used}")
        note = mg_diffusivity_check(D_MODEL, ep['T_MEAN_C'], An, A_SIO2)
        if note:
            print(f"         {note}")
    return results


def write_csvs(results, ep, prefix):
    """Writes <prefix>_MC_summary_py.csv and <prefix>_MC_timescales_py.csv,
    matching the MATLAB batch GUI's writeCSVs column convention."""
    summary_path = OUT_DIR / f"{prefix}_MC_summary_py.csv"
    timescales_path = OUT_DIR / f"{prefix}_MC_timescales_py.csv"
    hdr = ["profile", "name", "part_model", "SiO2_wt", "T_mean_C", "T_sigma_K",
           "sigma_Mg_wt", "sigma_x_um", "rim_pos", "An_smooth", "complete_BC", "core_BC", "upwind",
           "dMg_rim_wt", "dMg_init_wt", "A_custom", "B_custom", "N", "duration_yr",
           "t_median_d", "t_mean_d", "t_std_d", "t_geomean_d", "t_p2.5_d", "t_p97.5_d", "chi2red",
           "t_gsd", "bc_influence", "D_model", "aSiO2", "seed"]
    with open(summary_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(hdr)
        for r in results:
            w.writerow([r['num'], r['name'], PART_MODEL, SIO2_MELT, ep['T_MEAN_C'], ep['T_SIGMA'],
                        ep['SIGMA_MG'], SIGMA_X, RIM_POS, AN_SMOOTH_WINDOW, COMPLETE, CORE_BC, UPWIND,
                        ep['DMG_RIM'], ep['DMG_INIT'], ep['A_CUSTOM'], ep['B_CUSTOM'],
                        ep['N'], DURATION_YR, r['t_median'], r['t_mean'], r['t_std'], r['t_geomean'],
                        r['t_p2_5'], r['t_p97_5'], r['oref'].best_chi2red, r['t_gsd'],
                        r['oref'].bc_influence, D_MODEL, A_SIO2, r['seed']])
    with open(timescales_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([r['name'] for r in results])
        maxN = max(len(r['t_all']) for r in results)
        for row in range(maxN):
            w.writerow([r['t_all'][row] if row < len(r['t_all']) else "" for r in results])
    print(f"summary CSV written: {summary_path}")
    print(f"timescales CSV written: {timescales_path}\n")


if __name__ == "__main__":
    profiles = load_profiles(DATA_XLSX)
    print(f"loaded {len(profiles)} profiles from {DATA_XLSX}\n")

    print("=== STEP 1 ===")
    step1_results = run_episode(profiles, STEP1, custom_init=None, label="step1")
    write_csvs(step1_results, STEP1, f"{OUT_PREFIX}_step1")

    if RUN_STEP2:
        print("=== STEP 2 (custom initial condition from step 1) ===")
        custom_init = [r['oref'].c_best for r in step1_results]   # same order as `profiles`
        step2_results = run_episode(profiles, STEP2, custom_init=custom_init, label="step2")
        write_csvs(step2_results, STEP2, f"{OUT_PREFIX}_step2")
