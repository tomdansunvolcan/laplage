"""Mg-in-plagioclase diffusion chronometry: partitioning + apparent-melt diffusion.

Python port of the validated MATLAB functions ``compute_partitioning.m``,
``diffusion_core.m`` and ``diffusion_forward.m`` (see the Matlab version
folder and methods.pdf for the full method description). Verified against
the MATLAB implementation by ``test_regression.py`` / ``reference_values.json``.

Method summary
--------------
Anorthite (An) is treated as fixed in time; Mg partitioning between plagioclase
and melt depends on An and T through RTlnK(An, T) (four models). Initial and
final equilibrium Mg profiles are reconstructed from the partitioning
relationship, then Mg diffusion is solved in "apparent melt" space
u = C * exp(-q), q = RTlnK/(R*T), where the An coupling appears as a static
drift velocity V = dD/dx + D*dq/dx:

    du/dt = D d2u/dx2 + V du/dx

D(An, T[, aSiO2]) comes from one of three published models (mg_diffusivity:
Van Orman et al. 2014 by default, Faak et al. 2013, Audétat et al. 2026),
with a Dirichlet melt reservoir at the rim (x = 0) and either a no-flux core
(partial profile, default) or a second Dirichlet rim (complete, rim-to-rim).
The best-fit timescale minimises either the equal-weight RMSD or, when
sigma_c is given, the effective-variance reduced chi-square
sum(r^2 / (sigma_c^2 + (dc/dx)^2 sigma_x^2)) / (n-1).

Units: x in micrometres, Mg in wt%, An in mol%, T in kelvin, durations in
seconds; retrieved times in days.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from types import SimpleNamespace

import numpy as np

R_GAS = 8.3144621  # gas constant, J mol-1 K-1


# --------------------------------------------------------------------------
# Mg diffusivity
# --------------------------------------------------------------------------

# model key -> display name (same keys/order as mg_diffusivity_models.m)
D_MODELS = {
    "vanorman2014": "Van Orman 2014",
    "faak2013": "Faak 2013",
    "audetat2026": "Audétat 2026",
}

# experimental calibration ranges: (T_C range, An mol% range, aSiO2 range or None)
D_MODEL_RANGES = {
    "vanorman2014": ((800, 1150), (23, 93), None),
    "faak2013": ((1100, 1200), (51, 68), (0.55, 1.0)),
    "audetat2026": ((800, 1200), (23, 93), (0.55, 1.0)),
}


def mg_diffusivity(XAn, T, model="vanorman2014", a_sio2=1.0, R=R_GAS):
    """Mg-in-plagioclase diffusivity in um^2/s (mirrors mg_diffusivity.m).

    XAn : anorthite mole fraction (scalar or array, 0-1)
    T : temperature (K)
    model :
        'vanorman2014' -- Van Orman et al. (2014), EPSL 385, eq. 4:
            ln D = -6.06 - 7.96 XAn - 287 kJ/mol / RT  (m^2/s). An23-93,
            800-1150 C; experiments near aSiO2 = 1, so a_sio2 is NOT used.
        'faak2013' -- Faak et al. (2013), GCA 123, eq. 41:
            D = 2.2e-3 exp(-355109 / RT) aSiO2^2.6  (m^2/s). An51-68,
            1100-1200 C; no XAn dependence, so dD/dx = 0.
        'audetat2026' -- Audétat et al. (2026), J. Petrology, eq. 1 (joint
            fit to the Faak and Van Orman data):
            log10 D = -2.99 XAn - 4.03 - 262914 / (2.303 RT) - 1.87 (1 - aSiO2)
    a_sio2 : silica activity relative to quartz, 0 < a_sio2 <= 1
             (ignored by 'vanorman2014').
    """
    XAn = np.asarray(XAn, float)
    model = str(model).lower()
    if model != "vanorman2014" and not (0 < a_sio2 <= 1):
        raise ValueError(f"a_sio2 must be in (0, 1] (silica activity relative to quartz); got {a_sio2}")
    if model == "vanorman2014":
        D = np.exp(-6.06 - 7.96 * XAn - 287000.0 / (R * T))
    elif model == "faak2013":
        D = 2.2e-3 * np.exp(-355109.0 / (R * T)) * a_sio2**2.6 * np.ones_like(XAn)
    elif model == "audetat2026":
        # 2.303 kept as printed in the paper (not ln 10) to reproduce it exactly
        D = 10.0**(-2.99 * XAn - 4.03 - 262914.0 / (2.303 * R * T) - 1.87 * (1 - a_sio2))
    else:
        raise ValueError(f"unknown diffusivity model {model!r} "
                         f"(use one of {', '.join(D_MODELS)})")
    return D * 1e12   # m^2/s -> um^2/s


def mg_diffusivity_check(model, T_C, An, a_sio2=1.0):
    """Returns '' if the model is used inside its experimental calibration
    range, otherwise a one-line warning (mirrors mg_diffusivity_check.m).
    An is the profile in mol% (min/max are checked). Nothing is clamped."""
    rng = D_MODEL_RANGES.get(str(model).lower())
    if rng is None:
        return ""
    (T0, T1), (A0, A1), ar = rng
    parts = []
    if T_C < T0 or T_C > T1:
        parts.append(f"T {T_C:.0f} C outside {T0}-{T1} C")
    An = np.asarray(An, float)
    amin, amax = float(np.min(An)), float(np.max(An))
    if amin < A0 or amax > A1:
        parts.append(f"An {amin:.0f}-{amax:.0f} outside An{A0}-{A1}")
    if ar is not None and (a_sio2 < ar[0] or a_sio2 > ar[1]):
        parts.append(f"aSiO2 {a_sio2:.2f} outside {ar[0]:.2f}-{ar[1]:.2f}")
    return "D_Mg extrapolated: " + "; ".join(parts) if parts else ""


# --------------------------------------------------------------------------
# Partitioning
# --------------------------------------------------------------------------

@dataclass
class PartitioningResult:
    """Outputs of compute_partitioning (mirrors the MATLAB struct P)."""
    A: np.ndarray | float
    B: np.ndarray | float
    RTlnKMg_new: np.ndarray
    RTlnKMg_EPMA: np.ndarray
    C_Mg_liq_eq_rim: float
    C_Mg_liq_eq: np.ndarray
    C_Mg_liq_obs: np.ndarray
    C_Mg_liq_initial: np.ndarray
    C_Mg_plg_new: np.ndarray
    C_Mg_plg_old: np.ndarray
    rim_pos: int


def compute_partitioning(An, x, Mg_epma, T_new, part_model, SiO2_melt_new,
                         R=R_GAS, rim_pos=3, *, dMg_rim=0.0, dMg_init=0.0,
                         A_custom=-34100.0, B_custom=-17400.0,
                         complete=False) -> PartitioningResult:
    """Mg-in-plagioclase partitioning and initial/final equilibrium profiles.

    Parameters
    ----------
    An : array, smoothed anorthite (mol%)
    x : array, position (um)
    Mg_epma : array, measured Mg (wt%; may already include noise)
    T_new : float, temperature (K)
    part_model : 1=Bindeman 1998, 2=Mutch 2022, 3=custom linear, 4=Dohmen & Blundy 2014
    SiO2_melt_new : float, melt SiO2 (wt%), used by models 2 and 4
    rim_pos : int, rim nodes defining the initial melt step
    dMg_rim, dMg_init : manual melt offsets (wt%) at the rim / interior
    A_custom, B_custom : linear coefficients for part_model=3
    complete : False = rim-core (one-sided step), True = rim-to-rim (both ends)
    """
    An = np.asarray(An, float).ravel()
    x = np.asarray(x, float).ravel()
    Mg = np.asarray(Mg_epma, float).ravel()
    n = x.size
    XAn = 0.01 * An

    if part_model == 1:      # Bindeman et al. 1998 (linear, negative Mg-An)
        A, B = -26100.0, -25700.0
        RTlnK = A * XAn + B

    elif part_model == 2:    # Mutch et al. 2022 (piecewise, C1-I1 transition)
        a1, a2, a3, a4 = 16.9e3, -37.2e3, 0.83e3, -83.3e3
        XAn_CI = 0.12 + 0.00038 * T_new          # transition XAn (T-dependent)
        dev = XAn - XAn_CI
        lo = dev <= 0                            # below transition: slope a1 (>0)
        RTlnK = np.where(lo, a1 * dev, (a1 + a2) * dev) + a3 * SiO2_melt_new + a4
        # per-node A,B set analytically from the known slopes (reference only;
        # the diffusion uses the RTlnK field directly)
        c0 = a3 * SiO2_melt_new + a4
        A = np.where(lo, a1, a1 + a2)
        B = np.where(lo, c0 - a1 * XAn_CI, c0 - (a1 + a2) * XAn_CI)

    elif part_model == 3:    # custom linear model
        A, B = float(A_custom), float(B_custom)
        RTlnK = A * XAn + B

    elif part_model == 4:    # Dohmen & Blundy 2014 (lattice strain)
        KCa = math.exp((-19107 + 467 * SiO2_melt_new) / (R * T_new))
        rMg, rCa = 0.89, 1.12
        EM = 120.03824 - 0.3686 * XAn
        T_ref = 1290 + 273.15
        rM = 1.2895 + 0.00013 * (T_new - T_ref) + (-0.0952 - 0.00004 * (T_new - T_ref)) * XAn
        KMg = KCa * np.exp(-910.17 * (EM / T_new)
                           * ((rM / 2) * (rCa**2 - rMg**2) - (1 / 3) * (rCa**3 - rMg**3)))
        RTlnK = R * T_new * np.log(KMg)
        A, B = np.polyfit(XAn, RTlnK, 1)         # linearised reference A,B
    else:
        raise ValueError(f"part_model must be 1-4 (got {part_model})")

    # --- equivalent melt compositions --------------------------------------
    expq = np.exp(RTlnK / (R * T_new))
    C_liq_eq_rim = Mg[0] / expq[0] + dMg_rim
    C_liq_eq = np.full(n, C_liq_eq_rim)
    C_liq_obs = Mg / expq

    # --- step-like initial melt profile ------------------------------------
    if complete:
        # rim-to-rim: rim_pos nodes at BOTH ends, central plateau between
        rim_pos = max(1, min(round(rim_pos), (n - 1) // 2))
        lo_pl = min(rim_pos + 10, n)             # 1-based, as in MATLAB
        hi_pl = max(lo_pl, n - rim_pos - 9)
        plateau = C_liq_obs[lo_pl - 1:hi_pl].mean() + dMg_init
        C_liq_init = np.full(n, plateau)
        C_liq_init[:rim_pos] = C_liq_eq_rim
        C_liq_init[n - rim_pos:] = C_liq_eq_rim
    else:
        # partial (rim-core, default): step at rim_pos, core plateau beyond
        rim_pos = max(1, min(round(rim_pos), n - 1))
        ci_start = min(rim_pos + 10, n)          # 1-based
        C_liq_init = np.empty(n)
        C_liq_init[:rim_pos] = C_liq_eq_rim
        C_liq_init[rim_pos:] = C_liq_obs[ci_start - 1:].mean() + dMg_init

    RTlnK_EPMA = R * T_new * np.log(Mg / C_liq_eq_rim)

    # --- equilibrium plagioclase profiles before/after mixing --------------
    C_plg_new = C_liq_eq_rim * expq              # final (eq. with rim melt)
    C_plg_old = C_liq_init * expq                # initial (pre-mixing)

    return PartitioningResult(A=A, B=B, RTlnKMg_new=RTlnK, RTlnKMg_EPMA=RTlnK_EPMA,
                              C_Mg_liq_eq_rim=C_liq_eq_rim, C_Mg_liq_eq=C_liq_eq,
                              C_Mg_liq_obs=C_liq_obs, C_Mg_liq_initial=C_liq_init,
                              C_Mg_plg_new=C_plg_new, C_Mg_plg_old=C_plg_old,
                              rim_pos=rim_pos)


# --------------------------------------------------------------------------
# Monte Carlo random numbers
# --------------------------------------------------------------------------

def mc_rng(seed=None):
    """Random generator for one Monte Carlo run, and the seed it uses.

    ``seed`` None or blank draws a new seed, which is returned so the run can be
    reproduced later by passing that number back; a number is used as given.
    Mirrors startMC in the MATLAB batch GUI. The generators differ (NumPy PCG64
    here, Mersenne Twister in MATLAB), so the same seed gives different draws in
    the two languages.
    """
    if seed is None or (isinstance(seed, str) and not seed.strip()):
        seed_used = int(np.random.default_rng().integers(1, 2**31 - 1))
    else:
        seed_used = abs(int(round(float(seed))))
    return np.random.default_rng(seed_used), seed_used


# --------------------------------------------------------------------------
# Finite-difference weights on uneven node spacing
# --------------------------------------------------------------------------

def nonuniform_fd(x):
    """Three-point finite-difference weights on the measured node positions.

    Analytical spots are often unevenly spaced (profiles merged from several
    sessions or instruments, a finer step near the rim, ...), so the solvers work
    on the true positions instead of an average spacing. For interior node i with
    hm = x[i]-x[i-1] and hp = x[i+1]-x[i]:

      d2u/dx2 ~ am*u[i-1] + a0*u[i] + ap*u[i+1]
                am = 2/(hm(hm+hp)), ap = 2/(hp(hm+hp)), a0 = -(am+ap)
      du/dx   ~ bm*u[i-1] + b0*u[i] + bp*u[i+1]      (centered, 2nd order)
                bm = -hp/(hm(hm+hp)), bp = hm/(hp(hm+hp)), b0 = (hp-hm)/(hm*hp)

    On a uniform grid these reduce to the usual (1,-2,1)/dx^2 and (-1,0,1)/(2dx)
    stencils. Mirrors nonuniform_fd.m.
    """
    x = np.asarray(x, float).ravel()
    h = np.diff(x)
    if not np.all(np.isfinite(h)) or np.any(h <= 0):
        raise ValueError("Node positions must be strictly increasing with no repeated "
                         "values (check for duplicate distances in the profile).")
    hm, hp = h[:-1], h[1:]
    am = 2.0 / (hm * (hm + hp))
    ap = 2.0 / (hp * (hm + hp))
    return SimpleNamespace(
        hm=hm, hp=hp, am=am, ap=ap, a0=-(am + ap),
        bm=-hp / (hm * (hm + hp)), bp=hm / (hp * (hm + hp)), b0=(hp - hm) / (hm * hp),
        h_first=float(h[0]), h_last=float(h[-1]),
        hloc=np.concatenate(([h[0]], np.minimum(hm, hp), [h[-1]])))


# --------------------------------------------------------------------------
# Diffusion (apparent-melt formulation)
# --------------------------------------------------------------------------

@dataclass
class DiffusionResult:
    """Outputs of diffusion_core (mirrors the MATLAB struct out).

    ``min_idx`` is 0-based (Python convention); the MATLAB struct is 1-based.
    """
    c_best: np.ndarray
    c_final: np.ndarray
    misfit: np.ndarray
    time_days: np.ndarray
    best_time_days: float
    min_idx: int
    best_score: float
    best_rmsd: float
    best_chi2red: float
    weighted: bool
    DMg: np.ndarray = field(repr=False, default=None)
    core_bc: str = "noflux"
    bc_influence: float = math.nan   # interior-node drift at the best fit,
                                     # as a fraction of the initial profile range
    d_model: str = "vanorman2014"
    a_sio2: float = 1.0


def diffusion_core(An, x, Mg_target, P: PartitioningResult, T_new, R=R_GAS,
                   duration_s=10 * 365 * 24 * 3600.0, both_rim=False,
                   upwind=False, sigma_c=None, sigma_x=0.0,
                   core_bc="noflux", d_model="vanorman2014",
                   a_sio2=1.0) -> DiffusionResult:
    """One Mg diffusion run in apparent-melt space; returns the best fit vs Mg_target.

    both_rim : False = no-flux core (partial profile, default);
               True  = both ends Dirichlet at the same rim value (rim-to-rim).
    core_bc  : interior boundary for a partial profile, ignored when both_rim.
               'noflux' (default) = Neumann; the crystal beyond the traverse is
               in local partitioning equilibrium with the last measured node.
               'fixed' = Dirichlet pinned at the inferred INITIAL core apparent
               melt. The two bracket the plausible range (no exchange vs
               unlimited exchange with the unmeasured part of the crystal).
    upwind   : False = centered advection (2nd-order, default);
               True  = 1st-order sign-based upwind (robust on very sharp An steps).
    sigma_c  : analytical Mg uncertainty (wt%). If given (>0) the misfit is the
               effective-variance reduced chi-square; otherwise the plain RMSD.
    sigma_x  : spatial (positional) uncertainty (um) for the weighted misfit.
    d_model  : Mg diffusivity model, 'vanorman2014' (default), 'faak2013' or
               'audetat2026' (see mg_diffusivity).
    a_sio2   : silica activity, used by faak2013 and audetat2026 only.
    """
    An = np.asarray(An, float).ravel()
    x = np.asarray(x, float).ravel()
    Mg_target = np.asarray(Mg_target, float).ravel()
    nodes = An.size
    XAn = 0.01 * An
    use_weighted = sigma_c is not None and sigma_c > 0
    core_bc = str(core_bc).lower()
    if core_bc not in ("noflux", "fixed"):
        raise ValueError("core_bc must be 'noflux' or 'fixed'")

    # Mg diffusivity in um^2/s (default Van Orman et al. 2014; see mg_diffusivity)
    DMg = mg_diffusivity(XAn, T_new, d_model, a_sio2, R)

    # static potential field q = RTlnK/(R*T) and the melt mapping exp(q)
    q = np.asarray(P.RTlnKMg_new, float) / (R * T_new)
    expq = np.exp(q)

    # finite-difference weights on the true (possibly uneven) node positions
    G = nonuniform_fd(x)

    # static advection velocity V = dD/dx + D*dq/dx (centered interior, one-sided ends)
    D_difx = np.empty(nodes)
    q_difx = np.empty(nodes)
    D_difx[1:-1] = G.bm * DMg[:-2] + G.b0 * DMg[1:-1] + G.bp * DMg[2:]
    q_difx[1:-1] = G.bm * q[:-2] + G.b0 * q[1:-1] + G.bp * q[2:]
    D_difx[0] = (DMg[1] - DMg[0]) / G.h_first
    D_difx[-1] = (DMg[-1] - DMg[-2]) / G.h_last
    q_difx[0] = (q[1] - q[0]) / G.h_first
    q_difx[-1] = (q[-1] - q[-2]) / G.h_last
    V = D_difx + DMg * q_difx

    # explicit stability: diffusion limit + advection CFL (smallest local spacing)
    dt_diff = float(np.min(0.45 * G.hloc**2 / DMg))
    absV = np.abs(V)
    with np.errstate(divide="ignore"):
        dt_adv = float(np.min(np.where(absV > 0, 0.9 * G.hloc / absV, math.inf)))
    dt = min(dt_diff, dt_adv)
    timesteps = int(math.ceil(duration_s / dt))

    # work in apparent-melt space: u = C/exp(q)
    u = np.asarray(P.C_Mg_plg_old, float) / expq   # initial condition
    u_rim = P.C_Mg_plg_new[0] / expq[0]            # fixed rim apparent melt
    u_init_core = float(u[-1])                     # pinned value when core_bc='fixed'
    u_init_range = float(np.max(u) - np.min(u))    # scale for bc_influence

    misfit = np.zeros(timesteps)
    time_days = np.zeros(timesteps)
    u_core_hist = np.zeros(timesteps)              # interior node (diagnostic)
    best_score = math.inf
    best_rmsd_val = math.inf
    c_best = u * expq
    min_idx = 0

    Vi = V[1:-1]
    Di = DMg[1:-1]
    for j in range(timesteps):
        u_old = u.copy()

        dif2 = G.am * u_old[:-2] + G.a0 * u_old[1:-1] + G.ap * u_old[2:]
        if upwind:  # sign-based 1st-order upwind
            dif1 = np.where(Vi >= 0,
                            (u_old[2:] - u_old[1:-1]) / G.hp,
                            (u_old[1:-1] - u_old[:-2]) / G.hm)
        else:       # centered (2nd-order)
            dif1 = G.bm * u_old[:-2] + G.b0 * u_old[1:-1] + G.bp * u_old[2:]
        u[1:-1] = u_old[1:-1] + dt * (Di * dif2 + Vi * dif1)

        # rim: Dirichlet melt reservoir, pin only the surface node
        u[0] = u_rim

        if both_rim:
            # complete (rim-to-rim): far end pinned to the same rim value
            u[-1] = u_rim
        elif core_bc == "fixed":
            # core: Dirichlet pinned at the inferred initial core composition --
            # the unmeasured crystal acts as an unlimited reservoir
            u[-1] = u_init_core
        else:
            # core: no-flux (du/dx = 0), ghost node u[n] = u[n-2]
            un_dif2 = 2 * (u_old[-2] - u_old[-1]) / G.h_last**2
            u[-1] = u_old[-1] + dt * (DMg[-1] * un_dif2)
        u_core_hist[j] = u[-1]

        # back-transform to real Mg-in-plag and score against the target
        c = u * expq
        r = c - Mg_target
        rmsd = math.sqrt(float(np.sum(r**2)) / nodes)
        if use_weighted:
            slope = np.empty(nodes)                 # dc/dx on the uneven nodes
            slope[1:-1] = G.bm * c[:-2] + G.b0 * c[1:-1] + G.bp * c[2:]
            slope[0] = (c[1] - c[0]) / G.h_first
            slope[-1] = (c[-1] - c[-2]) / G.h_last
            veff = sigma_c**2 + (slope * sigma_x)**2
            score = float(np.sum(r**2 / veff)) / (nodes - 1)
        else:
            score = rmsd
        misfit[j] = score
        time_days[j] = (j + 1) * dt / 86400.0
        if score < best_score:
            best_score = score
            best_rmsd_val = rmsd
            c_best = c.copy()
            min_idx = j

    # Interior-boundary influence: drift of the last node from its initial value
    # by the best-fit time, as a fraction of the initial profile range. Small
    # values mean the diffusion front never reached the truncation, so the
    # retrieved timescale does not depend on the interior condition imposed.
    if both_rim or u_init_range <= 0:
        bc_influence = math.nan
    else:
        bc_influence = abs(u_core_hist[min_idx] - u_init_core) / u_init_range

    return DiffusionResult(c_best=c_best, c_final=u * expq, misfit=misfit,
                           time_days=time_days, best_time_days=time_days[min_idx],
                           min_idx=min_idx, best_score=misfit[min_idx],
                           best_rmsd=best_rmsd_val,
                           best_chi2red=best_score if use_weighted else math.nan,
                           weighted=use_weighted, DMg=DMg,
                           core_bc=core_bc, bc_influence=bc_influence,
                           d_model=str(d_model).lower(), a_sio2=a_sio2)


# --------------------------------------------------------------------------
# Diffusion (forward-only, no fitting)
# --------------------------------------------------------------------------

@dataclass
class ForwardResult:
    """Outputs of diffusion_forward (mirrors the MATLAB struct out)."""
    c_snap: np.ndarray         # [n_times x nodes] Mg profiles at the snapshots
    u_snap: np.ndarray         # same, apparent-melt space u = C*exp(-q)
    t_snap_days: np.ndarray    # actual snapshot times (days), same order as requested
    dt: float
    DMg: np.ndarray = field(repr=False, default=None)
    V: np.ndarray = field(repr=False, default=None)
    hloc: np.ndarray = field(repr=False, default=None)   # local node spacing (um)


def diffusion_forward(An, x, P: PartitioningResult, T_new, R=R_GAS,
                      times_s=(1 * 365 * 24 * 3600.0, 10 * 365 * 24 * 3600.0,
                                100 * 365 * 24 * 3600.0),
                      both_rim=False, upwind=False,
                      core_bc="noflux", d_model="vanorman2014",
                      a_sio2=1.0) -> ForwardResult:
    """Forward Mg diffusion: profile snapshots at requested times, no fitting.

    Same apparent-melt numerics as diffusion_core (centered/upwind advection,
    Dirichlet rim, no-flux core or rim-to-rim), but the model is integrated
    once from the initial profile P.C_Mg_plg_old up to max(times_s), and the
    Mg profile is captured at each requested time (the nearest time step, so
    actual times can differ from requested by up to dt).

    times_s : sequence of snapshot times in seconds, any order.
    both_rim, upwind, core_bc, d_model, a_sio2 : same meaning as diffusion_core.
    """
    An = np.asarray(An, float).ravel()
    x = np.asarray(x, float).ravel()
    nodes = An.size
    XAn = 0.01 * An
    core_bc = str(core_bc).lower()
    if core_bc not in ("noflux", "fixed"):
        raise ValueError("core_bc must be 'noflux' or 'fixed'")
    times_s = np.asarray(times_s, float).ravel()

    # Mg diffusivity in um^2/s (default Van Orman et al. 2014; see mg_diffusivity)
    DMg = mg_diffusivity(XAn, T_new, d_model, a_sio2, R)

    # static potential field q = RTlnK/(R*T) and the melt mapping exp(q)
    q = np.asarray(P.RTlnKMg_new, float) / (R * T_new)
    expq = np.exp(q)

    # finite-difference weights on the true (possibly uneven) node positions
    G = nonuniform_fd(x)

    # static advection velocity V = dD/dx + D*dq/dx (centered interior, one-sided ends)
    D_difx = np.empty(nodes)
    q_difx = np.empty(nodes)
    D_difx[1:-1] = G.bm * DMg[:-2] + G.b0 * DMg[1:-1] + G.bp * DMg[2:]
    q_difx[1:-1] = G.bm * q[:-2] + G.b0 * q[1:-1] + G.bp * q[2:]
    D_difx[0] = (DMg[1] - DMg[0]) / G.h_first
    D_difx[-1] = (DMg[-1] - DMg[-2]) / G.h_last
    q_difx[0] = (q[1] - q[0]) / G.h_first
    q_difx[-1] = (q[-1] - q[-2]) / G.h_last
    V = D_difx + DMg * q_difx

    # explicit stability: diffusion limit + advection CFL (smallest local spacing)
    dt_diff = float(np.min(0.45 * G.hloc**2 / DMg))
    absV = np.abs(V)
    with np.errstate(divide="ignore"):
        dt_adv = float(np.min(np.where(absV > 0, 0.9 * G.hloc / absV, math.inf)))
    dt = min(dt_diff, dt_adv)

    # snapshot step indices (nearest step; time 0 -> initial profile)
    snap_steps = np.maximum(0, np.round(times_s / dt)).astype(int)
    timesteps = int(np.max(snap_steps))

    u = np.asarray(P.C_Mg_plg_old, float) / expq   # initial condition
    u_rim = P.C_Mg_plg_new[0] / expq[0]
    u_init_core = float(u[-1])                     # pinned when core_bc='fixed'

    nt = times_s.size
    c_snap = np.zeros((nt, nodes))
    u_snap = np.zeros((nt, nodes))
    t_snap = np.zeros(nt)
    hit = snap_steps == 0                          # t=0 snapshots = initial profile
    if np.any(hit):
        c_snap[hit] = u * expq
        u_snap[hit] = u

    Vi = V[1:-1]
    Di = DMg[1:-1]
    for j in range(1, timesteps + 1):
        u_old = u.copy()

        dif2 = G.am * u_old[:-2] + G.a0 * u_old[1:-1] + G.ap * u_old[2:]
        if upwind:
            dif1 = np.where(Vi >= 0,
                            (u_old[2:] - u_old[1:-1]) / G.hp,
                            (u_old[1:-1] - u_old[:-2]) / G.hm)
        else:
            dif1 = G.bm * u_old[:-2] + G.b0 * u_old[1:-1] + G.bp * u_old[2:]
        u[1:-1] = u_old[1:-1] + dt * (Di * dif2 + Vi * dif1)

        # rim: Dirichlet melt-reservoir BC, pins only the outermost node
        u[0] = u_rim

        if both_rim:
            # complete (rim-to-rim): far end also pinned
            u[-1] = u_rim
        elif core_bc == "fixed":
            # core: Dirichlet pinned at the inferred initial core composition
            u[-1] = u_init_core
        else:
            # core: no-flux, ghost node u[n] = u[n-2]
            un_dif2 = 2 * (u_old[-2] - u_old[-1]) / G.h_last**2
            u[-1] = u_old[-1] + dt * (DMg[-1] * un_dif2)

        hit = snap_steps == j
        if np.any(hit):
            c_snap[hit] = u * expq
            u_snap[hit] = u
            t_snap[hit] = j * dt / 86400.0

    return ForwardResult(c_snap=c_snap, u_snap=u_snap, t_snap_days=t_snap,
                         dt=dt, DMg=DMg, V=V, hloc=G.hloc)


def read_profile_table(path):
    """Read a cleaned profile spreadsheet (.xlsx/.xls/.csv) with or without a
    header row, like MATLAB's readtable in the GUIs.

    Columns are positional (spot, profile, Mg, x, An[, Mg sigma]). The first
    row is treated as a header only if its Mg, x and An cells are not all
    numeric. Reading with pandas' default header=0 would otherwise silently
    consume the first data row -- the rim spot of the first profile -- in a
    header-less file.
    """
    import pandas as pd
    from pathlib import Path
    p = Path(path)
    read = pd.read_csv if p.suffix.lower() == ".csv" else pd.read_excel
    T = read(p, header=None)
    first = pd.to_numeric(T.iloc[0, 2:5], errors="coerce") if T.shape[1] >= 5 else None
    if first is not None and first.notna().all():
        T.columns = [f"col{k + 1}" for k in range(T.shape[1])]    # no header row
        return T
    T.columns = [str(c) for c in T.iloc[0]]
    T = T.iloc[1:].reset_index(drop=True)
    # restore numeric dtypes lost by reading the header row as data
    for c in T.columns[1:]:
        conv = pd.to_numeric(T[c], errors="coerce")
        if conv.notna().sum() >= T[c].notna().sum():
            T[c] = conv
    return T


def smooth_an(An_raw, window):
    """Gaussian smoothing of the An profile (MATLAB smoothdata 'gaussian' equivalent).

    window <= 1 returns the raw profile. Matches MATLAB's definition: a Gaussian
    kernel of the given window length with std = window/5, normalised over
    the in-bounds part at the edges.
    """
    An_raw = np.asarray(An_raw, float).ravel()
    w = int(round(window))
    if w <= 1:
        return An_raw.copy()
    n = An_raw.size
    sigma = w / 5.0
    # window offsets: -floor(w/2) .. ceil(w/2)-1 (even windows weight the
    # element BEFORE the centre, matching MATLAB's movwindow convention)
    offs = np.arange(-(w // 2), w - (w // 2))
    kern = np.exp(-0.5 * (offs / sigma)**2)
    out = np.empty(n)
    for i in range(n):
        idx = i + offs
        ok = (idx >= 0) & (idx < n)
        kk = kern[ok]
        out[i] = np.sum(kk * An_raw[idx[ok]]) / np.sum(kk)
    return out
