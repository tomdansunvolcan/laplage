function out = diffusion_core(An, x, Mg_target, P, T_new, R, duration_s, bothRim, upwind, sigma_c, sigma_x, coreBC, Dmodel, aSiO2)
%DIFFUSION_CORE  One Mg-in-plagioclase diffusion run, apparent-melt formulation.
%
%   Solves the An-coupled Mg diffusion (Costa et al. 2003) after a change of
%   variable to the "apparent melt" u = C/exp(q), q = RTlnK/(R*T). Because An is
%   fixed in time, q is static and the C-equation
%        dC/dt = d/dx[ D ( dC/dx - C dq/dx ) ]
%   becomes a plain advection-diffusion equation for u
%        du/dt = D d2u/dx2 + V du/dx ,   V = dD/dx + D dq/dx .
%   The An coupling is NOT removed -- it survives as the drift velocity V and in
%   the back-transform C = u*exp(q). The advantage over the C-form is that the
%   coupling now enters through dq/dx (first derivative of RTlnK: a finite STEP
%   at the Mutch C1-I1 inversion) instead of d2q/dx2 (a spike), so the sign
%   inversion is handled gracefully. For constant-slope models (Bindeman /
%   custom / Dohmen) q is smooth and this reduces to the previous scheme.
%
%   In : An smoothed (mol%), x (um; spots may be unevenly spaced, the solver
%        uses the true positions, see nonuniform_fd),
%        Mg_target (wt%, the EPMA profile to match),
%        P from compute_partitioning, T_new (K), R, duration_s (seconds),
%        bothRim (optional logical, default false): if true the profile is
%        treated as rim-to-rim (complete) -- both ends are Dirichlet melt
%        reservoirs pinned to the same rim value; if false the core (last node)
%        is a no-flux boundary (partial profile, the default).
%        upwind (optional logical, default false): false = centered advection
%        (2nd-order); true = 1st-order sign-based upwind.
%        sigma_c (optional, wt%): analytical Mg uncertainty for the goodness-of-fit.
%        sigma_x (optional, um, default 0): spatial (positional) uncertainty.
%        If sigma_c>0 the misfit is the effective-variance reduced chi-square
%          chi2red = (1/(n-1)) * sum( r^2 / (sigma_c^2 + (dc/dx)^2 sigma_x^2) ),
%        which down-weights steep regions by the amount sigma_x justifies; the
%        best fit minimises it. If sigma_c is omitted/<=0 the misfit is the plain
%        equal-weight RMSD (the original metric). sigma_x=0 reduces chi2red to a
%        scaled RMSD, so the best-fit time matches the unweighted case.
%        coreBC (optional char, default 'noflux'): interior boundary for a
%        partial profile (ignored when bothRim is true). 'noflux' = Neumann;
%        the crystal beyond the traverse is in local partitioning equilibrium
%        with the last measured node. 'fixed' = Dirichlet pinned at the inferred
%        INITIAL core apparent melt. The two bracket the plausible range: no
%        exchange vs unlimited exchange with the unmeasured part of the crystal.
%        Dmodel (optional char, default 'vanorman2014'): Mg diffusivity model,
%        'vanorman2014', 'faak2013' or 'audetat2026' (see mg_diffusivity).
%        aSiO2 (optional, default 1): silica activity, used by faak2013 and
%        audetat2026 only.
%   Out: struct with c_best, c_final, misfit, time_days, best_time_days, min_idx,
%        best_score, best_rmsd, best_chi2red, weighted, and bc_influence -- the
%        drift of the interior node at the best fit as a fraction of the initial
%        profile range. Below ~0.01-0.02 the diffusion front never reached the
%        boundary and the timescale is insensitive to the choice of coreBC.

if nargin < 8 || isempty(bothRim), bothRim = false; end
% advection differencing: upwind=false -> centered (2nd-order, default);
% upwind=true -> 1st-order sign-based upwind (more dissipative but robust on
% very sharp An steps).
if nargin < 9  || isempty(upwind),  upwind  = false; end
if nargin < 10 || isempty(sigma_c), sigma_c = []; end
if nargin < 11 || isempty(sigma_x), sigma_x = 0;  end
% interior boundary for partial profiles: 'noflux' (Neumann, default) or
% 'fixed' (Dirichlet at the inferred initial core). Ignored if bothRim is true.
if nargin < 12 || isempty(coreBC), coreBC = 'noflux'; end
coreBC = lower(char(coreBC));
if ~any(strcmp(coreBC, {'noflux','fixed'}))
    error('diffusion_core:badCoreBC', 'coreBC must be ''noflux'' or ''fixed''.');
end
if nargin < 13 || isempty(Dmodel), Dmodel = 'vanorman2014'; end
if nargin < 14 || isempty(aSiO2),  aSiO2  = 1; end
useWeighted = ~isempty(sigma_c) && sigma_c > 0;     % effective-variance reduced chi-square

nodes = numel(An);
XAn   = 0.01.*An;

% Mg diffusivity in um^2/s (default Van Orman et al. 2014; see mg_diffusivity)
DMg = mg_diffusivity(XAn, T_new, Dmodel, aSiO2, R);

% static potential field q = RTlnK/(R*T) and the melt mapping exp(q)
q    = P.RTlnKMg_new./(R.*T_new);
expq = exp(q);

% finite-difference weights on the true (possibly uneven) node positions
G = nonuniform_fd(x);
I = (2:nodes-1)';                          % interior nodes

% --- static advection velocity V = dD/dx + D*dq/dx (centered interior, ---
%     one-sided ends), kept in the _difx labeling ------------------------
D_difx = zeros(nodes,1);   q_difx = zeros(nodes,1);
D_difx(I) = G.bm.*DMg(I-1) + G.b0.*DMg(I) + G.bp.*DMg(I+1);
q_difx(I) = G.bm.*q(I-1)   + G.b0.*q(I)   + G.bp.*q(I+1);
D_difx(1)     = (DMg(2)-DMg(1))./G.h_first;  q_difx(1)     = (q(2)-q(1))./G.h_first;
D_difx(nodes) = (DMg(nodes)-DMg(nodes-1))./G.h_last;
q_difx(nodes) = (q(nodes)-q(nodes-1))./G.h_last;
V = D_difx + DMg.*q_difx;

% explicit stability: diffusion limit, plus advection CFL when V is large,
% both set by the smallest local spacing
dt_diff = min((0.45.*G.hloc.^2)./DMg);
dt_adv  = min(0.9.*G.hloc./abs(V));        % Inf when V==0 (no An gradient)
dt      = min(dt_diff, dt_adv);
timesteps = ceil(duration_s/dt);
upw_fwd = V(I) >= 0;                       % upwind direction (used if upwind)

% work in apparent-melt space: u = C/exp(q)
u_init = P.C_Mg_plg_old./expq;         % initial condition (= C_Mg_liq_initial)
u_new  = u_init;
u_rim  = P.C_Mg_plg_new(1)./expq(1);   % fixed rim apparent melt (= C_Mg_liq_eq_rim)
u_init_core = u_init(nodes);           % pinned value when coreBC = 'fixed'
u_init_range = max(u_init) - min(u_init);   % scale for the bc_influence diagnostic

misfit       = zeros(timesteps,1);
time_days    = zeros(timesteps,1);
u_core_hist  = zeros(timesteps,1);     % interior node through time (diagnostic)
best_score   = inf;
best_rmsd_val= inf;
c_best       = u_new.*expq;
min_idx      = 1;

for j = 1:timesteps
    u_old = u_new;

    u_old_dif2x = G.am.*u_old(I-1) + G.a0.*u_old(I) + G.ap.*u_old(I+1);
    if upwind                                                 % toggle (default false)
        u_old_difx = (u_old(I) - u_old(I-1))./G.hm;           % backward upwind
        u_fwd      = (u_old(I+1) - u_old(I))./G.hp;           % forward upwind
        u_old_difx(upw_fwd) = u_fwd(upw_fwd);
    else
        u_old_difx = G.bm.*u_old(I-1) + G.b0.*u_old(I) + G.bp.*u_old(I+1);  % centered
    end
    u_new(I) = u_old(I) + dt.*( DMg(I).*u_old_dif2x + V(I).*u_old_difx );

    % rim: Dirichlet melt-reservoir BC. Pins only the outermost (surface) node;
    % this boundary width is independent of rim_pos (which only sets the
    % initial-profile step in compute_partitioning). Pin more nodes if a profile
    % needs a firmer rim anchor.
    u_new(1) = u_rim;

    if bothRim
        % complete (rim-to-rim) profile: the last node is also a melt rim,
        % pinned to the same value as node 1 (Dirichlet at both ends)
        u_new(nodes) = u_rim;
    elseif strcmp(coreBC,'fixed')
        % core: Dirichlet pinned at the inferred initial core composition --
        % the unmeasured crystal acts as an unlimited reservoir. Together with
        % 'noflux' (no exchange) this brackets the plausible interior behaviour.
        u_new(nodes) = u_init_core;
    else
        % core: no-flux (Neumann). J ~ exp(q)*du/dx, so no-flux <=> du/dx = 0;
        % second derivative uses the ghost node u(n+1)=u(n-1)
        un_difx   = 0;
        un_dif2x  = 2.*(u_old(nodes-1) - u_old(nodes))./(G.h_last.^2);
        u_new(nodes) = u_old(nodes) + dt.*( DMg(nodes).*un_dif2x + V(nodes).*un_difx );
    end
    u_core_hist(j) = u_new(nodes);

    % back-transform to real Mg-in-plag and score against the EPMA target
    c_new = u_new.*expq;
    r = c_new - Mg_target;
    rmsd = sqrt(sum(r.^2)./nodes);                         % equal-weight RMSD (wt%)
    if useWeighted
        slope = fd_slope(c_new, G);                        % local model slope (wt%/um)
        veff  = sigma_c.^2 + (slope.*sigma_x).^2;          % effective per-point variance
        score = sum(r.^2./veff)./(nodes-1);                % reduced chi-square
    else
        score = rmsd;
    end
    misfit(j)    = score;
    time_days(j) = (j.*dt)/86400;
    if score < best_score
        best_score = score;  best_rmsd_val = rmsd;  c_best = c_new;  min_idx = j;
    end
end

out.c_best         = c_best;
out.c_final        = u_new.*expq;
out.misfit         = misfit;
out.time_days      = time_days;
out.best_time_days = time_days(min_idx);
out.min_idx        = min_idx;
out.best_score     = misfit(min_idx);          % the quantity minimised (chi2red or RMSD)
out.best_rmsd      = best_rmsd_val;            % unweighted RMSD at the best fit (wt%)
out.weighted       = useWeighted;
if useWeighted, out.best_chi2red = best_score; else, out.best_chi2red = NaN; end
out.DMg            = DMg;
out.coreBC         = coreBC;
out.Dmodel         = lower(char(Dmodel));
out.aSiO2          = aSiO2;
% Interior-boundary influence: how far the last node drifted from its initial
% value by the best-fit time, as a fraction of the initial profile range. Small
% values mean the diffusion front never reached the truncation, so the retrieved
% timescale does not depend on the interior condition imposed there.
if bothRim || u_init_range <= 0
    out.bc_influence = NaN;                % undefined for rim-to-rim / flat profiles
else
    out.bc_influence = abs(u_core_hist(min_idx) - u_init_core)./u_init_range;
end
end

function s = fd_slope(c, G)
% dc/dx on the (possibly uneven) nodes: 2nd-order centered interior, one-sided
% ends (same as numpy.gradient(c, x) with edge_order=1)
n = numel(c);
s = zeros(size(c));
s(2:n-1) = G.bm.*c(1:n-2) + G.b0.*c(2:n-1) + G.bp.*c(3:n);
s(1) = (c(2) - c(1))./G.h_first;
s(n) = (c(n) - c(n-1))./G.h_last;
end
