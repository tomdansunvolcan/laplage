function out = diffusion_forward(An, x, P, T_new, R, times_s, bothRim, upwind, coreBC, Dmodel, aSiO2)
%DIFFUSION_FORWARD  Forward Mg diffusion: profile snapshots at requested times.
%
%   Same apparent-melt numerics as diffusion_core (centered/upwind advection,
%   Dirichlet rim, no-flux core or rim-to-rim), but with NO fitting: the model
%   is integrated once from the initial profile P.C_Mg_plg_old up to
%   max(times_s), and the Mg profile is captured at each requested time (the
%   nearest time step, so actual times can differ from requested by up to dt).
%
%   In : An smoothed (mol%), x (um), P from compute_partitioning, T_new (K), R,
%        times_s (vector of snapshot times in seconds, any order),
%        bothRim (optional, default false), upwind (optional, default false),
%        coreBC (optional char, default 'noflux'): interior boundary for a
%        partial profile, 'noflux' (Neumann) or 'fixed' (Dirichlet at the
%        inferred initial core). Ignored when bothRim is true. See diffusion_core.
%        Dmodel (optional char, default 'vanorman2014') and aSiO2 (optional,
%        default 1): Mg diffusivity model and silica activity, see mg_diffusivity.
%   Out: struct with
%        c_snap        [numel(times) x nodes] Mg profiles at the snapshots
%        u_snap        same in apparent-melt space u = C*exp(-q)
%        t_snap_days   actual snapshot times (days)
%        dt, DMg, V    time step (s), diffusivity, drift velocity
%        hloc          smallest spacing adjacent to each node (um); spots may be
%                      unevenly spaced, see nonuniform_fd

if nargin < 7 || isempty(bothRim), bothRim = false; end
if nargin < 8 || isempty(upwind),  upwind  = false; end
if nargin < 9 || isempty(coreBC), coreBC = 'noflux'; end
coreBC = lower(char(coreBC));
if ~any(strcmp(coreBC, {'noflux','fixed'}))
    error('diffusion_forward:badCoreBC', 'coreBC must be ''noflux'' or ''fixed''.');
end
if nargin < 10 || isempty(Dmodel), Dmodel = 'vanorman2014'; end
if nargin < 11 || isempty(aSiO2),  aSiO2  = 1; end

nodes = numel(An);
XAn   = 0.01.*An;
times_s = times_s(:)';                         % row, keep user order

% Mg diffusivity in um^2/s (default Van Orman et al. 2014; see mg_diffusivity)
DMg = mg_diffusivity(XAn, T_new, Dmodel, aSiO2, R);

% static potential field q = RTlnK/(R*T) and the melt mapping exp(q)
q    = P.RTlnKMg_new./(R.*T_new);
expq = exp(q);

% finite-difference weights on the true (possibly uneven) node positions
G = nonuniform_fd(x);
I = (2:nodes-1)';                          % interior nodes

% static advection velocity V = dD/dx + D*dq/dx (centered interior, one-sided ends)
D_difx = zeros(nodes,1);   q_difx = zeros(nodes,1);
D_difx(I) = G.bm.*DMg(I-1) + G.b0.*DMg(I) + G.bp.*DMg(I+1);
q_difx(I) = G.bm.*q(I-1)   + G.b0.*q(I)   + G.bp.*q(I+1);
D_difx(1)     = (DMg(2)-DMg(1))./G.h_first;  q_difx(1)     = (q(2)-q(1))./G.h_first;
D_difx(nodes) = (DMg(nodes)-DMg(nodes-1))./G.h_last;
q_difx(nodes) = (q(nodes)-q(nodes-1))./G.h_last;
V = D_difx + DMg.*q_difx;

% explicit stability: diffusion limit + advection CFL (smallest local spacing)
dt_diff = min((0.45.*G.hloc.^2)./DMg);
dt_adv  = min(0.9.*G.hloc./abs(V));
dt      = min(dt_diff, dt_adv);
upw_fwd = V(I) >= 0;                       % upwind direction (used if upwind)

% snapshot step indices (nearest step; time 0 -> initial profile)
snap_steps = max(0, round(times_s./dt));
timesteps  = max(snap_steps);

u_new = P.C_Mg_plg_old./expq;
u_rim = P.C_Mg_plg_new(1)./expq(1);
u_init_core = u_new(nodes);            % pinned value when coreBC = 'fixed'

nt = numel(times_s);
c_snap = zeros(nt, nodes);  u_snap = zeros(nt, nodes);  t_snap = zeros(1, nt);
hit = (snap_steps == 0);                      % t=0 snapshots = initial profile
c_snap(hit,:) = repmat((u_new.*expq)', sum(hit), 1);
u_snap(hit,:) = repmat(u_new', sum(hit), 1);

for j = 1:timesteps
    u_old = u_new;

    u_old_dif2x = G.am.*u_old(I-1) + G.a0.*u_old(I) + G.ap.*u_old(I+1);
    if upwind
        u_old_difx = (u_old(I) - u_old(I-1))./G.hm;           % backward upwind
        u_fwd      = (u_old(I+1) - u_old(I))./G.hp;           % forward upwind
        u_old_difx(upw_fwd) = u_fwd(upw_fwd);
    else
        u_old_difx = G.bm.*u_old(I-1) + G.b0.*u_old(I) + G.bp.*u_old(I+1);  % centered
    end
    u_new(I) = u_old(I) + dt.*( DMg(I).*u_old_dif2x + V(I).*u_old_difx );

    u_new(1) = u_rim;                          % rim: Dirichlet melt reservoir
    if bothRim
        u_new(nodes) = u_rim;                  % rim-to-rim: far end also pinned
    elseif strcmp(coreBC,'fixed')              % core: Dirichlet at initial core
        u_new(nodes) = u_init_core;
    else                                       % core: no-flux (ghost node)
        un_dif2x = 2.*(u_old(nodes-1) - u_old(nodes))./(G.h_last.^2);
        u_new(nodes) = u_old(nodes) + dt.*( DMg(nodes).*un_dif2x );
    end

    hit = (snap_steps == j);
    if any(hit)
        c_snap(hit,:) = repmat((u_new.*expq)', sum(hit), 1);
        u_snap(hit,:) = repmat(u_new', sum(hit), 1);
        t_snap(hit)   = j.*dt/86400;
    end
end

out.c_snap      = c_snap;
out.u_snap      = u_snap;
out.t_snap_days = t_snap;
out.dt          = dt;
out.DMg         = DMg;
out.V           = V;
out.hloc        = G.hloc;          % local node spacing (um), for the cell Peclet number
end
