%MAKE_REFERENCE  Generate reference_values.json for the Python port regression test.
%   Runs the validated MATLAB compute_partitioning + diffusion_core + diffusion_forward
%   over a battery of configurations (all 4 partition models, offsets, complete BC,
%   upwind, weighted misfit, the sharp-step Mutch synthetic profile, the three Mg
%   diffusivity models, and forward-model snapshot cases) and stores the inputs and outputs as JSON. Re-run this after
%   any MATLAB science change, then re-run test_regression.py to keep the Python port
%   in sync. Self-contained: only depends on reference_data/ next to this script and
%   the ../Matlab version core functions -- no dependency on files outside this repo.

here  = fileparts(mfilename('fullpath'));
mlDir = fullfile(here,'..','Matlab version');
addpath(mlDir);

R = 8.3144621;

% --- dataset 1: example profile (24 nodes) ----------------------------------
d1.An = load(fullfile(here,'reference_data','profile1','An.mat')).An(:);
d1.x  = load(fullfile(here,'reference_data','profile1','x.mat')).x(:);
d1.Mg = load(fullfile(here,'reference_data','profile1','Mg_epma.mat')).Mg_epma(:);

% --- dataset 2: the sharp-step Mutch synthetic (450 nodes) -----------------
d2.An = load(fullfile(here,'reference_data','mutch_sharpstep','An.mat')).An(:);
d2.x  = load(fullfile(here,'reference_data','mutch_sharpstep','x.mat')).x(:);
d2.Mg = load(fullfile(here,'reference_data','mutch_sharpstep','Mg_epma.mat')).Mg_epma(:);

% --- dataset 3: dataset 1 truncated near the rim (14 nodes) ---------------
% Short enough that the diffusion front reaches the interior boundary within
% the best-fit time, so the no-flux and fixed-core options give measurably
% different timescales -- this is what pins the coreBC branch cross-language.
d3.An = d1.An(1:14);  d3.x = d1.x(1:14);  d3.Mg = d1.Mg(1:14);

% --- dataset 4: dataset 1 with uneven spot spacing --------------------------
% Same An/Mg as dataset 1, but the spacing is halved over the first 8 intervals
% and stretched by 1.5x beyond -- the situation of profiles merged from
% different sessions/instruments. Pins the uneven-spacing stencils
% (nonuniform_fd) cross-language.
w4 = [0.5*ones(8,1); 1.5*ones(numel(d1.x)-9,1)];
d4.An = d1.An;  d4.Mg = d1.Mg;  d4.x = d1.x(1) + [0; cumsum(diff(d1.x).*w4)];

yr = 365*24*3600;
def = struct('dMg_rim',0,'dMg_init',0,'A_custom',-34100,'B_custom',-17400,'complete',false);

% name, dataset, pm, SiO2, T(K), rim, opts, dur_s, bothRim, upwind, sigc, sigx, coreBC, Dmodel, aSiO2
T1 = 970+273.15;
cfgs = {
 'model1_default',  1, 1, 65, T1, 3,  def,                                              10*yr, false, false, [],     0, 'noflux', 'vanorman2014', 1
 'model2_mutch',    1, 2, 60, T1, 3,  def,                                              10*yr, false, false, [],     0, 'noflux', 'vanorman2014', 1
 'model3_custom',   1, 3, 65, T1, 3,  setfield(setfield(def,'A_custom',-30000),'B_custom',-20000), 10*yr, false, false, [], 0, 'noflux', 'vanorman2014', 1
 'model4_dohmen',   1, 4, 65, T1, 3,  def,                                              10*yr, false, false, [],     0, 'noflux', 'vanorman2014', 1
 'model1_offsets',  1, 1, 65, T1, 3,  setfield(setfield(def,'dMg_rim',0.15),'dMg_init',-0.10),     10*yr, false, false, [], 0, 'noflux', 'vanorman2014', 1
 'model1_complete', 1, 1, 65, T1, 3,  setfield(def,'complete',true),                    10*yr, true,  false, [],     0, 'noflux', 'vanorman2014', 1
 'model1_upwind',   1, 1, 65, T1, 3,  def,                                              10*yr, false, true,  [],     0, 'noflux', 'vanorman2014', 1
 'model1_weighted', 1, 1, 65, T1, 3,  def,                                              10*yr, false, false, 0.0020, 3, 'noflux', 'vanorman2014', 1
 'mutch_sharpstep', 2, 2, 60, 1000+273.15, 150, setfield(setfield(def,'dMg_init',0.7),'complete',true), 2*yr, true, true, 0.0002, 5, 'noflux', 'vanorman2014', 1
 'model1_fixedcore', 1, 1, 65, T1, 3,  def,                                             10*yr, false, false, [],     0, 'fixed', 'vanorman2014', 1
 'trunc_noflux',    3, 1, 65, T1, 3,  def,                                              10*yr, false, false, [],     0, 'noflux', 'vanorman2014', 1
 'trunc_fixed',     3, 1, 65, T1, 3,  def,                                              10*yr, false, false, [],     0, 'fixed', 'vanorman2014', 1
 'dmodel_faak',     1, 1, 65, 1150+273.15, 3, def,                                      10*yr, false, false, [],     0, 'noflux', 'faak2013',    0.62
 'dmodel_audetat',  1, 1, 65, T1, 3,  def,                                              50*yr, false, false, [],     0, 'noflux', 'audetat2026', 0.6
 'dmodel_aud_mutch',1, 2, 60, 1100+273.15, 3, def,                                      10*yr, false, false, 0.0020, 3, 'fixed',  'audetat2026', 0.8
 'uneven_centered', 4, 1, 65, T1, 3,  def,                                              10*yr, false, false, 0.0020, 3, 'noflux', 'vanorman2014', 1
 'uneven_upwind',   4, 2, 60, T1, 3,  def,                                              10*yr, false, true,  [],     0, 'fixed',  'vanorman2014', 1
};

out = struct();
out.R = R;
out.dataset1 = d1;  out.dataset2 = d2;  out.dataset3 = d3;  out.dataset4 = d4;
out.cases = {};

for c = 1:size(cfgs,1)
    [nm,ds,pm,SiO2,T,rim,opts,dur,bothRim,upwind,sigc,sigx,coreBC,Dmodel,aSiO2] = cfgs{c,:};
    if ds==1, D=d1; elseif ds==2, D=d2; elseif ds==3, D=d3; else, D=d4; end
    P = compute_partitioning(D.An,D.x,D.Mg,T,pm,SiO2,R,rim,opts);
    o = diffusion_core(D.An,D.x,D.Mg,P,T,R,dur,bothRim,upwind,sigc,sigx,coreBC,Dmodel,aSiO2);

    r = struct();
    r.name=nm; r.dataset=ds; r.part_model=pm; r.SiO2=SiO2; r.T=T; r.rim_pos=rim;
    r.opts=opts; r.duration_s=dur; r.bothRim=bothRim; r.upwind=upwind; r.coreBC=coreBC;
    r.Dmodel=Dmodel; r.aSiO2=aSiO2;
    if isempty(sigc), r.sigma_c=-1; else, r.sigma_c=sigc; end   % -1 encodes "unset"
    r.sigma_x=sigx;
    % partitioning outputs
    r.RTlnKMg_new      = P.RTlnKMg_new;
    r.C_Mg_liq_eq_rim  = P.C_Mg_liq_eq_rim;
    r.C_Mg_liq_initial = P.C_Mg_liq_initial;
    r.C_Mg_plg_old     = P.C_Mg_plg_old;
    r.C_Mg_plg_new     = P.C_Mg_plg_new;
    % diffusion outputs
    r.best_time_days = o.best_time_days;
    r.best_rmsd      = o.best_rmsd;
    r.best_chi2red   = o.best_chi2red;      % NaN when unweighted
    r.min_idx        = o.min_idx;           % 1-based
    r.n_timesteps    = numel(o.misfit);
    r.bc_influence   = o.bc_influence;      % NaN for rim-to-rim
    if ds~=2
        r.c_best = o.c_best;                % full profile (small)
    else
        r.c_best_sum = sum(o.c_best);  r.c_best_max = max(o.c_best);
        r.c_best_first = o.c_best(1); r.c_best_last = o.c_best(end);
    end
    out.cases{end+1} = r;
    fprintf('%-16s best=%.4f d  rmsd=%.6g  steps=%d\n', nm, o.best_time_days, o.best_rmsd, r.n_timesteps);
end

% An-smoothing references (MATLAB smoothdata gaussian, several windows)
out.smooth = struct('windows',[2 4 5 8], ...
    'w2',smoothdata(d1.An,'gaussian',2), 'w4',smoothdata(d1.An,'gaussian',4), ...
    'w5',smoothdata(d1.An,'gaussian',5), 'w8',smoothdata(d1.An,'gaussian',8));

% --- forward-model cases: diffusion_forward, no fitting ---------------------
% P is built the way the forward GUI's makeForwardP does: RTlnK comes from
% compute_partitioning (dummy Mg -- RTlnK doesn't depend on Mg), but
% C_Mg_plg_old/C_Mg_plg_new are reconstructed from user-entered rim/interior
% melt values, not from real EPMA data. Both dataset-1 (small, fast) cases
% below exercise the two boundary/advection branches diffusion_core's cases
% already cover for the fitting path: default (centered, no-flux core) and
% upwind + complete (rim-to-rim).
fcfgs = {
 'forward_default',         950+273.15,  4, 1.2, 2.0, [0.3 1.37 13.7].*yr, false, false, 1, 65, 'vanorman2014', 1
 'forward_complete_upwind', 1000+273.15, 5, 0.8, 1.5, [1 10 50].*yr,       true,  true,  2, 60, 'vanorman2014', 1
 'forward_audetat',         1100+273.15, 4, 1.2, 2.0, [0.3 3 30].*yr,      false, false, 1, 65, 'audetat2026',  0.6
};

out.forward_cases = {};
for c = 1:size(fcfgs,1)
    [nm,T,rim,MgRim,MgInt,times_s,bothRim,upwind,pm,SiO2,Dmodel,aSiO2] = fcfgs{c,:};
    D = d1;
    n = numel(D.An);
    Pm = compute_partitioning(D.An,D.x,ones(n,1),T,pm,SiO2,R,rim,def);
    q = Pm.RTlnKMg_new./(R.*T);  expq = exp(q);
    if bothRim
        rp = max(1, min(rim, floor((n-1)/2)));
        C_liq_init = MgInt.*ones(n,1);
        C_liq_init(1:rp)       = MgRim;
        C_liq_init(n-rp+1:end) = MgRim;
    else
        rp = max(1, min(rim, n-1));
        C_liq_init = MgInt.*ones(n,1);
        C_liq_init(1:rp) = MgRim;
    end
    Pf = struct();
    Pf.RTlnKMg_new     = Pm.RTlnKMg_new;
    Pf.C_Mg_liq_eq_rim = MgRim;
    Pf.C_Mg_plg_new    = MgRim.*expq;
    Pf.C_Mg_plg_old    = C_liq_init.*expq;

    fwd = diffusion_forward(D.An, D.x, Pf, T, R, times_s, bothRim, upwind, 'noflux', Dmodel, aSiO2);

    rf = struct();
    rf.name=nm; rf.T=T; rf.rim_pos=rp; rf.Mg_rim=MgRim; rf.Mg_int=MgInt;
    rf.part_model=pm; rf.SiO2=SiO2; rf.bothRim=bothRim; rf.upwind=upwind;
    rf.Dmodel=Dmodel; rf.aSiO2=aSiO2;
    rf.times_s      = times_s;
    rf.c_snap       = fwd.c_snap;
    rf.u_snap       = fwd.u_snap;
    rf.t_snap_days  = fwd.t_snap_days;
    rf.dt           = fwd.dt;
    out.forward_cases{end+1} = rf;
    fprintf('%-24s dt=%.4g s  t_snap=%s d\n', nm, fwd.dt, mat2str(fwd.t_snap_days,6));
end

% --- Mg diffusivity models evaluated directly on a grid ---------------------
% XAn x T x aSiO2 for every model, so the three expressions are pinned
% cross-language independently of the solver.
gXAn = [0.2 0.5 0.85];  gTC = [800 1000 1200];  gA = [0.5 0.8 1];
dk = {'vanorman2014','faak2013','audetat2026'};
out.dmodel = struct('XAn',gXAn,'T_C',gTC,'aSiO2',gA,'models',{dk});
[GX, GT, GA] = ndgrid(gXAn, gTC, gA);     % column-major: XAn fastest, then T, then aSiO2
for m = 1:numel(dk)
    vals = zeros(numel(GX),1);
    for k = 1:numel(GX)
        vals(k) = mg_diffusivity(GX(k), GT(k)+273.15, dk{m}, GA(k), R);
    end
    out.dmodel.(dk{m}) = vals;
end

txt = jsonencode(out);
fid = fopen(fullfile(here,'reference_values.json'),'w');
fwrite(fid,txt); fclose(fid);
fprintf('reference_values.json written (%d cases, %d forward cases)\n', numel(out.cases), numel(out.forward_cases));
