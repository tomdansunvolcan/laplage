function P = compute_partitioning(An, x, Mg_epma, T_new, part_model, SiO2_melt_new, R, rim_pos, opts)
%COMPUTE_PARTITIONING  Mg-in-plagioclase partitioning and initial/final profiles.
%   Refactored (computation only) from partitioning_new.m so it can be called
%   by the GUI or scripts. An is expected already smoothed; Mg_epma may already
%   include analytical noise. Returns a struct P with all fields the diffusion
%   model and the partitioning plots need.
%
%   part_model: 1=Bindeman 1998, 2=Mutch 2022, 3=custom, 4=Dohmen & Blundy 2014
%
%   opts (optional struct, all fields optional):
%     .dMg_rim   additive offset (melt wt%) applied to C_Mg_liq_eq_rim, the melt
%                Mg in equilibrium with the rim. Use to nudge an outlier rim-most
%                EPMA point. Default 0.
%     .dMg_init  additive offset (melt wt%) applied to the interior (core-plateau)
%                melt Mg of the reconstructed initial profile. Default 0.
%     .A_custom,.B_custom  linear partition coefficients for part_model==3
%                (RTlnK = A*XAn + B). Defaults -34100, -17400.

if nargin < 9 || isempty(opts), opts = struct(); end
dMg_rim  = getdef(opts,'dMg_rim',0);
dMg_init = getdef(opts,'dMg_init',0);
A_custom = getdef(opts,'A_custom',-34100);
B_custom = getdef(opts,'B_custom',-17400);
complete = getdef(opts,'complete',false);   % false=rim-core (default), true=rim-to-rim

switch part_model
    case 1   % Bindeman et al. 1998 (negative Mg-An)
        A = -26100;
        B = -25700;
        RTlnKMg_new = A.*0.01.*An + B;

    case 2   % Mutch et al. 2022 (C1-I1 structural transition)
        a1 =  16.9e3;  a2 = -37.2e3;  a3 = 0.83e3;  a4 = -83.3e3;
        XAn_C_I_new = 0.12 + 0.00038.*T_new;       % XAn at the C1-I1 transition
        XAn_dev_new = 0.01.*An - XAn_C_I_new;

        % true piecewise RTlnK: slope a1 below the transition (positive Mg-An),
        % slope a1+a2 above it (negative Mg-An)
        lo = XAn_dev_new <= 0;  hi = ~lo;
        RTlnKMg_new = zeros(numel(An),1);
        RTlnKMg_new(lo) =  a1.*XAn_dev_new(lo)     + a3.*SiO2_melt_new + a4;
        RTlnKMg_new(hi) = (a1+a2).*XAn_dev_new(hi) + a3.*SiO2_melt_new + a4;

        % per-node A,B (RTlnK = A*XAn + B) set ANALYTICALLY from the known slopes.
        % The old two-line fit was skipped when a T sample left <=2 nodes on one
        % side of the transition, zeroing A/B there and producing spurious
        % melt-level eq-Mg spikes in the Monte Carlo. Diffusion now uses the
        % RTlnK field directly, so these are only kept for reference/plots.
        c0 = a3.*SiO2_melt_new + a4;
        A = zeros(numel(An),1);  B = zeros(numel(An),1);
        A(lo) = a1;       B(lo) = c0 - a1.*XAn_C_I_new;
        A(hi) = a1 + a2;  B(hi) = c0 - (a1+a2).*XAn_C_I_new;

    case 3   % custom linear model (A,B user-supplied)
        A = A_custom;
        B = B_custom;
        RTlnKMg_new = A.*0.01.*An + B;

    case 4   % Dohmen & Blundy 2014 (positive Mg-An)
        KCa   = exp((-19107 + 467.*SiO2_melt_new)./(R.*T_new));
        rMg   = 0.89;  rCa = 1.12;
        EM_Mg = 120.03824 - 0.3686.*0.01.*An;
        T_ref = 1290 + 273.15;
        rM_Mg = 1.2895 + 0.00013.*(T_new-T_ref) + (-0.0952 + -0.00004.*(T_new-T_ref)).*0.01.*An;
        KMg   = KCa.*exp(-910.17.*(EM_Mg./T_new).*((rM_Mg./2).*(rCa.^2-rMg.^2) - (1/3).*(rCa.^3-rMg.^3)));
        RTlnKMg_new = R.*T_new.*log(KMg);

        pf = polyfit(0.01.*An(:), RTlnKMg_new(:), 1);  % linearize for the diffusion cross-term
        A = pf(1);  B = pf(2);                         % (base MATLAB; no toolbox needed)

    otherwise
        error('compute_partitioning:badModel','part_model must be 1-4 (got %g).', part_model);
end

% --- equivalent melt compositions -----------------------------------------
C_Mg_liq_eq_rim = Mg_epma(1)./exp(RTlnKMg_new(1)./(R.*T_new)) + dMg_rim;   % +manual offset
C_Mg_liq_eq     = ones(numel(x),1).*C_Mg_liq_eq_rim;          % melt in eq. with rim everywhere
C_Mg_liq_obs    = Mg_epma./exp(RTlnKMg_new./(R.*T_new));      % apparent melt from EPMA

% --- step-like initial melt profile (the rim_pos decision) ----------------
n = numel(x);
if complete
    % rim-to-rim: rim_pos nodes at BOTH ends set to the rim melt, interior plateau
    rim_pos = max(1, min(round(rim_pos), floor((n-1)/2)));
    lo = min(rim_pos+10, n);  hi = max(lo, n-rim_pos-9);     % central plateau, skip both transitions
    C_Mg_liq_initial = (mean(C_Mg_liq_obs(lo:hi)) + dMg_init).*ones(n,1);
    C_Mg_liq_initial(1:rim_pos)       = C_Mg_liq_eq_rim;
    C_Mg_liq_initial(n-rim_pos+1:end) = C_Mg_liq_eq_rim;
else
    % partial (rim-core, default): rim_pos nodes at the rim, core plateau for the rest
    rim_pos  = max(1, min(round(rim_pos), n-1));
    ci_start = min(rim_pos+10, n);                           % skip transition zone for core plateau
    C_Mg_liq_initial = zeros(n,1);
    C_Mg_liq_initial(1:rim_pos)     = C_Mg_liq_eq_rim;
    C_Mg_liq_initial(rim_pos+1:end) = mean(C_Mg_liq_obs(ci_start:end)) + dMg_init;   % +manual offset
end

RTlnKMg_EPMA = R.*T_new.*log(Mg_epma./C_Mg_liq_eq_rim);

% --- equilibrium Mg-in-plagioclase profiles before/after mixing -----------
C_Mg_plg_new = C_Mg_liq_eq_rim.*exp(RTlnKMg_new./(R.*T_new));  % final (eq. with rim melt)
C_Mg_plg_old = C_Mg_liq_initial.*exp(RTlnKMg_new./(R.*T_new)); % initial (pre-mixing)

% --- pack -----------------------------------------------------------------
P.A = A;  P.B = B;
P.RTlnKMg_new      = RTlnKMg_new;
P.RTlnKMg_EPMA     = RTlnKMg_EPMA;
P.C_Mg_liq_eq_rim  = C_Mg_liq_eq_rim;
P.C_Mg_liq_eq      = C_Mg_liq_eq;
P.C_Mg_liq_obs     = C_Mg_liq_obs;
P.C_Mg_liq_initial = C_Mg_liq_initial;
P.C_Mg_plg_new     = C_Mg_plg_new;
P.C_Mg_plg_old     = C_Mg_plg_old;
P.rim_pos          = rim_pos;
end

function v = getdef(s,f,d)
%GETDEF  Return s.(f) if present and non-empty, else default d.
if isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
