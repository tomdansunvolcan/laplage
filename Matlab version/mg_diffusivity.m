function D = mg_diffusivity(XAn, T, model, aSiO2, R)
%MG_DIFFUSIVITY  Mg-in-plagioclase diffusivity (um^2/s) from a published model.
%
%   D = mg_diffusivity(XAn, T, model, aSiO2, R)
%
%   In : XAn   anorthite mole fraction (scalar or vector, 0-1)
%        T     temperature (K)
%        model (optional char, default 'vanorman2014'):
%          'vanorman2014' - Van Orman et al. (2014), EPSL 385, eq. 4
%                ln D = -6.06 - 7.96 XAn - 287 kJ/mol / RT            (m^2/s)
%                An23-An93, 800-1150 C; experiments buffered near
%                aSiO2 = 1, so aSiO2 is NOT used.
%          'faak2013'     - Faak et al. (2013), GCA 123, eq. 41
%                D = 2.2e-3 exp(-355109 / RT) aSiO2^2.6               (m^2/s)
%                An51-An68, 1100-1200 C. No XAn dependence (none was
%                resolvable over that range), so dD/dx = 0 and the drift
%                term V comes from the partitioning alone.
%          'audetat2026'  - Audetat et al. (2026), J. Petrology, eq. 1, a joint
%                fit to the Faak et al. (2013) and Van Orman et al. (2014) data
%                log10 D = -2.99 XAn - 4.03 - 262914 / (2.303 RT)
%                          - 1.87 (1 - aSiO2)                          (m^2/s)
%        aSiO2 (optional, default 1): silica activity relative to quartz,
%              0 < aSiO2 <= 1. Ignored by 'vanorman2014'.
%        R     (optional, default 8.3144621) gas constant, J/mol/K
%   Out: D, same size as XAn, in um^2/s (the solver's units).

if nargin < 3 || isempty(model), model = 'vanorman2014'; end
if nargin < 4 || isempty(aSiO2), aSiO2 = 1; end
if nargin < 5 || isempty(R),     R = 8.3144621; end
model = lower(char(model));

if ~strcmp(model,'vanorman2014') && ~(isscalar(aSiO2) && aSiO2 > 0 && aSiO2 <= 1)
    error('mg_diffusivity:badASiO2', ...
          'aSiO2 must be a scalar in (0, 1] (silica activity relative to quartz); got %g.', aSiO2);
end

switch model
    case 'vanorman2014'
        D_m2s = exp(-6.06 - 7.96.*XAn - 287000./(R.*T));
    case 'faak2013'
        D_m2s = 2.2e-3 .* exp(-355109./(R.*T)) .* aSiO2.^2.6 .* ones(size(XAn));
    case 'audetat2026'
        % 2.303 kept as printed in the paper (not log(10)) to reproduce it exactly
        D_m2s = 10.^(-2.99.*XAn - 4.03 - 262914./(2.303.*R.*T) - 1.87.*(1 - aSiO2));
    otherwise
        error('mg_diffusivity:badModel', ...
              'Unknown diffusivity model ''%s'' (use vanorman2014, faak2013 or audetat2026).', model);
end

D = D_m2s .* 1e12;     % m^2/s -> um^2/s
end
