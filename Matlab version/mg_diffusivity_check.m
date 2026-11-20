function note = mg_diffusivity_check(model, T_C, An, aSiO2)
%MG_DIFFUSIVITY_CHECK  Flags use of a D_Mg model outside its experimental range.
%
%   note = mg_diffusivity_check(model, T_C, An, aSiO2)
%
%   In : model  key understood by mg_diffusivity
%        T_C    temperature (C), scalar
%        An     anorthite profile (mol%), any shape; its min/max are checked
%        aSiO2  silica activity (ignored for vanorman2014)
%   Out: note   '' when everything is inside the calibration, otherwise a
%               one-line warning naming what is extrapolated.
%
%   Calibration ranges (experimental conditions of the underlying data):
%     vanorman2014  800-1150 C, An23-93
%     faak2013      1100-1200 C, An51-68, aSiO2 ~0.62-1
%     audetat2026   800-1200 C, An23-93, aSiO2 ~0.62-1 (union of both data sets)
%   The GUIs only report this; nothing is clamped or blocked.

if nargin < 4 || isempty(aSiO2), aSiO2 = 1; end
switch lower(char(model))
    case 'vanorman2014', Tr = [800 1150];  Ar = [23 93];  ar = [];
    case 'faak2013',     Tr = [1100 1200]; Ar = [51 68];  ar = [0.62 1];
    case 'audetat2026',  Tr = [800 1200];  Ar = [23 93];  ar = [0.62 1];
    otherwise, note = '';  return;
end

parts = {};
if T_C < Tr(1) || T_C > Tr(2)
    parts{end+1} = sprintf('T %.0f C outside %d-%d C', T_C, Tr(1), Tr(2));
end
Amin = min(An(:));  Amax = max(An(:));
if Amin < Ar(1) || Amax > Ar(2)
    parts{end+1} = sprintf('An %.0f-%.0f outside An%d-%d', Amin, Amax, Ar(1), Ar(2));
end
if ~isempty(ar) && (aSiO2 < ar(1) || aSiO2 > ar(2))
    parts{end+1} = sprintf('aSiO2 %.2f outside %.2f-%.2f', aSiO2, ar(1), ar(2));
end

if isempty(parts)
    note = '';
else
    note = ['D_Mg extrapolated: ' strjoin(parts, '; ')];
end
end
