function [keys, labels, tip] = mg_diffusivity_models()
%MG_DIFFUSIVITY_MODELS  Choices for the GUIs' Mg diffusivity dropdown.
%   keys   model identifiers understood by mg_diffusivity (ItemsData)
%   labels display names (Items)
%   tip    tooltip text summarising each model's calibration range
%   Single source of truth for both GUIs; add a model to mg_diffusivity first.

aud    = ['Aud' char(233) 'tat'];      % e-acute via char(): immune to file-encoding settings
keys   = {'vanorman2014','faak2013','audetat2026'};
labels = {'Van Orman 2014','Faak 2013',[aud ' 2026']};   % short, like the partition-model list
tip    = sprintf(['Van Orman et al. 2014: An23-93, 800-1150 C, aSiO2 ~1 (aSiO2 field ignored).\n' ...
                  'Faak et al. 2013: An51-68, 1100-1200 C; no An dependence; D ~ aSiO2^2.6.\n' ...
                  '%s et al. 2026: joint fit to both data sets; depends on An, T and aSiO2.'], aud);
end
