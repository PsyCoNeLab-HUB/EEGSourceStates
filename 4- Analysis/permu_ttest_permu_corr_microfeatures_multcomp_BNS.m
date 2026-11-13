function [G, C] = permu_ttest_permu_corr_microfeatures_multcomp_BNS(S, tag, labelset)
%PERMU_TTEST_PERMU_CORR_MICROFEATURES_MULTCOMP_BNS Temporal features of the states: group tests and correlations.
%   [G, C] = permu_ttest_permu_corr_microfeatures_multcomp_BNS(S, tag, labelset)
%   tag       '<inv>_<band>_<conn>' of stage 3, e.g. 'eloreta_beta1_wpli'
%   labelset  'raw' or 'smoothed'
%   Called by run_statistics.m. Parameters:
%   TotalExpVar, IndExpVar, MeanDuration, MeanOccurrence, Coverage, MeanGCP,
%   DurationStdDev, GCPStdDev, DurationCoeffVar, GCPCoeffVar (GFP of the
%   stage 3 files = global connectivity power, GCP), the transition
%   matrices (OrgTM, DeltaTM, one test per pair of states) and, with the
%   raw labels, the energy and entropy of the state activations (they do
%   not depend on the labels).
%   Covariates: S.covariates and S.covariate_sets (permu_ttest_permu_corr_BNS).
%   Writes microfeatures_<labelset>_group_comparison.csv and
%   microfeatures_<labelset>_correlations.csv (Analysis/Statistical analysis/<tag>).

%% 1.1. Define basic param
params = {'TotalExpVar', 'IndExpVar', 'MeanDuration', 'MeanOccurrence', 'Coverage', 'MeanGFP', ...
          'DurationStdDev', 'GFPStdDev', 'DurationCoeffVar', 'GFPCoeffVar', 'OrgTM', 'DeltaTM'};
rename = {'MeanGFP', 'MeanGCP'; 'GFPStdDev', 'GCPStdDev'; 'GFPCoeffVar', 'GCPCoeffVar'};
out_dir = fullfile(bns_run_dir(S), 'Analysis', 'Statistical analysis', tag);

%% 2. Load the features of every group
F = load_bns_features(S, 'microfeatures', 'microfeatures', labelset, tag, params, rename);
ee = fullfile(bns_run_dir(S), 'Results', ['signal_energy_entropy_' tag '.mat']);
if strcmp(labelset, 'raw') && isfile(ee)
    E = load(ee, 'signalAll', 'run_id');
    R = load(fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']), 'run_id');
    if ~isfield(E, 'run_id') || ~strcmp(E.run_id, R.run_id)        % another run's file
        error('permu_microfeatures:stale', '%s does not come from the current stage 3 run: run stage 3 again', ee);
    end
    ids = string(E.signalAll.ids);
    [st, sb] = ndgrid(1:size(E.signalAll.energy, 1), 1:numel(ids));
    F = [F; table(ids(sb(:)), repmat("Energy", numel(sb), 1), st(:), E.signalAll.energy(:), ...
            'VariableNames', F.Properties.VariableNames); ...
         table(ids(sb(:)), repmat("Entropy", numel(sb), 1), st(:), E.signalAll.entropy(:), ...
            'VariableNames', F.Properties.VariableNames)];
end

%% 3. Group comparisons and correlations (permutations, max-T, FDR)
[G, C] = permu_ttest_permu_corr_BNS(S, F, ['microfeatures_' labelset], out_dir);
end
