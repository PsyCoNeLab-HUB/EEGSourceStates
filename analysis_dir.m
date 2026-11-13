function d = analysis_dir(S)
%ANALYSIS_DIR Folder of the outputs of the statistics.
%   d = analysis_dir(S): <bns_run_dir(S)>/Analysis, beside the states of
%   the brain-network-state run that the statistics test; in a static-only run
%   (S.dynamic = false, no states), results/Statistics/<S.run_name>
%   ('main' when S.run_name is empty). With S.analysis_name (a variant of
%   the statistics on the same states and matrices, e.g. other
%   covariates): <bns_run_dir(S)>/Analysis_<S.analysis_name>, or
%   results/Statistics/<S.run_name or main>_<S.analysis_name>.
suffix = '';
if isfield(S, 'analysis_name') && ~isempty(S.analysis_name), suffix = ['_' char(S.analysis_name)]; end
if ~isfield(S, 'dynamic') || S.dynamic
    d = fullfile(bns_run_dir(S), ['Analysis' suffix]);
else
    name = 'main';
    if isfield(S, 'run_name') && ~isempty(S.run_name), name = char(S.run_name); end
    d = fullfile(S.results, 'Statistics', [name suffix]);
end
end
