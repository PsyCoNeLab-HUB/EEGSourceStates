function L = compute_language_network_strength(S, tag)
%COMPUTE_LANGUAGE_NETWORK_STRENGTH Language-network strength of each state map.
%   L = compute_language_network_strength(S, tag) for the state maps and
%   the mean connectivity of each state's windows (CAT_IC_dyn_<tag>.mat),
%   with the four language lists (enlarged and restricted), using
%   exactly the definitions of stage 3 (extract_language_GT_metrics).
%   Writes language_strength_<tag>.csv; skipped without S.language_file,
%   and for dwPLI (its positive part, which these values use, grows with
%   the noise: run_statistics does not test them either).
L = table();
if isempty(S.language_file) || ~isfile(S.language_file), return; end
if strcmpi(S.conn{S.co}, 'dwpli')
    fprintf('Language network strength skipped: the positive part of dwPLI grows with the noise\n');
    return
end
check_state_outputs(S, tag);                         % the states of these settings and stage 1 outputs
R = load(fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']), 'results');
opt = struct('cCAT', size(R.results.kept_maps, 3), 'language_file', S.language_file);
rows = {};
for which = ["state map", "mean " + string(S.conn{S.co})]   % the mean of the state measure's windows
    if which == "state map", M = R.results.kept_maps; else, M = R.results.mean_wpli_maps; end
    try
        V = extract_language_GT_metrics(opt, {1}, M, {M(:, :, 1)}, 1, R.results.roi_labels);
    catch err
        fprintf('Language network strength skipped: %s\n', err.message);
        return
    end
    for f = fieldnames(V)'
        if startsWith(f{1}, 'Maps')
            v = V.(f{1});
            for k = 1:numel(v)
                rows(end + 1, :) = {which, k, string(erase(f{1}, 'Maps')), v(k)}; %#ok<AGROW>
            end
        end
    end
end
L = cell2table(rows, 'VariableNames', {'matrix', 'state', 'measure', 'value'});
out = fullfile(analysis_dir(S), 'Network visualization', tag);
if ~isfolder(out), mkdir(out); end
writetable(L, fullfile(out, ['language_strength_' tag '.csv']));
end
