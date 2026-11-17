function f = unused_settings(S)
%UNUSED_SETTINGS The settings that a run does not use.
%   f = unused_settings(S), S checked by check_settings: the names of the
%   fields of S that change nothing in this run:
%   - static only (S.dynamic = false): the settings of the brain network
%     states (with the state measure, the language lists and the per-group
%     file names of stage 3); without the window mean (S.static_matrices without
%     'window_mean') also those of the windows (window_overlap, aec_window,
%     aec_step, measure_windows), and window_cycles and window_length when
%     the filter is not the 'window' rule (which reads them);
%   - S.filter_span, unless the filter is the 'window' rule.
%   check_settings warns when one of them is set in a static-only run; the
%   statistics leave them out of the settings compared with an earlier run
%   (run_statistics, statistics_snapshot), as stage 1 leaves them out of
%   its key (settings_key).
f = {};
window_rule = ~isfield(S, 'filter_transition') || strcmpi(char(string(S.filter_transition)), 'window');
if isfield(S, 'dynamic') && ~S.dynamic
    f = {'NCs', 'k_selection', 'k_fixed', 'k_alternatives', ...
        'stability', 'reps', 'max_iterations', 'clustering', 'clustering_engine', 'null_test', 'continuum_test', ...
        'minTime', 'minTime_s', 'minTime_dwpli', 'energy_entropy', 'label_sets', 'network_tests', 'state_free', ...
        'window_measures', 'surrogate_variability', 'surrogate_variability_n', 'duration_checks', 'duration_strata', ...
        'sequence_features', 'sequence_windows', 'sequence_surrogates', 'state_conn', 'language_file', 'group_files'};
    window_mean = ~isfield(S, 'static_matrices') || isempty(S.static_matrices) || ...  % the default, or asked
        ((iscellstr(S.static_matrices) || ischar(S.static_matrices) || isstring(S.static_matrices)) && ...
        any(strcmp(cellstr(S.static_matrices), 'window_mean')));
    if ~window_mean, f = [{'window_overlap', 'aec_window', 'aec_step', 'measure_windows'}, f]; end
    if ~window_mean && ~window_rule, f = [f, {'window_cycles', 'window_length'}]; end
end
if ~window_rule, f = [f, {'filter_span'}]; end
end
