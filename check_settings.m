function S = check_settings(S)
%CHECK_SETTINGS Validate the settings and fill the optional ones.
%   S = check_settings(S) with S from pipeline_settings (or a copy edited
%   for another dataset). Optional fields that are missing get the
%   defaults below, so a settings file for a new dataset only needs the
%   fields that differ. Errors name the field to fix. A field that the
%   pipeline does not know (e.g. a misspelled name) is an error that
%   suggests the closest known name.

% optional fields and their defaults (S.dynamic: true where the folder
% of the brain network states is, false in a static-only pipeline)
has_states = ~isempty(stage_folder(S.root, 'Dynamic connectivity'));
def = struct( ...
    'toolboxes', fullfile(fileparts(S.root), 'Toolboxes'), ...
    'id_regexp', '', 'srate', [], 'resample', [], 'core_start', 0, 'core_duration', [], ...
    'edge_trim', 1, 'filter_transition', 'window', 'filter_span', 2, 'boundary_events', {{'boundary', 'New Segment'}}, 'bad_events', {{'bad*'}}, 'min_segment', 4, ...
    'channel_subset', {{}}, 'min_channels', 16, 'eloreta_lambda', 0.05, 'lcmv_lambda', '5%', 'lcmv_kappa', [], ...
    'wmne', struct('weightExp', 0.5, 'weightLimit', 10, 'SNR', 3), ...
    'window_cycles', 6, 'window_length', [], 'window_overlap', 0.5, 'aec_window', 6, 'aec_step', 0.5, 'measure_windows', struct(), ...
    'aec_orth_regression', 'recording', 'dwpli_epoch_cycles', 6, 'dwpli_epoch_length', [], ...
    'anatomy', '', 'anatomy_individual', false, 'anatomy_fallback', false, ...
    'save_scouts', true, 'orientation', 'normal', 'scout_function', 'mean', 'toolbox_check', 'warn', 'drop_flat_channels', true, 'parallel', true, 'max_workers', 8, ...
    'subs_info', '', 'id_column', 'ID', 'group_column', 'group', 'group_files', {{}}, 'id_fields', '', ...
    'table_id_field', '', 'wide_by', '', 'exchangeability_blocks', '', ...
    'state_conn', 'wpli', 'NCs', 3:7, 'k_selection', 'stability', 'k_rule', 'tolerance', 'k_fixed', [], 'k_alternatives', 0.1, 'stability', struct('splits', 20, 'reps', 50), 'reps', 200, 'max_iterations', 1000, 'clustering', 'modkmeans', 'clustering_engine', 'fast', 'null_test', struct('n_surrogates', 19, 'reps', 20), 'continuum_test', struct('n_null', 19, 'nulls', {{'recording', 'pooled'}}, 'n_windows', 20000, 'reps', 20, 'splits', 10, 'stab_reps', 5), 'minTime', 5, 'minTime_s', [], 'minTime_dwpli', 0, ...
    'energy_entropy', false, 'network_table', '', 'language_file', '', 'seed', 20261015, ...
    'n_perm', 10000, 'alpha', 0.05, 'correlation_type', 'pearson', 'correlation_test', 'wild_bootstrap', 'group_test', 'permutation', 'label_sets', {{'raw', 'smoothed'}}, ...
    'comparisons', struct('name', {}, 'A', {}, 'B', {}), 'covariates', {{}}, 'categorical_covariates', {{}}, ...
    'correlations', struct('name', {}, 'columns', {}, 'subjects', {}, 'covariates', {}, 'zero_as_missing', {}), ...
    'covariate_sets', struct('name', {}, 'correlations', {}, 'covariates', {}, 'columns', {}), ...
    'nbs', struct('thresh', 3.1, 'perms', 5000, 'size', 'extent'), ...
    'network_tests', struct('n_perm', 10000, 'n_boot', 1000, 'min_windows', 10), 'figures', true, 'figures_within_family', true, 'state_free', true, 'spectral_profile', true, ...
    'window_measures', true, 'surrogate_variability', true, 'surrogate_variability_n', 5, 'sequence_features', true, 'state_matrix', 'windows', 'sequence_windows', 'shortest', 'sequence_surrogates', 200, 'fit_windows', 'all', 'reliability', true, 'reliability_block', 10, 'duration_checks', true, 'duration_strata', '', ...
    'dynamic', has_states, 'static_measures', {{}}, 'static_matrices', {{}}, 'static_families', {{'global'}}, ...
    'enrichment', struct('n_perm', 10000), 'analysis_name', '', 'replace_outputs', false, 'statistical_analysis', true);
required = {'root', 'results', 'data', 'file_pattern', 'montages', 'atlases', 'inv', 'bands', 'conn', 'groups'};
% other fields the pipeline reads: optional ones without a default here,
% a former name, and fields that check_settings and setup_toolboxes add
other = {'iaf', 'psd', 'individual_bands', 'bands_individual', 'run_name', 'stop_on_error', 'toolbox_paths', ...
         'openmeeg_python', 'modkmeans_engine', 'co', 'iaf_used', 'versions', 'signal_entropy_dir', 'n_null', 'derived'};
known = [fieldnames(def)', required, other];
unknown = setdiff(fieldnames(S)', known);
if ~isempty(unknown)
    msg = strings(1, numel(unknown));
    for i = 1:numel(unknown)
        d = cellfun(@(k) edit_distance(lower(unknown{i}), lower(k)), known);
        [dm, j] = min(d);
        msg(i) = "S." + unknown{i};
        if dm <= max(2, floor(numel(unknown{i}) / 3)), msg(i) = msg(i) + " (did you mean S." + known{j} + "?)"; end
    end
    error('check_settings:unknown', 'Unknown setting(s): %s. See pipeline_settings.m for the fields', strjoin(msg, ', '));
end
% the fields of settings that are structs: a misspelled field inside one
% (S.nbs.perm for S.nbs.perms) is an error too, not a default used
% silently (S.psd: check_psd; S.measure_windows: its fields are measures)
sub = struct('wmne', {fieldnames(def.wmne)'}, 'stability', {fieldnames(def.stability)'}, ...
    'null_test', {fieldnames(def.null_test)'}, 'continuum_test', {fieldnames(def.continuum_test)'}, ...
    'nbs', {fieldnames(def.nbs)'}, 'network_tests', {fieldnames(def.network_tests)'}, ...
    'enrichment', {fieldnames(def.enrichment)'}, 'iaf', {{'bins', 'bin_hz', 'measure', 'no_peak', 'channels', ...
    'search', 'cmin', 'sgf_frame', 'sgf_order', 'checks', 'max_disagreement', 'edge_check'}});
for f = fieldnames(sub)'
    if ~isfield(S, f{1}) || ~isstruct(S.(f{1})) || ~isscalar(S.(f{1})), continue; end
    bad = setdiff(fieldnames(S.(f{1}))', sub.(f{1}));
    if ~isempty(bad)
        msg = strings(1, numel(bad));
        for i = 1:numel(bad)
            d = cellfun(@(k) edit_distance(lower(bad{i}), lower(k)), sub.(f{1}));
            [dm, j] = min(d);
            msg(i) = "S." + f{1} + "." + bad{i};
            if dm <= max(2, floor(numel(bad{i}) / 3)), msg(i) = msg(i) + " (did you mean S." + f{1} + "." + sub.(f{1}){j} + "?)"; end
        end
        error('check_settings:unknown', 'Unknown setting(s): %s; the fields of S.%s are %s', strjoin(msg, ', '), ...
            f{1}, strjoin(sub.(f{1}), ', '));
    end
end
if isfield(S, 'n_null')                             % small-worldness's null graphs: not computed
    warning('check_settings:n_null', 'S.n_null is no longer used: small-worldness is not computed');
    S = rmfield(S, 'n_null');
end
% settings already checked and checked again (e.g. S.state_conn changed
% in a loop over measures): the values that check_settings derived from
% other settings or filled in as defaults (S.derived) are derived again
% from the current ones, unless they were edited since
rechecked = isfield(S, 'derived');
if rechecked
    for f = fieldnames(S.derived)'
        d = S.derived.(f{1});
        if isfield(S, f{1}) && isequal(S.(f{1}), d.set)
            if d.absent, S = rmfield(S, f{1}); else, S.(f{1}) = d.given; end
        end
    end
    S = rmfield(S, 'derived');
end
derived = struct();
given = fieldnames(S);
filled = setdiff(fieldnames(def)', given);         % defaults filled in (recorded in S.derived at the end)
for f = filled
    S.(f{1}) = def.(f{1});
end
if ~S.dynamic                                       % static only: the defaults of the static-only template
    static_def = {'save_scouts', false; ...                         % nothing reads the region time series
        'static_families', {'global', 'networks', 'regions', 'power'}; ...
        'filter_transition', 'brainstorm'; ...                      % Brainstorm's filter
        'min_segment', 6};
    for k = 1:size(static_def, 1)
        f = static_def{k, 1};
        if ~ismember(f, given)
            S.(f) = static_def{k, 2};
            derived.(f) = struct('absent', true, 'given', [], 'set', {S.(f)});
        end
    end
    changed = intersect({'filter_transition', 'min_segment'}, setdiff(static_def(:, 1)', given));
    if ~isempty(changed) && ~rechecked              % said (once), not silent: another filter than a run with states
        fprintf(['Static only (S.dynamic = false): %s (the defaults of a static-only run; a run with states uses ' ...
            'filter_transition ''window'' and min_segment 4 s, so set them to compare the two)\n'], ...
            strjoin(cellfun(@(f) sprintf('S.%s = %s', f, mat2str(S.(f))), changed, 'UniformOutput', false), ', '));
    end
end
mw = S.max_workers;
S.max_workers = local_workers(S);
if ~isequal(mw, S.max_workers), derived.max_workers = struct('absent', false, 'given', mw, 'set', S.max_workers); end
for f = required
    if ~isfield(S, f{1}) || (isempty(S.(f{1})) && ~strcmp(f{1}, 'groups'))   % S.groups = {}: one group, all
        error('check_settings:missing', 'Setting S.%s is required (see pipeline_settings.m)', f{1});
    end
end

% types
S.file_pattern = cellstr(S.file_pattern);
S.montages = cellstr(S.montages);
S.atlases = cellstr(S.atlases);
S.inv = lower(cellstr(S.inv));
S.conn = lower(cellstr(S.conn));
if ~(ischar(S.groups) || isstring(S.groups) || iscellstr(S.groups))   % e.g. [1 2] or {1, 2}
    error('check_settings:groups', ['S.groups: the group names as text, as they are written in the column ' ...
        'S.group_column (compared as text, case ignored), e.g. {''1'', ''2''} for a column holding 1 and 2']);
end
S.groups = cellstr(S.groups);
if isempty(S.groups)                               % one group of every recording (e.g. no subject table):
    S.groups = {'all'};                            % named by no ID, so prefix_groups puts them all in it
    S.group_column = '';
end
S.boundary_events = cellstr(S.boundary_events);
S.bad_events = cellstr(S.bad_events);
S.channel_subset = cellstr(S.channel_subset);
S.label_sets = cellstr(S.label_sets);
S.covariates = cellstr(S.covariates);
group_files_given = S.group_files;
if isempty(S.group_files)                         % 'ctrl', 'psych' for two groups (fixed names),
    S.group_files = default_group_files(S.groups); % whatever the groups are; the group names otherwise
    if ~ismember('group_files', filled)
        derived.group_files = struct('absent', false, 'given', {group_files_given}, 'set', []);   % (set below)
    end
end
S.group_files = cellstr(S.group_files);
if numel(S.group_files) ~= numel(S.groups)
    error('check_settings:groups', 'S.group_files needs one name per group in S.groups');
end
if ~all(cellfun(@isvarname, S.group_files)) || numel(unique(S.group_files)) < numel(S.group_files)
    error('check_settings:groups', ['S.group_files: one distinct name per group, of letters, digits and _ ' ...
        '(they are part of the names of files and variables of the states), e.g. {''ctrl'', ''psych''}']);
end

% values
ok_inv = {'eloreta', 'lcmv', 'wmne'};
bad = setdiff(S.inv, ok_inv);
if ~isempty(bad), error('check_settings:inv', 'Unknown inverse method %s (use %s)', strjoin(bad, ', '), strjoin(ok_inv, ', ')); end
if numel(unique(S.inv)) < numel(S.inv), error('check_settings:inv', 'S.inv lists an inverse method twice'); end
ok_conn = {'plv', 'wpli', 'aec', 'pli', 'ciplv', 'aec_orth', 'aec_symorth', 'plv_symorth', 'dwpli'};
bad = setdiff(S.conn, ok_conn);
if ~isempty(bad), error('check_settings:conn', 'Unknown connectivity measure %s (use %s)', strjoin(bad, ', '), strjoin(ok_conn, ', ')); end
if numel(unique(S.conn)) < numel(S.conn), error('check_settings:conn', 'S.conn lists a measure twice'); end
if ~isscalar(S.dynamic) || ~(islogical(S.dynamic) || isequal(S.dynamic, 0) || isequal(S.dynamic, 1))
    error('check_settings:dynamic', 'S.dynamic is true (windows and brain network states) or false (static only)');
end
S.dynamic = logical(S.dynamic);
if S.dynamic && ~has_states
    error('check_settings:dynamic', ['S.dynamic = true needs the brain network states, not part ' ...
        'of this copy of the pipeline (%s): set S.dynamic = false'], S.root);
end
if ~S.dynamic                                      % settings of the windows and states, set but not used
    dyn = unused_settings(S);                      % (the windows' too without the window mean)
    Sg = S;  Sg.group_files = group_files_given;   % as given (filled in above)
    unused = dyn(cellfun(@(f) ~isequal(Sg.(f), def.(f)), dyn));
    if ~isempty(unused)
        warning('check_settings:not_used', ['S.dynamic = false (static only): %s not used (windows and ' ...
            'brain network states only)'], strjoin("S." + string(unused), ', '));
    end
end
S.state_conn = lower(char(string(S.state_conn)));   % as S.conn: 'WPLI' is wpli (stage 3 reads it by name)
S.co = find(strcmp(S.conn, S.state_conn));      % index into cmats{}
if isempty(S.co) && ~S.dynamic                     % static only: no states; S.state_conn is only the
    derived.state_conn = struct('absent', false, 'given', S.state_conn, 'set', S.conn{1});
    S.state_conn = S.conn{1};                      % measure of the language networks (load_static_matrices)
    S.co = 1;
end
if S.dynamic && ismember(lower(S.state_conn), {'aec', 'aec_orth', 'aec_symorth', 'dwpli'})
    polarity = '';                                 % of the clustering (clustering_method)
    if exist('clustering_method', 'file')
        try
            polarity = getfield(clustering_method(char(S.clustering), 'fast'), 'polarity'); %#ok<GFLD>
        catch
        end
    elseif strcmpi(S.clustering, 'kmeans_correlation')   % stage 3's folder not yet on the path
        polarity = 'signed';
    end
    if strcmp(polarity, 'signed')
        how = sprintf('S.clustering = ''%s'' keeps the sign of a pattern', char(S.clustering));
    else
        how = sprintf(['S.clustering = ''%s'' ignores the sign of a pattern, so a pattern and its opposite ' ...
            'make one state (''kmeans_correlation'' keeps the sign)'], char(S.clustering));
    end
    warning('check_settings:signed', ['S.state_conn = ''%s'' is signed: %s; the graph metrics of the states ' ...
        'use its positive part only'], S.state_conn, how);
end
if isempty(S.co)
    error('check_settings:state_conn', 'S.state_conn = ''%s'' is not in S.conn', S.state_conn);
end
% the static analyses of the statistics (static_analysis): measures, matrices, families
S.static_measures = lower(cellstr(S.static_measures));
if isempty(S.static_measures)                      % the state measure; static only: every measure
    S.static_measures = S.conn(S.co);
    if ~S.dynamic, S.static_measures = S.conn; end
    derived.static_measures = struct('absent', false, 'given', {{}}, 'set', {S.static_measures});
end
if numel(unique(S.static_measures)) < numel(S.static_measures)   % each family would be run twice into the same files
    error('check_settings:static_measures', 'S.static_measures lists a measure twice');
end
tested = S.static_measures;                         % measures whose matrices are tested
if S.dynamic, tested = unique([tested, {lower(char(S.state_conn))}]); end
leaky = intersect(tested, {'aec', 'plv'});
if ~isempty(leaky)                                 % zero-lag measures between region signals: leakage
    warning('check_settings:leakage', ['%s tested (S.state_conn, S.static_measures): plain AEC and PLV keep ' ...
        'the zero-lag leakage between the regions'' signals, which grows with power and SNR, so a group ' ...
        'difference in power can appear as one in connectivity. Prefer aec_orth (AEC after pairwise ' ...
        'orthogonalisation), wpli, ciplv or dwpli for inference'], strjoin(leaky, ', '));
end
bad = setdiff(S.static_measures, S.conn);
if ~isempty(bad)
    error('check_settings:static_measures', ['S.static_measures: %s not in S.conn (settings already ' ...
        'checked keep the measures of the S.conn they had: set S.static_measures = {} after changing S.conn)'], ...
        strjoin(bad, ', '));
end
S.static_matrices = cellstr(S.static_matrices);
if isempty(S.static_matrices)                     % the default: each measure over the whole
    S.static_matrices = {'full'};                  % recording (the window mean only when asked for)
end
if ~all(ismember(S.static_matrices, {'full', 'window_mean'})) || numel(unique(S.static_matrices)) < numel(S.static_matrices)
    error('check_settings:static_matrices', ['S.static_matrices: ''full'' (each measure over the whole recording) ' ...
        'and/or ''window_mean'' (the mean of its windows: S.window_cycles or S.window_length, S.window_overlap; ' ...
        'AEC: S.aec_window, S.aec_step)']);
end
if ~(ischar(S.aec_orth_regression) || isstring(S.aec_orth_regression)) || ...
        ~ismember(lower(char(S.aec_orth_regression)), {'recording', 'window'})
    error('check_settings:aec_orth_regression', ['S.aec_orth_regression: ''recording'' (the leakage regression ' ...
        'of aec_orth over the whole recording) or ''window'' (in each window)']);
end
S.aec_orth_regression = lower(char(S.aec_orth_regression));
S.static_families = lower(cellstr(S.static_families));
bad = setdiff(S.static_families, {'global', 'networks', 'regions', 'power'});
if ~isempty(bad)
    error('check_settings:static_families', 'Unknown static feature family %s (use global, networks, regions, power)', ...
        strjoin(bad, ', '));
end
if numel(unique(S.static_families)) < numel(S.static_families)
    error('check_settings:static_families', 'S.static_families lists a family twice');
end
if isempty(S.static_families)                      % allowed: the edges only
    warning('check_settings:static_families', ['S.static_families is empty: no feature family is tested; the ' ...
        'static analyses test the edges only (NBS, network enrichment) and their reliability']);
end
% individual alpha frequency (used only by bands anchored on it, band_edges)
iaf_def = struct('bins', 2, 'bin_hz', 1, 'measure', 'paf', 'no_peak', 'exclude', ...
    'channels', {{'O1', 'Oz', 'O2', 'PO3', 'POz', 'PO4', 'PO7', 'PO8', 'P3', 'Pz', 'P4'}}, ...
    'search', [7 13], 'cmin', 3, 'sgf_frame', 11, 'sgf_order', 5, 'checks', {{'irasa', 'specparam'}}, ...
    'max_disagreement', 0.5, 'edge_check', true);
if ~isfield(S, 'iaf') || ~isstruct(S.iaf), S.iaf = struct(); end
for f = fieldnames(iaf_def)'
    if ~isfield(S.iaf, f{1}), S.iaf.(f{1}) = iaf_def.(f{1}); end
end
S.iaf.checks = cellstr(S.iaf.checks);
if ~ismember(S.iaf.measure, {'paf', 'cog'}) || ~ismember(S.iaf.no_peak, {'exclude', 'cog'}) || ...
        ~all(ismember(S.iaf.checks, {'irasa', 'specparam'})) || ~(S.iaf.bins >= 0 && S.iaf.bin_hz > 0)
    error('check_settings:iaf', ['S.iaf: measure ''paf''/''cog'', no_peak ''exclude''/''cog'', ' ...
        'checks among {''irasa'', ''specparam''}, bins >= 0, bin_hz > 0']);
end
if ~isfield(S, 'individual_bands'), S.individual_bands = false; end
if S.individual_bands                              % the switch of pipeline_settings.m
    if ~isfield(S, 'bands_individual') || isempty(S.bands_individual)
        error('check_settings:bands', 'S.individual_bands is true but S.bands_individual is not set');
    end
    derived.bands = struct('absent', false, 'given', {S.bands}, 'set', []);   % (set below)
    S.bands = S.bands_individual;
end
S.iaf_used = false;
for b = 1:numel(S.bands)
    B = S.bands(b);
    if ~(isfield(B, 'name') && isfield(B, 'fmin') && isfield(B, 'fmax'))
        error('check_settings:bands', 'S.bands(%d) needs name, fmin and fmax', b);
    end
    [fmin, fmax, anchored] = band_edges(B, 10, S.iaf);   % anchored edges: at a typical IAF
    if ~(fmin > 0 && fmax > fmin)
        error('check_settings:bands', 'S.bands(%d) (%s) needs fmin > 0 and fmax > fmin (for an IAF of 10 Hz: %g-%g Hz)', ...
            b, B.name, fmin, fmax);
    end
    S.iaf_used = S.iaf_used || anchored;
end
% a band at or above the Nyquist frequency of the rate every recording
% will have (S.resample, else S.srate when set): an error now, not one in
% every recording of stage 1 (which leaves such a band out of a recording
% whose own rate is too low)
rate = S.resample;
if isempty(rate), rate = S.srate; end
if ~isempty(rate) && isnumeric(rate) && isscalar(rate)
    for b = 1:numel(S.bands)
        [fmin, fmax] = band_edges(S.bands(b), 10, S.iaf);
        if fmax >= rate / 2
            error('check_settings:nyquist', ['S.bands(%d) (%s, %g-%g Hz at an IAF of 10 Hz) reaches the Nyquist ' ...
                'frequency of %g Hz (S.resample or S.srate = %g Hz)'], b, S.bands(b).name, fmin, fmax, rate / 2, rate);
        end
    end
end
S = check_psd(S);
if isempty(S.window_length) && ~(S.window_cycles > 0)
    error('check_settings:window', 'Set S.window_cycles > 0 or a fixed S.window_length');
end
% the epochs (trials) of the debiased wPLI (connectivity.dwpli_epoch)
if ~(is_num(S.dwpli_epoch_cycles) && S.dwpli_epoch_cycles > 0) || ...
        ~(isempty(S.dwpli_epoch_length) || (is_num(S.dwpli_epoch_length) && S.dwpli_epoch_length > 0))
    error('check_settings:dwpli', ['S.dwpli_epoch_cycles: cycles of the band centre (> 0, default 6); ' ...
        'S.dwpli_epoch_length: [] (cycles) or seconds (> 0)']);
end
if ismember('dwpli', S.conn)
    windows = S.dynamic || any(strcmp(cellstr(S.static_matrices), 'window_mean'));
    % bands anchored on the IAF: epochs and windows in cycles of the band's
    % centre at IAF 10 Hz, the same in every recording (cycles_centre)
    for b = 1:numel(S.bands)
        [fmin, fmax] = band_edges(S.bands(b), 10, S.iaf);
        ep = connectivity_epoch(S, fmin, fmax);
        if isempty(ep.freqs)
            error('check_settings:dwpli', ['dwPLI in band %s (%g-%g Hz): epochs of %.3g s have no Fourier frequency ' ...
                'inside the band (one every %.3g Hz): longer epochs (S.dwpli_epoch_cycles or S.dwpli_epoch_length)'], ...
                S.bands(b).name, fmin, fmax, ep.seconds, 1 / ep.seconds);
        end
        o = measure_settings(S, 'dwpli', fmin, fmax);
        w = o.window_length;
        if isempty(w), w = o.window_cycles / (0.5 * (fmin + fmax)); end
        if windows && floor(round(w * 1e6) / round(ep.seconds * 1e6)) < ep.min_epochs
            error('check_settings:dwpli', ['dwPLI in band %s: its windows of %.3g s hold %d epochs of %.3g s; ' ...
                'the debiased wPLI needs at least %d per window: longer windows (S.measure_windows.dwpli) or ' ...
                'shorter epochs'], S.bands(b).name, w, floor(w / ep.seconds), ep.seconds, ep.min_epochs);
        end
    end
elseif ~isequal(S.dwpli_epoch_cycles, def.dwpli_epoch_cycles) || ~isequal(S.dwpli_epoch_length, def.dwpli_epoch_length)
    warning('check_settings:not_used', 'S.dwpli_epoch_cycles and S.dwpli_epoch_length are not used: no ''dwpli'' in S.conn');
end
% windows of single measures (S.measure_windows): a field
% named after a measure of S.conn holds the window settings it uses
% instead of the common ones
if isempty(S.measure_windows), S.measure_windows = struct(); end
if ~isstruct(S.measure_windows) || ~isscalar(S.measure_windows)
    error('check_settings:measure_windows', ['S.measure_windows: a struct with a field for each measure that has ' ...
        'windows of its own, e.g. struct(''wpli'', struct(''window_length'', 2))']);
end
w_rules = {
    'window_cycles',  @(v) is_num(v) && v > 0,                           '> 0'
    'window_length',  @(v) isempty(v) || (is_num(v) && v > 0),          '[] or > 0 (s)'
    'window_overlap', @(v) is_num(v) && v >= 0 && v < 1,                 'in [0, 1)'
    'aec_window',     @(v) is_num(v) && v > 0,                           '> 0 (s)'
    'aec_step',       @(v) is_num(v) && v > 0,                           '> 0 (s)'
    };
for m = fieldnames(S.measure_windows)'
    if ~ismember(m{1}, S.conn)
        error('check_settings:measure_windows', 'S.measure_windows.%s: %s is not a measure of S.conn', m{1}, m{1});
    end
    ok = {'window_cycles', 'window_length', 'window_overlap'};       % phase measures
    if startsWith(m{1}, 'aec'), ok = {'aec_window', 'aec_step'}; end
    mw = S.measure_windows.(m{1});
    if ~isstruct(mw) || ~isscalar(mw) || isempty(fieldnames(mw)) || ~all(ismember(fieldnames(mw), ok))
        error('check_settings:measure_windows', 'S.measure_windows.%s: a struct of %s', m{1}, strjoin(ok, ', '));
    end
    for i = find(isfield(mw, w_rules(:, 1)'))
        if ~w_rules{i, 2}(mw.(w_rules{i, 1}))
            error('check_settings:measure_windows', 'S.measure_windows.%s.%s must be %s', m{1}, w_rules{i, 1}, w_rules{i, 3});
        end
    end
end
% the windows of the clustered measure must fit in the shortest piece kept
% (S.min_segment), or recordings cut into short pieces have none
if S.dynamic
    o = measure_settings(S, S.state_conn);
    w_state = o.window_length;
    if startsWith(lower(char(S.state_conn)), 'aec'), w_state = o.aec_window; end
    if strcmpi(S.state_conn, 'dwpli')                  % its own windows: the longest over the bands
        w_state = 0;
        for b = 1:numel(S.bands)
            [fmin, fmax] = band_edges(S.bands(b), 10, S.iaf);
            o = measure_settings(S, 'dwpli', fmin, fmax);
            wb = o.window_length;
            if isempty(wb), wb = o.window_cycles / (0.5 * (fmin + fmax)); end
            w_state = max(w_state, wb);
        end
    end
    if ~isempty(w_state) && w_state > S.min_segment
        warning('check_settings:window_vs_segment', ['The windows of %s (%g s) are longer than S.min_segment ' ...
            '(%g s): pieces of the recordings between them give no window, and a recording made only of such ' ...
            'pieces is left out of the states and their statistics. Set S.min_segment >= %g if your recordings are cut often'], ...
            S.state_conn, w_state, S.min_segment, w_state);
    end
end
% static only with the window mean: the windows of every measure should
% fit in the shortest piece kept, or such pieces add nothing to the mean
% and a recording made only of them has none (NaN; run_pipeline warns)
if ~S.dynamic && ismember('window_mean', S.static_matrices)
    w_max = zeros(1, numel(S.conn));
    for k = 1:numel(S.conn)
        o = measure_settings(S, S.conn{k});
        if startsWith(S.conn{k}, 'aec')
            w_max(k) = o.aec_window;
        elseif strcmp(S.conn{k}, 'dwpli')          % its own windows, band by band
            for b = 1:numel(S.bands)
                [fmin, fmax] = band_edges(S.bands(b), 10, S.iaf);
                ob = measure_settings(S, 'dwpli', fmin, fmax);
                wb = ob.window_length;
                if isempty(wb), wb = ob.window_cycles / (0.5 * (fmin + fmax)); end
                w_max(k) = max(w_max(k), wb);
            end
        elseif ~isempty(o.window_length)
            w_max(k) = o.window_length;
        else                                      % cycles: the longest window is that of the lowest band
            for b = 1:numel(S.bands)
                [fmin, fmax] = band_edges(S.bands(b), 10, S.iaf);
                w_max(k) = max(w_max(k), o.window_cycles / (0.5 * (fmin + fmax)));
            end
        end
    end
    long = w_max > S.min_segment;
    if any(long)
        warning('check_settings:window_vs_segment', ['The windows of %s (up to %g s) are longer than ' ...
            'S.min_segment (%g s): pieces of the recordings between them add nothing to the window mean, and a ' ...
            'recording made only of such pieces has none (NaN). Set S.min_segment >= %g if your recordings are cut often'], ...
            strjoin(S.conn(long), ', '), max(w_max(long)), S.min_segment, max(w_max(long)));
    end
end
if ~ismember(S.toolbox_check, {'warn', 'error', 'off'})
    error('check_settings:toolbox_check', 'S.toolbox_check: ''warn'' (default), ''error'' or ''off''');
end
if ~ismember(S.orientation, {'normal', 'free'})
    error('check_settings:orientation', 'S.orientation: ''normal'' (default) or ''free''');
end
S.scout_function = lower(char(string(S.scout_function)));
if ~ismember(S.scout_function, {'mean', 'pca', 'max', 'power', 'rms'})
    error('check_settings:scout_function', ['S.scout_function: ''mean'' (default), ''pca'', ''max'', ''power'' ' ...
        'or ''rms'' (Brainstorm''s scout functions; get_scouts_timeseries)']);
end
if strcmp(S.orientation, 'free') && ~strcmp(S.scout_function, 'pca')
    error('check_settings:scout_function', ['S.orientation = ''free'' takes the first principal component of ' ...
        'each region''s sources: set S.scout_function = ''pca''']);
end
phase = intersect(S.conn, {'plv', 'wpli', 'pli', 'ciplv', 'dwpli', 'plv_symorth'}, 'stable');
if ismember(S.scout_function, {'power', 'rms'}) && ~isempty(phase)
    what = struct('power', 'mean of its squared sources', 'rms', 'root mean square of its sources');
    warning('check_settings:scout_function', ['S.scout_function = ''%s'': each region''s signal is the %s, ' ...
        'without sign, and its band-passed part is the band''s share of the fluctuations of the region''s power, ' ...
        'not the region''s oscillation; %s do not measure the phase of the band''s oscillation'], ...
        S.scout_function, what.(S.scout_function), strjoin(upper(phase), ', '));
end
if ~(S.window_overlap >= 0 && S.window_overlap < 1)
    error('check_settings:window', 'S.window_overlap must be in [0, 1)');
end
if ~(ischar(S.clustering) || isstring(S.clustering)) || ~isvarname(char(S.clustering))
    error('check_settings:clustering', 'S.clustering: the name of a method of clustering_method.m (''modkmeans'')');
end
S.clustering = char(S.clustering);
if ~(isnumeric(S.filter_span) && isscalar(S.filter_span) && S.filter_span > 0)
    error('check_settings:filter_span', 'S.filter_span: the number of windows a filter may spread over (e.g. 2)');
end
if ~isstruct(S.null_test) || ~all(isfield(S.null_test, {'n_surrogates', 'reps'}))
    error('check_settings:null_test', 'S.null_test: struct(''n_surrogates'', 19, ''reps'', 20)');
end
if S.null_test.n_surrogates > 0 && S.null_test.n_surrogates < 19
    warning('check_settings:null_test', ['With %d surrogates the p-value cannot go below %.2f: ' ...
        '19 is the minimum for p = 0.05'], S.null_test.n_surrogates, 1 / (S.null_test.n_surrogates + 1));
end
if S.dynamic && S.null_test.n_surrogates > 0 && ~S.save_scouts
    error('check_settings:null_test', 'The surrogate test (S.null_test) needs the region time series: S.save_scouts = true');
end
if isfield(S, 'modkmeans_engine'), S.clustering_engine = S.modkmeans_engine; end   % a former name, still accepted
if ~ismember(S.clustering_engine, {'fast', 'toolbox'})
    error('check_settings:clustering_engine', 'S.clustering_engine: ''fast'' or ''toolbox''');
end
if ~ismember(S.k_selection, {'stability', 'median_vote', 'meta_criterion'})
    error('check_settings:k_selection', 'S.k_selection: ''stability'', ''median_vote'' or ''meta_criterion''');
end
if ~isstruct(S.stability) || ~all(isfield(S.stability, {'splits', 'reps'})) || ~is_int(S.stability.splits) ...
        || S.stability.splits < 1 || ~is_int(S.stability.reps) || S.stability.reps < 1
    error('check_settings:stability', 'S.stability: struct(''splits'', 20, ''reps'', 50), integers >= 1');
end
if ~isnumeric(S.NCs) || any(S.NCs < 2) || numel(S.NCs) < 3 || any(S.NCs ~= round(S.NCs)) || any(diff(S.NCs(:)) ~= 1)
    error('check_settings:NCs', ['S.NCs needs at least three consecutive numbers of states in increasing order, ' ...
        'all >= 2 (e.g. 3:7; the criteria compare neighbours)']);
end
if ~isempty(S.k_fixed) && ~(is_int(S.k_fixed) && ismember(S.k_fixed, S.NCs))
    error('check_settings:k_fixed', 'S.k_fixed: [] (chosen by S.k_selection) or one of the numbers of states tested (S.NCs = %s)', ...
        mat2str(S.NCs));
end
if ~is_num(S.k_alternatives) || S.k_alternatives < 0 || S.k_alternatives >= 1
    error('check_settings:k_alternatives', 'S.k_alternatives: a stability margin from 0 (no flag) to below 1 (0.1)');
end
% the head model (get_anatomy): the shipped ICBM152, a folder, or one folder per subject
if ~(ischar(S.anatomy) || (isstring(S.anatomy) && isscalar(S.anatomy)))
    error('check_settings:anatomy', 'S.anatomy is '''' (the shipped ICBM152) or a folder (tools/make_anatomy.m)');
end
S.anatomy = char(S.anatomy);
for f = {'anatomy_individual', 'anatomy_fallback'}
    if ~isscalar(S.(f{1})) || ~(islogical(S.(f{1})) || isequal(S.(f{1}), 0) || isequal(S.(f{1}), 1))
        error(['check_settings:' f{1}], 'S.%s is true or false', f{1});
    end
    S.(f{1}) = logical(S.(f{1}));
end
if ~isempty(S.anatomy) && ~isfolder(S.anatomy)
    error('check_settings:anatomy', 'S.anatomy: folder %s not found (tools/make_anatomy.m makes it)', S.anatomy);
end
if S.anatomy_individual && isempty(S.anatomy)
    error('check_settings:anatomy', 'S.anatomy_individual = true needs S.anatomy, the folder of the subjects'' folders');
end
if S.anatomy_individual && any(cellfun(@isfile, S.atlases))
    error('check_settings:anatomy', ['S.anatomy_individual = true: a scout file is defined on one cortex; give atlases ' ...
        'by name (''Desikan_Killiany_68'', ''Destrieux'', ...: the atlases of each subject''s cortex)']);
end
if S.anatomy_fallback && ~S.anatomy_individual
    warning('check_settings:not_used', 'S.anatomy_fallback is used only with S.anatomy_individual = true');
end
% the subject table of another folder while the recordings' folder has one:
% the template sets S.subs_info from its own S.data, so a settings file
% that changes S.data alone keeps the table of the template's folder (whose
% BIDS IDs, sub-01, ..., may match the new recordings)
if (ischar(S.subs_info) || (isstring(S.subs_info) && isscalar(S.subs_info))) && strlength(S.subs_info) > 0 && ...
        (ischar(S.data) || isstring(S.data)) && isfile(fullfile(char(S.data), 'participants.tsv')) && ...
        ~inside_folder(char(S.subs_info), char(S.data))
    warning('check_settings:subs_info', ['S.subs_info (%s) is not in S.data (%s), which has a ' ...
        'participants.tsv: set S.subs_info after S.data if that table is the one of these recordings'], ...
        char(S.subs_info), char(S.data));
end
% numbers in their ranges: name, test, what is expected
rules = {
    'core_start',     @(v) is_num(v) && v >= 0,                          '>= 0 (s)'
    'core_duration',  @(v) isempty(v) || (is_num(v) && v > 0),          '[] or > 0 (s)'
    'edge_trim',      @(v) is_num(v) && v >= 0,                          '>= 0 (s)'
    'min_segment',    @(v) is_num(v) && v > 0,                           '> 0 (s)'
    'srate',          @(v) isempty(v) || (is_num(v) && v > 0),          '[] or > 0 (Hz)'
    'resample',       @(v) isempty(v) || (is_num(v) && v > 0),          '[] or > 0 (Hz)'
    'min_channels',   @(v) is_int(v) && v >= 1,                          'an integer >= 1'
    'window_cycles',  @(v) is_num(v) && v > 0,                           '> 0'
    'window_length',  @(v) isempty(v) || (is_num(v) && v > 0),          '[] or > 0 (s)'
    'aec_window',     @(v) is_num(v) && v > 0,                           '> 0 (s)'
    'aec_step',       @(v) is_num(v) && v > 0,                           '> 0 (s)'
    'reps',           @(v) is_int(v) && v >= 1,                          'an integer >= 1'
    'max_iterations', @(v) is_int(v) && v >= 1,                          'an integer >= 1'
    'minTime',        @(v) is_int(v) && v >= 0,                          'an integer >= 0 (windows)'
    'minTime_s',      @(v) isempty(v) || (is_num(v) && v >= 0),         '[] or >= 0 (s)'
    'minTime_dwpli',  @(v) is_int(v) && v >= 0,                          'an integer >= 0 (windows)'
    'seed',           @(v) is_int(v) && v >= 0,                          'an integer >= 0'
    'n_perm',         @(v) is_int(v) && v >= 1,                          'an integer >= 1'
    'alpha',          @(v) is_num(v) && v > 0 && v < 1,                  'in (0, 1)'
    'max_workers',    @(v) is_int(v) && v >= 1,                          'an integer >= 1'
    'filter_span',    @(v) is_num(v) && v > 0,                           '> 0'
    'lcmv_kappa',     @(v) isempty(v) || strcmp(string(v), "rank") || (is_int(v) && v >= 1), '[], ''rank'' or an integer >= 1'
    };
for i = 1:size(rules, 1)
    if ~rules{i, 2}(S.(rules{i, 1}))
        error('check_settings:range', 'S.%s must be %s', rules{i, 1}, rules{i, 3});
    end
end
if ~isempty(S.lcmv_kappa) && ~isnumeric(S.lcmv_kappa), S.lcmv_kappa = 'rank'; end   % one spelling in the key
ct = S.continuum_test;
ct_fields = {'n_null', 'nulls', 'n_windows', 'reps', 'splits', 'stab_reps'};
if ~isstruct(ct) || ~all(isfield(ct, ct_fields)) || ~is_int(ct.n_null) || ct.n_null < 0 || ~is_int(ct.n_windows) || ...
        ct.n_windows < 100 || ~is_int(ct.reps) || ct.reps < 1 || ~is_int(ct.splits) || ct.splits < 1 || ...
        ~is_int(ct.stab_reps) || ct.stab_reps < 1 || isempty(ct.nulls) || ~all(ismember(cellstr(ct.nulls), {'recording', 'pooled'}))
    error('check_settings:continuum_test', ['S.continuum_test: struct(''n_null'', 19, ''nulls'', {{''recording'', ''pooled''}}, ' ...
        '''n_windows'', 20000, ''reps'', 20, ''splits'', 10, ''stab_reps'', 5); n_null = 0: no test']);
end
S.continuum_test.nulls = cellstr(ct.nulls);
if ~islogical(S.state_free) && ~isequal(S.state_free, 0) && ~isequal(S.state_free, 1)
    error('check_settings:state_free', 'S.state_free is true or false');
end
if ~islogical(S.spectral_profile) && ~isequal(S.spectral_profile, 0) && ~isequal(S.spectral_profile, 1)
    error('check_settings:spectral_profile', 'S.spectral_profile is true or false');
end
if ~((ischar(S.correlation_type) || (isstring(S.correlation_type) && isscalar(S.correlation_type))) && ...
        ismember(lower(char(S.correlation_type)), {'pearson', 'spearman'}))
    error('check_settings:correlation_type', 'S.correlation_type is ''pearson'' or ''spearman''');
end
S.correlation_type = lower(char(S.correlation_type));
if ~((ischar(S.correlation_test) || (isstring(S.correlation_test) && isscalar(S.correlation_test))) && ...
        ismember(lower(char(S.correlation_test)), {'permutation', 'wild_bootstrap'}))
    error('check_settings:correlation_test', 'S.correlation_test is ''permutation'' or ''wild_bootstrap''');
end
S.correlation_test = lower(char(S.correlation_test));
if ~((ischar(S.group_test) || (isstring(S.group_test) && isscalar(S.group_test))) && ...
        ismember(lower(char(S.group_test)), {'sign_flip', 'permutation'}))
    error('check_settings:group_test', 'S.group_test is ''sign_flip'' or ''permutation''');
end
S.group_test = lower(char(S.group_test));
for f = {'window_measures', 'surrogate_variability', 'reliability', 'duration_checks', 'sequence_features'}
    if ~islogical(S.(f{1})) && ~isequal(S.(f{1}), 0) && ~isequal(S.(f{1}), 1)
        error(['check_settings:' f{1}], 'S.%s is true or false', f{1});
    end
end
if ~isscalar(S.statistical_analysis) || ~(islogical(S.statistical_analysis) || ...
        isequal(S.statistical_analysis, 0) || isequal(S.statistical_analysis, 1))
    error('check_settings:statistical_analysis', ['S.statistical_analysis is true (the tests of the statistics ' ...
        'and the PSD analysis) or false (features only: every feature written, nothing tested)']);
end
S.statistical_analysis = logical(S.statistical_analysis);
if ~isscalar(S.figures_within_family) || ~(islogical(S.figures_within_family) || ...
        isequal(S.figures_within_family, 0) || isequal(S.figures_within_family, 1))
    error('check_settings:figures_within_family', ['S.figures_within_family is true (the figures of results ' ...
        'significant within their family only kept in figures/within_family) or false (removed)']);
end
S.figures_within_family = logical(S.figures_within_family);
if ~((ischar(S.state_matrix) || (isstring(S.state_matrix) && isscalar(S.state_matrix))) && ...
        ismember(lower(char(S.state_matrix)), {'windows', 'pooled'}))
    error('check_settings:state_matrix', ['S.state_matrix: ''windows'' (the mean of each state''s windows) or ' ...
        '''pooled'' (one estimate over all the samples of the state''s windows)']);
end
S.state_matrix = lower(char(S.state_matrix));
if strcmp(S.state_matrix, 'pooled') && S.dynamic
    if ~ismember(lower(S.state_conn), {'wpli', 'plv', 'pli', 'ciplv'})
        error('check_settings:state_matrix_measure', ['S.state_matrix = ''pooled'' is for the phase measures ' ...
            'wpli, plv, pli and ciplv (S.state_conn = ''%s'')'], S.state_conn);
    end
    if ~S.save_scouts
        error('check_settings:state_matrix_scouts', ['S.state_matrix = ''pooled'' needs the region time series ' ...
            '(S.save_scouts = true in stage 1)']);
    end
end
S.k_rule = lower(char(S.k_rule));
if ~ismember(S.k_rule, {'tolerance', 'null_excess'})
    error('check_settings:k_rule', ['S.k_rule: ''tolerance'' (the largest k within 0.02 of the most stable) or ' ...
        '''null_excess'' (the fewest states more stable than every null of the continuum test)']);
end
if strcmp(S.k_rule, 'null_excess') && (~strcmp(S.k_selection, 'stability') || S.continuum_test.n_null < 1)
    error('check_settings:k_rule', ['S.k_rule = ''null_excess'' compares the split-half stability with the ' ...
        'continuum test''s nulls: it needs S.k_selection = ''stability'' and the continuum test ' ...
        '(S.continuum_test.n_null >= 1; 19, the default, or more) (now ''%s'' and %d)'], S.k_selection, ...
        S.continuum_test.n_null);
end
if strcmp(S.k_rule, 'null_excess') && S.continuum_test.n_null < 19
    warning('check_settings:k_rule_nulls', ['S.k_rule = ''null_excess'' with %d nulls of each kind: at each k, ' ...
        'windows without clusters beat them all by chance with a probability of up to 1/%d (19 nulls: 0.05)'], ...
        S.continuum_test.n_null, S.continuum_test.n_null + 1);
end
fw = S.fit_windows;
if ~((is_int(fw) && fw >= 1) || ((ischar(fw) || (isstring(fw) && isscalar(fw))) && ismember(lower(char(fw)), {'all', 'equal'})))
    error('check_settings:fit_windows', ['S.fit_windows: ''all'' (the states fitted on every window), ''equal'' ' ...
        '(on as many windows of each recording as the shortest has) or a number of windows of each recording']);
end
if ~is_int(fw), S.fit_windows = lower(char(fw)); end
sw = S.sequence_windows;
if ~((is_int(sw) && sw >= 10) || ((ischar(sw) || (isstring(sw) && isscalar(sw))) && ismember(lower(char(sw)), {'shortest', 'all'})))
    error('check_settings:sequence_windows', ['S.sequence_windows: ''shortest'' (the shortest recording''s ' ...
        'number of windows), ''all'', or a number of windows (10 or more)']);
end
if ~is_int(sw), S.sequence_windows = lower(char(sw)); end
if ~is_int(S.sequence_surrogates) || S.sequence_surrogates < 19
    error('check_settings:sequence_surrogates', ['S.sequence_surrogates is the number of first-order Markov surrogates of each recording ' ...
        '(the syntax test, the null G of memory and non-stationarity), 19 or more']);
end
if ~is_int(S.surrogate_variability_n) || S.surrogate_variability_n < 1
    error('check_settings:surrogate_variability_n', 'S.surrogate_variability_n is the number of surrogates per recording, 1 or more');
end
if ~isnumeric(S.reliability_block) || ~isscalar(S.reliability_block) || ~(S.reliability_block > 0)
    error('check_settings:reliability_block', 'S.reliability_block is a block length in seconds, above 0');
end
if ~(ischar(S.duration_strata) || (isstring(S.duration_strata) && isscalar(S.duration_strata)))
    error('check_settings:duration_strata', 'S.duration_strata is a column of the subject table, or '''' for none');
end
if ~is_int(S.null_test.n_surrogates) || S.null_test.n_surrogates < 0 || ~is_int(S.null_test.reps) || S.null_test.reps < 1
    error('check_settings:null_test', 'S.null_test: n_surrogates an integer >= 0, reps an integer >= 1');
end
bad = setdiff(S.label_sets, {'raw', 'smoothed'});
if isempty(S.label_sets) || ~isempty(bad)
    error('check_settings:label_sets', 'S.label_sets: ''raw'' and/or ''smoothed''');
end
% the smoothing of dwPLI states: its windows (60 cycles,
% each over at least 10 epochs) are ten times those of the other phase
% measures, so S.minTime's 5 windows would reject segments ten times
% longer (up to 180 cycles); its own
% threshold S.minTime_dwpli (default 0: none), and S.minTime / S.minTime_s
% for the other measures
if S.dynamic && strcmpi(S.state_conn, 'dwpli')
    if ~isequal(S.minTime, def.minTime) || ~isempty(S.minTime_s)
        warning('check_settings:not_used', ['S.minTime and S.minTime_s are not used with dwPLI states: ' ...
            'S.minTime_dwpli (%d windows) instead'], S.minTime_dwpli);
    end
    if S.minTime_dwpli == 0 && all(ismember({'raw', 'smoothed'}, S.label_sets))
        derived.label_sets = struct('absent', false, 'given', {S.label_sets}, 'set', {{'raw'}});
        S.label_sets = {'raw'};
        warning('check_settings:smoothing', ['dwPLI states are not smoothed (S.minTime_dwpli = 0): their ' ...
            'smoothed labels are the raw ones, so the statistics test them once, as ''raw''']);
    end
elseif S.dynamic
    if ~isequal(S.minTime_dwpli, def.minTime_dwpli)
        warning('check_settings:not_used', 'S.minTime_dwpli is not used: the states are of %s, not dwPLI', S.state_conn);
    end
    % no smoothing for the other measures either (S.minTime = 0 without
    % S.minTime_s, or S.minTime_s = 0): the same rule
    unsmoothed = (isempty(S.minTime_s) && S.minTime == 0) || (~isempty(S.minTime_s) && S.minTime_s == 0);
    if unsmoothed && all(ismember({'raw', 'smoothed'}, S.label_sets))
        derived.label_sets = struct('absent', false, 'given', {S.label_sets}, 'set', {{'raw'}});
        S.label_sets = {'raw'};
        warning('check_settings:smoothing', ['The states are not smoothed (S.minTime = 0 or S.minTime_s = 0): ' ...
            'their smoothed labels are the raw ones, so the statistics test them once, as ''raw''']);
    end
end
names = {S.bands.name};                            % band names are parts of file names
if ~all(cellfun(@(n) (ischar(n) || isstring(n)) && ~isempty(regexp(char(n), '^[A-Za-z][A-Za-z0-9_]*$', 'once')), names)) ...
        || numel(unique(cellfun(@char, names, 'UniformOutput', false))) < numel(names)
    error('check_settings:bands', 'S.bands: names must be unique, start with a letter and use only letters, digits and _');
end
if ~isstruct(S.nbs) || ~all(isfield(S.nbs, {'thresh', 'perms', 'size'})) || ~(isnumeric(S.nbs.thresh) && isscalar(S.nbs.thresh) ...
        && S.nbs.thresh > 0) || ~(is_int(S.nbs.perms) && S.nbs.perms >= 1) ...
        || ~ismember(lower(char(S.nbs.size)), {'extent', 'intensity'})
    error('check_settings:nbs', ['S.nbs: struct(''thresh'', 3.1, ''perms'', 5000, ''size'', ''extent''): ' ...
        'threshold > 0, at least 1 permutation, size ''extent'' or ''intensity''']);
end
S.nbs.size = lower(char(S.nbs.size));             % NBS 1.2 compares 'Intensity' exactly
if ~isstruct(S.network_tests) || ~all(isfield(S.network_tests, {'n_perm', 'n_boot', 'min_windows'})) ...
        || ~is_int(S.network_tests.n_perm) || S.network_tests.n_perm < 1 || ~is_int(S.network_tests.n_boot) ...
        || S.network_tests.n_boot < 1 || ~is_int(S.network_tests.min_windows) || S.network_tests.min_windows < 1
    error('check_settings:network_tests', ['S.network_tests: struct(''n_perm'', 10000, ''n_boot'', 1000, ' ...
        '''min_windows'', 10), integers >= 1']);
end
if ~isstruct(S.enrichment) || ~isfield(S.enrichment, 'n_perm') || ~is_int(S.enrichment.n_perm) || S.enrichment.n_perm < 1
    error('check_settings:enrichment', 'S.enrichment: struct(''n_perm'', 10000), an integer >= 1');
end
if isfield(S, 'run_name') && ~isempty(S.run_name) && (~(ischar(S.run_name) || isstring(S.run_name)) || ...
        isempty(regexp(char(S.run_name), '^[A-Za-z0-9][A-Za-z0-9_.-]*$', 'once')))
    error('check_settings:run_name', 'S.run_name: a folder name (letters, digits, _ . -)');
end
if isfield(S, 'run_name') && strcmpi(char(S.run_name), 'spectra')   % results/PSD/spectra keeps the spectra
    error('check_settings:run_name', ['S.run_name ''spectra'': the PSD analysis keeps its spectra in ' ...
        'results/PSD/spectra, and each run empties results/PSD/<run name>: choose another name']);
end
if isstring(S.analysis_name) && isscalar(S.analysis_name), S.analysis_name = char(S.analysis_name); end
if ~isempty(S.analysis_name) && (~(ischar(S.analysis_name) || isstring(S.analysis_name)) || ...
        isempty(regexp(char(S.analysis_name), '^[A-Za-z0-9][A-Za-z0-9_.-]*$', 'once')))
    error('check_settings:analysis_name', ['S.analysis_name: a folder name (letters, digits, _ . -), the ' ...
        'name of a variant of the statistics on the same states and matrices; '''' = none']);
end
S.analysis_name = char(S.analysis_name);
if ~isscalar(S.replace_outputs) || ~(islogical(S.replace_outputs) || isequal(S.replace_outputs, 0) || ...
        isequal(S.replace_outputs, 1))
    error('check_settings:replace_outputs', ['S.replace_outputs is false (outputs made with other settings ' ...
        'stop the run) or true (they are replaced)']);
end
S.replace_outputs = logical(S.replace_outputs);
for k = 1:numel(S.comparisons)
    if ~all(isfield(S.comparisons(k), {'name', 'A', 'B'}))
        error('check_settings:comparisons', 'S.comparisons(%d) needs name, A and B', k);
    end
end
S.comparisons = check_paired_fields(S.comparisons);
S.id_fields = char(S.id_fields);
if ~isempty(S.id_fields)
    t = regexp(S.id_fields, '\(\?<([A-Za-z]\w*)>', 'tokens');
    if isempty(t)
        error('check_settings:id_fields', ['S.id_fields is a regular expression with named tokens, one per ' ...
            'column read from the file names, e.g. ''(?<subject>sub-\\d+)_(?<time>T\\d)_(?<condition>E[CO])''']);
    end
    try
        regexp('x', S.id_fields, 'names', 'once');
    catch err
        error('check_settings:id_fields', 'S.id_fields is not a valid regular expression: %s', err.message);
    end
    if ismember(S.id_column, cellfun(@(c) c{1}, t, 'UniformOutput', false))
        error('check_settings:id_fields', 'S.id_fields: a token named %s (S.id_column) would replace the IDs', S.id_column);
    end
end
% one row per subject (S.table_id_field) and per-time columns (S.wide_by):
% tokens of S.id_fields, with a subject table
id_tokens = regexp(S.id_fields, '\(\?<([A-Za-z]\w*)>', 'tokens');
id_tokens = cellfun(@(c) c{1}, id_tokens, 'UniformOutput', false);
for fld = {'table_id_field', 'wide_by'}
    fv = S.(fld{1});
    if ~(ischar(fv) || (isstring(fv) && isscalar(fv)))
        error('check_settings:subject_rows', 'S.%s is the name of a token of S.id_fields, or '''' for none', fld{1});
    end
    S.(fld{1}) = char(fv);
    if isempty(S.(fld{1})), continue; end
    if ~ismember(S.(fld{1}), id_tokens)
        error('check_settings:subject_rows', ['S.%s = ''%s'' is not a named token of S.id_fields (%s): e.g. ' ...
            'S.id_fields = ''(?<subject>sub-\\d+)_(?<time>T\\d)'' with S.table_id_field = ''subject'' and ' ...
            'S.wide_by = ''time'''], fld{1}, S.(fld{1}), some_text(S.id_fields));
    end
    if isempty(S.subs_info)
        error('check_settings:subject_rows', ['S.%s = ''%s'' reads the subject table (S.subs_info), which is '''': ' ...
            'without a table the columns of S.id_fields are the table'], fld{1}, S.(fld{1}));
    end
end
if ~isempty(S.table_id_field) && strcmp(S.table_id_field, S.wide_by)
    error('check_settings:subject_rows', 'S.table_id_field and S.wide_by name the same token (%s)', S.wide_by);
end
if ~(ischar(S.exchangeability_blocks) || (isstring(S.exchangeability_blocks) && isscalar(S.exchangeability_blocks)))
    error('check_settings:exchangeability_blocks', ['S.exchangeability_blocks is the name of a column of the subject ' ...
        'table (e.g. ''site''), or '''' for none']);
end
S.exchangeability_blocks = char(S.exchangeability_blocks);
% names of comparisons and of correlation and covariate sets: they name the
% families (the adjustment over families), their tables and figures, so
% two of the same name, or of names that give the same file name
% (punctuation and case aside: 'P - C' and 'p_c'), would be merged and
% overwrite each other
unique_names(S.comparisons, 'S.comparisons');
unique_names([to_names(S.correlations), to_names(S.covariate_sets)], 'S.correlations and S.covariate_sets');
for k = 1:numel(S.correlations)
    if ~isfield(S.correlations(k), 'zero_as_missing') || isempty(S.correlations(k).zero_as_missing)
        S.correlations(k).zero_as_missing = false;
    end
    S.correlations(k).covariates = cellstr(S.correlations(k).covariates);
end
for k = 1:numel(S.covariate_sets)
    S.covariate_sets(k).covariates = cellstr(S.covariate_sets(k).covariates);
end
S.categorical_covariates = cellstr(S.categorical_covariates);
named = S.covariates;                              % the covariates named anywhere
for k = 1:numel(S.correlations), named = [named, S.correlations(k).covariates]; end %#ok<AGROW>
for k = 1:numel(S.covariate_sets), named = [named, S.covariate_sets(k).covariates]; end %#ok<AGROW>
bad = setdiff(S.categorical_covariates, named);
if ~isempty(bad)
    error('check_settings:categorical_covariates', ['S.categorical_covariates names covariates of S.covariates, ' ...
        'S.correlations or S.covariate_sets; not among them: %s'], strjoin(bad, ', '));
end
for f = intersect(fieldnames(derived)', {'group_files', 'bands'})   % their final values
    derived.(f{1}).set = S.(f{1});
end
for f = filled                                     % the defaults filled in, with their final values
    if ~isfield(derived, f{1}) && isfield(S, f{1})
        derived.(f{1}) = struct('absent', true, 'given', [], 'set', {S.(f{1})});
    end
end
S.derived = derived;                                % values derived from other settings (see above)
end

function S = check_psd(S)
% the PSD analysis (run_psd_analysis, stage 2): S.psd, its missing fields
% filled with the defaults below (pipeline_settings.m, section "PSD analysis")
def = struct('run', true, 'levels', {{'sensor', 'source'}}, ...
    'bands', struct('name', {'delta', 'theta', 'alpha', 'alpha1', 'alpha2', 'beta', 'beta1', 'beta2'}, ...
                    'fmin', {1, 4, 7, 7, 10, 13, 13, 20}, 'fmax', {4, 7, 13, 10, 13, 30, 20, 30}), ...
    'total', [1 30], 'measures', {{'absolute', 'relative', 'periodic', 'aperiodic', 'alpha_frequency'}}, ...
    'segment', 4, 'overlap', 0.5, 'freq_range', [1 45], 'fit_range', [2 40], ...
    'cluster', struct('run', true, 'alpha', 0.05), 'n_perm', [], 'region_spectra', 'signal', ...
    'vertex_maps', true, 'power_line', '50', 'min_r2', [], 'channel_share', 1);  % (a struct array value is one field: not split)
if ~isfield(S, 'psd') || isempty(S.psd), S.psd = struct(); end
if ~isstruct(S.psd) || ~isscalar(S.psd)
    error('check_settings:psd', 'S.psd is a struct (pipeline_settings.m, section "PSD analysis")');
end
bad = setdiff(fieldnames(S.psd), fieldnames(def));
if ~isempty(bad)
    error('check_settings:psd', 'Unknown field(s) of S.psd: %s (fields: %s)', strjoin(bad, ', '), ...
        strjoin(fieldnames(def), ', '));
end
for f = fieldnames(def)'
    if ~isfield(S.psd, f{1}), S.psd.(f{1}) = def.(f{1}); end
end
o = S.psd;
if ~isscalar(o.run) || ~(islogical(o.run) || isequal(o.run, 0) || isequal(o.run, 1))
    error('check_settings:psd', 'S.psd.run is true (run_full_pipeline runs the PSD analysis after stage 1) or false');
end
o.run = logical(o.run);
o.levels = lower(cellstr(o.levels));
if isempty(o.levels) || ~all(ismember(o.levels, {'sensor', 'source'}))
    error('check_settings:psd', 'S.psd.levels: ''sensor'' (channels) and/or ''source'' (regions)');
end
o.measures = lower(cellstr(o.measures));
known = {'absolute', 'relative', 'periodic', 'aperiodic', 'alpha_frequency'};
if isempty(o.measures) || ~all(ismember(o.measures, known))
    error('check_settings:psd', 'S.psd.measures: among %s', strjoin(known, ', '));
end
range_ok = @(v) isnumeric(v) && numel(v) == 2 && all(isfinite(v)) && v(1) > 0 && v(2) > v(1);
if ~(is_num(o.segment) && o.segment > 0) || ~(is_num(o.overlap) && o.overlap >= 0 && o.overlap < 1)
    error('check_settings:psd', 'S.psd.segment > 0 (s) and S.psd.overlap in [0, 1)');
end
if ~range_ok(o.freq_range)
    error('check_settings:psd', 'S.psd.freq_range: [fmin fmax] Hz, 0 < fmin < fmax');
end
if o.freq_range(1) < 2 / o.segment - 1e-9
    warning('check_settings:psd_low_frequency', ['S.psd.freq_range starts at %g Hz, below 2 frequency bins ' ...
        '(2 / S.psd.segment = %g Hz): only the mean of each piece is removed, not a drift, so on data not ' ...
        'high-pass filtered a slow drift leaks into the lowest bins'], o.freq_range(1), 2 / o.segment);
end
if ~range_ok(o.fit_range) || o.fit_range(1) < o.freq_range(1) || o.fit_range(2) > o.freq_range(2) ...
        || diff(o.fit_range) < 4
    error('check_settings:psd', 'S.psd.fit_range: [fmin fmax] Hz inside S.psd.freq_range, at least 4 Hz wide');
end
if ~range_ok(o.total) || o.total(1) < o.freq_range(1) - 1e-9 || o.total(2) > o.freq_range(2) + 1e-9
    error('check_settings:psd', 'S.psd.total (relative power: %% of this range): [fmin fmax] Hz inside S.psd.freq_range');
end
B = o.bands;
if ~isstruct(B) || isempty(B) || ~all(isfield(B, {'name', 'fmin', 'fmax'}))
    error('check_settings:psd', 'S.psd.bands: struct(''name'', ..., ''fmin'', ..., ''fmax'', ...), at least one band');
end
names = {B.name};
if ~all(cellfun(@(n) (ischar(n) || isstring(n)) && ~isempty(regexp(char(n), '^[A-Za-z][A-Za-z0-9_]*$', 'once')), names)) ...
        || numel(unique(cellfun(@char, names, 'UniformOutput', false))) < numel(names)
    error('check_settings:psd', 'S.psd.bands: names must be unique, start with a letter and use only letters, digits and _');
end
for b = 1:numel(B)
    [lo, hi] = band_edges(B(b), 10, S.iaf);          % anchored edges: at a typical IAF
    if ~(lo > 0 && hi > lo) || lo < o.freq_range(1) - 1e-9 || hi > o.freq_range(2) + 1e-9
        error('check_settings:psd', ['S.psd.bands(%d) (%s): fmin > 0, fmax > fmin, inside S.psd.freq_range ' ...
            '(%g-%g Hz; for an IAF of 10 Hz: %g-%g Hz)'], b, char(B(b).name), o.freq_range(1), o.freq_range(2), lo, hi);
    end
end
if ismember('periodic', o.measures)                % power above the 1/f fit: only inside the fit
    cut = strings(0, 1);
    for b = 1:numel(B)
        [lo, hi] = band_edges(B(b), 10, S.iaf);    % the upper edge (the lower one, near the fit's start:
        a = max(lo, o.fit_range(1));  z = min(hi, o.fit_range(2));   % psd:fit_start and near_fit_start)
        if hi > o.fit_range(2) + 1e-9 || z - a < 1
            if z - a >= 1
                cut(end + 1) = sprintf('%s %g-%g Hz over %g-%g Hz', char(B(b).name), lo, hi, a, z); %#ok<AGROW>
            else
                cut(end + 1) = sprintf('%s %g-%g Hz: none (NaN)', char(B(b).name), lo, hi); %#ok<AGROW>
            end
        end
    end
    if ~isempty(cut)
        warning('check_settings:periodic_range', ['Periodic power (S.psd.measures) is the power above the 1/f ' ...
            'fit, so it exists only inside S.psd.fit_range (%g-%g Hz): %s (for an IAF of 10 Hz). Report these ' ...
            'bands with the range used, or widen S.psd.fit_range'], o.fit_range(1), o.fit_range(2), strjoin(cut, '; '));
    end
end
c = o.cluster;
if ~isstruct(c) || ~all(isfield(c, {'run', 'alpha'})) || ~(islogical(c.run) || isequal(c.run, 0) || ...
        isequal(c.run, 1)) || ~(is_num(c.alpha) && c.alpha > 0 && c.alpha < 1)
    error('check_settings:psd', 'S.psd.cluster: struct(''run'', true, ''alpha'', 0.05) (cluster-forming p, in (0, 1))');
end
o.cluster.run = logical(c.run);
if ~(isempty(o.n_perm) || (is_int(o.n_perm) && o.n_perm >= 1))
    error('check_settings:psd', 'S.psd.n_perm: [] (S.n_perm) or an integer >= 1, the permutations of the PSD statistics');
end
if ~(ischar(o.region_spectra) || (isstring(o.region_spectra) && isscalar(o.region_spectra))) || ...
        ~ismember(char(o.region_spectra), {'signal', 'vertex_mean'})
    error('check_settings:psd', ['S.psd.region_spectra: ''signal'' (the PSD of each region''s signal, as stage 1 ' ...
        'makes it) or ''vertex_mean'' (the mean of its sources'' PSDs)']);
end
o.region_spectra = char(o.region_spectra);
if ~(islogical(o.vertex_maps) || isequal(o.vertex_maps, 0) || isequal(o.vertex_maps, 1)) || ~isscalar(o.vertex_maps)
    error('check_settings:psd', 'S.psd.vertex_maps is true (maps of every source''s band power) or false');
end
o.vertex_maps = logical(o.vertex_maps);
if ~(isempty(o.min_r2) || (is_num(o.min_r2) && o.min_r2 > 0 && o.min_r2 < 1))
    error('check_settings:psd', ['S.psd.min_r2: [] (every fit used) or the R^2 below which a fit''s exponent, ' ...
        'offset, periodic power and alpha frequency are left out (NaN), between 0 and 1 (e.g. 0.8)']);
end
if ~(is_num(o.channel_share) && o.channel_share > 0 && o.channel_share <= 1)
    error('check_settings:psd', ['S.psd.channel_share: the share of the recordings a channel must be in to ' ...
        'enter the sensor-level maps and tests, in (0, 1] (1, the default: every recording; e.g. 0.9)']);
end
pl = o.power_line;
if isnumeric(pl) && isscalar(pl) && ismember(pl, [50 60]), pl = sprintf('%d', pl); end
if ~(ischar(pl) || (isstring(pl) && isscalar(pl))) || ~ismember(lower(char(pl)), {'50', '60', 'none'})
    error('check_settings:psd', ['S.psd.power_line: ''50'' or ''60'' (Hz of the mains, whose harmonics ' ...
        'the specparam fit leaves out) or ''none''']);
end
o.power_line = lower(char(pl));
if ismember('relative', o.measures)                  % relative power outside the total: a ratio, not a share
    out = {};
    for b = 1:numel(B)
        [lo, hi] = band_edges(B(b), 10, S.iaf);
        if lo < o.total(1) - 1e-9 || hi > o.total(2) + 1e-9, out{end + 1} = char(B(b).name); end %#ok<AGROW>
    end
    if ~isempty(out)
        warning('check_settings:psd_total', ['S.psd.bands outside S.psd.total (%g-%g Hz): %s. Their relative ' ...
            'power is a ratio to the power over S.psd.total, not a share of it (it can exceed 100%%); ' ...
            'widen S.psd.total to cover them'], o.total(1), o.total(2), strjoin(out, ', '));
    end
end
S.psd = o;
end

function unique_names(list, what)
% names (a struct array with field name, or a cell of names) unique, also as file names
if isstruct(list)
    if isempty(list), return; end
    list = to_names(list);
end
if isempty(list), return; end
n = string(list);
f = lower(regexprep(regexprep(n, '[^A-Za-z0-9]+', '_'), '^_|_$', ''));
[~, first] = unique(f, 'stable');
twice = setdiff(1:numel(f), first);
if ~isempty(twice)
    k = twice(1);
    j = find(f == f(k), 1);
    error('check_settings:names', ['%s: the names ''%s'' and ''%s'' are the same as file names (%s): they name ' ...
        'the families, their tables and figures; give each its own name'], what, n(j), n(k), f(k));
end
end

function c = to_names(list)
% the names of a struct array (field name; none: {})
c = {};
if isstruct(list) && ~isempty(list) && isfield(list, 'name')
    c = cellfun(@(x) char(string(x)), {list.name}, 'UniformOutput', false);
end
end

function tf = is_num(v)
tf = isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v);
end

function o = measure_settings(S, measure, fmin, fmax)
% the window settings of one measure: the common ones, with those of
% S.measure_windows.(measure) instead (window_cycles alone: cycles), as
% get_all_connectivity_mats; dwPLI (with its band) starts from its own:
% 60 cycles of the band centre, half overlapping, or 10 epochs when that
% holds fewer
o = S;
if strcmp(measure, 'dwpli') && nargin > 2
    ep = connectivity_epoch(S, fmin, fmax);
    o.window_length = max(60 / (0.5 * (fmin + fmax)), ep.min_epochs * ep.seconds);
    o.window_overlap = 0.5;
end
if ~isfield(S.measure_windows, measure), return; end
mw = S.measure_windows.(measure);
if isfield(mw, 'window_cycles') && ~isfield(mw, 'window_length'), o.window_length = []; end
for f = fieldnames(mw)'
    o.(f{1}) = mw.(f{1});
end
end

function tf = is_int(v)
tf = is_num(v) && v == round(v);
end

function e = connectivity_epoch(S, fmin, fmax)
% dwPLI's epochs in a band (connectivity.dwpli_epoch, at 1000 Hz: the
% sampling rate is not known yet; the length in seconds and the Fourier
% frequencies differ by less than a sample)
if isempty(which('connectivity.dwpli_epoch'))       % stage 1's folder, not yet on the path
    addpath(fullfile(S.root, '1- EEG source connectivity'));
end
e = connectivity.dwpli_epoch(1000, fmin, fmax, S);
end

function tf = inside_folder(file, folder)
% file is in folder or one of its subfolders (paths resolved: relative
% parts, links)
tf = startsWith(full_path(file), [full_path(folder) filesep]);
end

function p = full_path(p)
try
    p = char(java.io.File(p).getCanonicalPath());
catch
end
end

function d = edit_distance(a, b)
% Levenshtein distance between two texts
m = numel(a);  n = numel(b);
D = zeros(m + 1, n + 1);
D(:, 1) = 0:m;  D(1, :) = 0:n;
for i = 1:m
    for j = 1:n
        D(i + 1, j + 1) = min([D(i, j + 1) + 1, D(i + 1, j) + 1, D(i, j) + (a(i) ~= b(j))]);
    end
end
d = D(end, end);
end

function n = local_workers(S)
% S.max_workers, at most the workers of this computer's local cluster (parpool
% errors when asked for more; 8 is the default). Looked up once per MATLAB session.
% Without the Parallel Computing Toolbox, or its licence (getCurrentTask and
% parcluster are its functions), parfor runs as a for loop: S.max_workers as set.
persistent n_local has_pct
n = S.max_workers;
if isempty(has_pct), has_pct = ~isempty(ver('parallel')) && license('test', 'Distrib_Computing_Toolbox'); end
if ~S.parallel || ~has_pct || ~isempty(getCurrentTask()), return; end
if isempty(n_local)
    n_local = Inf;
    try
        n_local = parcluster('Processes').NumWorkers;
    catch
    end
    if n > n_local
        fprintf('S.max_workers = %d, but this computer runs at most %d workers: %d used\n', n, n_local, n_local);
    end
end
n = min(n, n_local);
end

function C = check_paired_fields(C)
% the optional fields of a comparison: pair_by (a column naming the subject
% of each recording: a paired, within-subject comparison of A and B),
% covariates (of a paired comparison only) and change ({conditions 1,
% conditions 2}: each subject's change from its recording of conditions 2
% to that of conditions 1, compared between the groups A and B; needs
% pair_by)
for k = 1:numel(C)
    c = C(k);
    pair = isfield(c, 'pair_by') && ~isempty(c.pair_by);
    if isfield(c, 'pair_by') && ~isempty(c.pair_by) && ~(ischar(c.pair_by) || (isstring(c.pair_by) && isscalar(c.pair_by)))
        error('check_settings:pair_by', 'S.comparisons(%d).pair_by is the name of a column of the subject table', k);
    end
    if pair, C(k).pair_by = char(c.pair_by); end
    if isfield(c, 'covariates') && ~isempty(c.covariates)
        if ~pair || (isfield(c, 'change') && ~isempty(c.change))
            error('check_settings:comparison_covariates', ['S.comparisons(%d) (%s): covariates of a comparison are ' ...
                'for paired comparisons (pair_by, no change); the other comparisons use S.covariates'], k, c.name);
        end
        C(k).covariates = cellstr(c.covariates);
    end
    if isfield(c, 'change') && ~isempty(c.change)
        if ~pair
            error('check_settings:change', 'S.comparisons(%d) (%s): change needs pair_by (the subject column)', k, c.name);
        end
        if ~iscell(c.change) || numel(c.change) ~= 2 || ~all(cellfun(@(x) iscell(x) && size(x, 2) == 3, c.change))
            error('check_settings:change', ['S.comparisons(%d).change is {conditions 1, conditions 2}, each ' ...
                '{column, operator, value; ...}, e.g. {{''time'', ''=='', ''T1''}, {''time'', ''=='', ''T0''}}: ' ...
                'each subject''s change from its recording of conditions 2 to that of conditions 1'], k);
        end
    end
end
end

function s = some_text(x)
s = char(x);
if isempty(s), s = 'none'; end
end
