function failures = run_psd_analysis(S)
%RUN_PSD_ANALYSIS  Stage 2: power spectra at the scalp and in the regions, group statistics and maps.
%   run_psd_analysis() uses pipeline_settings(); run_psd_analysis(S) uses
%   the settings S (a variable S in the workspace is not used).
%   failures = run_psd_analysis(...): the steps that failed (string array:
%   what, message; empty when none), as run_statistics. A failing step
%   (statistics, figures, region check, vertex maps) does not stop the
%   others, unless S.stop_on_error = true; they are listed in failures.csv
%   and run_full_pipeline then ends "Done with errors" (when only figures
%   failed: "every result written, but N figure step(s) failed",
%   failure_summary). Every run starts
%   from an empty results/PSD/<run>/ (the spectra, kept in results/PSD/spectra,
%   are reused), so no table, figure or log of an earlier run is left
%   beside the new ones.
%   run_full_pipeline runs it after stage 1 when S.psd.run is true. It
%   reads the recordings itself (stage 1's outputs are not needed), with
%   the settings of S.psd (pipeline_settings.m, section "PSD analysis"):
%   1. Spectra (psd_spectra; kept with keys in results/PSD/spectra, only
%      what changed is recomputed): each recording read as stage 1 reads it
%      (analysed stretch, continuous pieces, the channels of the first cap,
%      flat channels left out, average reference); the PSD of each channel
%      ('sensor') and of each region of the first atlas for every inverse
%      method of S.inv ('source', the regions' signals of stage 1:
%      psd_source_signals), by Welch's method (MATLAB's pwelch on each
%      continuous piece, Hann segments of S.psd.segment s, S.psd.overlap;
%      psd_welch), and its specparam fit over S.psd.fit_range (psd_specparam).
%   2. Measures (psd_measures) of each channel or region, for the bands of
%      S.psd.bands (their own setting, not the connectivity bands of
%      S.bands; edges can be anchored on the IAF as there, band_edges):
%      'absolute' (log10 band power), 'relative' (% of S.psd.total),
%      'periodic' (log10 power above the 1/f fit), 'aperiodic' (exponent
%      and offset of the fit) and 'alpha_frequency' (specparam's alpha
%      peak; NaN without one), as listed in S.psd.measures; the centre of
%      gravity of the power above the fit in the alpha range is reported,
%      not tested. Channels: those of every recording, or of at least the
%      share S.psd.channel_share of them (NaN in the others; their tests use
%      the recordings that have them, the cluster test keeps to the channels
%      of every recording); warnings name those left out and those kept
%      with missing recordings. Each recording's spectra are checked for narrow
%      lines (psd_line_check) and spectra that rise over the fit range
%      (a negative exponent): recordings.csv and a warning; so are bands
%      whose periodic power starts within 2 Hz of the start of the fit
%      (near_fit_start), where it depends on where the fit starts.
%   3. Statistics (psd_statistics), the methods of the statistics: each level x
%      measure x band is a family whose states are the channels or regions
%      (permu_ttest_permu_corr_BNS): every comparison of S.comparisons
%      (Welch t, or ANCOVA with S.covariates and Freedman-Lane
%      permutations; Hedges' g, adjusted with covariates) and correlation
%      set (S.correlations, S.covariate_sets; the slope over its HC3
%      standard error, S.correlation_type), S.psd.n_perm permutations (S.n_perm when empty),
%      max-T over the channels or regions (p_maxT) and over the family
%      (p_maxT_family, family_p), Benjamini-Hochberg q within the family
%      (q_fdr, a description), and the families of the PSD selected by
%      Benjamini-Bogomolov (family_adjust: p_bb, significant); with
%      S.psd.cluster, a cluster
%      test over neighbouring channels or regions on the same permutations
%      (cluster_perm_test, psd_adjacency; cluster_p, decided in the
%      selected families: cluster_p_bb, cluster_significant; cluster_q,
%      Benjamini-Hochberg over all clusters, a description).
%      Not with S.statistical_analysis = false (features only): the spectra
%      and measures (values_*.csv), and the descriptive steps below, without
%      any test.
%   4. Figures (psd_figures, S.figures): group spectra (absolute and above
%      the 1/f fit), box plots of the measures averaged over channels or
%      regions, scalp and cortex maps of g (or r) with the
%      significant channels, regions and clusters marked, and the
%      significant clusters' values.
%   5. The regions' two spectra (psd_region_check): the power of each
%      region's signal against the mean of its sources' power, which no
%      cancellation lowers (their ratio, correlation and group g); and how
%      much of each region's signal comes from its own sources (the
%      point spread of the region signals, psd_point_spread).
%      S.psd.region_spectra = 'vertex_mean' runs steps 2 to 4 on the
%      second (levels source_<inverse>_vertexmean).
%   6. The power of every source of the cortex (psd_vertex_maps, with
%      S.psd.vertex_maps): values, group means and g (r) per band on the
%      cortex, LORETA-style; descriptive, not tested.
%   Outputs in results/PSD/<S.run_name, or main>/ (psd_dir; with
%   S.analysis_name, <S.run_name, or main>_<S.analysis_name>/). A run again
%   replaces the outputs of the same settings; outputs made with other
%   settings stop the run (guard_outputs), unless S.replace_outputs = true
%   (the settings are stored when a run starts, so this holds for a run
%   that stopped early too: provenance_psd.mat, complete = false; not for
%   one that stopped before any result, with only its settings and log):
%     psd_log.txt, provenance_psd.mat    the log, the settings and versions
%     subject_table_used.csv             with one row per subject (S.table_id_field)
%                                        or columns per time point (S.wide_by): the
%                                        table used, one row per recording; its
%                                        fingerprint in the log and the provenance
%                                        (subject_table_used, subject_table_used.m)
%     failures.csv                       the steps that failed (none: no file)
%     recordings.csv                     each recording: what was analysed,
%                                        fit quality, IAF, lines, rising
%                                        spectra, bands near the fit's
%                                        start (near_fit_start), failures
%     values_<level>_<measure>.csv       the measures: one row per
%                                        recording, a column per band x channel/region
%     psd_values.mat                     the same and the spectra (recording x
%                                        unit x frequency), for other plots
%     region_power_check.csv             the regions' two spectra compared
%                                        (psd_region_check)
%     region_point_spread.csv            how much of each region's signal
%                                        comes from its own sources
%                                        (psd_region_check)
%     vertex_values_<inverse>.mat        every source's band power, group
%                                        means, g and r (psd_vertex_maps)
%     Statistical analysis/              summary.csv, families.csv,
%                                        clusters.csv, neighbours_<level>.csv,
%                                        <level>/<family>_group_comparison.csv,
%                                        <family>_correlations.csv (.xlsx too)
%     figures/                           the figures
%   <level> is 'sensor' or 'source_<inverse>' (e.g. source_eloreta;
%   source_<inverse>_vertexmean with S.psd.region_spectra = 'vertex_mean').
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
if nargin < 1, S = []; end
S = setup_toolboxes(stage_settings(S, 'run_psd_analysis'));
o = S.psd;
out = psd_dir(S);
if isfolder(out)                                    % a run again: nothing of the earlier one kept, unless it
    prov = fullfile(out, 'provenance_psd.mat');     % was made with other settings (then the run stops)
    if isfile(prov)                                 % (written when a run starts: also that of a run
        w = load(prov, 'provenance');               % that stopped early, complete = false)
        old = w.provenance.settings;
        if isfield(w.provenance, 'snapshot'), old = w.provenance.snapshot; else, old = psd_snapshot(old); end
        where = out;
        if isfield(w.provenance, 'complete') && ~w.provenance.complete
            where = sprintf('%s (a PSD analysis that did not finish)', out);
            x = dir(fullfile(out, '**', '*'));     % one that stopped before any result: nothing to keep
            if ~any(~[x.isdir] & ~ismember({x.name}, {'provenance_psd.mat', 'psd_log.txt', 'subject_table_used.csv'}))
                where = '';
            end
        end
        if ~isempty(where)
            guard_outputs(S, where, old, psd_snapshot(S), ['Set S.analysis_name to write the new ' ...
                'analysis next to it (results/PSD/<run>_<analysis_name>).']);
        end
    end
    rmdir(out, 's');
end
mkdir(out);
provenance = struct('stage', 2, 'date', char(datetime('now')), 'settings', S, 'snapshot', psd_snapshot(S), ...
    'complete', false);                             % the settings from the start (the guard above)
save(fullfile(out, 'provenance_psd.mat'), 'provenance');
diary(fullfile(out, 'psd_log.txt'));
stop_diary = onCleanup(@() diary('off'));
fprintf(['PSD analysis, %s\nLevels: %s; bands: %s; measures: %s\nSpectra: Welch, %g s Hann segments, %g%% ' ...
    'overlap, %g-%g Hz; specparam %g-%g Hz; relative power: %% of %g-%g Hz\n'], char(datetime('now')), ...
    strjoin(o.levels, ', '), strjoin(arrayfun(@band_text, o.bands, 'UniformOutput', false), ', '), ...
    strjoin(o.measures, ', '), o.segment, 100 * o.overlap, o.freq_range, o.fit_range, o.total);
t0 = tic;
failures = strings(0, 2);                           % what, message (failures.csv)
stop = isfield(S, 'stop_on_error') && S.stop_on_error;
[R, stems] = psd_spectra(S);
absolute_scale_note(S, o, R);                       % absolute source power: one scale for everyone?
L = assemble(S, R, stems);
counts = write_values(S, L, R, stems, out);         % (recordings without an IAF per group)
stats = struct('families', table(), 'summary', table(), 'clusters', table(), 'res', struct([]));
table_used = '';                                    % one row per subject or columns per time point: the table used
if ~isempty(S.subs_info)
    try
        table_used = subject_table_used(S, out);
    catch err
        failures = note_failure(failures, 'subject table used', err, stop);
    end
end
has_tests = S.statistical_analysis && (~isempty(S.comparisons) || ~isempty(S.correlations));
if has_tests
    try
        check_subject_table(S, false);           % the table against the recordings (also when run alone; no
                                                 % S.subs_info: the table built from the recordings)
        stats = psd_statistics(S, L, fullfile(out, 'Statistical analysis'));
    catch err
        failures = note_failure(failures, 'PSD statistics', err, stop);
    end
elseif ~S.statistical_analysis
    fprintf('Features only (S.statistical_analysis = false): spectra and measures, no tests\n');
else
    fprintf('No comparisons or correlations (S.comparisons, S.correlations): spectra and measures only\n');
end
if S.figures
    try
        psd_figures(S, L, stats, fullfile(out, 'figures'));
    catch err
        failures = note_failure(failures, 'PSD figures', err, stop);
    end
end
try                                                  % after psd_figures, which empties the figures folder
    psd_region_check(S, L, out);
catch err
    failures = note_failure(failures, 'region power check', err, stop);
end
try
    psd_vertex_maps(S, L, out);
catch err
    failures = note_failure(failures, 'vertex maps', err, stop);
end
if ~isempty(failures)
    writetable(table(failures(:, 1), failures(:, 2), 'VariableNames', {'what', 'message'}), ...
        fullfile(out, 'failures.csv'));
end
provenance = struct('stage', 2, 'date', char(datetime('now')), 'settings', S, ...
    'snapshot', psd_snapshot(S), 'recordings', {stems}, 'families', stats.families, 'summary', stats.summary, ...
    'failures', failures, 'group_counts', counts, 'subject_table_used', table_used, 'complete', true);
save(fullfile(out, 'provenance_psd.mat'), 'provenance');
if isempty(failures)
    fprintf('PSD analysis finished in %.1f min: %s\n', toc(t0) / 60, out);
else
    fprintf(2, 'PSD analysis finished in %.1f min WITH %d FAILURE(S) (failures.csv):\n', toc(t0) / 60, ...
        size(failures, 1));
    fprintf(2, '  %s: %s\n', failures');
    fprintf('Outputs: %s\n', out);
end
end

function bands_left_out(S, name, stems, left)
% the bands not computed for some recordings (psd_measures, left_out: an
% anchored band a recording cannot have, as in stage 1, or an edge outside
% S.psd.freq_range), counted per group: their measures are NaN there, and
% the tests leave those recordings out of that band
if ~any(left(:)), return; end
grp = zeros(numel(stems), 1);
try
    [~, ~, grp] = evalc('get_subject_groups(S, stems)');   % its warnings were given earlier
catch
end
for b = find(any(left, 1))
    parts = strings(0);
    for g = 1:numel(S.groups)
        if any(left(grp == g, b)), parts(end + 1) = sprintf('%s %d', S.groups{g}, nnz(left(grp == g, b))); end %#ok<AGROW>
    end
    if any(left(grp == 0, b)), parts(end + 1) = sprintf('no group %d', nnz(left(grp == 0, b))); end %#ok<AGROW>
    warning('psd:band_left_out', ['%s: band %s not computed for %d of %d recordings (%s): an anchored band ' ...
        'the recording cannot have (no IAF, or edges less than 1 Hz apart or not above 0 Hz, as in stage 1), ' ...
        'or an edge outside S.psd.freq_range'], name, S.psd.bands(b).name, nnz(left(:, b)), numel(stems), ...
        strjoin(parts, ', '));
end
end

function alpha_missing(S, names, share, name, level)
% the share of a recording's channels or regions without an alpha peak
% (alpha_frequency NaN there), per group: median, and a rank-sum test
% between each two groups (a warning when p < 0.05)
try
    [~, grp] = get_subject_groups(S, names);
catch
    return
end
parts = strings(1, numel(S.groups));
for g = 1:numel(S.groups)
    parts(g) = sprintf('%s median %.0f%% (%d recordings)', S.groups{g}, 100 * median(share(grp == g), 'omitnan'), ...
        nnz(grp == g));
end
fprintf('%s: %s without an alpha peak (alpha_frequency NaN), per recording: %s\n', name, unit_word(level), ...
    strjoin(parts, ', '));
for a = 1:numel(S.groups) - 1
    for b = a + 1:numel(S.groups)
        x = share(grp == a);  y = share(grp == b);
        x = x(~isnan(x));  y = y(~isnan(y));
        if numel(x) < 2 || numel(y) < 2, continue; end
        p = ranksum(x, y);
        if p < 0.05
            warning('psd:alpha_missing', ['%s: %s and %s differ in the share of %s without an alpha peak ' ...
                '(rank-sum p = %.3g): alpha_frequency compares the %s with a peak, a selected sample that ' ...
                'differs between the groups (recordings.csv: alpha_peak_share_%s)'], name, S.groups{a}, ...
                S.groups{b}, unit_word(level), p, unit_word(level), name);
        end
    end
end
end

function Q = muscle_index(S, o, L, Q, stems)
% hf_temporal: log10 of the share of 30-45 Hz in the 1-45 Hz power of the
% mean spectrum of the temporal channels, per recording (as the spectral
% profile of stage 4, spectral_profile_summary); muscle activity (EMG)
% has most of its power above 20 Hz, largest near the temporal muscles
% (Goncharova et al. 2003; Whitham et al. 2007). Descriptive: a warning
% when the groups differ in it (rank-sum p < 0.05)
k = find(strcmp({L.level}, 'sensor'), 1);
if isempty(k), return; end
if o.freq_range(1) > 1 || o.freq_range(2) < 45
    fprintf('Muscle index (hf_temporal): not computed, S.psd.freq_range does not cover 1-45 Hz\n');
    return
end
try
    elec = get_ftElec(S.montages{1});
catch
    elec = [];
end
names = {'FT7', 'FT8', 'T7', 'T8', 'TP7', 'TP8', 'FT9', 'FT10', 'T9', 'T10', 'TP9', 'TP10', 'T3', 'T4'};
[temp, how] = cap_channels(names, L(k).units, elec);
if isempty(temp)
    fprintf('Muscle index (hf_temporal): no temporal channel on this cap\n');
    return
end
in = ismember(lower(L(k).units), lower(temp));
f = L(k).freq(:)';
hi = f >= 30 & f <= 45;  all_ = f >= 1 & f <= 45;
v = nan(height(Q), 1);
for i = 1:numel(L(k).rec)
    pT = mean(double(reshape(L(k).pow(i, in, :), nnz(in), [])), 1, 'omitnan');   % (a channel it lacks: NaN)
    v(L(k).rec(i)) = log10(sum(pT(hi)) / sum(pT(all_)));
end
Q.hf_temporal = v;
if ~isempty(how), how = [' (by position: ' how ')']; end
fprintf(['Muscle index (hf_temporal, log10 share of 30-45 Hz in 1-45 Hz at %s%s): median %.2f, ' ...
    'range %.2f to %.2f\n'], strjoin(temp, ' '), how, median(v, 'omitnan'), min(v), max(v));
group_share(S, stems, v, 'PSD', 'the muscle index (hf_temporal)', ['recordings.csv: hf_temporal; muscle ' ...
    'activity raises the power above about 20 Hz (beta, the exponent, relative power) most at the edge of the cap'], ...
    'psd:muscle_groups', true);
end

function group_share(S, names, share, name, what, where, id, as_value)
% a share per recording compared between each two groups (rank-sum test):
% a warning when p < 0.05; as_value: values, not shares (medians as they are)
if nargin < 8, as_value = false; end
try
    [~, grp] = get_subject_groups(S, names);
catch
    return
end
for a = 1:numel(S.groups) - 1
    for b = a + 1:numel(S.groups)
        x = share(grp == a);  y = share(grp == b);
        x = x(~isnan(x));  y = y(~isnan(y));
        if numel(x) < 2 || numel(y) < 2, continue; end
        p = ranksum(x, y);
        if p < 0.05
            if as_value
                med = sprintf('%.2f and %.2f', median(x), median(y));
            else
                med = sprintf('%.0f%% and %.0f%%', 100 * median(x), 100 * median(y));
            end
            warning(id, '%s: %s and %s differ in %s (medians %s, rank-sum p = %.3g; %s)', ...
                name, S.groups{a}, S.groups{b}, what, med, p, where);
        end
    end
end
end

function V = psd_snapshot(S)
% the settings that shape the outputs of the PSD analysis (settings_snapshot):
% how the recordings are read and their sources computed, S.psd and S.iaf,
% the subject table, groups and tests (and whether there are any,
% S.statistical_analysis); not the connectivity, states or
% stage 4 settings, which change nothing here
keep = {'file_pattern', 'id_regexp', 'srate', 'resample', 'core_start', 'core_duration', 'boundary_events', ...
    'bad_events', 'drop_flat_channels', 'channel_subset', 'min_channels', 'montages', 'atlases', 'inv', ...
    'eloreta_lambda', 'lcmv_lambda', 'lcmv_kappa', 'wmne', 'orientation', 'scout_function', 'anatomy', ...
    'anatomy_individual', 'anatomy_fallback', 'iaf', 'psd', 'subs_info', 'id_column', 'group_column', 'groups', ...
    'group_files', 'comparisons', 'covariates', 'categorical_covariates', 'correlations', 'correlation_type', ...
    'correlation_test', 'group_test', 'covariate_sets', 'n_perm', 'alpha', 'seed', 'statistical_analysis'};
V = settings_snapshot(S);
V = rmfield(V, setdiff(fieldnames(V), keep));
if isfield(V, 'psd') && isfield(V.psd, 'run'), V.psd = rmfield(V.psd, 'run'); end   % only run_full_pipeline's switch
end

function failures = note_failure(failures, what, err, stop)
% a step that failed: named on the console and in failures.csv; with
% S.stop_on_error the error stops the stage
fprintf(2, '%s failed: %s\n', what, err.getReport('extended', 'hyperlinks', 'off'));
if stop
    diary off
    rethrow(err);
end
failures(end + 1, :) = [string(what), string(err.message)];
end

function L = assemble(S, R, stems)
% one entry per level (sensor, source_<inverse>): the recordings with
% spectra, the channels or regions, the spectra and the measures
o = S.psd;
n = numel(R);
ids = subject_ids(S, stems);
names = {};  lev = {};  inv = {};
if ismember('sensor', o.levels), names{end + 1} = 'sensor'; lev{end + 1} = 'sensor'; inv{end + 1} = ''; end
vm = strcmp(o.region_spectra, 'vertex_mean');         % the regions' spectra: the mean of their sources' PSDs
if ismember('source', o.levels)
    for iv = 1:numel(S.inv)
        names{end + 1} = ['source_' S.inv{iv} repmat('_vertexmean', 1, vm)]; lev{end + 1} = 'source'; %#ok<AGROW>
        inv{end + 1} = S.inv{iv}; %#ok<AGROW>
    end
end
iaf = nan(n, 1);
for s = 1:n
    if ~isfield(R(s).sensor, 'error') && isfield(R(s).sensor, 'iaf'), iaf(s) = R(s).sensor.iaf.value; end
end
L = struct('name', {}, 'level', {}, 'inverse', {}, 'units', {}, 'rec', {}, 'stems', {}, 'ids', {}, ...
    'freq', {}, 'pow', {}, 'flat', {}, 'M', {}, 'iaf', {}, 'failed', {}, 'check', {}, 'present', {});
for k = 1:numel(names)
    spec = cell(n, 1);  failed = strings(0, 1);
    for s = 1:n
        if strcmp(lev{k}, 'sensor')
            x = R(s).sensor;
        else
            x = R(s).source;
            if ~isfield(x, 'error')
                x = x.inverses(strcmp({x.inverses.inverse}, inv{k}));
                if isempty(x), x = struct('error', "not computed for this inverse method"); end
            end
        end
        if isfield(x, 'error')
            failed(end + 1) = string(stems{s}) + ": " + x.error; %#ok<AGROW>
        else
            spec{s} = x;
        end
    end
    ok = find(~cellfun(@isempty, spec));
    if ~isempty(failed)
        warning('psd:failed', '%s: %d recording(s) left out: %s', names{k}, numel(failed), strjoin(failed, '; '));
    end
    if isempty(ok)
        warning('psd:none', '%s: no recording has spectra', names{k});
        continue
    end
    % the channels (regions) of every recording, in the order of the first;
    % channels also when at least S.psd.channel_share of the recordings have
    % them (present: recordings x channels)
    all_labels = cellfun(@(x) lower(x.labels), spec(ok), 'UniformOutput', false);
    units = spec{ok(1)}.labels;
    if strcmp(lev{k}, 'sensor')                      % every recording's channels, the first's first
        for i = 2:numel(ok)
            u = spec{ok(i)}.labels;
            units = [units(:)', u(~ismember(lower(u), lower(units)))];
        end
    end
    present = cell2mat(cellfun(@(l) ismember(lower(units), l), all_labels(:), 'UniformOutput', false));
    kept = all(present, 1);
    if strcmp(lev{k}, 'sensor'), kept = sum(present, 1) >= o.channel_share * numel(ok) - 1e-9; end
    common = units(kept);  present = present(:, kept);
    if strcmp(lev{k}, 'sensor')
        elec = get_ftElec(S.montages{1});                 % the cap's order
        [~, ord] = ismember(lower(common), lower(elec.label));
        [~, s_] = sort(ord);  common = common(s_);  present = present(:, s_);
        everyone = unique([all_labels{:}]);
        left = setdiff(everyone, lower(common));
        if ~isempty(left)
            why = 'not in every recording';
            if o.channel_share < 1
                why = sprintf('in fewer than %g%% of the recordings, S.psd.channel_share = %g', ...
                    100 * o.channel_share, o.channel_share);
            end
            cnt = cellfun(@(c) sum(cellfun(@(l) ismember(c, l), all_labels)), left);
            warning('psd:channels', ['Channels left out of the PSD maps and tests (%s; recordings with ' ...
                'them): %s'], why, strjoin(compose('%s (%d)', string(left(:)), cnt(:)), ', '));
        end
        part = find(~all(present, 1));
        if ~isempty(part)
            warning('psd:channels_missing', ['Channels kept in the PSD maps and tests although some ' ...
                'recordings lack them (S.psd.channel_share = %g; recordings with them, of %d): %s. Their ' ...
                'values are NaN in the others, their tests use the recordings that have them, and the ' ...
                'cluster test leaves them out (it keeps to the channels of every recording)'], ...
                o.channel_share, numel(ok), strjoin(compose('%s (%d)', string(reshape(common(part), [], 1)), ...
                reshape(sum(present(:, part), 1), [], 1)), ', '));
        end
    elseif numel(common) < numel(units)
        error('psd:regions', '%s: the recordings have different regions', names{k});
    end
    K = numel(common);
    freq = spec{ok(1)}.freq;
    F = numel(freq);
    nr = numel(ok);
    pow = nan(nr, K, F, 'single');  flat = pow;
    nb = numel(o.bands);
    M = struct('absolute', nan(nr, K, nb), 'relative', nan(nr, K, nb), 'periodic', nan(nr, K, nb), ...
        'exponent', nan(nr, K), 'offset', nan(nr, K), 'fit_r2', nan(nr, K), 'alpha_frequency', nan(nr, K), ...
        'alpha_peak', false(nr, K), 'alpha_cog', nan(nr, K), 'edges', nan(nr, nb, 2), ...
        'n_peaks', nan(nr, K), 'peaks_at_limit', false(nr, K), 'fit_excluded', false(nr, K));
    left = false(nr, nb);                            % bands not computed (psd_measures, left_out)
    chk = [];                                        % the regions: both spectra's measures (psd_region_check)
    if strcmp(lev{k}, 'source')
        e = struct('absolute', nan(nr, K, nb), 'relative', nan(nr, K, nb), 'periodic', nan(nr, K, nb));
        chk = struct('signal', e, 'vertex_mean', e, 'spread', struct());
        for f = {'own_share', 'rank_focal', 'rank_whole', 'kept_whole', 'n_sources'}
            chk.spread.(f{1}) = nan(nr, K);           % the regions' point spread (psd_point_spread)
        end
    end
    for i = 1:nr
        x = spec{ok(i)};
        [has, row] = ismember(lower(common), lower(x.labels));   % has: the units it has (all but with
        row = row(has);                                          % S.psd.channel_share < 1)
        if strcmp(lev{k}, 'source') && vm
            P = double(x.pow_vertex_mean(row, :));
            fit = fit_rows(x.fit_vertex_mean, row);
        else
            P = double(x.pow(row, :));
            fit = fit_rows(x.fit, row);
        end
        m = psd_measures(freq, P, fit, o, iaf(ok(i)), S.iaf);
        if ~isempty(chk) && isfield(x, 'pow_vertex_mean')
            kinds = {'signal', 'vertex_mean'};
            if vm, Po = x.pow;  fo = x.fit; else, Po = x.pow_vertex_mean;  fo = x.fit_vertex_mean; end   % the other one
            other = psd_measures(freq, double(Po(row, :)), fit_rows(fo, row), o, iaf(ok(i)), S.iaf);
            for f = {'absolute', 'relative', 'periodic'}
                chk.(kinds{1 + vm}).(f{1})(i, has, :) = m.(f{1});
                chk.(kinds{2 - vm}).(f{1})(i, has, :) = other.(f{1});
            end
            if isfield(x, 'spread') && isstruct(x.spread)
                for f = fieldnames(chk.spread)'
                    chk.spread.(f{1})(i, has) = x.spread.(f{1})(row);
                end
            end
        end
        pow(i, has, :) = P;
        flat(i, has, :) = log10(P) - fit.ap;
        for f = {'absolute', 'relative', 'periodic'}, M.(f{1})(i, has, :) = m.(f{1}); end
        for f = {'exponent', 'offset', 'alpha_frequency', 'alpha_peak', 'alpha_cog', 'n_peaks', 'peaks_at_limit', ...
                'fit_excluded'}
            M.(f{1})(i, has) = m.(f{1});
        end
        M.fit_r2(i, has) = m.fit_r2;
        M.edges(i, :, :) = m.edges;
        left(i, :) = m.left_out;
    end
    bands_left_out(S, names{k}, stems(ok), left);
    L(end + 1) = struct('name', names{k}, 'level', lev{k}, 'inverse', inv{k}, 'units', {common(:)'}, ...
        'rec', ok(:), 'stems', {stems(ok)}, 'ids', ids(ok), 'freq', freq, 'pow', pow, 'flat', flat, ...
        'M', M, 'iaf', iaf(ok), 'failed', failed, 'check', chk, 'present', present); %#ok<AGROW>
    fprintf(['%s: %d recordings, %d %s; median specparam R^2 %.3f, below 0.9 in %.0f%% of the fits, ' ...
        'the most peaks (3) in %.0f%%\n'], names{k}, nr, K, unit_word(lev{k}), median(M.fit_r2(:), 'omitnan'), ...
        100 * mean(M.fit_r2(~isnan(M.fit_r2)) < 0.9), 100 * mean(M.peaks_at_limit(~isnan(M.fit_r2))));
    if ~isempty(o.min_r2)
        fprintf('%s: %.0f%% of the fits below R^2 = %g left out (their exponent, offset, periodic power, alpha frequency)\n', ...
            names{k}, 100 * mean(M.fit_excluded(~isnan(M.fit_r2))), o.min_r2);
    end
end
if isempty(L), error('psd:none', 'No recording has spectra (see the messages above)'); end
end

function fit = fit_rows(fit, row)
% the specparam fit (psd_specparam) of the units row, in that order
for f = {'offset', 'exponent', 'r2', 'error'}, fit.(f{1}) = fit.(f{1})(row); end
fit.peaks = fit.peaks(row);  fit.ap = fit.ap(row, :);
end

function counts = write_values(S, L, R, stems, out)
% recordings.csv (each recording), values_<level>_<measure>.csv and psd_values.mat
o = S.psd;
n = numel(stems);
Q = table(string(stems(:)), subject_ids(S, stems), 'VariableNames', {'recording', 'ID'});
Q.srate = nan(n, 1);  Q.analysed_s = nan(n, 1);  Q.used_s = nan(n, 1);  Q.used_share = nan(n, 1);
Q.n_pieces = nan(n, 1);  Q.n_segments = nan(n, 1);
Q.n_channels = nan(n, 1);  Q.iaf = nan(n, 1);  Q.iaf_flag = strings(n, 1);  Q.status = repmat("ok", n, 1);
Q.line_hz = nan(n, 1);  Q.line_ratio = nan(n, 1);  Q.line_channels = nan(n, 1);
for s = 1:n
    x = R(s).sensor;
    if isfield(x, 'error'), Q.status(s) = "failed: " + x.error; continue; end
    Q.srate(s) = x.info.srate;  Q.analysed_s(s) = x.info.analysed_s;  Q.n_pieces(s) = x.info.n_pieces;
    Q.n_segments(s) = x.n_segments;  Q.n_channels(s) = numel(x.labels);
    if isfield(x.info, 'used_s')                     % inside the Welch segments
        Q.used_s(s) = x.info.used_s;  Q.used_share(s) = x.info.used_s / x.info.analysed_s;
    end
    [Q.line_hz(s), Q.line_ratio(s), ~, Q.line_channels(s)] = psd_line_check(x.freq, x.pow);   % narrow lines
    Q.iaf(s) = x.iaf.value;
    if isfield(x.iaf, 'flag'), Q.iaf_flag(s) = string(x.iaf.flag); end
    if isfield(R(s), 'source') && isfield(R(s).source, 'error')
        Q.status(s) = "regions failed: " + R(s).source.error;
    end
end
low = find(Q.used_share < 0.5 | Q.n_segments < 30);
if ~isempty(low)
    warning('psd:data_used', ['%d recording(s) with less than half of their analysed seconds inside the ' ...
        'Welch segments (pieces shorter than S.psd.segment = %g s, and the end of each piece, are not used) ' ...
        'or fewer than 30 segments (recordings.csv: used_s, used_share, n_segments): %s'], numel(low), ...
        o.segment, strjoin(compose('%s (%.0f%%, %d)', Q.recording(low), 100 * Q.used_share(low), ...
        Q.n_segments(low)), ', '));
end
group_share(S, stems, Q.used_share, 'PSD', 'the share of the analysed seconds inside the Welch segments', ...
    'recordings.csv: used_share', 'psd:data_used_groups');
hi = find(Q.srate * 0.35 < o.fit_range(2));
if ~isempty(hi)
    warning('psd:fit_range_rate', ['S.psd.fit_range reaches %g Hz, above 0.35 x the sampling rate of %d ' ...
        'recording(s) (%s): the roll-off of their anti-alias filter, from about 0.4 x the rate, bends the top ' ...
        'of the specparam fit; lower S.psd.fit_range(2)'], o.fit_range(2), numel(hi), ...
        strjoin(compose('%s (%g Hz)', Q.recording(hi), Q.srate(hi)), ', '));
end
fl = find(Q.line_ratio >= 2);
if ~isempty(fl)
    warning('psd:line', ['%d recording(s) with a narrow line in the mean of their channels'' spectra, at ' ...
        'least twice the power 1-2 Hz away (recordings.csv: line_hz, line_ratio, line_channels): %s. A line ' ...
        'enters the band powers, the total of relative power and the specparam fit; remove it before the ' ...
        'pipeline (docs/psd.md, "Line noise")'], numel(fl), ...
        strjoin(compose('%s (%.2f Hz, %.1f)', Q.recording(fl), Q.line_hz(fl), Q.line_ratio(fl)), ', '));
end
for k = 1:numel(L)                                   % fit quality, alpha peaks, rising spectra of each level
    v = nan(n, 1);  a = nan(n, 1);  u = nan(n, 1);
    v(L(k).rec) = median(L(k).M.fit_r2, 2, 'omitnan');
    a(L(k).rec) = sum(L(k).M.alpha_peak, 2) ./ sum(L(k).present, 2);   % of the channels it has
    u(L(k).rec) = sum(L(k).M.exponent < 0, 2);
    Q.(['fit_r2_' L(k).name]) = v;
    w = nan(n, 1);  w(L(k).rec) = sum(L(k).M.fit_r2 < 0.9, 2) ./ sum(~isnan(L(k).M.fit_r2), 2);
    Q.(['fit_r2_low_' L(k).name]) = w;
    w = nan(n, 1);  w(L(k).rec) = sum(L(k).M.peaks_at_limit, 2) ./ sum(~isnan(L(k).M.fit_r2), 2);
    Q.(['peaks_at_limit_' L(k).name]) = w;
    if isempty(o.min_r2)
        tested = 'their exponent, offset, periodic power and alpha frequency are tested whatever the fit';
    else                                             % S.psd.min_r2: the poor fits left out, counted
        w = nan(n, 1);  w(L(k).rec) = sum(L(k).M.fit_excluded, 2) ./ sum(~isnan(L(k).M.fit_r2), 2);
        Q.(['fit_excluded_' L(k).name]) = w;
        tested = sprintf(['fits below R^2 = %g left out (S.psd.min_r2; recordings.csv: fit_excluded_%s), ' ...
            'so groups with poorer fits lose more values'], o.min_r2, L(k).name);
        group_share(S, stems, w, L(k).name, sprintf(['the share of its %s whose fit measures are left out ' ...
            '(specparam R^2 below S.psd.min_r2 = %g)'], unit_word(L(k).level), o.min_r2), ...
            ['recordings.csv: fit_excluded_' L(k).name], 'psd:fit_excluded_groups');
    end
    group_share(S, stems, Q.(['fit_r2_low_' L(k).name]), L(k).name, ...
        sprintf('the share of its %s whose specparam R^2 is below 0.9', unit_word(L(k).level)), ...
        ['recordings.csv: fit_r2_low_' L(k).name '; ' tested], 'psd:fit_groups');
    Q.(['alpha_peak_share_' L(k).name]) = a;
    Q.(['rising_' L(k).name]) = u;
    if any(u > 0)
        warning('psd:rising', ['%s: %d %s in %d recording(s) have a spectrum that rises over the fit range ' ...
            '(a negative exponent; recordings.csv: rising_%s), usually an artefact such as muscle activity'], ...
            L(k).name, sum(u, 'omitnan'), unit_word(L(k).level), nnz(u > 0), L(k).name);
    end
end
Q = muscle_index(S, o, L, Q, stems);
% who is lost, per group: recordings without an IAF (bands anchored on it
% NaN), and the channels or regions without an alpha peak (alpha_frequency
% then NaN there: a selected sample, which can differ between groups)
anchored = false;
for b = 1:numel(o.bands)
    [~, ~, a] = band_edges(o.bands(b), 10, S.iaf);
    anchored = anchored || a;
end
counts = table();
if anchored && strcmp(S.iaf.no_peak, 'exclude')
    [~, counts] = group_counts(S, stems, isnan(Q.iaf) & Q.status == "ok", ...
        'PSD: no individual alpha frequency (bands anchored on it NaN, S.iaf.no_peak = ''exclude'')');
end
if ismember('alpha_frequency', o.measures)
    for k = 1:numel(L)
        alpha_missing(S, stems(L(k).rec), 1 - sum(L(k).M.alpha_peak, 2) ./ sum(L(k).present, 2), L(k).name, ...
            L(k).level);
    end
end
if ismember('periodic', o.measures)                  % bands whose periodic power starts near the fit's start
    [Q.near_fit_start, msg] = near_fit_start(o, L, n);
    if ~isempty(msg)
        warning('psd:fit_start', ['Periodic power of %s starts within 2 Hz of the start of the specparam fit ' ...
            '(S.psd.fit_range(1) = %g Hz), where it depends on where the fit starts: the aperiodic fit is ' ...
            'least constrained at its edge. Repeat a periodic result of these bands with a later fit start ' ...
            '(e.g. S.psd.fit_range = [%g %g]), and check that the groups do not differ in the recordings ' ...
            'concerned (recordings.csv: near_fit_start; docs/psd.md, "Reading the measures")'], msg, ...
            o.fit_range(1), o.fit_range(1) + 1, o.fit_range(2));
    end
end
writetable(Q, fullfile(out, 'recordings.csv'));
bands = {o.bands.name};
for k = 1:numel(L)
    base = table(string(L(k).stems(:)), L(k).ids(:), 'VariableNames', {'recording', 'ID'});
    for m = {'absolute', 'relative', 'periodic'}
        V = L(k).M.(m{1});
        cols = strings(1, 0);  X = zeros(size(V, 1), 0);
        for b = 1:numel(bands)
            cols = [cols, string(bands{b}) + "__" + string(L(k).units)]; %#ok<AGROW>
            X = [X, V(:, :, b)]; %#ok<AGROW>
        end
        T = [base, array2table(X, 'VariableNames', cellstr(matlab.lang.makeUniqueStrings(cols)))];
        writetable(T, fullfile(out, sprintf('values_%s_%s.csv', L(k).name, m{1})));
    end
    for m = {'exponent', 'offset', 'alpha_frequency', 'alpha_cog', 'fit_r2', 'n_peaks'}
        T = [base, array2table(L(k).M.(m{1}), 'VariableNames', cellstr(matlab.lang.makeUniqueStrings(string(L(k).units))))];
        writetable(T, fullfile(out, sprintf('values_%s_%s.csv', L(k).name, m{1})));
    end
end
psd = rmfield(L, 'rec');
save(fullfile(out, 'psd_values.mat'), 'psd', 'bands', '-v7.3');
end

function [col, msg] = near_fit_start(o, L, n)
% per recording, the bands whose part inside the fit range, over which psd_measures takes periodic power,
% starts less than 2 Hz above the fit's first frequency (the edges of the first level: every level has the
% same, from the recording's IAF); msg: each such band with its number of recordings ('' if none)
col = strings(n, 1);  msg = '';
f = L(1).freq;
fit_lo = min(f(f >= o.fit_range(1) - 1e-9));  fit_hi = max(f(f <= o.fit_range(2) + 1e-9));
lo = L(1).M.edges(:, :, 1);  hi = L(1).M.edges(:, :, 2);   % recordings x bands; NaN without an IAF
a = max(lo, fit_lo);  z = min(hi, fit_hi);
measured = hi > lo & lo >= f(1) - 1e-9 & hi <= f(end) + 1e-9 & z - a >= 1;   % as psd_measures
hit = measured & a < fit_lo + 2 - 1e-9;
names = string({o.bands.name});
for i = 1:size(hit, 1), col(L(1).rec(i)) = strjoin(names(hit(i, :)), ';'); end
cnt = sum(hit, 1);
b = find(cnt);
if ~isempty(b)
    msg = strjoin(compose('%s (%d of %d recordings)', names(b)', cnt(b)', repmat(size(hit, 1), numel(b), 1)), ', ');
end
end

function s = band_text(b)
s = sprintf('%s %s-%s Hz', b.name, edge_text(b.fmin), edge_text(b.fmax));
end

function s = edge_text(e)
if isnumeric(e), s = sprintf('%g', e); else, s = char(e); end
end

function w = unit_word(level)
w = 'channels';
if strcmp(level, 'source'), w = 'regions'; end
end

function absolute_scale_note(S, o, R)
% absolute source power and the aperiodic offset are on one scale only
% when the recordings share one inverse operator: one head, the same
% channels, and eLORETA or wMNE, whose filters depend on the leadfield
% only. A leadfield c times larger gives source power 1/c^2 times smaller
% for the same scalp data. Relative and periodic power, the exponent and
% the alpha frequency are scale-free
if ~ismember('source', o.levels) || ~any(ismember({'absolute', 'aperiodic'}, o.measures)), return; end
why = strings(0, 1);
if isfield(S, 'anatomy_individual') && S.anatomy_individual
    why(end + 1) = "individual heads (S.anatomy_individual): each head's leadfield gain rescales its filters";
end
if any(strcmpi(S.inv, 'lcmv'))
    why(end + 1) = "LCMV: its filters follow each recording's covariance";
end
sets = strings(0, 1);
for s = 1:numel(R)
    try
        sets(end + 1) = strjoin(sort(lower(string(R(s).sensor.labels))), ","); %#ok<AGROW>
    catch                                          % a recording without spectra: said elsewhere
    end
end
[u, ~, k] = unique(sets);
if numel(u) > 1
    why(end + 1) = sprintf(['%d sets of channels (%d of %d recordings differ from the most common: flat channels ' ...
        'left out): the filters and the average reference differ'], numel(u), numel(k) - max(accumarray(k, 1)), numel(k));
end
if isempty(why), return; end
warning('psd:absolute_scale', ['Absolute source power and the aperiodic offset of the regions compare recordings ' ...
    'whose inverse operators differ (%s). Their scale then differs between recordings for the same scalp data, ' ...
    'and a group difference in them can come from the operators. Relative and periodic power, the exponent and ' ...
    'the alpha frequency do not depend on the scale: read those first (docs/psd.md)'], strjoin(why, '; '));
end
