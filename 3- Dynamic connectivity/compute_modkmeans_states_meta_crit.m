function compute_modkmeans_states_meta_crit(S)
%COMPUTE_MODKMEANS_STATES_META_CRIT  Stage 3: brain network states and their features.
%   compute_modkmeans_states_meta_crit() or run(...) uses pipeline_settings();
%   compute_modkmeans_states_meta_crit(S) uses the settings S. A variable S in
%   the workspace is not used.
% Sections:
%   1. subjects and settings
%   2. load and concatenate the windowed connectivity of all subjects
%   3. modified k-means (Poulsen's modkmeans; or another method,
%      S.clustering) for 3-7 states, on every window or on the same number
%      of windows of each recording (S.fit_windows, fit_window_selection:
%      then every window is labelled with the maps after), choice of the
%      number of states
%      (S.k_selection: by default the most reproducible across split halves,
%      k_stability, with a warning when none is stable, by the tolerance
%      rule or, S.k_rule = 'null_excess', the fewest states more stable
%      than every null of the continuum test; or the validity
%      criteria's median vote or meta-criterion,
%      calc_criteria_ignoring_no_members);
%      the states against phase-randomised surrogates (S.null_test); clusters or a continuum
%      (S.continuum_test: the windows against Gaussian-copula datasets
%      without clusters)
%   4. state maps, thresholded state networks (IC_net_*.xlsx)
%   5. energy and entropy of the state activations
%   6. backfitting of every window, per group (controls, patients)
%   7. smoothing of the labels (rejection of short segments)
%   8. microstate parameters, temporal ("microfeatures"), graph-theory and
%      language-network features, from raw and from smoothed labels
% Outputs in results/Connectivity/BNS analysis/<run>/Results and
% "Results - smoothing", with fixed file and variable names
% (ctrl/psych = S.group_files). Settings from pipeline_settings.m, or the
% argument S (another dataset).
% Subjects come from the stage 1 folders and groups from the subject table;
% the k-means is seeded; the windows are scaled before clustering;
% backfitting and smoothing use one similarity, the one of the clustering
% (modkmeans by default); cuts in the recordings are respected; any number
% of regions.

stage_dir = fileparts(mfilename('fullpath'));
addpath(fileparts(stage_dir));
if nargin < 1, S = []; end
S = setup_toolboxes(stage_settings(S, 'compute_modkmeans_states_meta_crit'));
if ~S.dynamic
    error('compute_modkmeans_states_meta_crit:static', ['S.dynamic is false (static only): stage 1 made no ' ...
        'windows, so there are no states to find. Run stage 4 (run_statistics) for the static analyses']);
end

%% 1. Define basic parameters
path_to_save = fullfile(bns_run_dir(S), 'Results');
path_to_save_smoothing = fullfile(bns_run_dir(S), 'Results - smoothing');
if ~isfolder(path_to_save), mkdir(path_to_save); end
if ~isfolder(path_to_save_smoothing), mkdir(path_to_save_smoothing); end
inv = S.inv;
conn = S.conn;
bands = {S.bands.name};
co = S.co;                                          % S.state_conn in cmats{}
if ispc                                             % Windows: MATLAB writes no MAT-file (-v7.3) whose
    check_path_length(S, path_to_save, path_to_save_smoothing, inv, bands, conn{co});   % path is too long
end
guard_states(S);                                    % a named run folder with states of other settings: kept
diary(fullfile(bns_run_dir(S), 'stage3_log.txt'));
stop_diary = onCleanup(@() diary('off'));           % also after an error
fprintf('Stage 3, %s\n', char(datetime('now')));

nb_groups = numel(S.groups);
if numel(S.montages) > 1 || numel(S.atlases) > 1
    warning('Stages 3 and 4 analyse the first montage and atlas only (%s, %s)', S.montages{1}, S.atlases{1});
end

method = clustering_method(S);
states = states_settings(S);                        % stored with the states (checked by stage 4)
ran = struct('tag', {}, 'subjects', {}, 'ids', {}, 'groups', {}, 'stage1', {});   % the recordings of every
% band and inverse, and the keys of the stage 1 outputs the states were made
% from ('<settings key>:<input key>' of each recording; stage 4 checks them)
% the settings from the start (complete = false until the end; the tags as
% they finish), so that the outputs of a run that stops early are guarded
% too (guard_states)
provenance = struct('stage', 3, 'date', char(datetime('now')), 'settings', S, 'states', states, ...
    'tags', ran, 'complete', false);
save_vars(fullfile(bns_run_dir(S), 'provenance_stage3.mat'), {'provenance'}, {provenance});   % atomic
measures = unique([conn(:)', {'aec_orth', 'aec_symorth', 'plv_symorth'}]);
for b = 1:numel(bands)
    for iv = 1:numel(inv)
        tag = [inv{iv} '_' bands{b} '_' conn{co}];
        % outputs of an earlier run of this tag are removed first (the caches
        % excepted, they carry their own keys), so that stage 4 never reads a
        % file from another run
        longer = strcat(inv{iv}, '_', bands{b}, '_', measures(startsWith(measures, [conn{co} '_'])));
        clear_outputs({path_to_save, path_to_save_smoothing}, tag, ...
            {[method.name '_' tag '.mat'], ['null_test_' tag '.mat'], ['stability_' tag '.mat'], ['continuum_test_' tag '.mat']}, ...
            longer);
        % recordings of S.data with stage 1 outputs made with these settings;
        % IDs and groups from the subject table
        [subs, subs_id, subs_group, cmat_list] = stage1_outputs(S, inv{iv}, bands{b});
        cmat_list = cmat_list(:)';
        nb_subs = numel(subs);
        if nb_subs < 2 && (strcmp(S.k_selection, 'stability') || S.continuum_test.n_null > 0)
            error('stage3:one_recording', ['One recording with stage 1 outputs (%s): the stability of the number ' ...
                'of states and the continuum test need recordings to split. With one recording set ' ...
                'S.k_selection = ''median_vote'' (or S.k_fixed) and S.continuum_test.n_null = 0'], subs{1});
        end
        for g = 1:nb_groups
            fprintf('%s: %d recordings\n', S.groups{g}, nnz(subs_group == g));
        end
        I = load(cmat_list{1}, 'info');
        roi_labels = I.info.roi_labels;
        nb_rois = numel(roi_labels);

        %% 2. Load and concatenate the cmats of all subjects (once)
        cfg = [];
        cfg.conn = co;
        cfg.data = cmat_list;
        cfg.n_parcels = nb_rois;
        [cmat_all, index, sub_trials, cmat_time, pieces, deltat] = load_and_concatenate(cfg);
        [~, ~, anchored] = band_edges(S.bands(b), 10, S.iaf);
        if max(deltat) - min(deltat) > 0.01 * min(deltat)   % anchored bands too: their windows use the
            warning('Window steps differ between recordings (%.4f-%.4f s): sampling rates differ', min(deltat), max(deltat));
        end                                                 % same reference band (band_ref) for everyone
        % the windows the states are fitted on: every window (S.fit_windows =
        % 'all') or the same number of each recording, drawn at random
        % (seeded) and labelled with the maps after the clustering
        fit = fit_window_selection(sub_trials, S.fit_windows, S.seed);
        if ~fit.all
            fprintf(['States fitted on %d windows of each recording (S.fit_windows = %s): %d of the %d ' ...
                'windows; every window labelled with the maps after\n'], fit.per_recording(1), ...
                mat2str(S.fit_windows), fit.n, numel(fit.selected));
        end
        % every window fitted weighs the same in the clustering: a group with
        % more windows per recording shapes the maps more
        share_w = arrayfun(@(g) sum(fit.per_recording(subs_group == g)), 1:nb_groups) / fit.n;
        share_r = arrayfun(@(g) nnz(subs_group == g), 1:nb_groups) / numel(subs_group);
        if nb_groups > 1 && max(abs(share_w - share_r)) > 0.1
            warning('states:windows_per_group', ['The groups'' shares of the windows clustered (%s) differ from ' ...
                'their shares of the recordings (%s) by more than 10 points: every window weighs the same in ' ...
                'the clustering, so the group with more windows per recording shapes the state maps more, and ' ...
                'its windows can fit them better (GEV, coverage). Equal durations (S.core_duration) or ' ...
                'S.fit_windows = ''equal'' avoid it'], ...
                strjoin(compose('%s %.0f%%', string(S.groups(:)), 100 * share_w(:)), ', '), ...
                strjoin(compose('%s %.0f%%', string(S.groups(:)), 100 * share_r(:)), ', '));
        end
        % each recording's band edges and individual alpha frequency (anchored bands)
        band_hz = nan(nb_subs, 2);  iaf_hz = nan(nb_subs, 1);  stage1_keys = cell(1, nb_subs);
        for s = 1:nb_subs
            w = load(cmat_list{s}, 'info');
            stage1_keys{s} = [w.info.settings_key ':' w.info.input_key];   % checked by stage1_outputs
            if isfield(w.info, 'band_hz'), band_hz(s, :) = w.info.band_hz; end
            if isfield(w.info, 'iaf') && isfield(w.info.iaf, 'value'), iaf_hz(s) = w.info.iaf.value; end
        end
        if anchored
            fprintf('Band %s anchored on the IAF: %.2f-%.2f Hz (lower edge) to %.2f-%.2f Hz (upper edge)\n', ...
                bands{b}, min(band_hz(:, 1)), max(band_hz(:, 1)), min(band_hz(:, 2)), max(band_hz(:, 2)));
        end

        % the windows in the form modkmeans takes them (edges x
        % windows), scaled to unit norm, NOT centred
        % (fun/Clustering/window_matrix: stops on NaN, Inf or all-zero windows,
        % and on constant windows for a correlation clustering)
        X = window_matrix(cmat_all, sub_trials, subs, method.similarity);
        memory_check(S, size(X, 2), size(X, 1), subs, inv{iv});
        Xf = X;                                         % the windows fitted (no copy when all)
        fit_trials = reshape(fit.per_recording, size(sub_trials));
        Wfit = cmat_all;                                % their connectivity (continuum test)
        if ~fit.all, Xf = X(:, fit.selected);  Wfit = cmat_all(fit.selected, :); end

        %% 3. Clustering (S.clustering; modkmeans, Poulsen, by default), seeded per number of states
        cfg = [];
        cfg.NCs = S.NCs;
        cfg.reps = S.reps;
        cfg.max_iterations = S.max_iterations;
        cfg.engine = S.clustering_engine;   % 'fast': the method's algorithm, one matrix product per iteration
        % cached: the clustering is the slow step; it is redone only when the
        % recordings (IDs, order, number of windows, stage 1 keys), the method,
        % its code or its settings change
        cache = fullfile(path_to_save, [method.name '_' tag '.mat']);
        kk = struct('ids', {cellstr(subs_id)}, 'windows', sub_trials, 'stage1', {stage1_keys}, 'cfg', cfg, ...
            'seed', S.seed, 'method', method.name);
        if ~fit.all, kk.fit_windows = hash_text(mat2str(find(fit.selected)')); end   % only then: the
        keys = clustering_cache_keys(S, kk);            % keys of every window stay those of 1.4.0
        % a clustering cached by another run of this results folder is reused
        % when its key matches (runs that differ only in the surrogates, the
        % smoothing or S.k_fixed share it), and so is one cached by earlier
        % clustering code listed in fun/Clustering/equivalent_code.txt; key
        % is then the key it was cached with, which the stability, surrogate
        % and continuum tests cached with it also carry
        [Res, key] = load_cached(cache, 'Res', 'key', keys);
        if ~isempty(Res), fprintf('%s: cached result reused\n', method.name); end
        if isempty(Res)
            t0 = tic;
            fprintf('%s: clustering %d windows, %s\n', method.name, size(Xf, 2), where_run(S, method));
            Res = run_clustering_by_k(Xf, cfg.NCs, method, cfg, S.seed, S.parallel, S.max_workers);
            fprintf('%s: %d windows, k = %s, %d restarts each (%.0f s)\n', method.name, size(Xf, 2), ...
                mat2str(cfg.NCs), cfg.reps, toc(t0));
            save_vars(cache, {'Res', 'key'}, {Res, key});
        end
        % the criteria compare windows and maps as the method does
        Xcrit = Xf;                                     % the windows fitted, with the clustering's labels
        if strcmp(method.similarity, 'correlation')
            Xcrit = Xf - mean(Xf, 1);
            Xcrit = Xcrit ./ vecnorm(Xcrit, 2, 1);
        end
        t0 = tic;
        evalCrit = calc_criteria_ignoring_no_members(Xcrit, Res.A_all, Res.L_all, cfg.NCs, ...
            struct('polarity', method.polarity, 'k_selection', S.k_selection));
        clear Xcrit
        % the number of states: by default the one whose states are most
        % reproducible across halves of the recordings (k_stability); the
        % validity criteria followed the range of k tested and are
        % kept in k_criteria_<tag>.csv for information
        continuum = table();                            % the continuum test (3c; first for 'null_excess')
        beats = [];  above = false;
        if strcmp(S.k_selection, 'stability')
            stab_cache = fullfile(path_to_save, ['stability_' tag '.mat']);
            % the groups too: the split-halves are stratified by group (a group
            % corrected in the subject table, or S.groups in another order,
            % draws other halves)
            stab_key = hash_text(jsonencode(struct('key', key, 'stability', S.stability, 'groups', subs_group(:)')));
            St = load_cached(stab_cache, 'St', 'stab_key', stab_key);
            if ~isempty(St), fprintf('Stability of the states: cached result reused\n'); end
            if isempty(St)
                t1 = tic;
                o = cfg;  o.reps = S.stability.reps;
                fprintf('Stability of the states: %d split-halves x %d numbers of states, %s\n', ...
                    S.stability.splits, numel(cfg.NCs), where_run(S, method));
                St = k_stability(Xf, fit_trials, subs_group, cfg.NCs, method, o, S.seed, S.stability.splits, ...
                    S.parallel, S.max_workers, true);
                fprintf('Stability of the states: %d split-halves x %d numbers of states, %d restarts (%.0f s)\n', ...
                    S.stability.splits, numel(cfg.NCs), S.stability.reps, toc(t1));
                save_vars(stab_cache, {'St', 'stab_key'}, {St, stab_key});
            end
            % the largest k as reproducible as the best (within 0.02), the most
            % stable k when none is stable (below 0.6: in the validation grid
            % of 16 simulated recordings this flagged every dataset without
            % states and 48 of 55 with states not recovered, under 0.15 above
            % chance, and none of 82 recovered ones; 0.5 missed 4 of 10
            % without states), or S.k_fixed; the other numbers of states within
            % S.k_alternatives of the best are flagged as solutions worth
            % analysing too (choose_k)
            stable = 0.6;
            best = max(St.stability);
            k_best = cfg.NCs(find(St.stability == best, 1));
            if strcmp(S.k_rule, 'null_excess') && isempty(S.k_fixed) && S.continuum_test.n_null > 0
                % S.k_rule = 'null_excess': the continuum test first, at every
                % k; the fewest states whose split-half stability (on its
                % sample of windows) exceeds that of every null without
                % clusters at that k (choose_k)
                continuum = continuum_cached(S, method, cfg, Wfit, fit_trials, subs_group, [], key, path_to_save, tag);
                [beats, null_stab, real_stab] = beats_nulls(continuum, cfg.NCs);
                St.continuum_stability = real_stab(:);
                St.null_stability_max = null_stab(:);
                St.beats_nulls = beats(:);
            end
            [evalCrit.indOptClu, alternatives, above] = choose_k(St.stability, cfg.NCs, S.k_alternatives, S.k_fixed, ...
                stable, beats);
            evalCrit.optClu = cfg.NCs(evalCrit.indOptClu);
            evalCrit.optNumClu = evalCrit.optClu;
            evalCrit.stability = St;
            evalCrit.alternatives = alternatives;
            St.nearly_as_stable = ismember(St.K, alternatives);
            St.analysed = St.K == evalCrit.optClu;
            stab_cols = {'stability', 'ari_p10', 'ari_p90', 'nearly_as_stable', 'analysed'};
            if ~isempty(beats), stab_cols = [stab_cols, {'continuum_stability', 'null_stability_max', 'beats_nulls'}]; end
            evalCrit.table = [evalCrit.table, St(:, stab_cols)];
            disp(St);
            if ~isempty(beats) && ~above
                warning('stage3:k_null_excess', ['No number of states is more reproducible than every null without ' ...
                    'clusters (S.k_rule = ''null_excess''; continuum test, split-half stability %s at k = %s against ' ...
                    'nulls up to %s): k = %d is analysed by the tolerance rule. The windows may form a continuum'], ...
                    mat2str(St.continuum_stability', 2), mat2str(cfg.NCs), mat2str(St.null_stability_max', 2), ...
                    cfg.NCs(evalCrit.indOptClu));
            end
            if ~isempty(S.k_fixed)
                fprintf('Number of states fixed at %d (S.k_fixed): stability %.2f, best %.2f at k = %d\n', S.k_fixed, ...
                    St.stability(evalCrit.indOptClu), best, k_best);
            end
            if ~isempty(alternatives)
                % named against the best, not the analysed k: with S.k_fixed
                % the analysed k can be the less stable one
                warning('stage3:alternatives', ['Numbers of states within %.2f of the best stability (%.2f at k = %d) ' ...
                    'besides the k = %d analysed (stability %.2f): k = %s (stability %s). Each is a solution worth ' ...
                    'analysing too: run stages 3 and 4 again with S.k_fixed = <k> (own run folder; the clustering and ' ...
                    'stability of this run are reused)'], S.k_alternatives, best, k_best, evalCrit.optClu, ...
                    St.stability(evalCrit.indOptClu), mat2str(alternatives), ...
                    mat2str(St.stability(ismember(St.K, alternatives))', 2));
            end
            if best < stable
                analysed = 'it is analysed';
                if ~isempty(S.k_fixed), analysed = sprintf('k = %d analysed (S.k_fixed)', S.k_fixed); end
                warning('stage3:unstable', ['No stable states: the best agreement between halves of the recordings ' ...
                    'is ARI %.2f (k = %d; %s); the states may not be reproducible. Read the state-free ' ...
                    'features first'], best, k_best, analysed);
            end
        end
        if ~isempty(S.k_fixed) && ~strcmp(S.k_selection, 'stability')
            evalCrit.indOptClu = find(cfg.NCs == S.k_fixed, 1);    % S.k_fixed overrides the criteria too
            evalCrit.optClu = S.k_fixed;  evalCrit.optNumClu = S.k_fixed;
        end
        indNbClu = evalCrit.indOptClu;
        maps = Res.A_all{indNbClu, 1};
        rule = S.k_selection;
        if ~isempty(beats), rule = 'null_excess'; end   % S.k_rule
        if ~isempty(beats) && ~above, rule = 'null_excess, none above the nulls: tolerance'; end
        if ~isempty(S.k_fixed), rule = 'S.k_fixed'; end
        fprintf('Chosen k = %d (%s; median vote %d, meta-criterion %d; votes %s; %.0f s)\n', cfg.NCs(indNbClu), ...
            rule, evalCrit.optClu_vote, evalCrit.optClu_meta, mat2str(evalCrit.votes), toc(t0));
        disp(evalCrit.table(:, {'K', 'K_with_members', 'IQM', 'IQR', 'MetaCrit'}));

        L_opt = Res.L_all{indNbClu, 1};
        Z_opt = Res.Z_all{indNbClu, 1};
        if ~fit.all                                     % every window labelled with the maps (as the
            [L_opt, Z_opt] = label_windows(maps, X, method);   % backfitting), the fitted ones too
        end
        % states numbered by coverage, the largest first, so that state 1 is
        % the same state whatever the clustering's starts; empty states last
        cover = accumarray(L_opt(:), 1, [size(maps, 2), 1]);
        [~, state_order] = sort(cover, 'descend');
        [~, new_number] = sort(state_order);
        maps = maps(:, state_order);
        L_opt = reshape(new_number(L_opt), size(L_opt));
        Z_opt = Z_opt(state_order, :);
        anticorrelated = NaN;
        anticorrelated_state = nan(1, size(maps, 2));
        if strcmp(method.polarity, 'ignore')
            % sign convention: each map is turned so that it correlates
            % positively with its own windows (modkmeans maps have an arbitrary sign)
            for i = 1:size(maps, 2)
                if any(maps(:, i)) && sum(maps(:, i)' * X(:, L_opt == i)) < 0
                    maps(:, i) = -maps(:, i);
                end
            end
            % share of windows assigned to a state they are anti-correlated with
            % (allowed by a method that ignores polarity)
            [anticorrelated, anticorrelated_state] = anticorrelated_windows(maps, X, L_opt);   % overall, per state
            per_state = strjoin(compose('%.1f%%', 100 * anticorrelated_state), ', ');
            fprintf('Windows anti-correlated with their state: %.1f%% (states 1-%d: %s)\n', 100 * anticorrelated, ...
                size(maps, 2), per_state);
            if anticorrelated > 0.05 || any(anticorrelated_state > 0.05)
                warning('states:anticorrelated', ['%.1f%% of the windows (states 1-%d: %s) are anti-correlated ' ...
                    'with their state: S.clustering = ''%s'' ignores the sign of a pattern, so a state of ' ...
                    'S.state_conn = ''%s'' holds patterns and their opposites (''kmeans_correlation'' keeps ' ...
                    'the sign)'], 100 * anticorrelated, size(maps, 2), per_state, char(S.clustering), S.state_conn);
            end
        end
        %% 3b. Are the states more than chance? Phase-randomised surrogates (S.null_test)
        null_test = table();
        if S.null_test.n_surrogates > 0
            K = cfg.NCs(indNbClu);
            null_cache = fullfile(path_to_save, ['null_test_' tag '.mat']);
            null_key = {key, S.null_test, K, file_fingerprint({which('state_null_test'), which('phase_randomise')})};
            % as the other caches: also one of another run folder of these
            % results with the same key (same clustering, test and code)
            null_test = load_cached(null_cache, 'null_test', 'null_key', {null_key});
            if ~isempty(null_test), fprintf('Surrogate test: cached result reused\n'); end
            if isempty(null_test)
                fprintf('Surrogate test: %d phase-randomised datasets, %d states, %d restarts\n', ...
                    S.null_test.n_surrogates, K, S.null_test.reps);
                t0 = tic;
                rng_before = rng;                    % it seeds each clustering: the generator restored after,
                restore = onCleanup(@() rng(rng_before));   % also when it stops with an error
                if fit.all
                    null_test = state_null_test(S, method, cfg, K, X, subs, inv{iv}, bands{b});
                else                                 % the same windows of every surrogate recording
                    null_test = state_null_test(S, method, cfg, K, Xf, subs, inv{iv}, bands{b}, fit.index);
                end
                clear restore
                fprintf('Surrogate test: %.0f s\n', toc(t0));
                save_vars(null_cache, {'null_test', 'null_key'}, {null_test, null_key});
            end
            writetable(null_test, fullfile(path_to_save, ['null_test_' tag '.csv']));
            disp(null_test(:, {'criterion', 'role', 'real', 'surrogate_mean', 'surrogate_sd', 'z', 'p', 'excess', 'relative_excess'}));
        end
        %% 3c. Clusters, or a continuum that the clustering divides? (S.continuum_test)
        if S.continuum_test.n_null > 0
            K = cfg.NCs(indNbClu);
            if isempty(continuum)                       % (done at every k for S.k_rule = 'null_excess')
                continuum = continuum_cached(S, method, cfg, Wfit, fit_trials, subs_group, K, key, path_to_save, tag);
            else                                        % the bimodality of the k chosen
                continuum = continuum(continuum.measure ~= "bimodality" | continuum.k == K, :);
            end
            writetable(continuum, fullfile(path_to_save, ['continuum_test_' tag '.csv']));
            disp(continuum(continuum.k == K, :));
            g = continuum(continuum.k == K & continuum.measure == "gain", :);
            if any(g.real <= g.null_max)    % not above every null (p > 1/(n_null + 1); with fewer
                                            % than 19 nulls p cannot reach 0.05, so p is not the rule)
                warning('stage3:continuum', ['The windows form a continuum, not clusters: at k = %d the states ' ...
                    'explain no more than in datasets without clusters that keep every edge''s distribution ' ...
                    'and the edges'' dependence (gain %s against nulls up to %s; %s nulls). The states are then ' ...
                    'a partition of one cloud of windows: coverage is a position along it, durations and ' ...
                    'transitions follow from coverage and the window overlap; read the state-free features ' ...
                    '(stage 4, S.state_free) first'], K, mat2str(g.real', 3), mat2str(g.null_max', 3), ...
                    strjoin(cellstr(g.null), ', '));
            end
        end
        results = struct();
        for i = 1:size(maps, 2)
            tmp = zeros(nb_rois, nb_rois);
            tmp(index) = maps(:, i);
            results.maps(:, :, i) = tmp + tmp';
        end
        % keep the states that have members (empty states have null maps;
        % a state left without windows by the final relabelling too)
        isNonZeroColumn = any(maps, 1) & accumarray(L_opt(:), 1, [size(maps, 2), 1])' > 0;
        kept_clust = maps(:, isNonZeroColumn);
        kept_idx = find(isNonZeroColumn);
        cCAT = size(kept_clust, 2);
        for i = 1:cCAT
            tmp = zeros(nb_rois, nb_rois);
            tmp(index) = kept_clust(:, i);
            results.kept_maps(:, :, i) = tmp + tmp';
            % mean connectivity of the windows of the state, for display (not used to classify)
            tmp = zeros(nb_rois, nb_rois);
            tmp(index) = mean(cmat_all(L_opt == kept_idx(i), :), 1);
            results.mean_wpli_maps(:, :, i) = tmp + tmp';   % the mean of S.state_conn (any measure; the
                                                            % name is kept for the readers of results)
        end
        results.labels = L_opt;
        results.activations = Z_opt(isNonZeroColumn, :);
        results.state_order = state_order;            % state i = state state_order(i) of results.Res
        results.Res = rmfield(Res, 'Z_all');
        results.evalCrit = evalCrit;
        results.time = (cmat_time - 1) * deltat(end);
        results.deltat = deltat;
        results.band_hz = band_hz;                    % per recording (anchored bands differ)
        results.iaf = iaf_hz;
        results.subjects = subs;
        results.ids = subs_id;
        results.groups = S.groups(subs_group);
        results.sub_trials = sub_trials;
        results.pieces = pieces;
        results.roi_labels = roi_labels;
        results.anticorrelated_windows = anticorrelated;
        results.anticorrelated_by_state = anticorrelated_state;   % share in each state (NaN: no windows)
        results.clustering = method.name;
        results.null_test = null_test;
        results.continuum_test = continuum;
        results.seed = S.seed;
        if ~fit.all                                   % the windows of the clustering (results.Res: its
            results.fit_windows = struct('setting', S.fit_windows, 'per_recording', fit.per_recording, ...
                'windows', find(fit.selected));       % labels are those of these windows only)
        end
        % fingerprint of this run, stored with every output of the tag;
        % stage 4 checks that all the files it reads carry the same;
        % the field name 'stage2' is fixed, so that run IDs stay the same
        run_id = hash_text(jsonencode(struct('key', key, 'k', cfg.NCs(indNbClu), 'stage2', states_settings(S))));
        results.run_id = run_id;
        stage1 = struct('subjects', {subs}, 'keys', {stage1_keys});   % the stage 1 outputs of the states (stage 4 checks them)
        % the checks in one row (stability, surrogates, continuum, k at the
        % largest of S.NCs, states that follow the recordings), copied by
        % stage 4 into its tables for the families of the states
        results.checks = state_checks(S, results, cfg.NCs, rule, tag);
        save_vars(fullfile(path_to_save, ['CAT_IC_dyn_' tag '.mat']), {'results', 'run_id', 'states', 'stage1'}, ...
            {results, run_id, states, stage1});
        writetable(evalCrit.table, fullfile(path_to_save, ['k_criteria_' tag '.csv']));
        writetable(results.checks, fullfile(path_to_save, ['states_checks_' tag '.csv']));
        if results.checks.failed ~= ""
            fprintf('Checks of the states failed: %s (states_checks_%s.csv)\n', results.checks.failed, tag);
        end

        %% 4. Thresholded state networks for plotting (strongest 0.5% of edges)
        NCs = size(results.kept_maps, 3);
        for i = 1:NCs
            temp_mat = threshold_FCmat(squeeze(results.kept_maps(:, :, i)), 0.995, 'thresh_conn');
            temp_mat(isnan(temp_mat)) = 0;
            thresholded_mat = double(logical(temp_mat));
            degrees = degrees_und(thresholded_mat);
            writematrix(thresholded_mat, fullfile(path_to_save, sprintf('IC_net_%s_%d.xlsx', tag, i)));
            writematrix(degrees(:), fullfile(path_to_save, sprintf('IC_net_%s_%d_degree.xlsx', tag, i)));
        end

        %% 5. Energy and entropy of the state activations (optional, S.energy_entropy)
        if S.energy_entropy
            stop = cumsum(sub_trials);
            start = stop - sub_trials + 1;
            [energy, entropy, R] = normalized_energy_entropy(results.activations, nb_subs, start, stop, S.signal_entropy_dir);
            signal_names = {'signalAll'};
            signal_values = {struct('energy', energy, 'entropy', entropy, 'R', R, 'subjects', {subs}, 'ids', subs_id)};
            for g = 1:nb_groups
                in = subs_group == g;
                sg = struct('energy', energy(:, in), 'entropy', entropy(:, in), 'subjects', {subs(in)}, 'ids', subs_id(in));
                sg.R = struct('rho', NaN, 'p', NaN);
                if cCAT > 2
                    [sg.R.rho, sg.R.p] = corr(log10(mean(sg.energy, 2, 'omitnan')), mean(sg.entropy, 2, 'omitnan'), 'rows', 'complete');
                end
                signal_names{end + 1} = ['signal' upper(S.group_files{g}(1)) S.group_files{g}(2:end)]; %#ok<AGROW> signalCtrl, signalPsych
                signal_values{end + 1} = sg; %#ok<AGROW>
            end
            save_vars(fullfile(path_to_save, ['signal_energy_entropy_' tag '.mat']), [signal_names, {'run_id'}], [signal_values, {run_id}]);
        end

        %% 6. Backfitting, per group, with the similarity of the clustering
        states_maps_all = results.kept_maps;
        cfg_algo = [];
        cfg_algo.cCAT = cCAT;
        cfg_algo.states_maps_all = states_maps_all;
        cfg_algo.conn = co;
        cfg_algo.method = method;                         % the similarity of the clustering
        G = struct();
        groups_present = find(arrayfun(@(g) any(subs_group == g), 1:nb_groups));
        for g = groups_present
            in = subs_group == g;
            gf = S.group_files{g};
            G(g).subjects = subs(in);
            G(g).ids = subs_id(in);
            G(g).files = cmat_list(in);
            G(g).pieces = pieces(in);
            G(g).deltat = deltat(in);
            [G(g).corr_tw, G(g).max_tw, G(g).ind_tw, G(g).cmat_all] = do_backfitting(cfg_algo, cmat_list(in), nnz(in));
            save_vars(fullfile(path_to_save, ['backfitting_' gf '_' tag '.mat']), ...
                {['corr_tw_' gf], ['max_tw_' gf], ['ind_tw_' gf], 'subjects', 'ids', 'run_id'}, ...
                {G(g).corr_tw, G(g).max_tw, G(g).ind_tw, G(g).subjects, G(g).ids, run_id});
        end

        %% 7. Smoothing: segments of up to minTime windows rejected
        cfg_algo_poulsen = [];
        cfg_algo_poulsen.minTime = S.minTime;
        if ~isempty(S.minTime_s)                          % band-independent threshold
            cfg_algo_poulsen.minTime = round(S.minTime_s / median(deltat));   % 0 s: no smoothing
            if S.minTime_s > 0, cfg_algo_poulsen.minTime = max(1, cfg_algo_poulsen.minTime); end
        end
        if strcmpi(S.state_conn, 'dwpli')                 % dwPLI's windows (60 cycles): its own
            cfg_algo_poulsen.minTime = 0;                 % threshold, none by default (S.minTime_dwpli)
            if isfield(S, 'minTime_dwpli'), cfg_algo_poulsen.minTime = S.minTime_dwpli; end
        end
        cfg_algo_poulsen.method = method;
        for g = groups_present
            gf = S.group_files{g};
            cfg_algo_poulsen.pieces = G(g).pieces;
            G(g).smoothed = MicroSmoothConn(G(g).cmat_all, states_maps_all, 'reject segments', cfg_algo_poulsen, numel(G(g).subjects));
            save_vars(fullfile(path_to_save_smoothing, ['backfitting_' gf '_' tag '.mat']), ...
                {['corr_tw_' gf], ['max_tw_' gf], ['ind_tw_' gf], ['poulsen_temporal_smoothedLabels_' gf], ...
                'cfg_algo_poulsen', 'subjects', 'ids', 'run_id'}, ...
                {G(g).corr_tw, G(g).max_tw, G(g).ind_tw, G(g).smoothed, cfg_algo_poulsen, G(g).subjects, G(g).ids, run_id});
        end

        %% 7b. State matrices pooled over all the samples of each state's windows (S.state_matrix)
        if strcmp(S.state_matrix, 'pooled')
            t0 = tic;
            tag_ma = [file_tag(S.montages{1}) '_' file_tag(S.atlases{1})];
            for g = groups_present
                ns_g = numel(G(g).subjects);
                sc = fullfile(S.results, 'Connectivity', 'Scouts time-series', G(g).subjects, ...
                    ['Scouts_' inv{iv} '_' tag_ma '.mat']);
                miss = ~cellfun(@isfile, sc);
                if any(miss)
                    error('states:state_matrix', ['S.state_matrix = ''pooled'': no region time series for %d ' ...
                        'recording(s) (%s ...); stage 1 saves them with S.save_scouts = true'], nnz(miss), ...
                        strjoin(G(g).subjects(find(miss, 3)), ', '));
                end
                files = G(g).files;  raw = G(g).ind_tw;  sm = G(g).smoothed;
                Pg = cell(1, ns_g);  chk = zeros(1, ns_g);
                nwk = 0;
                if S.parallel && parallel_available() && ns_g > 8, nwk = S.max_workers; end
                parfor (s = 1:ns_g, nwk)
                    [Pg{s}, chk(s)] = state_pooled_matrices(files{s}, sc{s}, [raw{s}(:), sm{s}(:)], cCAT, S, co);
                end
                G(g).pooled = Pg;
                fprintf(['State matrices pooled over each state''s windows, %s: %d recordings (first window ' ...
                    'against stage 1: largest difference %.1g)\n'], S.group_files{g}, ns_g, max(chk));
            end
            fprintf('Pooled state matrices: %.0f s\n', toc(t0));
        end

        %% 8. Features from raw and smoothed labels
        cfg_ms = [];
        cfg_ms.cCAT = cCAT;
        cfg_ms.ind_0s = 1;                                % resting state: no onset
        cfg_ms.polarity = strcmp(method.polarity, 'signed');
        cfg_ms.method = method;                          % the similarity of the explained variance
        cfg_ms.seed = S.seed;
        do_language = ~isempty(S.language_file) && isfile(S.language_file);
        if do_language
            cfg_ms.language_file = S.language_file;
            try                                   % the spreadsheet must name every region of the atlas
                extract_language_GT_metrics(struct('cCAT', 1, 'language_file', S.language_file), {1}, ...
                    zeros(nb_rois), {zeros(nb_rois)}, 1, roi_labels);
            catch err
                warning('Language features skipped: %s', err.message);
                do_language = false;
            end
        end
        % graph metrics of every window, computed once per subject (shared by both label sets)
        t0 = tic;
        for g = groups_present
            G(g).gt = cell(1, numel(G(g).subjects));
            for s = 1:numel(G(g).subjects)
                G(g).gt{s} = gt_window_metrics(G(g).cmat_all{s});
            end
        end
        fprintf('Graph metrics of every window: %.0f s\n', toc(t0));
        % the sequence features use the same number of windows of every recording (S.sequence_windows):
        % their entropies and G statistics depend on the length of the sequence
        seq_n = [];
        if S.sequence_features
            nwin = arrayfun(@(g) cellfun(@numel, G(g).ind_tw(:)'), groups_present, 'UniformOutput', false);
            nwin = [nwin{:}];
            if isnumeric(S.sequence_windows)
                seq_n = S.sequence_windows;
            elseif strcmp(S.sequence_windows, 'shortest')
                seq_n = min(nwin);
            end
            if isempty(seq_n)
                fprintf('Sequence features: every window of each recording (%d-%d windows)\n', min(nwin), max(nwin));
            else
                fprintf('Sequence features: the first %d windows of every recording (%d-%d windows, median %g)\n', ...
                    seq_n, min(nwin), max(nwin), median(nwin));
                if seq_n < 0.8 * median(nwin)
                    warning('states:sequence_windows', ['Sequence features: every recording cut to %d windows, ' ...
                        'less than 80%% of the median recording (%g windows; S.sequence_windows)'], seq_n, median(nwin));
                end
            end
        end
        label_sets = {path_to_save, 'ind_tw', '', 'raw'; path_to_save_smoothing, 'smoothed', 'poulsen_temporal_smoothed_', 'smoothed'};
        for k = 1:size(label_sets, 1)
            [folder, labels_field, prefix, labels_name] = label_sets{k, :};
            for g = groups_present
                gf = S.group_files{g};
                lab = G(g).(labels_field);
                n = numel(G(g).subjects);
                cfg_g = cfg_ms;
                cfg_g.deltat = G(g).deltat;
                cfg_g.pieces = G(g).pieces;
                cfg_g.window_metrics = G(g).gt;
                cfg_g.state_maps = states_maps_all;
                if isfield(G, 'pooled') && ~isempty(G(g).pooled)   % S.state_matrix = 'pooled'
                    cfg_g.pooled = cellfun(@(P) P(:, :, :, k), G(g).pooled, 'UniformOutput', false);
                end
                microparams = extract_microstates(cfg_g, G(g).corr_tw, lab, G(g).cmat_all, n);
                microfeatures = extract_microfeatures(cfg_g, lab, states_maps_all, G(g).cmat_all, n);
                GT = extract_GT_metrics(cfg_g, lab, states_maps_all, G(g).cmat_all, n);
                feats = {microparams, 'microparam', 'microparams'; microfeatures, 'microfeatures', 'microfeatures'; ...
                         GT, 'GT_metrics', 'GT'};
                if do_language
                    language_GT = extract_language_GT_metrics(cfg_g, lab, states_maps_all, G(g).cmat_all, n, roi_labels);
                    feats(end + 1, :) = {language_GT, 'language_GT_metrics', 'language_GT'}; %#ok<AGROW>
                end
                if S.sequence_features                    % Markov and information features
                    cfg_g.ids = G(g).ids;
                    cfg_g.n_windows = seq_n;
                    cfg_g.n_surr = S.sequence_surrogates;
                    cfg_g.min_run = 1;                    % the shortest run: smoothed labels have none
                    if strcmp(labels_name, 'smoothed')    % of up to minTime windows
                        cfg_g.min_run = cfg_algo_poulsen.minTime + 1;
                    end
                    [seqf, note] = extract_sequence_features(cfg_g, lab, n);
                    feats(end + 1, :) = {seqf, 'sequence_features', 'sequencefeatures'}; %#ok<AGROW>
                    if ~isempty(note), fprintf('Sequence features, %s labels, %s: %s\n', labels_name, gf, note); end
                end
                for f = 1:size(feats, 1)
                    V = feats{f, 1};
                    V.subjects = G(g).subjects;
                    V.ids = G(g).ids;
                    V.run_id = run_id;
                    save_vars(fullfile(folder, sprintf('%s_%s_%s.mat', feats{f, 2}, gf, tag)), ...
                        {[prefix feats{f, 3} '_' gf]}, {V});
                end
            end
        end
        clear G cmat_all X Res results
        ran(end + 1) = struct('tag', tag, 'subjects', {subs}, 'ids', {subs_id}, 'groups', {S.groups(subs_group)}, ...
            'stage1', {stage1_keys}); %#ok<AGROW>
        provenance.tags = ran;                       % the tags finished so far
        save_vars(fullfile(bns_run_dir(S), 'provenance_stage3.mat'), {'provenance'}, {provenance});   % atomic
        fprintf('Stage 3 %s finished: %s\n', tag, bns_run_dir(S));
    end
end
% the recordings of every band and inverse (tags; a recording can lack a
% band: stage1_outputs); subjects, ids and groups: those of the last tag,
% as earlier versions stored them (docs/outputs.md)
provenance = struct('stage', 3, 'date', char(datetime('now')), 'settings', S, 'states', states, ...
    'tags', ran, 'subjects', {subs}, 'ids', subs_id, 'groups', {S.groups(subs_group)}, 'complete', true);
save_vars(fullfile(bns_run_dir(S), 'provenance_stage3.mat'), {'provenance'}, {provenance});   % atomic
diary off
end

function guard_states(S)
% a run folder named by S.run_name holds the states of the settings in its
% provenance file: other settings of the states stop the run before any
% output is deleted (guard_outputs), unless S.replace_outputs. Folders
% named by the settings (no S.run_name) differ when the settings do. A run
% that stopped before finishing the states of any band (provenance tags
% empty) left none to keep
if ~isfield(S, 'run_name') || isempty(S.run_name), return; end
f = fullfile(bns_run_dir(S), 'provenance_stage3.mat');
if ~isfile(f), return; end                         % (written when a run starts: also that of a run
w = load(f, 'provenance');                         % that stopped early, complete = false)
if isfield(w.provenance, 'states'), old = w.provenance.states; else, old = states_settings(w.provenance.settings); end
where = bns_run_dir(S);
if isfield(w.provenance, 'complete') && ~w.provenance.complete
    if ~isfield(w.provenance, 'tags') || isempty(w.provenance.tags), return; end   % no states finished:
    where = sprintf('%s (states of a run that did not finish)', where);          % nothing to keep
end
guard_outputs(S, where, old, states_settings(S), ['Leave S.run_name empty (each setting of the ' ...
    'states then has a folder of its own) or choose another S.run_name.']);
end

function clear_outputs(folders, tag, keep, longer)
% delete every file of FOLDERS named *_<tag>.* or *_<tag>_* except KEEP and
% the files of LONGER, the tags of measures whose name continues this one
% (aec: aec_orth, aec_symorth; plv: plv_symorth), which share the pattern
for k = 1:numel(folders)
    d = [dir(fullfile(folders{k}, ['*_' tag '.*'])); dir(fullfile(folders{k}, ['*_' tag '_*']))];
    for f = d(~[d.isdir])'
        other = any(cellfun(@(t) ~isempty(regexp(f.name, ['_' regexptranslate('escape', t) '(\.|_)'], 'once')), longer));
        if ~ismember(f.name, keep) && ~other, delete(fullfile(f.folder, f.name)); end
    end
end
end

function memory_check(S, n_windows, n_edges, subs, inv)
% warning when stage 3 may not fit in memory (stage3_memory: the clustering,
% about 4 doubles per window and edge; the surrogate test, about 6 and the
% region signals of every recording; the continuum test's copula). Large
% atlases (Destrieux, Schaefer 400, ...) at many recordings exceed it: fewer
% regions, or chunks of recordings
M = stage3_memory(S, n_windows, n_edges, subs, inv);
avail = available_memory();
step = 'the clustering';
if M.surrogate > M.clustering
    step = sprintf('the surrogate test, %.1f GB of it the region signals; %.1f GB without it', ...
        M.signals / 2^30, (M.clustering + M.continuum) / 2^30);
end
fprintf('Stage 3: %d recordings, %d windows x %d edges: about %.1f GB of working memory at the most (%s) (%.1f GB free)\n', ...
    numel(subs), n_windows, n_edges, M.need / 2^30, step, avail / 2^30);
if M.need > 0.8 * avail
    less = '';
    if M.surrogate > M.clustering
        less = sprintf(', S.null_test.n_surrogates = 0 (about %.1f GB without the surrogate test)', ...
            (M.clustering + M.continuum) / 2^30);
    end
    warning('stage3:memory', ['Stage 3 needs about %.1f GB for %d windows x %d edges, more than the %.1f GB ' ...
        'free: it may fail or swap. Fewer regions (a coarser atlas), fewer recordings per run%s, or ' ...
        'S.continuum_test.n_null = 0 (its copula is edges x edges) reduce it'], M.need / 2^30, n_windows, ...
        n_edges, avail / 2^30, less);
end
end

function [V, key] = load_cached(file, var, key_var, keys)
% variable VAR of the cache FILE if its KEY_VAR is one of KEYS (a key, or
% the keys accepted, as clustering_cache_keys gives them); otherwise of a
% cache of the same name in another run folder of the same BNS analysis
% folder with such a key (the key names everything the result depends on);
% [] if none. key: the key of the cache read (KEYS{1} if none). A cache
% that cannot be read (truncated by a crash of an earlier version, which
% saved in place) is skipped with a warning and computed again
if ~iscell(keys), keys = {keys}; end
key = keys{1};
[results_dir, name, ext] = fileparts(file);
others = dir(fullfile(fileparts(fileparts(results_dir)), '*', 'Results', [name ext]));
candidates = [{file}, setdiff(fullfile({others.folder}, {others.name}), {file}, 'stable')];
V = [];
for c = candidates
    if ~isfile(c{1}), continue, end
    try
        K = load(c{1}, key_var);
        if isfield(K, key_var) && any(cellfun(@(k) isequal(K.(key_var), k), keys))
            C = load(c{1}, var);
            V = C.(var);
            key = K.(key_var);
            if ~strcmp(c{1}, file), fprintf('(from %s)\n', fileparts(fileparts(c{1}))); end
            return
        end
    catch err
        V = [];
        warning('stage3:cache', 'Cache %s cannot be read (%s): not used', c{1}, err.message);
    end
end
end

function check_path_length(S, path_to_save, path_to_save_smoothing, inv, bands, measure)
% stop before any clustering when the longest file stage 3 writes would
% have a path of more than 259 characters, which Windows does not allow
% (MATLAB then reports the MAT-file as corrupt)
inv = inv(:);  bands = bands(:);  gf = S.group_files(:);
[b, v] = ndgrid(1:numel(bands), 1:numel(inv));
tags = strcat(inv(v(:)), '_', bands(b(:)), '_', measure);
[t, g] = ndgrid(1:numel(tags), 1:numel(gf));
files = [fullfile(path_to_save_smoothing, strcat('sequence_features_', gf(g(:)), '_', tags(t(:)), '.mat')); ...
    fullfile(path_to_save, strcat('signal_energy_entropy_', tags, '.mat'))];
[n, i] = max(cellfun(@numel, files));
if n > 259
    [~, run] = fileparts(fileparts(path_to_save));
    error('stage3:path', ['On Windows a path holds at most 259 characters; stage 3 would write %s (%d ' ...
        'characters). Shorten the run''s folder with S.run_name (now %s), or move the results (S.results, ' ...
        'with what stage 1 wrote there) to a folder with a shorter path'], files{i}, n, run);
end
end

function save_vars(file, names, values)
% save VALUES under the fixed variable NAMES, to a temporary file of the
% same folder renamed when complete: an interrupted save (Ctrl-C, a crash,
% a full disk) leaves no truncated file under the name read later. The
% temporary file has the same name ending .tmp: no longer than the file
% itself, for Windows' limit on the length of a path
for i = 1:numel(names), V.(names{i}) = values{i}; end
[folder, name] = fileparts(file);
tmp = fullfile(folder, [name '.tmp']);
c = onCleanup(@() delete_partial(tmp));
save(tmp, '-struct', 'V', '-v7.3');
movefile(tmp, file, 'f');
end

function delete_partial(tmp)
if isfile(tmp), delete(tmp); end
end

function s = where_run(S, method)
% where the clusterings run: parallel workers (one per number of states), or
% this MATLAB alone, whose matrix products use every core it gets (a busy
% machine gives it fewer; S.max_workers does not shorten the step)
if S.parallel && method.parallel
    s = 'one number of states per parallel worker';
else
    s = 'in this MATLAB (its matrix products on every core; no parallel workers for this method and engine)';
end
end

function [L, Z] = label_windows(maps, X, method)
% every window's state (the largest similarity to the maps, as the
% backfitting and the clustering's own labels) and its fit to every map
% with its sign (the activations: A' X for modkmeans, the correlations for
% kmeans_correlation), K x windows
m = method;
m.polarity = 'signed';
Z = state_similarity(maps, X, m);
Sim = Z;
if strcmp(method.polarity, 'ignore'), Sim = abs(Z); end
[~, L] = max(Sim, [], 1);
end

function continuum = continuum_cached(S, method, cfg, W, trials, groups, K, key, folder, tag)
% the continuum test (continuum_test) of the windows W, or its result cached
% with the same clustering (key), settings, K ([]: every k, S.k_rule =
% 'null_excess') and code, as the other caches: also one of another run
% folder of these results (load_cached)
cont_cache = fullfile(folder, ['continuum_test_' tag '.mat']);
cont_key = hash_text(jsonencode(struct('key', key, 'test', S.continuum_test, 'K', K, ...
    'code', file_fingerprint({which('continuum_test')}), 'groups', groups(:)')));
continuum = load_cached(cont_cache, 'continuum', 'cont_key', cont_key);
if ~isempty(continuum), fprintf('Continuum test: cached result reused\n'); end
if isempty(continuum)
    continuum = continuum_test(S, method, cfg, W, trials, groups, K);
    save_vars(cont_cache, {'continuum', 'cont_key'}, {continuum, cont_key});
end
end

function [beats, null_max, real] = beats_nulls(T, NCs)
% for each k of NCs: the continuum test's split-half stability of the real
% windows, the largest of its nulls' (every kind), and whether the real one
% exceeds the largest of every kind of null
beats = false(1, numel(NCs));  null_max = nan(1, numel(NCs));  real = nan(1, numel(NCs));
for i = 1:numel(NCs)
    r = T(T.measure == "stability" & T.k == NCs(i), :);
    if isempty(r), continue; end
    real(i) = r.real(1);
    null_max(i) = max(r.null_max);
    beats(i) = all(r.real > r.null_max);
end
end
