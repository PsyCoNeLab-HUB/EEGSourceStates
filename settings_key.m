function [key, input_key, accepted, settings] = settings_key(S, file, inv, band, part)
%SETTINGS_KEY Fingerprints of the stage 1 settings and of one input recording.
%   [key, input_key] = settings_key(S, file)
%   [key, input_key] = settings_key(S, file, inv, band)
%   [key, input_key, accepted, settings] = settings_key(...)
%   key        changes when anything that shapes stage 1 changes: its
%              settings, its code (code_fingerprint 'stage1', with the
%              FieldTrip and Brainstorm versions) and the built-in inputs it
%              reads (the cap, leadfield, cortex and atlas files of inputs/,
%              by content). With inv and band, the key of that output only:
%              other bands and inverse methods of S do not enter it (adding
%              or removing a band does not make the other bands' outputs stale)
%              Settings that shape nothing are left out: S.srate (a check
%              of the files' rate), the parameters of the inverse methods
%              not computed for the output (eloreta_lambda, lcmv_lambda,
%              wmne; keys with them are accepted), S.filter_span unless the filter is the
%              'window' rule, and in a static-only run without the window
%              mean the settings of the windows (window_overlap, aec_window,
%              aec_step; window_cycles and window_length too unless the
%              'window' filter rule reads them). A cap or atlas given as a
%              file enters by its name and content, not by its folder: a
%              project moved to another folder or computer keeps its keys
%   accepted   key and the keys the same settings have with other stage 1
%              code listed in "1- EEG source connectivity/equivalent_code.txt"
%              as computing the same outputs as the current code (a change
%              that only adds a measure, for instance), and with the
%              fingerprints of FieldTrip's and Brainstorm's files alone (the
%              keys before 1.5.0) when their folders are the validated ones
%              (setup_toolboxes, code_fingerprint): outputs with any of
%              these keys are up to date; for a static-only run without
%              the window mean, also the keys of the same run with it
%              (S.static_matrices with 'window_mean': those outputs also
%              hold the whole-recording matrices); and the keys these
%              settings had before 1.4.0 (with S.srate, the folders of cap
%              and atlas files and the window settings, and the inputs/ files
%              found by name: their outputs are up to date)
%   settings   the settings part of key (a struct, without the code, the
%              toolboxes' files and the inputs, and without the window mean
%              of a static-only run, whose outputs hold everything a run
%              without it reads): stored with each output (info.settings),
%              so that a run with other settings is told which ones differ
%              and stops before replacing it (run_all, guard_outputs), while
%              newer code or toolboxes alone recompute it
%   Runs with dwPLI (computed by FieldTrip with epochs as trials, in
%   windows of 60 cycles by default: V.dwpli) or a symmetric
%   orthogonalisation (its rank rule: V.rank_rule) have keys of their own,
%   as have bands anchored on the IAF (windows, epochs and filter of the
%   band at IAF 10 Hz, the IAF from each piece's segments: V.anchored).
%   input_key  changes when the recording changes: its file and the files
%              next to it with the same name (EEGLAB .fdt, BrainVision .eeg
%              and .vmrk, ...), but not the sidecars and copies no reader
%              reads (.json and .tsv, such as a BIDS _eeg.json; .bak, .orig,
%              .old, .tmp and names ending in ~), and the data and marker
%              files a BrainVision header names under another name
%              (DataFile=, MarkerFile=), by content, so a copy on another computer
%              keeps its key ('' when file is ''); a recording that is a
%              folder (EGI .mff) by the files in it; with another head
%              (S.anatomy, get_anatomy) also that head's files: outputs
%              made with another head are not reused (nor, with a head
%              whose cortex normals are not of unit length, outputs of
%              earlier code listed as equivalent for unit normals only);
%              the shipped ICBM152 (also a fallback subject's) adds
%              nothing to the key
%   [...] = settings_key(S, file, inv, band, part): the key of a file that
%   run_pipeline stores next to the outputs, from the settings that shape
%   it only (with the code and the inputs, as above):
%     'iaf'     the individual alpha frequency (iaf_<cap>_<atlas>.mat): the
%               settings that read the recording and its channels, S.iaf
%               and restingIAF's files
%     'scouts'  the region time series (Scouts_<inv>_<cap>_<atlas>.mat):
%               those settings, the atlas, the inverse method (inv) and its
%               parameters, the orientation and the scout function
%   run_pipeline stores both with the outputs and recomputes a recording
%   whose stored keys differ, instead of reusing results made from another
%   file, with other settings or by other code; the states stop if the
%   recordings it combines were made differently.
if nargin < 5, part = ''; end
if nargin > 2 && ~isempty(inv), S.inv = {inv}; end
if nargin > 3 && ~isempty(band), S.bands = S.bands(strcmp({S.bands.name}, band)); end
switch part
    case {'iaf', 'scouts'}
        variants = {part_struct(S, part)};
        legacy = {};
    case ''
        % the fields of the bands in one order (name, fmin, fmax, then the
        % others alphabetically): the key does not depend on the order they
        % were written in; keys of the order given are accepted too (outputs
        % made by an earlier version)
        given = S;
        if isfield(S, 'bands'), S.bands = band_fields_ordered(S.bands); end
        [variants, legacy] = output_structs(S);
        if isfield(S, 'bands') && ~isequal(fieldnames(given.bands), fieldnames(S.bands))
            [v_given, l_given] = output_structs(given);
            variants = [variants, v_given];
            legacy = [legacy, l_given];
        end
    otherwise
        error('settings_key:part', 'Unknown part %s', part);
end
% the parameters of the inverse methods not computed (S.inv narrowed to the
% output's method) shape nothing: left out of the key, so that changing
% another method's parameter does not make the outputs stale; the keys
% with them (earlier code) are accepted too
[variants, with_all] = computed_inverse_only(variants);
variants = [variants, with_all];
[code_key, code, tbs] = code_fingerprint(S, 'stage1');
codes = [{code_key}, cellfun(@(e) hash_text([e tbs]), equivalent_code(S, code), 'UniformOutput', false)];
% outputs keyed with FieldTrip's and Brainstorm's files alone (before 1.5.0),
% when their folders are the validated ones (setup_toolboxes)
[~, ~, tbs2, code_files] = code_fingerprint(S, 'stage1');
if ~isempty(code_files)
    codes = [codes, {code_files}, cellfun(@(e) hash_text([e tbs2{2}]), equivalent_code(S, code), ...
        'UniformOutput', false)];
end
accepted = keys_of(variants, codes, builtin_inputs(S, false));
if ~isempty(legacy)
    accepted = unique([accepted, keys_of(legacy, codes, builtin_inputs(S, true))], 'stable');
end
key = accepted{1};
settings = settings_only(variants{1});
input_key = '';
if nargin > 1 && ~isempty(file) && (isfile(file) || isfolder(file))
    [folder, stem] = fileparts(file);
    d = dir(fullfile(folder, [stem '.*']));
    d = d(~[d.isdir]);
    names = sort({d.name});
    names = names(~not_read(names) | strcmpi(names, [stem ext_of(file)]));   % sidecars and copies left out
    files = cell(1, 0);
    if ~isempty(names), files = fullfile(folder, names); end
    g = brainvision_companions(file);              % a header's data and marker files of another name
    files = [files, g(~ismember(lower(g), lower(files)))];
    if isfolder(file)                              % a recording that is a folder (EGI .mff): its files
        c = dir(fullfile(file, '**', '*'));
        c = c(~[c.isdir]);
        files = [files, sort(fullfile({c.folder}, {c.name}))];
    end
    input_key = file_fingerprint(files);
    if isfile(file) && ~isempty(edf_discontinuous(file))   % EDF+D / BDF+D: stage 1 stops on them since 1.4.0,
        input_key = hash_text([input_key '|discontinuous']);   % so outputs made earlier are not up to date
    end
    if isfield(S, 'anatomy') && ~isempty(S.anatomy)
        A = get_anatomy(S, file);
        if ~isempty(A.key), input_key = hash_text([input_key '|anatomy:' A.key]); end
        if ~isempty(A.key) && ~unit_normals(A.cortex)   % normals of other lengths: earlier code
            input_key = hash_text([input_key '|normals:not_unit']);   % computed other outputs
        end                                          % (equivalent_code.txt), so none is reused
    end
end
end

function [out, earlier] = computed_inverse_only(variants)
% each variant without the parameters of the inverse methods it does not
% compute (its inv); earlier: the variants that had such parameters, as
% they were built before
p = {'eloreta', 'eloreta_lambda'; 'lcmv', 'lcmv_lambda'; 'wmne', 'wmne'};
out = variants;
earlier = cell(1, 0);
for i = 1:numel(variants)
    V = variants{i};
    if ~isfield(V, 'inv'), continue; end
    m = lower(cellstr(V.inv));
    for k = 1:size(p, 1)
        if ~ismember(p{k, 1}, m) && isfield(V, p{k, 2}), V = rmfield(V, p{k, 2}); end
    end
    if ~isequal(V, variants{i})
        out{i} = V;
        earlier{end + 1} = variants{i}; %#ok<AGROW>
    end
end
end

function tf = unit_normals(cortex)
% the cortex's normals are all of unit length (as Brainstorm's): the rows of
% equivalent_code.txt that hold for such normals apply
tf = true;
if ~isfile(cortex), return; end
w = whos('-file', cortex);
if ~ismember('VertNormals', {w.name}), return; end
C = load(cortex, 'VertNormals');
tf = all(abs(vecnorm(double(C.VertNormals), 2, 2) - 1) <= 1e-6);
end

function tf = not_read(names)
% the files next to a recording that no reader reads: sidecars (BIDS
% .json and .tsv) and copies (.bak, .orig, .old, .tmp, a name ending in ~)
tf = ~cellfun(@isempty, regexpi(names, '(\.(json|tsv|bak|orig|old|tmp)|~)$', 'once'));
end

function e = ext_of(file)
[~, ~, e] = fileparts(file);
end

function f = brainvision_companions(file)
% the data and marker files a BrainVision header names (DataFile=,
% MarkerFile=) that exist next to it
f = cell(1, 0);
[folder, ~, ext] = fileparts(file);
if ~isfile(file) || ~strcmpi(ext, '.vhdr'), return; end
tok = regexp(fileread(file), '(?mi)^\s*(?:DataFile|MarkerFile)\s*=\s*(.+?)\s*$', 'tokens');
for k = 1:numel(tok)
    g = fullfile(folder, tok{k}{1});
    if isfile(g), f{end + 1} = g; end %#ok<AGROW>
end
end

function accepted = keys_of(variants, codes, inputs)
% the hash of each variant with each code (the current one first)
accepted = cell(1, 0);
for iv = 1:numel(variants)
    for ic = 1:numel(codes)
        Vk = variants{iv};
        Vk.code = codes{ic};
        Vk.inputs = inputs;
        accepted{end + 1} = hash_text(jsonencode(Vk)); %#ok<AGROW>
    end
end
end

function B = band_fields_ordered(B)
% name, fmin and fmax first, then any other field alphabetically
if ~isstruct(B), return; end
f = fieldnames(B);
first = intersect({'name'; 'fmin'; 'fmax'}, f, 'stable');
B = orderfields(B, [first; sort(setdiff(f, first))]);
end

function [variants, legacy] = output_structs(S)
% the settings of a band output: the variants of this run (the window mean
% of a static-only run, below), and the same as built before 1.4.0
V = base_struct(S, false);
L = base_struct(S, true);
if ~isfield(S, 'filter_transition') || ~strcmpi(char(string(S.filter_transition)), 'window')
    V = rmfield(V, intersect(fieldnames(V), {'filter_span'}));   % read by the 'window' filter rule only
end
% a static-only run that asks for the window mean also computes and saves
% the windows' mean (S.dynamic always does): another key. Without it, the
% key has no window-mean part, and outputs made with the window mean are
% accepted too (they hold everything such a run reads)
% windows of single measures (S.measure_windows): only when some are given
% (otherwise they add nothing to the key) and windows are computed (the
% states, or the window mean)
mw = [];
if isfield(S, 'measure_windows') && isstruct(S.measure_windows) && ~isempty(fieldnames(S.measure_windows))
    mw = orderfields(S.measure_windows);
    for m = fieldnames(mw)'
        if isstruct(mw.(m{1})), mw.(m{1}) = orderfields(mw.(m{1})); end
    end
end
dynamic = ~isfield(S, 'dynamic') || S.dynamic;
if dynamic && ~isempty(mw), V.measure_windows = mw;  L.measure_windows = mw; end
variants = {V};
legacy = {L};
if ~dynamic
    Vw = V;  Vw.window_mean = true;
    Lw = L;  Lw.window_mean = true;
    if ~isempty(mw), Vw.measure_windows = mw;  Lw.measure_windows = mw; end
    if isfield(S, 'static_matrices') && any(strcmp(cellstr(S.static_matrices), 'window_mean'))   % asked for
        variants = {Vw};
        legacy = {Lw};
    else                                           % whole recording only: no windows, whose settings
        unused = {'window_overlap', 'aec_window', 'aec_step'};   % then shape nothing (but the 'window'
        if ~isfield(V, 'filter_span'), unused = [unused, {'window_cycles', 'window_length'}]; end   % filter rule's)
        variants = {rmfield(V, intersect(fieldnames(V), unused)), Vw};
        legacy = {L, Lw};
    end
end
end

function V = base_struct(S, legacy)
% the settings of the outputs; legacy: as built before 1.4.0 (with
% S.srate, and caps and atlases given as files by their path)
f = {'srate', 'resample', 'core_start', 'core_duration', 'edge_trim', 'filter_transition', 'filter_span', 'drop_flat_channels', ...
     'boundary_events', 'min_segment', 'montages', 'channel_subset', 'atlases', 'inv', ...
     'eloreta_lambda', 'lcmv_lambda', 'wmne', 'bands', 'window_cycles', 'window_length', ...
     'window_overlap', 'aec_window', 'aec_step', 'conn', 'orientation', 'dynamic', 'reliability_block'};
if ~legacy, f = setdiff(f, {'srate'}, 'stable'); end   % a check of the files' rate: shapes nothing
V = struct();
for i = 1:numel(f)
    if isfield(S, f{i}), V.(f{i}) = S.(f{i}); end
end
if ~legacy, V = file_names(V); end
% the scout function, unless it is the mean (the default adds nothing to
% the key)
if isfield(S, 'scout_function') && ~strcmp(S.scout_function, 'mean'), V.scout_function = S.scout_function; end
% LCMV's truncation (S.lcmv_kappa), only when set and LCMV is computed
% (otherwise it adds nothing to the key)
if isfield(S, 'lcmv_kappa') && ~isempty(S.lcmv_kappa) && isfield(S, 'inv') && ismember('lcmv', cellstr(S.inv))
    V.lcmv_kappa = S.lcmv_kappa;
end
% aec_orth's regression in each window, unless the default (over the
% recording) or aec_orth is not computed
if isfield(S, 'aec_orth_regression') && ~strcmp(S.aec_orth_regression, 'recording') && isfield(S, 'conn') && ...
        ismember('aec_orth', cellstr(S.conn))
    V.aec_orth_regression = S.aec_orth_regression;
end
% the events marking bad data, unless the default (as the scout function)
if isfield(S, 'bad_events') && ~isequal(S.bad_events, {'bad*'}), V.bad_events = S.bad_events; end
V = file_contents(V, S, {'montages', 'atlases'});
% dwPLI computed by FieldTrip with epochs as trials: its estimator, epochs
% and windows enter the key of every run with dwPLI; runs without dwPLI
% have no such part
if isfield(S, 'conn') && ismember('dwpli', cellstr(S.conn))
    V.dwpli = struct('estimator', 'fieldtrip_wpli_debiased_epochs', 'epoch_cycles', field_or(S, 'dwpli_epoch_cycles', 6), ...
        'epoch_length', field_or(S, 'dwpli_epoch_length', []), ...
        'windows', 'cycles60_or_10_epochs');   % default windows, epochs not lost to rounding
    if isfield(S, 'versions') && isfield(S.versions, 'fingerprints') && isfield(S.versions.fingerprints, 'fieldtrip_dwpli')
        V.dwpli.fieldtrip_files = S.versions.fingerprints.fieldtrip_dwpli;   % ft_connectivity_wpli, ft_specest_mtmfft, their helpers
    end
end
% the rank that decides the symmetric orthogonalisation (connectivity.
% signal_rank, MNE-Python's rule for 32-bit floats, bounded by the data
% rank, which does not count each channel's rounding: channel_rank): part
% of the key of runs with it
if isfield(S, 'conn') && any(ismember({'aec_symorth', 'plv_symorth'}, cellstr(S.conn)))
    V.rank_rule = 'mne_float32+channel_rounding';
end
if isfield(S, 'iaf')                               % bands anchored on the IAF: its settings too
    for b = 1:numel(S.bands)
        [~, ~, anchored] = band_edges(S.bands(b), 10, S.iaf);
        if anchored
            % windows, epochs and filter of the band at IAF 10 Hz
            % (cycles_centre), the IAF from each piece's segments
            % (resting_iaf_pieces), and restingIAF's files: part of the key
            % of anchored bands only (not of fixed bands)
            V = iaf_part(V, S);
            break
        end
    end
end
end

function V = part_struct(S, part)
% the settings of the IAF file or of the region time series (part)
f = {'resample', 'core_start', 'core_duration', 'edge_trim', 'drop_flat_channels', 'boundary_events', ...
     'min_segment', 'montages', 'channel_subset'};
if strcmp(part, 'scouts')
    f = [f, {'atlases', 'inv', 'eloreta_lambda', 'lcmv_lambda', 'wmne', 'orientation'}];
end
V = struct('part', part);
for i = 1:numel(f)
    if isfield(S, f{i}), V.(f{i}) = S.(f{i}); end
end
V = file_names(V);
if isfield(S, 'bad_events') && ~isequal(S.bad_events, {'bad*'}), V.bad_events = S.bad_events; end
if strcmp(part, 'scouts')
    if isfield(S, 'scout_function') && ~strcmp(S.scout_function, 'mean'), V.scout_function = S.scout_function; end
    if isfield(S, 'lcmv_kappa') && ~isempty(S.lcmv_kappa) && isfield(S, 'inv') && ismember('lcmv', cellstr(S.inv))
        V.lcmv_kappa = S.lcmv_kappa;
    end
    V = file_contents(V, S, {'montages', 'atlases'});
else
    V = file_contents(V, S, {'montages'});
    if isfield(S, 'iaf'), V = iaf_part(V, S); end
end
end

function V = iaf_part(V, S)
% S.iaf, the anchoring rule, restingIAF's files (fingerprints of
% toolbox_check, else its version) and the FieldTrip files of the IAF's
% checks (IRASA, specparam: fieldtrip_iaf of toolbox_manifest)
V.iaf = S.iaf;
V.anchored = 'iaf10_pieces';
if isfield(S, 'versions') && isfield(S.versions, 'fingerprints') && isfield(S.versions.fingerprints, 'restingiaf')
    V.restingiaf = S.versions.fingerprints.restingiaf;
elseif isfield(S, 'versions') && isfield(S.versions, 'restingiaf')
    V.restingiaf = S.versions.restingiaf;
end
if isfield(S, 'versions') && isfield(S.versions, 'fingerprints') && isfield(S.versions.fingerprints, 'fieldtrip_iaf')
    V.fieldtrip_iaf = S.versions.fingerprints.fieldtrip_iaf;
end
end

function V = file_names(V)
% caps and atlases given as files: by their name (with the extension),
% not their folder; their content enters by file_contents
for fld = {'montages', 'atlases'}
    if isfield(V, fld{1})
        c = cellstr(V.(fld{1}));
        for i = 1:numel(c)
            if isfile(c{i})
                [~, name, ext] = fileparts(c{i});
                c{i} = [name ext];
            end
        end
        V.(fld{1}) = c;
    end
end
end

function V = file_contents(V, S, fields)
% caps and atlases given as files: their content too
for fld = fields
    if isfield(S, fld{1})
        for c = cellstr(S.(fld{1}))
            if isfile(c{1})
                [~, name] = fileparts(c{1});
                V.([fld{1} '_files']).(matlab.lang.makeValidName(name)) = file_fingerprint(c(1));
            end
        end
    end
end
end

function h = builtin_inputs(S, legacy)
% the files of inputs/ that stage 1 reads, by content: the cortex, the
% scouts and the files of each cap and atlas named by the settings:
% channel_<cap>*.mat, ftLeadfield_<cap>*.mat and scout_<atlas>*.mat (the
% name followed by _ or .; for ASA_10-05_343 also its tangential gain, which
% wMNE's depth weights read), and, for a cap given as a file, the leadfield
% the run reads on the shipped head (cap_leadfield_file: named by the cap's
% content and orientation, with the results, or the earlier file of the
% cap's name in inputs/ while it fits; with wMNE along the normals also its
% three-orientation file). Not the head model that FieldTrip's route caches there
% (ftHeadmodel_*.mat, not shipped: computed when OpenMEEG's programs make
% a leadfield). legacy: the files whose name contains the cap's or atlas's
% name, as before 1.4.0 (the head model too), without the content-named
% leadfields of caps (made since)
in = fullfile(S.root, '1- EEG source connectivity', 'inputs');
d = dir(fullfile(in, '*.mat'));
names = {d.name};
use = ismember(names, {'tess_cortex_pial_low.mat', 'scout_Desikan-Killiany_68.mat'});
read = cell(1, 0);                                 % the leadfields of caps given as files, kept with the results
for c = [cellstr(S.montages), cellstr(S.atlases)]
    t = regexptranslate('escape', file_tag(c{1}));
    cap_file = isfile(c{1}) && any(strcmp(c{1}, cellstr(S.montages)));
    [~, stem] = fileparts(c{1});
    if legacy
        use = use | contains(names, file_tag(c{1}), 'IgnoreCase', true);
        if isfile(c{1})                            % its leadfield, named with makeValidName (so a name
            use = use | contains(names, ['ftLeadfield_' matlab.lang.makeValidName(stem) '_'], 'IgnoreCase', true);
        end                                        % with a space or a leading digit is found too)
    elseif cap_file                                % the cap's leadfield: the one file the run reads
        use = use | ~cellfun(@isempty, regexpi(names, ['^(channel|scout)_' t '[_.]'], 'once'));
        if isempty(which('cap_leadfield_file'))    % stage 1's folder, not yet on the path
            addpath(fullfile(S.root, '1- EEG source connectivity'));
        end
        f = cap_leadfield_file(c{1}, strcmp(field_or(S, 'orientation', 'normal'), 'free'), S);
        [~, n, e] = fileparts(f);
        if isempty(regexp(n, '_[0-9a-f]{10}_(normal|free)$', 'once'))   % an earlier file of inputs/:
            use = use | strcmpi(names, [n e]);     % in its place, as before
        elseif isfile(f)
            read{end + 1} = f; %#ok<AGROW>
        end
        if any(strcmp(cellstr(field_or(S, 'inv', {})), 'wmne')) && ~strcmp(field_or(S, 'orientation', 'normal'), 'free')
            f3 = cap_leadfield_file(c{1}, true, S);    % wMNE's depth weights: the cap's three orientations
            [~, n3, e3] = fileparts(f3);
            if isempty(regexp(n3, '_[0-9a-f]{10}_free$', 'once'))
                use = use | strcmpi(names, [n3 e3]);
            elseif isfile(f3)
                read{end + 1} = f3; %#ok<AGROW>
            end
        end
    else
        use = use | ~cellfun(@isempty, regexpi(names, ['^(channel|ftLeadfield|scout)_' t '[_.]'], 'once'));
    end
end
if legacy                                          % nor the files added since
    use = use & cellfun(@isempty, regexp(names, '^ftLeadfield_.+_[0-9a-f]{10}_(normal|free)\.mat$', 'once')) & ...
        ~strcmpi(names, 'ftLeadfield_ASA_10-05_343_tangential.mat');
end
h = file_fingerprint([fullfile(in, sort(names(use))), unique(read)]);
end

function V = settings_only(V)
% the settings of a key's struct: without what only code or toolboxes
% change (dwPLI's estimator, windows rule and FieldTrip files, the rank
% rule, the anchoring rule and restingIAF's files) and the window mean
V = rmfield(V, intersect(fieldnames(V), {'rank_rule', 'anchored', 'restingiaf', 'fieldtrip_iaf', 'window_mean'}));
if isfield(V, 'dwpli')
    V.dwpli = rmfield(V.dwpli, intersect(fieldnames(V.dwpli), {'estimator', 'windows', 'fieldtrip_files'}));
end
end

function v = field_or(S, f, default)
v = default;
if isfield(S, f) && ~isempty(S.(f)), v = S.(f); end
end

function earlier = equivalent_code(S, code)
% the earlier stage 1 codes that equivalent_code.txt lists for the current
% one: rows '<current> <earlier> <note>', lines starting with % are comments.
% A row whose note says 'when the cortex normals are of unit length' holds
% for heads whose normals are of unit length (the shipped ICBM152's,
% Brainstorm's): a head (S.anatomy) with normals of other lengths has an
% input key of its own (input_key above), so outputs made with it by
% earlier code, which differed for such normals, are computed again. A row whose
% note says 'with normal orientation' holds for S.orientation = 'normal'
% only: the outputs of free orientation are computed again
earlier = {};
f = fullfile(S.root, '1- EEG source connectivity', 'equivalent_code.txt');
if ~isfile(f), return; end
free = isfield(S, 'orientation') && strcmp(S.orientation, 'free');
rows = strtrim(splitlines(fileread(f)));
rows = rows(~startsWith(rows, '%') & strlength(rows) > 0);
for i = 1:numel(rows)
    w = split(rows{i});
    if numel(w) < 2 || ~strcmp(w{1}, code), continue; end
    if free && contains(rows{i}, 'with normal orientation'), continue; end
    earlier{end + 1} = w{2}; %#ok<AGROW>
end
end
