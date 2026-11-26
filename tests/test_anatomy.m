function tests = test_anatomy
%TEST_ANATOMY Other heads in stage 1 (S.anatomy, get_anatomy, get_atlas, tools/make_anatomy.m).
%   From the pipeline folder:  results = runtests('tests/test_anatomy.m')
%   Two of the simulated recordings of the static tests (static_test_recordings),
%   static stage 1. A head folder holding the shipped ICBM152's files
%   (surfaces, cap, and its leadfield) must give exactly the shipped
%   results; individual heads, the fallback, atlases by name, the
%   settings, the stale leadfield and wMNE's gain in three orientations
%   are checked on it. make_anatomy with
%   Brainstorm's own ICBM152 template (no download; skipped without
%   Brainstorm's full tree) must give the shipped head. A cap given as a
%   file of positions must get the shipped cap's leadfield (computed with
%   OpenMEEG; only with the environment variable OPENMEEG_PYTHON).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root, fullfile(root, 'simulation'), fullfile(root, 'tools'));
S = static_test_settings();
S.parallel = false;
S.conn = {'wpli', 'aec_orth'};
S = setup_toolboxes(S);
all_data = static_test_recordings(S);
tmp = tempname;
mkdir(tmp);
S.data = fullfile(tmp, 'data');
for id = {'sub-control01', 'sub-patient01'}
    mkdir(fullfile(S.data, id{1}));
    copyfile(fullfile(all_data, id{1}), fullfile(S.data, id{1}));
end
copyfile(fullfile(all_data, 'participants.tsv'), S.data);
S.file_pattern = {'sub-*/eeg/*_eeg.set', 'sub-*/eeg/*_eeg.edf'};   % the patient's recording is in EDF
S.id_regexp = '^(sub-[A-Za-z0-9]+)_';
S.subs_info = fullfile(S.data, 'participants.tsv');
S.results = fullfile(tmp, 'shipped');
evalc('run_all(S);');
tc.TestData.S = S;
tc.TestData.tmp = tmp;
tc.TestData.head = shipped_copy(fullfile(tmp, 'heads', 'copy'));
end

function teardownOnce(tc)
if isfolder(tc.TestData.tmp), rmdir(tc.TestData.tmp, 's'); end
end

function folder = shipped_copy(folder)
% a head folder with the shipped ICBM152's files and leadfield (get_anatomy's layout)
in = fullfile(fileparts(fileparts(mfilename('fullpath'))), '1- EEG source connectivity', 'inputs');
mkdir(folder);
for f = {'tess_head', 'tess_outerskull', 'tess_innerskull'}
    copyfile(fullfile(in, [f{1} '.mat']), folder);
end
copyfile(fullfile(in, 'tess_cortex_pial_low.mat'), fullfile(folder, 'tess_cortex.mat'));
copyfile(fullfile(in, 'channel_ASA_10-05_343_bs.mat'), fullfile(folder, 'channel_ASA_10-05_343.mat'));
lf = fullfile(folder, 'ftLeadfield_ASA_10-05_343_normal.mat');
copyfile(fullfile(in, 'ftLeadfield_ASA_10-05_343_normal.mat'), lf);
anatomy_key = file_fingerprint(fullfile(folder, {'tess_head.mat', 'tess_outerskull.mat', 'tess_innerskull.mat', ...
    'tess_cortex.mat', 'channel_ASA_10-05_343.mat'})); %#ok<NASGU>   % as get_ftHeadmodel_and_ftLeadfield keeps it
save(lf, 'anatomy_key', '-append');
end

function w = output(results, rec, atlas)
if nargin < 3, atlas = 'Desikan_Killiany_68'; end
w = load(fullfile(results, 'Connectivity', 'cmats', rec, ...
    ['static_cmats_eloreta_ASA_10-05_343_' file_tag(atlas) '_alpha.mat']));
end

function quiet(f)
% f() with its printed output hidden
evalc('f()');
end

function err = caught(f)
% the error f() throws (verifyError returns f's outputs, not the error)
err = MException('test_anatomy:none', 'no error');
try
    f();
catch err
end
end

function Q = summary(results)
Q = readtable(fullfile(results, 'Connectivity', 'stage1_summary.csv'), 'TextType', 'string');
end

%% A folder holding the shipped head gives the shipped results
function test_folder_with_the_shipped_head(tc)
S = tc.TestData.S;
Q0 = summary(S.results);
verifyEqual(tc, Q0.anatomy, ["ICBM152 (shipped)"; "ICBM152 (shipped)"]);
S.anatomy = tc.TestData.head;
S.results = fullfile(tc.TestData.tmp, 'folder');
evalc('run_all(S);');
Q = summary(S.results);
verifyEqual(tc, Q.status, ["ok"; "ok"], strjoin(string(Q.message), ' | '));
verifyEqual(tc, Q.anatomy, ["copy"; "copy"]);
for rec = {'sub-control01_task-rest_eeg', 'sub-patient01_task-rest_eeg'}
    a = output(tc.TestData.S.results, rec{1});
    b = output(S.results, rec{1});
    verifyEqual(tc, b.static_full_cmats, a.static_full_cmats);   % exactly: the same leadfield and cortex
    verifyEqual(tc, b.static_power, a.static_power);
    verifyEqual(tc, b.info.roi_labels, a.info.roi_labels);
    verifyEqual(tc, b.info.settings_key, a.info.settings_key);   % the settings are the same,
    verifyNotEqual(tc, b.info.input_key, a.info.input_key);      % the head is part of the input key
    verifyEqual(tc, b.info.anatomy.name, 'copy');
    verifyEmpty(tc, a.info.anatomy.key);
end
% the states and the statistics accept these outputs with the same head, not with another
quiet(@() stage1_outputs(S, 'eloreta', 'alpha'));
S0 = S;  S0.anatomy = '';
verifyError(tc, @() quiet(@() stage1_outputs(S0, 'eloreta', 'alpha')), 'stage1_outputs:input');
% the same head again: skipped; the shipped head in this folder: another
% head, so the run stops (the outputs are kept), unless S.replace_outputs
evalc('run_all(S);');
verifyEqual(tc, summary(S.results).status, ["skipped (up to date)"; "skipped (up to date)"]);
S.anatomy = '';
err = caught(@() quiet(@() run_all(S)));
verifyEqual(tc, err.identifier, 'guard_outputs:other_settings');
verifySubstring(tc, err.message, 'head');
verifyEqual(tc, summary(S.results).anatomy, ["copy"; "copy"]);
S.replace_outputs = true;
evalc('run_all(S);');
verifyEqual(tc, summary(S.results).status, ["ok"; "ok"]);
verifyEqual(tc, summary(S.results).anatomy, ["ICBM152 (shipped)"; "ICBM152 (shipped)"]);
end

%% One head per subject: missing ones stop the run, or use the shipped head
function test_individual_heads_and_fallback(tc)
S = tc.TestData.S;
root = fullfile(tc.TestData.tmp, 'individual');
mkdir(root);
copyfile(tc.TestData.head, fullfile(root, 'sub-control01'));   % only the control has a head
S.anatomy = root;
S.anatomy_individual = true;
err = caught(@() quiet(@() run_all(S)));
verifyEqual(tc, err.identifier, 'run_all:anatomy');
verifySubstring(tc, err.message, 'sub-patient01');
verifyFalse(tc, contains(err.message, 'sub-control01_task'));
verifyEqual(tc, get_anatomy(S, 'sub-control01_task-rest_eeg.set').name, 'sub-control01');
verifyError(tc, @() get_anatomy(S, 'sub-patient01_task-rest_eeg.set'), 'get_anatomy:missing');
S.anatomy_fallback = true;
S.results = fullfile(tc.TestData.tmp, 'fallback');             % a copy of the shipped results
copyfile(tc.TestData.S.results, S.results);
err = caught(@() quiet(@() run_all(S)));                       % the control's outputs: another head
verifyEqual(tc, err.identifier, 'guard_outputs:other_settings');
S.replace_outputs = true;
verifyWarning(tc, @() quiet(@() run_all(S)), 'run_all:anatomy_fallback');
Q = summary(S.results);
[~, i] = sort(Q.file);
Q = Q(i, :);
verifyEqual(tc, Q.anatomy, ["sub-control01"; "ICBM152 (shipped, fallback)"]);
verifyEqual(tc, Q.status, ["ok"; "skipped (up to date)"]);    % the fallback is the shipped head: reused
A = get_anatomy(S, 'sub-patient01_task-rest_eeg.set');
verifyTrue(tc, A.shipped && A.fallback);
% the folder exists but lacks a file: an error naming it
delete(fullfile(root, 'sub-control01', 'channel_ASA_10-05_343.mat'));
[~, problem] = get_anatomy(S, 'sub-control01_task-rest_eeg.set');
verifySubstring(tc, problem, 'channel_ASA_10-05_343.mat');
verifyError(tc, @() quiet(@() run_all(S)), 'run_all:anatomy');
end

%% Atlases by name, on any head, in the shipped head's order
function test_atlases_by_name(tc)
in = fullfile(tc.TestData.S.root, '1- EEG source connectivity', 'inputs');
dk = load(fullfile(in, 'scout_Desikan-Killiany_68.mat'));
Sc = get_atlas('Destrieux');
verifyEqual(tc, numel(Sc), 148);
verifyEqual(tc, numel(get_atlas('Schaefer_100_17net')), 100);
S = tc.TestData.S;
S.anatomy = tc.TestData.head;
A = get_anatomy(S);
Sc = get_atlas('Desikan_Killiany_68', A);                     % the cortex's 'Desikan-Killiany'
verifyEqual(tc, {Sc.Label}, {dk.Scouts.Label});
verifyEqual(tc, {Sc.Vertices}, {dk.Scouts.Vertices});
verifyError(tc, @() get_atlas('NoSuchAtlas', A), 'get_atlas:atlas');
% another head whose atlas lists the regions in another order, one of them
% missing, one extra: reordered like the shipped head's, the missing one an error
other = fullfile(tc.TestData.tmp, 'heads', 'shuffled');
copyfile(tc.TestData.head, other);
C = load(fullfile(other, 'tess_cortex.mat'));
i = find(strcmp({C.Atlas.Name}, 'Desikan-Killiany'));
C.Atlas(i).Scouts = C.Atlas(i).Scouts(end:-1:1);
C.Atlas(i).Scouts(end + 1) = C.Atlas(i).Scouts(1);
C.Atlas(i).Scouts(end).Label = 'unknown L';
save(fullfile(other, 'tess_cortex.mat'), '-struct', 'C');
S.anatomy = other;
B = get_anatomy(S);
Sc = get_atlas('Desikan_Killiany_68', B);
verifyEqual(tc, {Sc.Label}, {dk.Scouts.Label});
C.Atlas(i).Scouts(5) = [];
save(fullfile(other, 'tess_cortex.mat'), '-struct', 'C');
verifyError(tc, @() get_atlas('Desikan_Killiany_68', B), 'get_atlas:regions');
% through stage 1: Destrieux by name on the shipped head
S = tc.TestData.S;
S.atlases = {'Destrieux'};
S.results = fullfile(tc.TestData.tmp, 'destrieux');
S.data = fullfile(tc.TestData.tmp, 'one');
mkdir(fullfile(S.data, 'sub-control01'));
copyfile(fullfile(tc.TestData.S.data, 'sub-control01'), fullfile(S.data, 'sub-control01'));
evalc('run_all(S);');
w = output(S.results, 'sub-control01_task-rest_eeg', 'Destrieux');
verifyEqual(tc, size(w.static_full_cmats), [2, 148, 148]);
Sc = get_atlas('Destrieux');
verifyEqual(tc, w.info.roi_labels, {Sc.Label});
end

%% The settings
function test_anatomy_settings(tc)
S = tc.TestData.S;
S.anatomy = fullfile(tc.TestData.tmp, 'no_such_folder');
verifyError(tc, @() check_settings(S), 'check_settings:anatomy');
S.anatomy = '';
S.anatomy_individual = true;
verifyError(tc, @() check_settings(S), 'check_settings:anatomy');
S.anatomy = tc.TestData.tmp;
S.atlases = {fullfile(S.root, '1- EEG source connectivity', 'inputs', 'scout_Desikan-Killiany_68.mat')};
verifyError(tc, @() check_settings(S), 'check_settings:anatomy');      % a scout file is one cortex's
S = tc.TestData.S;
S.anatomy_fallback = true;
verifyWarning(tc, @() check_settings(S), 'check_settings:not_used');
S = tc.TestData.S;
S.anatomy_individual = 2;
verifyError(tc, @() check_settings(S), 'check_settings:anatomy_individual');
% the defaults: the shipped head, and the same settings key as without the anatomy fields
S = check_settings(rmfield(tc.TestData.S, {'anatomy', 'anatomy_individual', 'anatomy_fallback'}));
verifyEqual(tc, {S.anatomy, S.anatomy_individual, S.anatomy_fallback}, {'', false, false});
verifyEqual(tc, settings_key(S, '', 'eloreta', 'alpha'), settings_key(tc.TestData.S, '', 'eloreta', 'alpha'));
verifyTrue(tc, get_anatomy(S).shipped);
end

%% Normals not of unit length: an input key of their own
function test_input_key_of_normals_not_of_unit_length(tc)
% a head whose cortex normals are not of unit length has an input key of
% its own, so that the rows of equivalent_code.txt for unit normals do not
% apply to its outputs (earlier code computed other values with such
% normals); a head with unit normals has the key of its files only
S = tc.TestData.S;
f = dir(fullfile(S.data, 'sub-control01', 'eeg', '*_eeg.set'));
rec = fullfile(f(1).folder, f(1).name);
[~, k_rec] = settings_key(S, rec, 'eloreta', 'alpha');           % the shipped head: nothing added
S.anatomy = tc.TestData.head;
[~, k_unit] = settings_key(S, rec, 'eloreta', 'alpha');
verifyEqual(tc, k_unit, hash_text([k_rec '|anatomy:' get_anatomy(S, rec).key]));
S.anatomy = shipped_copy(fullfile(tc.TestData.tmp, 'heads', 'normals_x2'));
C = load(fullfile(S.anatomy, 'tess_cortex.mat'));
C.VertNormals = 2 * C.VertNormals;
save(fullfile(S.anatomy, 'tess_cortex.mat'), '-struct', 'C');
A = get_anatomy(S, rec);
[~, k_two] = settings_key(S, rec, 'eloreta', 'alpha');
verifyEqual(tc, k_two, hash_text([hash_text([k_rec '|anatomy:' A.key]) '|normals:not_unit']));
end

%% The positions of a new cap and the physics of its leadfield
function test_cap_positions_checked(tc)
% check_cap_positions (both routes of a new cap's leadfield, as the
% Python route's check_positions): the shipped cap fits the shipped head;
% positions in mm, shifted sideways by 3 cm or turned by 90 degrees stop the run
% (FieldTrip and OpenMEEG would project them on the scalp without a word);
% force = true makes it a warning. A CSV cap in mm stops when read
in = fullfile(fileparts(fileparts(mfilename('fullpath'))), '1- EEG source connectivity', 'inputs');
head = fullfile(in, 'tess_head.mat');
e = BS_to_ft_channels(fullfile(in, 'channel_ASA_10-05_343_bs.mat'), []);
[problems, d] = quiet_check(e.label, e.chanpos, head);
verifyEmpty(tc, problems);
verifyLessThan(tc, median(d), 0.005);
verifyError(tc, @() quiet_check(e.label, e.chanpos * 1000, head), 'check_cap_positions:positions');
verifyError(tc, @() quiet_check(e.label, e.chanpos + [0 0.03 0], head), 'check_cap_positions:positions');   % 2 cm off the scalp
R = [0 -1 0; 1 0 0; 0 0 1];                                       % 90 degrees about z: Fpz at T7's place
verifyError(tc, @() quiet_check(e.label, e.chanpos * R', head), 'check_cap_positions:positions');
verifyWarning(tc, @() check_cap_positions(e.label, e.chanpos * R', head, true), 'check_cap_positions:positions');
csv = fullfile(tc.TestData.tmp, 'cap_mm.csv');
writelines(["label,x,y,z"; "Cz,0,0,95"; "Pz,-60,0,70"], csv);
verifyError(tc, @() BS_to_ft_channels(csv, []), 'BS_to_ft_channels:units');
writelines(["label,x,y,z"; "Cz,0,0,0.095"; "Pz,-0.06,0,0.07"], csv);
verifyEqual(tc, BS_to_ft_channels(csv, []).chanpos, [0 0 0.095; -0.06 0 0.07]);
end

function test_leadfield_physics_checked(tc)
% check_leadfield_physics (both routes, as the Python route): on the
% shipped leadfield a source facing Cz, Fpz, Oz, T7 or T8 gives a positive
% potential there, maximal at that electrode or one next to it; the
% leadfield with the opposite sign, or with its electrodes' rows mixed up,
% stops the run; a cap without these labels is checked at its electrodes
% nearest to their positions (within 2 cm)
in = fullfile(fileparts(fileparts(mfilename('fullpath'))), '1- EEG source connectivity', 'inputs');
L = load(fullfile(in, 'ftLeadfield_ASA_10-05_343_normal.mat'), 'G_normal', 'labels', 'elec_pos', 'src_pos', 'src_nrm');
asa = fullfile(in, 'channel_ASA_10-05_343_bs.mat');
G = double(L.G_normal);
verifyEqual(tc, quiet_physics(G, L.labels, L.elec_pos, L.src_pos, L.src_nrm, asa), 5);
verifyError(tc, @() quiet_physics(-G, L.labels, L.elec_pos, L.src_pos, L.src_nrm, asa), ...
    'check_leadfield_physics:failed');
p = randperm(RandStream('mt19937ar', 'Seed', 1), size(G, 1));      % rows of other electrodes
verifyError(tc, @() quiet_physics(G(p, :), L.labels, L.elec_pos, L.src_pos, L.src_nrm, asa), ...
    'check_leadfield_physics:failed');
other = cellstr(strcat('E', string(1:numel(L.labels))));           % no 10-05 labels: by position
verifyEqual(tc, quiet_physics(G, other, L.elec_pos, L.src_pos, L.src_nrm, asa), 5);
end

function n = quiet_physics(varargin)
% check_leadfield_physics without its printed lines
n = [];
evalc('n = check_leadfield_physics(varargin{:});');
end

function [problems, d] = quiet_check(varargin)
% check_cap_positions without its printed lines
[problems, d] = deal([]);
evalc('[problems, d] = check_cap_positions(varargin{:});');
end

%% A leadfield is made again when the head's surfaces or cap change
function test_leadfield_of_a_changed_head(tc)
S = tc.TestData.S;
folder = fullfile(tc.TestData.tmp, 'heads', 'changed');
copyfile(tc.TestData.head, folder);
S.anatomy = folder;
A = get_anatomy(S);
[~, L] = get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', S, A);   % accepted: its key
verifyEqual(tc, numel(L.leadfield), 15002);
ch = load(fullfile(folder, 'channel_ASA_10-05_343.mat'));
ch.Channel(1).Loc = ch.Channel(1).Loc * 1.001;                  % the cap moved
save(fullfile(folder, 'channel_ASA_10-05_343.mat'), '-struct', 'ch');
A = get_anatomy(S);
[st, ~] = system('which om_assemble');
assumeTrue(tc, st ~= 0, 'OpenMEEG programs installed: the FieldTrip route would compute the leadfield');
S.openmeeg_python = fullfile(tc.TestData.tmp, 'no_python');     % so that it cannot be made here
verifyError(tc, @() quiet(@() get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', S, A)), ...
    'get_ftHeadmodel_and_ftLeadfield:openmeeg');
% the stale leadfield is kept until a new one is complete (runs sharing
% the cache never read a file being written), no partial file
% is left, and the stale one is never used: the next call tries again
verifyTrue(tc, isfile(fullfile(folder, 'ftLeadfield_ASA_10-05_343_normal.mat')));
verifyEmpty(tc, dir(fullfile(folder, '*_partial_*')));
verifyError(tc, @() quiet(@() get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', S, A)), ...
    'get_ftHeadmodel_and_ftLeadfield:openmeeg');
% a cap whose labels are not the montage's: an error
ch.Channel = ch.Channel([2 1 3:end]);
save(fullfile(folder, 'channel_ASA_10-05_343.mat'), '-struct', 'ch');
A = get_anatomy(S);
verifyError(tc, @() get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', S, A), ...
    'get_ftHeadmodel_and_ftLeadfield:labels');
end

%% wMNE on another head: each source's gain in three orientations
function test_wmne_gain_on_another_head(tc)
% wMNE along the normals weights each source's depth by its gain in three
% orientations: on another head, the G_free of its leadfield file, read
% when there (the shipped head's, made from its tangential gain, placed in
% a copy's file); not read without wMNE; without G_free the leadfield is
% computed again (here it cannot be: an error, the file kept)
S = tc.TestData.S;
S.inv = {'eloreta', 'wmne'};
S0 = S;  S0.anatomy = '';
[~, L0] = get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', S0, get_anatomy(S0));
G_free = single(cell2mat(L0.leadfield_free));
S.anatomy = shipped_copy(fullfile(tc.TestData.tmp, 'heads', 'wmne'));
save(fullfile(S.anatomy, 'ftLeadfield_ASA_10-05_343_normal.mat'), 'G_free', '-append');
A = get_anatomy(S);
[~, L] = get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', S, A);
verifyEqual(tc, cell2mat(L.leadfield_free), double(G_free));
verifyEqual(tc, cell2mat(L.leadfield), cell2mat(L0.leadfield));
[~, L] = get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', setfield(S, 'inv', {'eloreta'}), A); %#ok<SFLD>
verifyFalse(tc, isfield(L, 'leadfield_free'));
S.anatomy = shipped_copy(fullfile(tc.TestData.tmp, 'heads', 'wmne_no_free'));
A = get_anatomy(S);
[st, ~] = system('which om_assemble');
assumeTrue(tc, st ~= 0, 'OpenMEEG programs installed: the FieldTrip route would compute the leadfield');
S.openmeeg_python = fullfile(tc.TestData.tmp, 'no_python');
verifyError(tc, @() quiet(@() get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', S, A)), ...
    'get_ftHeadmodel_and_ftLeadfield:openmeeg');
verifyTrue(tc, isfile(fullfile(S.anatomy, 'ftLeadfield_ASA_10-05_343_normal.mat')));
verifyEmpty(tc, dir(fullfile(S.anatomy, '*_partial_*')));
end

%% The leadfield of a new cap
function test_leadfield_of_a_new_cap(tc)
% a cap given as a file of positions (label,x,y,z in metres) on the shipped
% head: its leadfield is computed the first time (OpenMEEG: FieldTrip's
% route with OpenMEEG's programs, else tools/build_leadfield_openmeeg.py
% with S.openmeeg_python), kept with the results (cap_leadfield_file) and
% read from there afterwards. 21 positions of the ASA 10-05 cap must give
% the shipped ASA_10-05_343 leadfield at these positions (same BEM, same
% sources), average-referenced over the 21. Computing it takes minutes and
% about 7 GB of memory (the BEM of the 15,002 sources): only when the
% environment variable OPENMEEG_PYTHON names a Python with OpenMEEG's
% package (pip install openmeeg numpy scipy; the Linux runs of
% .github/workflows/tests.yml set it); skipped otherwise.
py = getenv('OPENMEEG_PYTHON');
assumeNotEmpty(tc, py, 'OPENMEEG_PYTHON not set: the leadfield of a new cap is not computed');
cmd = sprintf('"%s" -c "import openmeeg, numpy, scipy"', py);
if ispc, cmd = ['"' cmd '"']; end
[st, out] = system(cmd);
assertEqual(tc, st, 0, sprintf('OPENMEEG_PYTHON = %s cannot import openmeeg, numpy and scipy:\n%s', py, out));
S = tc.TestData.S;
S.openmeeg_python = py;
S.orientation = 'normal';
S.results = fullfile(tc.TestData.tmp, 'new_cap');
in = fullfile(fileparts(fileparts(mfilename('fullpath'))), '1- EEG source connectivity', 'inputs');
names = {'Fp1', 'Fpz', 'Fp2', 'F7', 'F3', 'Fz', 'F4', 'F8', 'T7', 'C3', 'Cz', 'C4', 'T8', ...
    'P7', 'P3', 'Pz', 'P4', 'P8', 'O1', 'Oz', 'O2'};
ch = load(fullfile(in, 'channel_ASA_10-05_343_bs.mat'), 'Channel');
[found, at] = ismember(lower(names), lower({ch.Channel.Name}));
assertTrue(tc, all(found));
cap = fullfile(tc.TestData.tmp, 'cap21.csv');
fid = fopen(cap, 'w');
fprintf(fid, 'label,x,y,z\n');
for i = 1:numel(names)
    fprintf(fid, '%s,%.17g,%.17g,%.17g\n', names{i}, ch.Channel(at(i)).Loc(:, 1));
end
fclose(fid);
L = [];
evalc('[~, L] = get_ftHeadmodel_and_ftLeadfield(cap, ''Desikan_Killiany_68'', S);');
file = cap_leadfield_file(cap, false, S);
verifyTrue(tc, isfile(file));
verifyEmpty(tc, dir(fullfile(fileparts(file), '*_partial_*')));
verifyEqual(tc, L.label(:), names(:));
verifyEqual(tc, numel(L.leadfield), 15002);
[~, R] = get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', S);
[~, rows] = ismember(lower(names), lower(R.label));
G = cell2mat(L.leadfield);
G = G - mean(G, 1);
Gr = cell2mat(R.leadfield);
Gr = Gr(rows, :) - mean(Gr(rows, :), 1);
verifyLessThan(tc, norm(G - Gr, 'fro') / norm(Gr, 'fro'), 1e-4);
r = sum(G .* Gr, 1) ./ sqrt(sum(G .^ 2, 1) .* sum(Gr .^ 2, 1));
verifyGreaterThan(tc, min(r), 0.9999);
% read from the results afterwards, not computed again
before = dir(file);
L2 = [];
printed = evalc('[~, L2] = get_ftHeadmodel_and_ftLeadfield(cap, ''Desikan_Killiany_68'', S);');
after = dir(file);
verifyEqual(tc, after.datenum, before.datenum);
verifyEmpty(tc, strfind(printed, 'Computing the leadfield'));
verifyEqual(tc, cell2mat(L2.leadfield), cell2mat(L.leadfield));
end

function test_free_cap_file_is_the_same_forward_model(tc)
% wMNE with a cap given as a file takes each source's gain in three
% orientations from the cap's free-orientation file, eLORETA and LCMV the
% normal-orientation file (an earlier one is reused while its labels and
% positions fit): the two must be one forward model. Files of 21 ASA
% positions made from the shipped ASA leadfield (its normal gain and its
% three-orientation gain) pass; a free file of another forward model
% (its gain changed by 1%) stops with get_ftHeadmodel_and_ftLeadfield:free_gain
S = tc.TestData.S;
S.orientation = 'normal';  S.inv = {'eloreta', 'wmne'};
S.results = fullfile(tc.TestData.tmp, 'free_cap');
in = fullfile(S.root, '1- EEG source connectivity', 'inputs');
names = {'Fp1', 'Fpz', 'Fp2', 'F7', 'F3', 'Fz', 'F4', 'F8', 'T7', 'C3', 'Cz', 'C4', 'T8', ...
    'P7', 'P3', 'Pz', 'P4', 'P8', 'O1', 'Oz', 'O2'};
ch = load(fullfile(in, 'channel_ASA_10-05_343_bs.mat'), 'Channel');
[found, at] = ismember(lower(names), lower({ch.Channel.Name}));
assertTrue(tc, all(found));
cap = fullfile(tc.TestData.tmp, 'cap21_free.csv');
fid = fopen(cap, 'w');
fprintf(fid, 'label,x,y,z\n');
elec_pos = zeros(numel(names), 3);
for i = 1:numel(names)
    elec_pos(i, :) = ch.Channel(at(i)).Loc(:, 1)';
    fprintf(fid, '%s,%.17g,%.17g,%.17g\n', names{i}, elec_pos(i, :));
end
fclose(fid);
[~, R] = get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', S);
[~, rows] = ismember(lower(names), lower(R.label));
labels = names(:);  src_pos = R.pos;
G_normal = single(cell2mat(cellfun(@(g) g(rows, :), R.leadfield, 'UniformOutput', false)));
G_free = single(cell2mat(cellfun(@(g) g(rows, :), R.leadfield_free, 'UniformOutput', false)));
file_n = cap_leadfield_file(cap, false, S);
file_f = cap_leadfield_file(cap, true, S);
mkdir(fileparts(file_n));
save(file_n, 'G_normal', 'labels', 'src_pos', 'elec_pos');
save(file_f, 'G_free', 'labels', 'src_pos', 'elec_pos');
[~, L] = get_ftHeadmodel_and_ftLeadfield(cap, 'Desikan_Killiany_68', S);
verifyEqual(tc, cell2mat(L.leadfield_free), double(G_free));
G_free = G_free * 1.01;
save(file_f, 'G_free', 'labels', 'src_pos', 'elec_pos');
verifyError(tc, @() get_ftHeadmodel_and_ftLeadfield(cap, 'Desikan_Killiany_68', S), ...
    'get_ftHeadmodel_and_ftLeadfield:free_gain');
end

%% make_anatomy with Brainstorm's ICBM152 template: the shipped head
function test_make_anatomy_template(tc)
S = tc.TestData.S;
bst = fileparts(fileparts(fileparts(which('bst_bandpass_hfilter'))));
assumeTrue(tc, isfile(fullfile(bst, 'defaults', 'anatomy', 'ICBM152', 'tess_head.mat')), ...
    'Brainstorm''s ICBM152 template not found');
folder = fullfile(tc.TestData.tmp, 'heads', 'ICBM152');
evalc('make_anatomy(S, ''template'', ''ICBM152'', folder, ''leadfield'', false);');
verifyEmpty(tc, which('db_add_subject'));                        % Brainstorm's tree off the path again
in = fullfile(S.root, '1- EEG source connectivity', 'inputs');
for f = {'tess_head.mat', 'tess_outerskull.mat', 'tess_innerskull.mat', 'tess_cortex.mat', ...
        'subjectimage_T1.mat', 'channel_ASA_10-05_343.mat', 'anatomy_info.txt'}
    verifyTrue(tc, isfile(fullfile(folder, f{1})), f{1});
end
C0 = load(fullfile(in, 'tess_cortex_pial_low.mat'), 'Vertices', 'VertNormals');
C = load(fullfile(folder, 'tess_cortex.mat'), 'Vertices', 'VertNormals');
verifyEqual(tc, C.Vertices, C0.Vertices);
verifyEqual(tc, C.VertNormals, C0.VertNormals, 'AbsTol', 1e-9);   % Brainstorm's interface normals
H0 = load(fullfile(in, 'tess_head.mat'), 'Vertices');
H = load(fullfile(folder, 'tess_head.mat'), 'Vertices');
verifyEqual(tc, H.Vertices, H0.Vertices);
S.anatomy = folder;
A = get_anatomy(S);
dk = load(fullfile(in, 'scout_Desikan-Killiany_68.mat'));
Sc = get_atlas('Desikan_Killiany_68', A);
verifyEqual(tc, {Sc.Label}, {dk.Scouts.Label});
e0 = get_ftElec('ASA_10-05_343');
e = BS_to_ft_channels(fullfile(folder, 'channel_ASA_10-05_343.mat'), []);
verifyEqual(tc, e.label, e0.label);
d = sqrt(sum((e.chanpos - e0.chanpos) .^ 2, 2));
verifyLessThan(tc, median(d), 0.002);                            % the MNI round trip on the same head: ~0
verifySubstring(tc, fileread(fullfile(folder, 'anatomy_info.txt')), 'Desikan_Killiany_68: 68 regions');
end
