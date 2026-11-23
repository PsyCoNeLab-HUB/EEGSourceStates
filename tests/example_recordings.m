function [folder, names, files] = example_recordings(S)
%EXAMPLE_RECORDINGS Recordings for the tests: eight OpenNeuro recordings, or simulated stand-ins.
%   [folder, names, files] = example_recordings(S): eight recordings of the
%   OpenNeuro dataset ds003944 (eyes-open rest; Salisbury, Seebold and
%   Coffman; CC0), four of each group: names = sub-1448, sub-1971,
%   sub-1989, sub-1999, sub-1824, sub-1983, sub-1990, sub-1998; files =
%   <name>_task-Rest_eeg_ready.set (EEGLAB, 60 channels, 1000 Hz, about
%   300 s) in folder: cleaned copies of those recordings, read from S.data
%   (the layout of examples/settings_openneuro.m) when they are there.
%   When they are not, or with the environment
%   variable EEGSOURCESTATES_TESTS_SIMULATED set to 1, eight recordings are
%   simulated instead (sim.simulate_dataset: the same 60 channels at their
%   positions in S.montages{1}, 1000 Hz, 60 s, planted beta states), once
%   per computer, in a temporary folder, with the same names and file
%   layout, so that every test runs without these data; again when the
%   simulator's code or this file changes (simulation_key.txt). The first
%   call in a MATLAB session prints which recordings the tests use.
%   Either way the subject table of the eight (S.subs_info of dev_settings:
%   ID, group, age, sex) is written in the temporary folder, from the
%   dataset's participants.tsv (type Control or Psychosis as control or
%   patient, gender as sex, age to 0.01 year).
names = {'sub-1448', 'sub-1971', 'sub-1989', 'sub-1999', 'sub-1824', 'sub-1983', 'sub-1990', 'sub-1998'};
files = strcat(names, '_task-Rest_eeg_ready.set');
h = hash_text(char(S.root));                         % a folder per checkout (dev_settings, S.subs_info)
tmp = fullfile(tempdir, ['EEGSourceStates_test_recordings_' h(1:8)]);
if ~isfolder(tmp), mkdir(tmp); end
write_subject_table(fullfile(tmp, 'subjects.csv'), names);
persistent said
if ~strcmp(getenv('EEGSOURCESTATES_TESTS_SIMULATED'), '1') && all(isfile(fullfile(S.data, files)))
    folder = S.data;
    if isempty(said), said = true; fprintf('Test recordings: the eight real recordings, in %s\n', folder); end
    return
end
folder = tmp;
if isempty(said), said = true; fprintf('Test recordings: simulated stand-ins, in %s\n', folder); end
key = simulation_key(S);
keyfile = fullfile(folder, 'simulation_key.txt');
if all(isfile(fullfile(folder, files))) && isfile(keyfile) && strcmp(strtrim(fileread(keyfile)), key), return; end
if isfolder(fullfile(folder, 'simulation')), rmdir(fullfile(folder, 'simulation'), 's'); end
addpath(fullfile(S.root, 'simulation'));
p = sim.default_params(S);
p.out_dir = fullfile(folder, 'simulation');
p.n_per_group = [4, 4];
p.srate = 1000;
p.duration_s = 60;
p.channels = channels();
p.format = 'set';
p.seed = 11;
evalc('sim.simulate_dataset(S, p);');
sim_ids = [arrayfun(@(k) sprintf('%s_%03d', p.groups{1}, k), 1:4, 'UniformOutput', false), ...
    arrayfun(@(k) sprintf('%s_%03d', p.groups{2}, k), 1:4, 'UniformOutput', false)];
for i = 1:numel(names)
    L = load(fullfile(p.out_dir, 'eeg', [sim_ids{i} '_sim.set']), '-mat');
    EEG = L.EEG;
    [~, EEG.setname] = fileparts(files{i});
    EEG.filename = files{i};
    EEG.filepath = folder;
    save(fullfile(folder, files{i}), '-struct', 'EEG', '-mat');      % fields at the top, as the recordings' files
end
writelines(key, keyfile);
end

function k = simulation_key(S)
% the simulator's code (simulation/+sim) and this file, which sets the
% parameters: when either changes, the recordings are simulated again
d = dir(fullfile(S.root, 'simulation', '+sim', '*.m'));
k = file_fingerprint([fullfile({d.folder}, {d.name}), {[mfilename('fullpath') '.m']}]);
end

function c = channels()
% the 60 channels of the recordings, in their order
c = {'Fp1', 'Fpz', 'Fp2', 'AF7', 'AF3', 'AF4', 'AF6', 'F7', 'F5', 'F3', 'F1', 'Fz', 'F2', 'F4', ...
    'F6', 'F8', 'FT9', 'FT7', 'FC5', 'FC1', 'FC2', 'FC6', 'FT8', 'FT10', 'T9', 'T7', 'C5', 'C3', ...
    'C1', 'Cz', 'C2', 'C4', 'C6', 'T8', 'T10', 'TP9', 'TP7', 'CP3', 'CP1', 'CP2', 'CP4', 'TP8', ...
    'TP10', 'P7', 'P5', 'P3', 'P1', 'Pz', 'P2', 'P4', 'P6', 'P8', 'PO7', 'PO3', 'PO4', 'PO8', ...
    'O1', 'Oz', 'O2', 'Iz'};
end

function write_subject_table(file, names)
% the eight rows of the dataset's participants.tsv
group = [repmat("control", 4, 1); repmat("patient", 4, 1)];
age = [15.73; 22.44; 22.06; 22.84; 21.50; 19.35; 17.60; 21.74];
sex = ["M"; "F"; "F"; "F"; "F"; "M"; "F"; "F"];
writetable(table(string(names(:)), group, age, sex, 'VariableNames', {'ID', 'group', 'age', 'sex'}), file);
end
