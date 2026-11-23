function [folder, truth] = static_test_recordings(S)
%STATIC_TEST_RECORDINGS Simulated recordings for the static-only tests (BIDS layout, three file formats).
%   [folder, truth] = static_test_recordings(S): 4 + 4 recordings of 60 s
%   at 256 Hz on a 64-channel 10-10 cap (sim.simulate_static_dataset), in
%   EEGLAB, EDF and BrainVision formats in turn, with participants.tsv,
%   simulated once per computer in a temporary folder, and again when the
%   simulator's code or this file changes (simulation_key.txt). No real data.
h = hash_text(char(S.root));                         % a folder per checkout: two copies of the code
folder = fullfile(tempdir, ['static_test_recordings_' h(1:8)]);   % (e.g. both pipelines) do not share it
key = simulation_key(S);
keyfile = fullfile(folder, 'simulation_key.txt');
if ~isfile(fullfile(folder, 'truth.mat')) || ~isfile(keyfile) || ~strcmp(strtrim(fileread(keyfile)), key)
    if isfolder(folder), rmdir(folder, 's'); end
    addpath(fullfile(S.root, 'simulation'));
    p = sim.static_params(S);
    p.out_dir = folder;
    p.n_per_group = [4, 4];
    p.duration_s = 60;
    p.format = {'set', 'edf', 'vhdr'};
    p.seed = 5;
    evalc('sim.simulate_static_dataset(S, p);');
    writelines(key, keyfile);
end
L = load(fullfile(folder, 'truth.mat'));
truth = L.truth;
end

function k = simulation_key(S)
% the simulator's code (simulation/+sim) and this file, which sets the
% parameters: when either changes, the recordings are simulated again
d = dir(fullfile(S.root, 'simulation', '+sim', '*.m'));
k = file_fingerprint([fullfile({d.folder}, {d.name}), {[mfilename('fullpath') '.m']}]);
end
