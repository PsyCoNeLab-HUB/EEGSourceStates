function truth = simulate_dataset(S, p)
%SIMULATE_DATASET Simulated resting-state recordings with known states and effects.
%   truth = sim.simulate_dataset(S, p) writes, in p.out_dir:
%     eeg/<GROUP>_<nnn>_sim.<ext>   one recording per subject (p.format)
%     subject_table.csv             simulated phenotypes (sim.simulate_subject_table)
%     truth.mat                     everything that was planted (see below);
%                                   labels_100Hz(j) is the state at time (j - 1) / 100 s
%     truth_subjects.csv            per subject: group, true occupancy of each state,
%                                   number and mean length of state segments
%   S: settings (pipeline_settings; the cap and atlas of stage 1, the
%   network table; the recordings have the channels p.channels of the cap,
%   all of them when it is empty); p: sim.default_params (model described there). TRUTH
%   holds the parameters, the regions and phase lags of each state, the
%   state sequence of every subject at 100 Hz, and the planted group and
%   correlation effects, so that the results of stages 3 and 4 can be
%   scored (simulation/evaluate_simulation.m). Nothing here comes from
%   real participants.
rs = RandStream('mrg32k3a', 'Seed', p.seed);
lf_file = '';
if isfield(p, 'leadfield_file'), lf_file = p.leadfield_file; end
fm = sim.forward_model(S, lf_file);            % p.leadfield_file: a mismatched forward model
if isfield(p, 'channels') && ~isempty(p.channels)   % the cap's channels p.channels, average-referenced
    [ok, row] = ismember(lower(p.channels), lower(fm.labels));
    if ~all(ok)
        error('simulate_dataset:channels', 'Not in %s: %s', S.montages{1}, strjoin(p.channels(~ok), ', '));
    end
    fm.G = fm.G(row, :) - mean(fm.G(row, :), 1);
    fm.labels = p.channels(:)';
end
nroi = numel(fm.scouts);
K = numel(p.state_networks);
masks = false(nroi, K);
for k = 1:K
    masks(:, k) = fm.network == p.state_networks{k};
    if ~any(masks(:, k)), error('simulate_dataset:network', 'No region in network %s', p.state_networks{k}); end
end
lags = (rand(rs, nroi, K) - 0.5) * pi;          % phase lags per state, shared by all subjects
g = sim.roi_patterns(fm, p.patch_radius_m);     % coherent 1-cm patch around each seed
alpha_mask = fm.network == p.alpha_network;     % regions of the optional alpha rhythm

fs = p.srate;
n = round(p.duration_s * fs);
subjects = struct('id', {}, 'group', {}, 'file', {}, 'occupancy_true', {}, 'occupancy_sampled', {}, ...
    'labels_100Hz', {}, 'n_segments', {}, 'mean_segment_s', {}, 'iaf', {});
eeg_dir = fullfile(p.out_dir, 'eeg');
if ~isfolder(eeg_dir), mkdir(eeg_dir); end
fmts = cellstr(p.format);
s_all = 0;
for gi = 1:numel(p.groups)
    for si = 1:p.n_per_group(gi)
        s_all = s_all + 1;
        id = sprintf('%s_%03d', p.groups{gi}, si);
        occ = dirichlet(p.occupancy(gi, :) * p.occupancy_concentration, rs);
        lab = sim.state_sequence(n, fs, occ, p, rs);
        iaf = NaN;
        if p.alpha_rms > 0                          % drawn only then: the other simulations are unchanged
            iaf = p.alpha_iaf(gi) + p.alpha_iaf_sd * randn(rs);
            X = sim.simulate_recording(lab, masks, lags, g, fm.G, fs, p, rs, alpha_mask, iaf);
        else
            X = sim.simulate_recording(lab, masks, lags, g, fm.G, fs, p, rs);
        end
        fmt = fmts{mod(s_all - 1, numel(fmts)) + 1};
        file = sim.write_eeg(fullfile(eeg_dir, [id '_sim']), X, fs, fm.labels, fmt);
        runs = diff([0; find(diff(double(lab)) ~= 0); n]);
        subjects(end + 1) = struct('id', id, 'group', p.groups{gi}, 'file', file, ...
            'occupancy_true', occ, 'occupancy_sampled', accumarray(double(lab), 1, [K, 1])' / n, ...
            'labels_100Hz', lab(floor((0:floor(n / fs * 100) - 1) / 100 * fs) + 1), 'n_segments', numel(runs), ...
            'mean_segment_s', mean(runs) / fs, 'iaf', iaf); %#ok<AGROW>
        fprintf('  simulated %s (%s)\n', id, fmt);
    end
end

truth.params = p;
truth.roi_labels = {fm.scouts.Label};
truth.state_networks = p.state_networks;
truth.state_masks = masks;
truth.state_lags = lags;
truth.subjects = subjects;
truth.created = char(datetime('now'));
truth.labels_rate_hz = 100;
truth.channels = fm.labels;
truth.montage = S.montages{1};
save(fullfile(p.out_dir, 'truth.mat'), 'truth');

occ_true = vertcat(subjects.occupancy_sampled);
Ts = table(string({subjects.id})', string({subjects.group})', [subjects.n_segments]', ...
    [subjects.mean_segment_s]', [subjects.iaf]', 'VariableNames', {'id', 'group', 'n_segments', ...
    'mean_segment_s', 'iaf'});
for k = 1:K
    Ts.(sprintf('occupancy_state%d_%s', k, p.state_networks{k})) = occ_true(:, k);
end
writetable(Ts, fullfile(p.out_dir, 'truth_subjects.csv'));
sim.simulate_subject_table(truth, fullfile(p.out_dir, 'subject_table.csv'));
end

function x = dirichlet(a, rs)
y = arrayfun(@(ai) gamrnd_rs(ai, rs), a);
x = y / sum(y);
end

function y = gamrnd_rs(a, rs)
% Marsaglia-Tsang gamma variate with a given stream (shape a >= 1)
d = a - 1 / 3;  c = 1 / sqrt(9 * d);
while true
    z = randn(rs);  v = (1 + c * z) ^ 3;
    if v > 0 && log(rand(rs)) < 0.5 * z ^ 2 + d - d * v + d * log(v)
        y = d * v;
        return
    end
end
end
