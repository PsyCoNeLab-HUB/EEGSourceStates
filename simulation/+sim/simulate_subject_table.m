function T = simulate_subject_table(truth, file, seed)
%SIMULATE_SUBJECT_TABLE Simulated phenotype table for the subjects of a dataset.
%   T = sim.simulate_subject_table(truth, file) writes a semicolon-separated
%   CSV with the column layout of a clinical study's subject table: ID;
%   group; gender; age; onset age (years); illness duration (months);
%   CPZ_equival; premorbid_IQ; the 10 MCCB test and 8
%   domain T-scores (MCCB_*_TSCR); PSYRATS_AudHall_Scale;
%   PSYRATS_Delusion_Scale; BNSS_Motiv-Pleasure_Deficit;
%   BNSS_EmotExpress_Deficit; TLC; PSP.
%   ALL VALUES ARE SIMULATED. Built-in structure, so that stage 4 can be
%   checked against known answers:
%   - controls have no clinical scores (empty cells);
%   - MCCB: controls mean 50, patients mean 40 (SD 10), domains correlated;
%   - age: controls 22 +/- 3, patients 21 +/- 3 years; gender balanced;
%   - in the patient group (last group), PSYRATS_AudHall_Scale correlates
%     with the true occupancy of state 2 (truth.params.table.planted_r);
%     every other score is unrelated to the EEG;
%   - truth.params.table.missing_mccb patients have no MCCB scores.
%   truth may also be a struct with fields id and group (cells) only, e.g.
%   the IDs of real recordings; then nothing is planted.

if nargin < 3, seed = 7; end
rs = RandStream('mrg32k3a', 'Seed', seed);
if isfield(truth, 'subjects')
    ids = string({truth.subjects.id})';
    grp = string({truth.subjects.group})';
    groups = string(truth.params.groups);
    occ = vertcat(truth.subjects.occupancy_sampled);
    planted_r = truth.params.table.planted_r;
    n_missing = truth.params.table.missing_mccb;
else
    ids = string(truth.id(:));
    grp = string(truth.group(:));
    groups = unique(grp, 'stable');
    if isfield(truth, 'groups'), groups = string(truth.groups); end
    occ = [];
    planted_r = 0;
    n_missing = 0;
end
n = numel(ids);
isP = grp == groups(end);                           % patients = last group
nan_unless_P = @(v) setnan(v, ~isP);
clip = @(v, lo, hi) min(hi, max(lo, round(v)));

T = table(ids, grp, 'VariableNames', {'ID', 'group'});
g = ["women"; "men"];
T.gender = g(1 + (rand(rs, n, 1) > 0.5));
T.age = clip(22 - isP + 3 * randn(rs, n, 1), 18, 40);
T.('onset age (years)') = nan_unless_P(T.age - clip(1 + 2 * rand(rs, n, 1), 0, 3));
T.('illness duration (months)') = nan_unless_P(clip(12 + 6 * randn(rs, n, 1), 1, 36));
T.CPZ_equival = nan_unless_P(clip(330 + 80 * randn(rs, n, 1), 50, 800));
T.premorbid_IQ = clip(112 - 3 * isP + 10 * randn(rs, n, 1), 70, 140);

tests = {'TMT', 'BACSSC', 'HVLTR', 'WMS3SS', 'LNS', 'NAB', 'BVMTR', 'FLUEN', 'MSCEITME', 'CPTIP'};
domains = {'SPEED', 'ATT_VIG', 'WM', 'VERB', 'VIS', 'RPS', 'SOCCOG', 'OVERALL'};
general = randn(rs, n, 1);
pidx = find(isP);
miss = pidx(randperm(rs, numel(pidx), min(n_missing, numel(pidx))));
for c = [tests, domains]
    v = clip(50 - 10 * isP + 10 * (0.6 * general + 0.8 * randn(rs, n, 1)), 20, 80);
    v(miss) = NaN;
    T.(['MCCB_' c{1} '_TSCR']) = v;
end

z = randn(rs, n, 1);
if ~isempty(occ) && planted_r ~= 0
    o = occ(:, 2);
    o = (o - mean(o(isP))) / std(o(isP));
    z = planted_r * o + sqrt(1 - planted_r ^ 2) * z;   % correlation planted_r in patients
end
T.PSYRATS_AudHall_Scale = nan_unless_P(clip(24 + 6 * z, 0, 44));
T.PSYRATS_Delusion_Scale = nan_unless_P(clip(12 + 5 * randn(rs, n, 1), 0, 24));
T.('BNSS_Motiv-Pleasure_Deficit') = nan_unless_P(clip(17 + 7 * randn(rs, n, 1), 0, 42));
T.BNSS_EmotExpress_Deficit = nan_unless_P(clip(12 + 6 * randn(rs, n, 1), 0, 18));
T.TLC = nan_unless_P(clip(21 + 3 * randn(rs, n, 1), 0, 60));
T.PSP = nan_unless_P(clip(50 + 12 * randn(rs, n, 1), 1, 100));
if nargin >= 2 && ~isempty(file)
    writetable(T, file, 'Delimiter', ';');
end
end

function v = setnan(v, m)
v(m) = NaN;
end
