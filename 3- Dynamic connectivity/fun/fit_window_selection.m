function F = fit_window_selection(sub_trials, setting, seed)
%FIT_WINDOW_SELECTION The windows the states are fitted on (S.fit_windows).
%   F = fit_window_selection(sub_trials, setting, seed) with sub_trials the
%   number of windows of each recording (in the order of the windows) and
%   setting S.fit_windows:
%   'all'     every window (the default): F.all = true
%   'equal'   the same number of windows from each recording, as many as
%             the recording with the fewest has
%   n         n windows from each recording (at most as many as the
%             recording with the fewest has: then that number, as 'equal')
%   The windows of each recording are drawn at random without replacement,
%   seeded (seed: a RandStream of its own, the recordings in their order,
%   so the same recordings and seed draw the same windows), and kept in
%   time order. This is the Microstate EEGlab toolbox's selection of the
%   same number of random GFP peaks from every recording before the
%   clustering (pop_micro_selectdata, 'Npeaks', capped at the smallest
%   number of peaks; Poulsen et al. 2018): every recording weighs the same
%   in the state maps, whatever its length. The windows left out are then
%   labelled with the maps as every window is (backfitting).
%   F.all (true when every window is used), F.selected (logical, windows x
%   1), F.per_recording (windows used of each recording), F.index (cell:
%   the windows used of each recording, numbered within it), F.n (windows
%   used in all), F.setting.
sub_trials = double(sub_trials(:));
n_rec = numel(sub_trials);
F = struct('all', true, 'selected', true(sum(sub_trials), 1), 'per_recording', sub_trials, ...
    'index', {arrayfun(@(m) (1:m)', sub_trials, 'UniformOutput', false)}, 'n', sum(sub_trials), 'setting', setting);
if ischar(setting) || isstring(setting)
    setting = char(setting);
    if strcmp(setting, 'all'), return; end
    if ~strcmp(setting, 'equal')
        error('fit_window_selection:setting', 'S.fit_windows is ''all'', ''equal'' or a number of windows, not ''%s''', setting);
    end
    m = min(sub_trials);
else
    if ~(isscalar(setting) && isnumeric(setting) && setting >= 1 && setting == round(setting))
        error('fit_window_selection:setting', 'S.fit_windows is ''all'', ''equal'' or a number of windows (a positive integer)');
    end
    m = min(setting, min(sub_trials));
end
if all(sub_trials == m), return; end                 % every recording already has m windows: all of them
rs = RandStream('mrg32k3a', 'Seed', seed);
stop = cumsum(sub_trials);
start = stop - sub_trials + 1;
F.all = false;
F.selected = false(stop(end), 1);
for s = 1:n_rec
    k = sort(randperm(rs, sub_trials(s), m))';
    F.index{s} = k;
    F.selected(start(s) - 1 + k) = true;
end
F.per_recording = repmat(m, n_rec, 1);
F.n = m * n_rec;
end
