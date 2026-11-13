function [res, note] = extract_sequence_features(opt, ind_tw, n_subs)
%EXTRACT_SEQUENCE_FEATURES Markov and information features of each recording's state sequence.
%   [res, note] = extract_sequence_features(opt, ind_tw, n_subs)
%   opt.cCAT       number of states
%   opt.pieces     (optional) cell, per recording: the continuous piece of
%                  each window; no transition is counted across a cut
%   opt.ids        the recordings' IDs: each recording's surrogates have
%                  their own seed, from opt.seed and the ID, so a feature
%                  does not depend on the order or the group of the recordings
%   opt.seed       the run's seed (S.seed)
%   opt.n_windows  the windows of each recording used: the first
%                  n_windows ([] = all). A recording with fewer gets NaN
%   opt.n_surr     first-order Markov surrogates of each recording
%                  (S.sequence_surrogates): the syntax test, G0 of memory
%                  and nonstationarity, the bias of switch entropy and returns
%   opt.min_run    the shortest run the labels can have: 1 (raw labels,
%                  default), the smoothing's minTime + 1 (smoothed labels):
%                  the floor of the dwell reference; above 1, no
%                  nonstationarity (sequence_measures)
%   ind_tw{s}      1 x nWindows state labels of recording s
%   res            one cell per recording for each field: Memory,
%                  Irreversibility, ReturnEnrichment, SwitchEntropy,
%                  NonStationarity, CoverageEntropy, SyntaxZ (scalars),
%                  DwellCoVRatio (1 x K) - the features tested by stage 4
%                  (sequence_measures gives their definitions) - and, for the
%                  record, NWindows, NSwitches, MemoryP, IrreversibilityP,
%                  NonStationarityP, SyntaxP (the tests' chi-square or
%                  surrogate p of each recording)
%   note           a line on the measures that could not be computed
%
%   Every recording is cut to the same number of windows first
%   (S.sequence_windows, the shortest recording's by default), because the
%   plug-in entropies and the G statistics of the windows depend on the
%   length of the sequence. The switches are not equalised: their number
%   follows the switching rate, and the measures on the switches are
%   bias-corrected for it instead (G0 of the surrogates; the surrogates'
%   bias of switch entropy and returns).
K = opt.cCAT;
o = struct('n_surr', 200, 'n_blocks', 10, 'word_length', 3, 'min_counts', 10, 'min_run', 1);
if isfield(opt, 'n_surr') && ~isempty(opt.n_surr), o.n_surr = opt.n_surr; end
if isfield(opt, 'min_run') && ~isempty(opt.min_run), o.min_run = max(1, opt.min_run); end
nw = [];
if isfield(opt, 'n_windows'), nw = opt.n_windows; end
names = {'Memory', 'memory'; 'Irreversibility', 'irreversibility'; 'ReturnEnrichment', 'return_log2'; ...
    'SwitchEntropy', 'switch_entropy'; 'NonStationarity', 'nonstationarity'; ...
    'CoverageEntropy', 'coverage_entropy'; 'SyntaxZ', 'syntax_z'; 'DwellCoVRatio', 'dwell_cov_ratio'; ...
    'NWindows', 'n_windows'; 'NSwitches', 'n_switches'; 'MemoryP', 'memory_p'; ...
    'IrreversibilityP', 'irreversibility_p'; 'NonStationarityP', 'nonstationarity_p'; 'SyntaxP', 'syntax_p'};
for f = 1:size(names, 1), res.(names{f, 1}) = cell(1, n_subs); end
short = 0;  no_syntax = 0;  sw = nan(1, n_subs);
for s = 1:n_subs
    lab = double(ind_tw{s}(:)');
    pc = ones(size(lab));
    if isfield(opt, 'pieces') && numel(opt.pieces) >= s, pc = double(opt.pieces{s}(:)'); end
    if ~isempty(nw)
        if numel(lab) < nw
            lab = [];  short = short + 1;
        else
            lab = lab(1:nw);  pc = pc(1:nw);
        end
    end
    b = [0, find(diff(pc(1:numel(lab))) ~= 0), numel(lab)];    % the pieces
    segs = arrayfun(@(i) lab(b(i) + 1:b(i + 1)), 1:numel(b) - 1, 'UniformOutput', false);
    o.stream = RandStream('mt19937ar', 'Seed', recording_seed(opt.seed, opt.ids(s)));
    M = sequence_measures(segs, K, o);
    for f = 1:size(names, 1), res.(names{f, 1}){s} = M.(names{f, 2}); end
    sw(s) = M.n_switches;
    if ~isempty(lab) && isnan(M.syntax_z), no_syntax = no_syntax + 1; end
end
note = '';
if short > 0
    note = sprintf('%d of %d recording(s) shorter than %d windows: NaN. ', short, n_subs, nw);
end
if no_syntax > 0
    note = sprintf(['%sSyntaxZ not computed for %d of %d recording(s): fewer than %d switches (%d per cell ' ...
        'of the %d^%d table of words of %d states; median %g switches)'], note, no_syntax, n_subs, ...
        o.min_counts * K ^ o.word_length, o.min_counts, K, o.word_length, o.word_length, median(sw, 'omitnan'));
end
if o.min_run > 1
    note = strtrim(sprintf(['%s%sNonStationarity not computed: no run of these labels is shorter than %d ' ...
        'windows, which first-order surrogates do not reproduce'], note, repmat('; ', 1, ~isempty(note)), o.min_run));
end
note = strtrim(note);
end

function seed = recording_seed(seed0, id)
% the run's seed and the recording's ID: the same recording gets the same surrogates in every run
% (a polynomial hash of the ID's bytes, exact in double precision, the same with or without Java)
h = 0;
for c = double(unicode2native(char(string(id)), 'UTF-8'))
    h = mod(h * 31 + c, 2 ^ 31 - 1);
end
seed = mod(double(seed0) + h, 2 ^ 32);
end
