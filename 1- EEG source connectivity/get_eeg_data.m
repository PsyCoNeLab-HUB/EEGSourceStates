function eeg = get_eeg_data(file, S, montage_labels)
%GET_EEG_DATA Read one recording, in any format FieldTrip reads, and cut the analysed segment.
%   eeg = get_eeg_data(file, S) with S from pipeline_settings.
%   eeg = get_eeg_data(file, S, montage_labels): the channels of the file
%   that match these labels (the cap's, get_ftElec; with S.channel_subset,
%   as get_eeg_montage matches them) are the EEG channels: only they decide
%   the cuts at non-finite samples and flat stretches, the channels left
%   out as entirely non-finite and the units reported. Other channels of
%   the file (EOG, ECG, a status or trigger channel), which stage 1 leaves
%   out, do not cut the EEG (a NaN stretch in an ECG channel would cut
%   every channel). Without montage_labels, or when none matches, every channel.
%   Here:
%   - any format FieldTrip reads (ft_read_header / ft_read_data /
%     ft_read_event): EEGLAB .set (data inside or in a .fdt), EDF/BDF,
%     BrainVision, FIF, EGI .mff (a folder), ...; continuous or epoched;
%     the file itself only: BIDS sidecars (<stem>.json, _channels.tsv,
%     _events.tsv) are not read ('readbids', 'no'), so the rate, labels,
%     units and events are the file's own, and a changed sidecar can
%     neither change the outputs nor be missed by their key (settings_key
%     leaves sidecars out of a recording's fingerprint);
%   - a continuous file is read from the analysed segment only (S.core_start,
%     S.core_duration), with 1 s more on each side, not whole: a long file
%     (hours, many channels) is not held whole in memory. The channels
%     without any finite sample and the step of the values of a file of
%     integers converted to floats are those of the part read; epoched
%     files are read whole;
%   - the data are in microvolts: channels whose unit is V, mV or nV are
%     converted (FIF files are in V). The unit is FieldTrip's hdr.chanunit;
%     for BrainVision the unit of each channel in the .vhdr (FieldTrip
%     always says uV, though the values are in the .vhdr's unit), for BDF
%     the file's PhysDim when FieldTrip says 'unknown'. A unit that is
%     unknown or missing (EEGLAB files often) is taken as microvolts. The
%     units read and the factors applied are in eeg.info (unit,
%     unit_scale); a median channel SD below 0.01 or above 10,000 µV after
%     this gives a warning (get_eeg_data:amplitude: are the units right?).
%     Connectivity does not depend on the unit; band power does;
%   - the sampling rate is checked against S.srate (when set), and the data
%     resampled to S.resample (when set);
%   - discontinuities are kept apart: EEGLAB 'boundary' events (rejected
%     stretches; also the numeric boundary type -99 of EEGLAB files saved
%     with numeric event types) and the other events of S.boundary_events
%     (BrainVision 'New Segment'), and, for epoched files, the epoch
%     limits split the data into continuous pieces, which are filtered and
%     windowed separately by run_pipeline (no window or filter crosses a
%     cut);
%   - stretches marked bad by events are removed: events whose type or
%     value matches S.bad_events (default {'bad*'}, case ignored, * any
%     text: MNE's BAD_ annotations, BrainVision Analyzer's 'Bad Interval'),
%     as FieldTrip reads them from EEGLAB events, EDF+ annotations and
%     BrainVision markers, over their duration (a zero duration: a cut at
%     that sample, like MNE's 'BAD boundary'). FIF files: FieldTrip reads
%     no annotations, so their BAD_ spans are not removed (export the
%     recording from MNE to EEGLAB, EDF or BrainVision, where they become
%     events, or remove the spans before);
%   - samples that are NaN or Inf (stretches marked bad, e.g. by EEGLAB or
%     FieldTrip) are cuts like boundary events: the bad stretch is removed and
%     the data on each side are separate pieces; a channel with no finite
%     sample is left out (one NaN sample would make a whole piece NaN);
%   - stretches of at least 0.1 s in which every channel stays exactly
%     constant (blanked or held data, e.g. a rejected stretch filled with
%     its last value) are cut the same way: there is no EEG in them, and
%     their zero band-passed signal would give infinite wPLI values that
%     stop the states;
%   - the analysed segment is [S.core_start, S.core_start + S.core_duration]
%     s (the whole recording when S.core_duration is empty).
%   eeg.data      nChannels x nSamples (double, µV), pieces one after the other
%   eeg.label     channel labels of the file
%   eeg.srate     sampling rate of eeg.data
%   eeg.segments  nPieces x 2: first and last sample of each continuous piece in eeg.data
%   eeg.onset_s   nPieces x 1: time of each piece's first sample in the recording (s)
%   eeg.info      file, format, original rate, duration, number of cuts,
%                 seconds of the analysed segment removed as non-finite
%                 (nan_s), as flat (flat_s) and as marked bad by events
%                 (bad_s; n_bad_events), channels left out as entirely
%                 non-finite (nan_channels), the units of the EEG channels
%                 (unit) and the factors that made them µV (unit_scale),
%                 the step on which the values of the EEG channels sit
%                 (quantisation_step, µV, the largest, and
%                 quantisation_step_min, the smallest; NaN when none),
%                 where it was found (quantisation_source: 'header' for
%                 EDF, BDF and BrainVision files of integers, 'values' for
%                 a file of integers converted to floats without further
%                 processing, '' when none) and the variance of its
%                 rounding noise in eeg.data (quantisation_noise, µV^2:
%                 step^2 / 12, times S.resample / the file's rate when
%                 resampled to a lower rate; 0 when none), which
%                 run_pipeline's data rank does not count as signal
%   eeg.rounding_noise  nChannels x 1: that variance for each channel, from
%                 its own step (µV^2; 0 for a channel without a step), for
%                 the data rank of channels of different steps
%                 (connectivity.channel_rank)

if nargin < 3, montage_labels = {}; end
if ~isfield(S, 'bad_events'), S.bad_events = {'bad*'}; end
fmt = ft_filetype(file);
discontinuous_edf(file);
hdr = ft_read_header(file, 'readbids', 'no');            % the file's own header, not its BIDS sidecars
fs0 = hdr.Fs;
if ~isempty(S.srate) && abs(fs0 - S.srate) > 1e-6
    error('get_eeg_data:srate', '%s: sampling rate %g Hz, settings say %g Hz (set S.srate = [] to accept any rate)', ...
        file, fs0, S.srate);
end
nt = max(1, hdr.nTrials);                                 % epochs (1 = continuous)
ns = hdr.nSamples;                                        % samples per epoch
n_file = nt * ns;
% a continuous file is read from the analysed segment (S.core_start,
% S.core_duration) only, with a margin of 1 s on each side, so that a long
% file is not held whole in memory; what is measured at the segment's
% edges (flat stretches of 0.1 s) is as in the whole file. Epoched files are
% read whole. off: the samples of the file before the part read
off = 0;
b1 = n_file;
if nt == 1 && (S.core_start > 0 || ~isempty(S.core_duration))
    margin = ceil(fs0);
    off = max(0, floor(S.core_start * fs0) - margin);
    if ~isempty(S.core_duration), b1 = min(n_file, ceil((S.core_start + S.core_duration) * fs0) + margin); end
    off = min(off, max(0, b1 - 1));
end
if off > 0 || b1 < n_file
    dat = ft_read_data(file, 'header', hdr, 'begsample', off + 1, 'endsample', b1, 'checkboundary', false);
else
    dat = ft_read_data(file, 'header', hdr, 'checkboundary', false);
end
dat = reshape(double(dat), size(dat, 1), []);             % chan x samples, epochs one after the other
label = hdr.label(:);
% the EEG channels: those of the cap (as get_eeg_montage matches them)
use = true(numel(label), 1);
if ~isempty(montage_labels)
    w = warning('off', 'get_eeg_montage:mixed_reference');   % run_pipeline gives it, once
    rows = get_eeg_montage((1:numel(label))', label, montage_labels, S.channel_subset);
    warning(w);
    if ~isempty(rows), use(:) = false;  use(rows) = true; end
end
% units: microvolts
[unit, scale] = channel_units(file, fmt, hdr);
if any(scale ~= 1), dat = dat .* scale; end
step = header_step(fmt, hdr) .* scale;                   % files of integers: the step of their values (µV)
% channels without any finite sample are left out
dead = use & all(~isfinite(dat), 2);
nan_channels = label(dead);
if any(dead)
    warning('get_eeg_data:nan_channel', '%s: channel(s) %s have no finite sample and are left out', ...
        file, strjoin(nan_channels, ', '));
    dat = dat(~dead, :);  label = label(~dead);  use = use(~dead);
    unit = unit(~dead);  scale = scale(~dead);  step = step(~dead);
end
% the other EEG channels: a step found in their values (a file of integers
% converted to floats without further processing)
from_header = isfinite(step);
for i = find(use & ~from_header)'
    step(i) = value_step(dat(i, :));
end
n = size(dat, 2);
% the analysed segment, in samples of the file (removed seconds are counted there)
t0 = S.core_start;
t1 = inf;
if ~isempty(S.core_duration), t1 = t0 + S.core_duration; end
tf = (off + (0:n - 1)) / fs0;
in_core = tf >= t0 - 1e-9 & tf < t1 - 1e-9;
% continuous pieces: epochs, then cuts at boundary events and at bad
% events without duration; spans of bad events with a duration removed
cuts = (1:nt - 1)' * ns;                                  % last sample of each epoch
try
    ev = ft_read_event(file, 'header', hdr, 'readbids', 'no');   % the file's own events, not _events.tsv
catch err
    ev = [];
    if ~isempty(S.boundary_events) || ~isempty(S.bad_events)
        warning('get_eeg_data:events', '%s: events could not be read (%s); no cuts from events', file, err.message);
    end
end
nb_boundaries = 0;
marked = false(1, n);                                     % spans of bad events
n_bad_events = 0;
if ~isempty(ev)
    is_b = arrayfun(@(e) is_boundary(e, S.boundary_events, strcmp(fmt, 'eeglab_set')), ev(:)');
    b = round([ev(is_b).sample]);
    nb_boundaries = nnz(b > 1 & b < n_file);              % in the file
    b = b - off;                                          % in the part read
    b = b(b > 1 & b < n);
    is_bad = ~is_b & arrayfun(@(e) matches_pattern(e.type, S.bad_events) || ...
        matches_pattern(e.value, S.bad_events), ev(:)');
    for e = find(is_bad)
        s = round(ev(e).sample) - off;
        if ~(isnumeric(s) && isscalar(s) && isfinite(s)), continue; end
        d = 0;
        if isfield(ev, 'duration') && isnumeric(ev(e).duration) && isscalar(ev(e).duration) && ...
                isfinite(ev(e).duration)
            d = round(ev(e).duration);
        end
        if d >= 1
            marked(max(1, s):min(n, s + d - 1)) = true;
        elseif s > 1 && s < n
            b(end + 1) = s; %#ok<AGROW>                   % a marker without duration: a cut
        end
    end
    n_bad_events = nnz(is_bad);
    cuts = unique([cuts; b(:) - 1]);                      % piece ends just before the boundary sample
end
seg = [[1; cuts + 1], [cuts; n]];
seg = seg(seg(:, 2) >= seg(:, 1), :);
% non-finite samples (in an EEG channel) are cut out: each piece is split
% into its runs of finite samples
nonfinite = any(~isfinite(dat(use, :)), 1);
nan_s = nnz(nonfinite & in_core) / fs0;
% flat stretches: every EEG channel unchanged for at least 0.1 s (no EEG there)
same = [false, all(diff(dat(use, :), 1, 2) == 0, 1)];   % equal to the previous sample in every channel
d = diff([false, same, false]);
st = find(d == 1);  en = find(d == -1) - 1;              % runs of repeated samples
flat = false(1, n);
for k = find(en - st + 2 >= round(0.1 * fs0))            % the run plus the sample it repeats
    flat(st(k) - 1:en(k)) = true;
end
flat_s = nnz(flat & ~nonfinite & in_core) / fs0;
if flat_s > 0
    warning('get_eeg_data:flat', '%s: %.2f s in which every channel is constant cut out', file, flat_s);
end
bad_s = nnz(marked & ~nonfinite & ~flat & in_core) / fs0;
if n_bad_events > 0
    warning('get_eeg_data:bad_events', '%s: %d event(s) marking bad data (S.bad_events): %.2f s of the analysed segment cut out', ...
        file, n_bad_events, bad_s);
end
bad = nonfinite | flat | marked;
if any(bad)
    good = {};
    for k = 1:size(seg, 1)
        r = seg(k, 1):seg(k, 2);
        g = ~bad(r);
        st = r(find(diff([false, g]) == 1));
        en = r(find(diff([g, false]) == -1));
        good{end + 1} = [st(:), en(:)]; %#ok<AGROW>
    end
    seg = vertcat(good{:});
    if nan_s > 0
        warning('get_eeg_data:nan', '%s: %.2f s of non-finite samples cut out (%d pieces left)', file, nan_s, size(seg, 1));
    end
end
onset = (seg(:, 1) - 1 + off) / fs0;                      % s from the start of the file

% analysed segment (in seconds of the recording)
pieces = {};
keep_onset = [];
for k = 1:size(seg, 1)
    tk = onset(k) + (0:seg(k, 2) - seg(k, 1)) / fs0;      % time of each sample of the piece
    in = tk >= t0 - 1e-9 & tk < t1 - 1e-9;
    if nnz(in) > 1
        idx = seg(k, 1) - 1 + find(in);
        pieces{end + 1} = dat(:, idx); %#ok<AGROW>
        keep_onset(end + 1, 1) = tk(find(in, 1)); %#ok<AGROW>
    end
end
if isempty(pieces)
    error('get_eeg_data:empty', '%s: no data between %g and %g s', file, t0, t1);
end
available = sum(cellfun(@(p) size(p, 2), pieces)) / fs0;
if ~isempty(S.core_duration) && available < S.core_duration - 1 / fs0
    if nb_boundaries == 0 && nt == 1 && nan_s == 0 && flat_s == 0 && n_bad_events == 0
        error('get_eeg_data:short', '%s is %.1f s long from %g s, shorter than the %g s analysed', ...
            file, available, t0, S.core_duration);
    end
    warning('get_eeg_data:short', '%s: %.1f s of usable data between %g and %g s (cuts, epochs or bad samples)', ...
        file, available, t0, t1);
end
% units: a cleaned EEG has channel SDs of a few to a few hundred µV
sd = median(cellfun(@(p) median(std(p(use, :), 0, 2, 'omitnan')), pieces));
if sd < 0.01 || sd > 1e4
    warning('get_eeg_data:amplitude', ['%s: median channel SD %.3g µV after reading (unit %s): are the units ' ...
        'right? (power depends on them; connectivity does not)'], file, sd, strjoin(unique(unit(use)), ', '));
end

% resampling (each piece separately: the anti-aliasing filter must not cross a cut)
fs = fs0;
if ~isempty(S.resample) && abs(S.resample - fs0) > 1e-6
    [p, q] = rat(S.resample / fs0, 1e-9);
    for k = 1:numel(pieces)
        pieces{k} = resample(pieces{k}', p, q)';
    end
    fs = fs0 * p / q;
end
len = cellfun(@(x) size(x, 2), pieces);
eeg.data = [pieces{:}];
eeg.label = label;
eeg.srate = fs;
eeg.segments = [cumsum([1, len(1:end - 1)])', cumsum(len)'];
eeg.onset_s = keep_onset;
[~, name, ext] = fileparts(file);
% the rounding of files of integers: the largest step of the EEG channels;
% its noise (uniform, variance step^2 / 12) in eeg.data, of the file's
% rate or less after resampling to a lower rate (the anti-aliasing filter
% keeps the share fs / fs0 of a white noise)
q = max([step(use); NaN], [], 'omitnan');
q_source = '';
if isfinite(q)
    q_source = 'values';
    if any(from_header(use)), q_source = 'header'; end
end
q_noise = 0;
if isfinite(q), q_noise = q ^ 2 / 12 * min(1, fs / fs0); end
q_min = min([step(use); NaN], [], 'omitnan');
% each channel's own rounding noise: channels of different steps (an
% auxiliary channel of a wider range labelled as EEG) are counted each
% with its own (connectivity.channel_rank)
eeg.rounding_noise = zeros(numel(label), 1);
has = isfinite(step);
eeg.rounding_noise(has) = step(has) .^ 2 / 12 * min(1, fs / fs0);
eeg.info = struct('file', [name ext], 'format', fmt, 'srate_file', fs0, 'srate', fs, ...
    'duration_file_s', n_file / fs0, 'analysed_s', size(eeg.data, 2) / fs, 'n_pieces', numel(pieces), ...
    'n_boundaries', nb_boundaries, 'n_epochs', nt, 'nan_s', nan_s, 'flat_s', flat_s, 'bad_s', bad_s, ...
    'n_bad_events', n_bad_events, 'nan_channels', {nan_channels}, ...
    'unit', strjoin(unique(unit(use)), ' '), 'unit_scale', unique(scale(use))', ...
    'quantisation_step', q, 'quantisation_step_min', q_min, 'quantisation_source', q_source, ...
    'quantisation_noise', q_noise);
end

function q = header_step(fmt, hdr)
% the step of each channel's values in the file's unit, from the header of
% files that store integers; NaN otherwise. EDF and BDF: each signal's
% physical range over its digital range (FieldTrip's Cal), matched by
% label; BrainVision INT_16 and INT_32: each channel's resolution
nc = numel(hdr.label);
q = nan(nc, 1);
if ~isfield(hdr, 'orig') || ~isstruct(hdr.orig), return; end
o = hdr.orig;
if ismember(fmt, {'edf', 'biosemi_bdf'}) && isfield(o, 'Cal') && isfield(o, 'Label')
    [found, k] = ismember(hdr.label(:), cellstr(o.Label));
    q(found) = o.Cal(k(found));
elseif startsWith(fmt, 'brainvision') && isfield(o, 'BinaryFormat') && isfield(o, 'resolution') && ...
        startsWith(upper(strtrim(char(o.BinaryFormat))), 'INT') && numel(o.resolution) == nc
    q = double(o.resolution(:));
end
q = abs(double(q(:)));
q(~(q > 0)) = NaN;
end

function q = value_step(x)
% the step on which the values of a channel sit, NaN when there is none:
% the smallest gap between distinct values, refined over their range,
% when every distinct value is a whole number of steps from the smallest
% (within 5% of a step) and the step is more than 100 times the rounding
% of 32-bit floats at the largest value. Processed data (filtered,
% re-referenced over channels of different steps, ICA-cleaned) have dense
% values and no step
q = NaN;
x = x(isfinite(x));
if numel(x) > 2 ^ 20, x = x(round(linspace(1, numel(x), 2 ^ 20))); end
res = 100 * double(eps('single')) * max(abs(x));
u = unique(x(1:min(end, 4096)));                         % a first look: dense values end it
if numel(u) > 2 && min(diff(u)) <= res, return; end
u = unique(x);
if numel(u) < 3, return; end
q0 = min(diff(u));
if q0 <= res, return; end
q1 = (u(end) - u(1)) / round((u(end) - u(1)) / q0);
r = (u - u(1)) / q1;
if max(abs(r - round(r))) < 0.05, q = q1; end
end

function tf = is_boundary(e, list, eeglab)
% an event of S.boundary_events (type or value, case ignored); in EEGLAB
% files also the numeric boundary type -99 (EEGLAB's boundary when the
% event types are numbers), when 'boundary' is listed
tf = matches_any(e.type, list) || matches_any(e.value, list);
if ~tf && eeglab && any(strcmpi(list, 'boundary'))
    tf = (isnumeric(e.value) && isscalar(e.value) && e.value == -99) || ...
         (ischar(e.value) && strcmp(strtrim(e.value), '-99'));
end
end

function tf = matches_any(v, list)
tf = (ischar(v) || isstring(v)) && any(strcmpi(strtrim(char(v)), list));
end

function tf = matches_pattern(v, list)
% v matches one of the patterns (case ignored, * any text)
tf = false;
if isempty(list) || ~(ischar(v) || isstring(v)) || strlength(string(v)) == 0, return; end
p = strcat('^', regexptranslate('wildcard', cellstr(list)), '$');
tf = any(~cellfun(@isempty, regexpi(strtrim(char(v)), p, 'once')));
end

function [unit, scale] = channel_units(file, fmt, hdr)
% the unit of each channel and the factor that makes it µV (1 when unknown)
nc = numel(hdr.label);
unit = repmat({'unknown'}, nc, 1);
if isfield(hdr, 'chanunit') && numel(hdr.chanunit) == nc
    unit = cellstr(string(hdr.chanunit(:)));
end
if startsWith(fmt, 'brainvision')
    % FieldTrip ignores the unit field of the .vhdr ("Ch1=Fp1,,0.1,µV") and
    % always says uV, but the resolution, which it applies, is in that unit
    [folder, stem] = fileparts(file);
    v = vhdr_units(fullfile(folder, [stem '.vhdr']), nc);
    if ~isempty(v), unit = v; end
elseif strcmp(fmt, 'biosemi_bdf') && isfield(hdr, 'orig') && isfield(hdr.orig, 'PhysDim')
    p = strtrim(cellstr(hdr.orig.PhysDim));
    if numel(p) >= nc
        unknown = strcmpi(unit, 'unknown');
        unit(unknown) = p(unknown);
    end
end
unit = strtrim(unit);
unit(cellfun(@isempty, unit)) = {'unknown'};
scale = cellfun(@microvolt_factor, unit);
scale(isnan(scale)) = 1;                                  % unknown: taken as µV
end

function f = microvolt_factor(u)
% µV per unit; NaN when the unit is not a voltage
u = lower(strtrim(char(u)));
u = regexprep(u, '^[^\x00-\x7f]+v', 'uv');                % µV, μV, in any encoding
u = regexprep(u, '^micro', 'u');
switch u
    case {'uv', 'uvolt', 'uvolts'}, f = 1;
    case {'v', 'volt', 'volts'}, f = 1e6;
    case {'mv', 'millivolt', 'millivolts'}, f = 1e3;
    case {'nv', 'nanovolt', 'nanovolts'}, f = 1e-3;
    otherwise, f = NaN;
end
end

function unit = vhdr_units(vhdr, nc)
% units of the channels of a BrainVision header ([Channel Infos], 4th field;
% microvolts when it is empty, as the format defines)
unit = {};
if ~isfile(vhdr), return; end
txt = strtrim(splitlines(string(fileread(vhdr))));
unit = repmat({'uV'}, nc, 1);
section = "";
for i = 1:numel(txt)
    if startsWith(txt(i), "["), section = lower(txt(i)); continue; end
    if section ~= "[channel infos]", continue; end     % not [Coordinates], whose lines are also Ch<n>=
    t = regexp(char(txt(i)), '^Ch(\d+)=(.*)$', 'tokens', 'once');
    if isempty(t), continue; end
    k = str2double(t{1});
    f = strsplit(t{2}, ',', 'CollapseDelimiters', false);   % Fp1,,0.1,µV: the empty reference is a field
    if k >= 1 && k <= nc && numel(f) >= 4 && ~isempty(strtrim(f{4}))
        unit{k} = strtrim(f{4});
    end
end
end

function discontinuous_edf(file)
% EDF+D and BDF+D files (edf_discontinuous: data records with gaps between
% them) are read by FieldTrip as one continuous signal, so filters and
% windows would run across the gaps: the run stops
kind = edf_discontinuous(file);
if ~isempty(kind)
    error('get_eeg_data:discontinuous', ['%s is %s (discontinuous: gaps between its data records), which is read ' ...
        'as one continuous signal: export it as continuous data with each gap marked by a boundary event ' ...
        '(EEGLAB .set), or as one file per continuous stretch'], file, kind);
end
end
