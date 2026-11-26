function tests = test_stage1
%TEST_STAGE1 Tests of stage 1 (EEG files -> source connectivity).
%   From the pipeline folder:  results = runtests('tests');  table(results)
%   Uses one of the tests' recordings (example_recordings: a recording of
%   the OpenNeuro example, or a simulated stand-in when it is not there), converted to
%   other formats in a temporary folder; the tests that simulate recordings
%   use the 61-channel cap shipped with the pipeline (EEGLAB_61).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
tc.TestData.S = setup_toolboxes(dev_settings());
tc.TestData.tmp = tempname;
mkdir(tc.TestData.tmp);
[tc.TestData.data, ~, files] = example_recordings(tc.TestData.S);   % recordings of the OpenNeuro example, or simulated ones
tc.TestData.name = files{1};
tc.TestData.set = fullfile(tc.TestData.data, files{1});
h = load(tc.TestData.set, '-mat', 'srate', 'nbchan');
tc.TestData.fs = h.srate;                                   % 1000 Hz
tc.TestData.nchan = h.nbchan;                               % 60 channels
end

function teardownOnce(tc)
rmdir(tc.TestData.tmp, 's');
end

%% Reading
function test_formats_give_the_same_data(tc)
% the .set read by FieldTrip; the same data written as BrainVision and EDF
S = tc.TestData.S;  S.core_duration = 20;  fs = tc.TestData.fs;
E = get_eeg_data(tc.TestData.set, S);
hdr = ft_read_header(tc.TestData.set);
dat = ft_read_data(tc.TestData.set);
vhdr = fullfile(tc.TestData.tmp, 'sub01.vhdr');
ft_write_data(vhdr, dat(:, 1:fs * 30), 'header', hdr, 'dataformat', 'brainvision_eeg');
Eb = get_eeg_data(vhdr, S);
verifyEqual(tc, Eb.data, E.data, 'AbsTol', 1e-4 * max(abs(E.data(:))));     % float32 on disk
verifyEqual(tc, Eb.label, E.label);
edf = fullfile(tc.TestData.tmp, 'sub01.edf');
ft_write_data(edf, dat(:, 1:fs * 30), 'header', hdr, 'dataformat', 'edf');
Ee = get_eeg_data(edf, S);
verifyEqual(tc, Ee.srate, fs);
verifyGreaterThan(tc, corr(Ee.data(:), E.data(:)), 0.9999);             % 16-bit EDF
end

function test_quantisation_step(tc)
% the step on which a file's values sit (eeg.info.quantisation_step, µV,
% the largest of the EEG channels), whose rounding noise run_pipeline's
% data rank does not count: from the header of files of integers (EDF and
% BDF: each signal's physical range over its digital range, in µV;
% BrainVision INT_16: the resolution), from the values of a file of
% integers converted to floats (a lattice with an offset), none for
% processed data; the noise variance is step^2 / 12, half of it after
% resampling to half the rate
S = tc.TestData.S;  S.core_duration = 20;  fs = tc.TestData.fs;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'simulation'));
hdr = ft_read_header(tc.TestData.set);
X = ft_read_data(tc.TestData.set);
X = double(X(:, 1:30 * fs));  lab = hdr.label(:)';
d = fullfile(tc.TestData.tmp, 'steps');
P = get_eeg_data(tc.TestData.set, S);                % processed (cleaned) float data
verifyTrue(tc, isnan(P.info.quantisation_step));
verifyEqual(tc, P.info.quantisation_source, '');
verifyEqual(tc, P.info.quantisation_noise, 0);
for fmt = {'edf', 'bdf'}
    f = sim.write_eeg(fullfile(d, ['rec_' fmt{1}]), X, fs, lab, fmt{1});
    o = ft_read_header(f).orig;
    cal = (o.PhysMax - o.PhysMin) ./ (o.DigMax - o.DigMin);
    Q = get_eeg_data(f, S);
    verifyEqual(tc, Q.info.quantisation_source, 'header', fmt{1});
    verifyEqual(tc, Q.info.quantisation_step, max(cal), 'RelTol', 1e-12, fmt{1});
    verifyEqual(tc, Q.info.quantisation_noise, max(cal) ^ 2 / 12, 'RelTol', 1e-12, fmt{1});
end
f = sim_write_edf(fullfile(d, 'millivolts'), X / 1000, fs, lab, 'mV');   % in mV: the step in µV
o = ft_read_header(f).orig;
Q = get_eeg_data(f, S);
verifyEqual(tc, Q.info.quantisation_step, 1000 * max((o.PhysMax - o.PhysMin) ./ (o.DigMax - o.DigMin)), 'RelTol', 1e-12);
f = sim.write_eeg(fullfile(d, 'int16'), X, fs, lab, 'vhdr');            % BrainVision INT_16, 0.1 µV
fid = fopen(fullfile(d, 'int16.eeg'), 'w', 'ieee-le');
fwrite(fid, max(-32768, min(32767, round(X / 0.1))), 'int16');
fclose(fid);
txt = fileread(f, 'Encoding', 'UTF-8');
txt = regexprep(strrep(txt, 'IEEE_FLOAT_32', 'INT_16'), '(Ch\d+=[^,\r\n]*),,1,', '$1,,0.1,');
fid = fopen(f, 'w', 'n', 'UTF-8');  fprintf(fid, '%s', txt);  fclose(fid);
Q = get_eeg_data(f, S);
verifyEqual(tc, Q.info.quantisation_source, 'header');
verifyEqual(tc, Q.info.quantisation_step, 0.1, 'RelTol', 1e-12);
verifyEqual(tc, Q.data, round(Q.data / 0.1) * 0.1, 'AbsTol', 1e-9);
f = sim.write_eeg(fullfile(d, 'converted'), round(X / 0.05) * 0.05 + 0.013, fs, lab, 'set');   % float32
Q = get_eeg_data(f, S);
verifyEqual(tc, Q.info.quantisation_source, 'values');
verifyEqual(tc, Q.info.quantisation_step, 0.05, 'RelTol', 1e-5);
verifyEqual(tc, Q.info.quantisation_noise, Q.info.quantisation_step ^ 2 / 12, 'RelTol', 1e-12);
S2 = S;  S2.resample = fs / 2;
Q2 = get_eeg_data(f, S2);
verifyEqual(tc, Q2.info.quantisation_noise, Q.info.quantisation_noise / 2, 'RelTol', 1e-12);
f = sim.write_eeg(fullfile(d, 'filtered'), round(X / 0.05) * 0.05 + 1e-3 * randn(size(X)), fs, lab, 'set');
verifyTrue(tc, isnan(get_eeg_data(f, S).info.quantisation_step));      % off the lattice: none
end

function test_discontinuous_edf_stops(tc)
% an EDF+D file (gaps between its data records, which FieldTrip would read
% as one signal) stops stage 1, and its input key is marked so that outputs
% made from it by an earlier version are not up to date; EDF+C is read
S = tc.TestData.S;  S.core_duration = 20;  fs = tc.TestData.fs;
hdr = ft_read_header(tc.TestData.set);
dat = ft_read_data(tc.TestData.set);
for kind = {'EDF+C', 'EDF+D'}
    edf = fullfile(tc.TestData.tmp, ['sub_' kind{1}(end) '.edf']);
    ft_write_data(edf, dat(:, 1:fs * 30), 'header', hdr, 'dataformat', 'edf');
    fid = fopen(edf, 'r+');
    fseek(fid, 192, 'bof');                                          % the 'reserved' field, bytes 193-236
    fwrite(fid, sprintf('%-44s', kind{1}), 'char');
    fclose(fid);
    [~, key] = settings_key(S, edf);
    if strcmp(kind{1}, 'EDF+C')
        verifyEmpty(tc, edf_discontinuous(edf));
        verifyEqual(tc, key, file_fingerprint({edf}));
        verifyEqual(tc, get_eeg_data(edf, S).srate, fs);
    else
        verifyEqual(tc, edf_discontinuous(edf), 'EDF+D');
        verifyEqual(tc, key, hash_text([file_fingerprint({edf}) '|discontinuous']));
        verifyError(tc, @() get_eeg_data(edf, S), 'get_eeg_data:discontinuous');
    end
end
end

function test_band_edges_and_individual_switch(tc)
% fixed and IAF-anchored band edges; individual bands only when switched on
% (S.individual_bands); the anchored set gives the classical bands at 10 Hz
opt = struct('bins', 2, 'bin_hz', 1);
alpha = struct('name', 'alpha_iaf', 'fmin', 'iaf-bins', 'fmax', 'iaf+bins');
[f1, f2, anchored] = band_edges(alpha, 9, opt);
verifyEqual(tc, [f1, f2], [7, 11]);
verifyTrue(tc, anchored);
[f1, f2] = band_edges(alpha, 9, setfield(opt, 'bins', 3)); %#ok<SFLD>
verifyEqual(tc, [f1, f2], [6, 12]);
[f1, f2, anchored] = band_edges(struct('name', 'beta1', 'fmin', 13, 'fmax', 20), 9, opt);
verifyEqual(tc, [f1, f2], [13, 20]);
verifyFalse(tc, anchored);
[f1, f2] = band_edges(alpha, NaN, opt);
verifyTrue(tc, isnan(f1) && isnan(f2));
verifyError(tc, @() band_edges(struct('name', 'x', 'fmin', 'iaf*2', 'fmax', 20), 9, opt), 'band_edges:edge');
S = tc.TestData.S;                                     % default: off
verifyFalse(tc, S.iaf_used);
verifyEqual(tc, {S.bands.name}, {'alpha'});
verifyEqual(tc, [S.bands.fmin, S.bands.fmax], [7, 13]);    % default alpha 7-13 Hz
S = pipeline_settings();
S.individual_bands = true;
S = check_settings(S);
verifyTrue(tc, S.iaf_used);
E = zeros(numel(S.bands), 2);
for b = 1:numel(S.bands), [E(b, 1), E(b, 2)] = band_edges(S.bands(b), 10, S.iaf); end
verifyEqual(tc, E, [1 4; 4 8; 8 12; 12 20; 20 30; 30 45]);
end

function test_window_matched_filter(tc)
% the 'window' rule: the narrowest transition whose filter holds 99% of its
% energy within S.filter_span windows of the band (a 20% narrower one does
% not fit); 'eeglab' and a width in Hz are kept
S = tc.TestData.S;
fs = 512;
x = randn(2, fs * 30);
seg = [1, size(x, 2)];
S.filter_transition = 'window';
for span = [1 2]
    S.filter_span = span;
    for B = [4 8; 13 20]'
        [~, ~, ~, tran] = bandpass_pieces(x, fs, B(1), B(2), seg, 0, S);
        win = S.window_cycles / mean(B);
        verifyLessThanOrEqual(tc, filter_span_s(fs, B, tran), span * win);
        verifyGreaterThan(tc, filter_span_s(fs, B, 0.8 * tran), span * win);
    end
end
S.filter_transition = 'eeglab';
[~, ~, ~, tran] = bandpass_pieces(x, fs, 13, 20, seg, 0, S);
verifyEqual(tc, tran, 3.25);
S.filter_transition = 1.5;
[~, ~, ~, tran] = bandpass_pieces(x, fs, 13, 20, seg, 0, S);
verifyEqual(tc, tran, 1.5);
end

function test_low_band_pieces_are_trimmed_by_the_filter_length(tc)
% Theta (4-8 Hz, a 10 s filter with the 'window' rule) in 20 s
% pieces: the analytic signal kept after trimming matches that of the
% whole recording (95th percentile of the relative error 2%; 7% with
% Brainstorm's 99% transient); beta1 keeps the 1 s trim of
% S.edge_trim
S = tc.TestData.S;
fs = 512;  rng(3);
x = filter(1, [1 -0.98], randn(2, 300 * fs));
[ref, ~, on_ref] = bandpass_pieces(x, fs, 4, 8, [1, size(x, 2)], 0, S);
r0 = round(on_ref * fs);
err = [];
for st = 30:40:230
    a = st * fs + 1;  z = a + 20 * fs - 1;
    [y, ~, on] = bandpass_pieces(x, fs, 4, 8, [a, z], (a - 1) / fs, S);
    idx = round(on * fs) + (1:size(y, 2));
    yr = ref(:, idx - r0);
    err = [err, abs(y(:) - yr(:))' ./ abs(yr(:))']; %#ok<AGROW>
end
verifyLessThan(tc, prctile(err, 95), 0.03);
[~, ~, on] = bandpass_pieces(x, fs, 13, 20, [1, 30 * fs], 0, S);
verifyEqual(tc, on, S.edge_trim, 'AbsTol', 1 / fs);
end

function s = filter_span_s(fs, B, tran)
% span (s) holding 99% of the energy of Brainstorm's filter
[~, F] = bst_bandpass_hfilter(zeros(1, 8), fs, B(1), B(2), 0, 0, [], tran, 'bst-hfilter-2019');
e = cumsum(F.b(:) .^ 2) / sum(F.b .^ 2);
s = (find(e > 0.995, 1) - find(e > 0.005, 1)) / fs;
end

function test_boundaries_split_the_recording(tc)
% an EEGLAB boundary event at 10.5 s makes two continuous pieces
S = tc.TestData.S;  S.core_duration = 30;  fs = tc.TestData.fs;
EEG = load(tc.TestData.set, '-mat');
EEG.event = struct('type', 'boundary', 'latency', 10.5 * fs, 'duration', 0, 'urevent', []);
f = fullfile(tc.TestData.tmp, 'with_boundary.set');
save(f, '-struct', 'EEG', '-mat');
E = get_eeg_data(f, S);
verifyEqual(tc, size(E.segments, 1), 2);
verifyEqual(tc, E.info.n_boundaries, 1);
verifyLessThan(tc, abs(E.segments(1, 2) - 10.5 * fs), 2);
% windows never cross the cut
starts = connectivity.window_starts(E.segments, 187, 94);
crosses = arrayfun(@(s) any(s <= E.segments(:, 2) & s + 186 > E.segments(:, 2)), starts);
verifyFalse(tc, any(crosses));
end

function test_nan_samples_are_cuts(tc)
% a stretch of NaN samples is cut out like a boundary event; a channel with
% no finite sample is left out; the removed time is reported
S = tc.TestData.S;  S.core_duration = 30;  fs = tc.TestData.fs;
EEG = load(tc.TestData.set, '-mat');
EEG.data = double(EEG.data);
EEG.data(:, 5 * fs + (1:fs / 2)) = NaN;            % 0.5 s bad in every channel
EEG.data(7, 20 * fs) = Inf;                        % one bad sample in one channel
EEG.data(12, :) = NaN;                             % a dead channel
f = fullfile(tc.TestData.tmp, 'with_nan.set');
save(f, '-struct', 'EEG', '-mat');
E = verifyWarning(tc, @() get_eeg_data(f, S), 'get_eeg_data:nan_channel');
verifyEqual(tc, size(E.segments, 1), 3);
verifyEqual(tc, E.info.nan_s, (fs / 2 + 1) / fs, 'AbsTol', 1e-9);
verifyEqual(tc, numel(E.label), EEG.nbchan - 1);
verifyFalse(tc, ismember(EEG.chanlocs(12).labels, E.label));
verifyTrue(tc, all(isfinite(E.data(:))));
verifyEqual(tc, E.onset_s(2), 5.5, 'AbsTol', 1e-9);   % second piece starts after the bad stretch
end

function test_flat_stretches_are_cuts(tc)
% a stretch in which every channel holds its last value (blanked data, as
% in some real recordings) is cut out like NaN samples; the windows of what
% is left are finite, and a zero signal gives finite PLV and wPLI in [0, 1]
% (not Inf, which would stop stage 3)
S = tc.TestData.S;  S.core_duration = 30;  fs = tc.TestData.fs;
EEG = load(tc.TestData.set, '-mat');
EEG.data = double(EEG.data);
a = 10 * fs;
EEG.data(:, a + (1:fs)) = repmat(EEG.data(:, a), 1, fs);     % 1 s held at sample a
EEG.data(:, 20 * fs + (1:10)) = repmat(EEG.data(:, 20 * fs), 1, 10);   % 10 samples: too short to cut
f = fullfile(tc.TestData.tmp, 'with_flat.set');
save(f, '-struct', 'EEG', '-mat');
E = verifyWarning(tc, @() get_eeg_data(f, S), 'get_eeg_data:flat');
verifyEqual(tc, size(E.segments, 1), 2);
verifyEqual(tc, E.info.flat_s, (fs + 1) / fs, 'AbsTol', 1e-9);   % the held samples and the one they repeat
verifyEqual(tc, E.onset_s(2), (a + fs) / fs, 'AbsTol', 1e-9);
x = randn(4, 4000);  x(:, 1501:2500) = 0;                    % 1000 samples of zero signal
[plv, ~, wpli] = connectivity.plv_wpli_sliding_window(x, 512, 0.5, 0.25, [1, 4000]);
verifyTrue(tc, all(isfinite(plv(:))) && all(isfinite(wpli(:))));
verifyTrue(tc, all(wpli(:) >= 0 & wpli(:) <= 1) && all(plv(:) >= 0 & plv(:) <= 1 + 1e-6));
end

function test_resampling_and_any_rate(tc)
S = tc.TestData.S;  S.core_duration = 20;  S.srate = [];  S.resample = 250;
E = get_eeg_data(tc.TestData.set, S);
verifyEqual(tc, E.srate, 250);
verifyEqual(tc, size(E.data, 2), 20 * 250);
S.srate = 500;  S.resample = [];
verifyError(tc, @() get_eeg_data(tc.TestData.set, S), 'get_eeg_data:srate');
end

function test_epoched_file(tc)
% an epoched .set: every epoch is a continuous piece
S = tc.TestData.S;  S.core_duration = [];
EEG = load(tc.TestData.set, '-mat');
n = 10 * EEG.srate;
EEG.data = reshape(EEG.data(:, 1:6 * n), EEG.nbchan, n, 6);
EEG.pnts = n;  EEG.trials = 6;  EEG.xmax = (n - 1) / EEG.srate;  EEG.event = [];
f = fullfile(tc.TestData.tmp, 'epoched.set');
save(f, '-struct', 'EEG', '-mat');
E = get_eeg_data(f, S);
verifyEqual(tc, size(E.segments, 1), 6);
verifyEqual(tc, E.segments(:, 2) - E.segments(:, 1) + 1, repmat(n, 6, 1));
end

function test_units_are_microvolts(tc)
% data whose unit is V (as FIF files), mV or nV are converted to µV:
% FieldTrip's chanunit (EDF PhysDim), for BrainVision the unit of each
% channel in the .vhdr (FieldTrip says uV whatever it is); EEGLAB files,
% whose unit FieldTrip often does not know, are taken as µV
S = tc.TestData.S;  S.core_duration = 20;  fs = tc.TestData.fs;
E = get_eeg_data(tc.TestData.set, S);
verifyEqual(tc, E.info.unit_scale, 1);
hdr = ft_read_header(tc.TestData.set);
dat = ft_read_data(tc.TestData.set);
dat = double(dat(:, 1:fs * 30));
% BrainVision in V
vhdr = fullfile(tc.TestData.tmp, 'volts.vhdr');
ft_write_data(vhdr, dat * 1e-6, 'header', hdr, 'dataformat', 'brainvision_eeg');
txt = fileread(vhdr);
txt = regexprep(txt, '(Ch\d+=[^\r\n]*)(\r?\n)', '$1,V$2');            % Ch1=Fp1,,1 -> Ch1=Fp1,,1,V
fid = fopen(vhdr, 'w');  fwrite(fid, txt);  fclose(fid);
verifyEqual(tc, ft_read_header(vhdr).chanunit{1}, 'uV');             % what FieldTrip says
Ev = get_eeg_data(vhdr, S);
verifyEqual(tc, Ev.info.unit, 'V');
verifyEqual(tc, Ev.info.unit_scale, 1e6);
verifyEqual(tc, Ev.data, E.data, 'AbsTol', 1e-4 * max(abs(E.data(:))));   % float32 on disk
% BrainVision in µV: "Ch1=Fp1,,1,µV" (the empty reference field counts),
% in UTF-8 and as the single byte 0xB5 of older files
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'simulation'));
vh = sim.write_eeg(fullfile(tc.TestData.tmp, 'micro'), dat, fs, hdr.label, 'vhdr');
for latin1 = [false true]
    if latin1
        fid = fopen(vh, 'r');  b = fread(fid, inf, 'uint8=>uint8')';  fclose(fid);
        k = strfind(char(b), char([194 181]));         % µ in UTF-8
        verifyNotEmpty(tc, k);
        b(k) = 181;  b(k + 1) = [];                    % µ in Latin-1
        fid = fopen(vh, 'w');  fwrite(fid, b, 'uint8');  fclose(fid);
    end
    Eu = get_eeg_data(vh, S);
    verifyEqual(tc, Eu.info.unit_scale, 1);
    verifyEqual(tc, Eu.data, E.data, 'AbsTol', 1e-4 * max(abs(E.data(:))));
end
% EDF in mV (PhysDim)
lab = hdr.label(:)';
edf = sim_write_edf(fullfile(tc.TestData.tmp, 'millivolts'), dat / 1000, fs, lab, 'mV');
verifyEqual(tc, unique(ft_read_header(edf).chanunit), {'mV'});
Ee = get_eeg_data(edf, S);
verifyEqual(tc, Ee.info.unit_scale, 1e3);
% FieldTrip's EDF reader applies the gain but not the offset of each channel
% (a constant per channel when the physical range is not symmetric, as
% this writer's): compared without the channel means
Ee.data = Ee.data - mean(Ee.data, 2);  E.data = E.data - mean(E.data, 2);
verifyEqual(tc, std(Ee.data(:)), std(E.data(:)), 'RelTol', 1e-3);
verifyGreaterThan(tc, corr(Ee.data(:), E.data(:)), 0.9999);         % 16-bit EDF
% the units: an amplitude far from EEG in µV gives a warning
edf = sim_write_edf(fullfile(tc.TestData.tmp, 'volts_as_uv'), dat * 1e-6, fs, lab, 'uV');   % volts labelled µV
verifyWarning(tc, @() get_eeg_data(edf, S), 'get_eeg_data:amplitude');
end

function file = sim_write_edf(stem, X, fs, labels, unit)
% an EDF file written by the simulator (PhysDim uV), its PhysDim set to unit
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'simulation'));
file = sim.write_eeg(stem, X, fs, labels, 'edf');
nch = numel(labels);
fid = fopen(file, 'r+');
fseek(fid, 256 + nch * 96, 'bof');                 % PhysDim: 8 characters per channel
fwrite(fid, repmat(sprintf('%-8s', unit), 1, nch), 'char');
fclose(fid);
end

function test_eeg_channels_alone_decide_the_cuts(tc)
% given the cap's labels, only the channels of the cap decide the cuts: a
% NaN stretch in a channel that is not EEG (ECG) does not cut the EEG, and
% EEG held constant while the ECG goes on is cut as flat; the seconds
% removed are those of the analysed segment
S = tc.TestData.S;  S.core_duration = 30;  fs = tc.TestData.fs;
EEG = load(tc.TestData.set, '-mat');
EEG.data = double(EEG.data);
ecg = randn(1, size(EEG.data, 2));
ecg(5 * fs + (1:fs / 2)) = NaN;                    % 0.5 s of NaN in the ECG
EEG.data(end + 1, :) = ecg;
EEG.chanlocs(end + 1).labels = 'ECG';
EEG.nbchan = EEG.nbchan + 1;
a = 12 * fs;
EEG.data(1:end - 1, a + (1:fs)) = repmat(EEG.data(1:end - 1, a), 1, fs);     % EEG held 1 s, ECG goes on
EEG.data(1:end - 1, 40 * fs + (1:100)) = NaN;      % after the analysed 30 s
f = fullfile(tc.TestData.tmp, 'with_ecg.set');
save(f, '-struct', 'EEG', '-mat');
cap = get_ftElec(S.montages{1}).label;
E = verifyWarning(tc, @() get_eeg_data(f, S, cap), 'get_eeg_data:flat');
verifyEqual(tc, size(E.segments, 1), 2);
verifyEqual(tc, E.onset_s(2), (a + fs) / fs, 'AbsTol', 1e-9);
verifyEqual(tc, E.info.flat_s, (fs + 1) / fs, 'AbsTol', 1e-9);
verifyEqual(tc, E.info.nan_s, 0);                  % the ECG's NaN and the NaN after 30 s do not count
verifyEqual(tc, numel(E.label), EEG.nbchan);      % the ECG is still read (get_eeg_montage leaves it out)
A = get_eeg_data(f, S);                           % every channel: the ECG's NaN cuts, the held EEG does not
verifyEqual(tc, size(A.segments, 1), 2);
verifyEqual(tc, A.info.nan_s, 0.5, 'AbsTol', 1e-9);
verifyEqual(tc, A.info.flat_s, 0);
end

function test_bad_events_and_numeric_boundaries(tc)
% events marking bad data (S.bad_events, 'bad*': MNE's BAD_ annotations,
% BrainVision's 'Bad Interval') are removed over their duration, or cut
% the data when they have none (MNE's 'BAD boundary'); other events do
% nothing. EEGLAB's numeric boundary type (-99) cuts like 'boundary'
S = tc.TestData.S;  S.core_duration = 30;  fs = tc.TestData.fs;
EEG = load(tc.TestData.set, '-mat');
EEG.event = struct('type', {'BAD_muscle', 'BAD boundary', 'stimulus'}, 'latency', {5 * fs + 1, 20 * fs + 1, 8 * fs}, ...
    'duration', {fs, 0, fs}, 'urevent', {[], [], []});
f = fullfile(tc.TestData.tmp, 'with_bad.set');
save(f, '-struct', 'EEG', '-mat');
E = verifyWarning(tc, @() get_eeg_data(f, S), 'get_eeg_data:bad_events');
verifyEqual(tc, size(E.segments, 1), 3);
verifyEqual(tc, E.onset_s(:)', [0, 6, 20], 'AbsTol', 1e-9);
verifyEqual(tc, E.info.bad_s, 1, 'AbsTol', 1e-9);
verifyEqual(tc, E.info.n_bad_events, 2);
verifyEqual(tc, E.info.n_boundaries, 0);
S0 = S;  S0.bad_events = {};
verifyEqual(tc, size(get_eeg_data(f, S0).segments, 1), 1);
% BrainVision marker 'Bad Interval'
hdr = ft_read_header(tc.TestData.set);
dat = ft_read_data(tc.TestData.set);
vhdr = fullfile(tc.TestData.tmp, 'bad_interval.vhdr');
evt = struct('type', 'Bad Interval', 'value', 'Bad Min-Max', 'sample', 10 * fs + 1, 'duration', fs / 2, 'offset', 0);
ft_write_data(vhdr, dat(:, 1:fs * 30), 'header', hdr, 'dataformat', 'brainvision_eeg', 'event', evt);
E = get_eeg_data(vhdr, S);
verifyEqual(tc, E.onset_s(:)', [0, 10.5], 'AbsTol', 1e-9);
verifyEqual(tc, E.info.bad_s, 0.5, 'AbsTol', 1e-9);
% numeric event types: EEGLAB's boundary is -99
EEG.event = struct('type', {-99, 3}, 'latency', {10.5 * fs, 15 * fs}, 'duration', {0, 0}, 'urevent', {[], []});
f = fullfile(tc.TestData.tmp, 'numeric_boundary.set');
save(f, '-struct', 'EEG', '-mat');
E = get_eeg_data(f, S);
verifyEqual(tc, size(E.segments, 1), 2);
verifyEqual(tc, E.info.n_boundaries, 1);
verifyLessThan(tc, abs(E.segments(1, 2) - 10.5 * fs), 2);
end

function test_bids_sidecars_are_not_read(tc)
% a recording named as in BIDS (sub-*) with a sidecar <stem>.json that
% gives another rate and an _events.tsv without the file's marker:
% get_eeg_data reads the file's own rate and events ('readbids', 'no'), as
% the input key assumes (settings_key leaves sidecars out of it);
% FieldTrip's default ('ifmakessense') takes the sidecars
S = tc.TestData.S;  S.core_duration = 30;  S.srate = [];  fs = tc.TestData.fs;
hdr = ft_read_header(tc.TestData.set);
dat = ft_read_data(tc.TestData.set);
d = fullfile(tc.TestData.tmp, 'bids', 'sub-01', 'eeg');
mkdir(d);
vhdr = fullfile(d, 'sub-01_task-rest_eeg.vhdr');
evt = struct('type', 'Bad Interval', 'value', 'Bad Min-Max', 'sample', 10 * fs + 1, 'duration', fs / 2, 'offset', 0);
ft_write_data(vhdr, dat(:, 1:fs * 30), 'header', hdr, 'dataformat', 'brainvision_eeg', 'event', evt);
fileWrite(fullfile(d, 'sub-01_task-rest_eeg.json'), sprintf('{"SamplingFrequency": %d, "TaskName": "rest"}', fs / 2));
fileWrite(fullfile(d, 'sub-01_task-rest_events.tsv'), sprintf('onset\tduration\ttrial_type\n1.0\t0\tstimulus\n'));
verifyEqual(tc, ft_read_header(vhdr).Fs, fs / 2);                 % FieldTrip's default: the sidecar's rate
E = get_eeg_data(vhdr, S);
verifyEqual(tc, E.srate, fs);
verifyEqual(tc, E.info.srate_file, fs);
verifyEqual(tc, E.info.bad_s, 0.5, 'AbsTol', 1e-9);                % the file's own marker
verifyEqual(tc, E.onset_s(:)', [0, 10.5], 'AbsTol', 1e-9);
end

function test_cap_labels_of_another_system_stop(tc)
% 20 channels with 10-20 names and 41 with labels of another cap system
% (BioSemi D1..D32, H1..H9): the 20 matches are taken as coincidences and
% the recording stops (check_cap_labels, run_pipeline:cap_labels), unless
% S.channel_subset names the channels to use
S = tc.TestData.S;  S.core_duration = 20;  S.stop_on_error = true;
EEG = load(tc.TestData.set, '-mat');
other = [compose('D%d', 1:32), compose('H%d', 1:9)];
for k = 21:numel(EEG.chanlocs), EEG.chanlocs(k).labels = other{k - 20}; end
d = fullfile(tc.TestData.tmp, 'biosemi_labels');
mkdir(d);
save(fullfile(d, 'biosemi_labels.set'), '-struct', 'EEG', '-mat');
S.results = fullfile(tc.TestData.tmp, 'results_biosemi');
try
    evalc('run_pipeline(''biosemi_labels.set'', d, fullfile(S.results, ''Connectivity''), S)');
    verifyFail(tc, 'no error');
catch err
    verifyEqual(tc, err.identifier, 'run_pipeline:cap_labels');
    verifySubstring(tc, err.message, 'D1, D2, D3, D4');
end
matched = {EEG.chanlocs(1:20).labels};
verifyError(tc, @() check_cap_labels('x', other, matched, 'EEGLAB_61', S, 'any:id'), 'any:id');
S.channel_subset = matched;
check_cap_labels('x', other, matched, 'EEGLAB_61', S, 'any:id');     % the channels named: no stop
S.channel_subset = {};
check_cap_labels('x', other(1:20), matched, 'EEGLAB_61', S, 'any:id');   % not more than the matches: no stop
end

%% Montage
function test_channels_matched_by_label(tc)
% file channels in another order, EDF-style names, old 10-20 names, an extra
% EOG channel: rows come back in montage order
el = get_ftElec('EEGLAB_61');
lab = el.label;
X = (1:61)' * ones(1, 5);
p = randperm(61);
lab_file = cellstr("EEG " + string(lab(p)) + "-REF");
lab_file{strcmp(lab(p), 'T7')} = 'EEG T3-REF';
X = [X(p, :); zeros(1, 5)];
lab_file{end + 1} = 'EOG';
[Y, labels, idx, rep] = get_eeg_montage(X, lab_file, lab, {});
verifyEqual(tc, Y(:, 1), (1:61)');
verifyEqual(tc, labels, lab);
verifyEqual(tc, idx(:)', 1:61);
verifyEqual(tc, string(rep.left_out), "EOG");
verifyEqual(tc, rep.reference_suffixes, {'ref'});
% C3-A2 and C4-A1 (contralateral mastoids): not one reference, a warning
mixed = lab_file;
mixed(1:30) = regexprep(mixed(1:30), '-REF$', '-A2');
mixed(31:61) = regexprep(mixed(31:61), '-REF$', '-A1');
[~, ~, ~, rep] = verifyWarning(tc, @() get_eeg_montage(X, mixed, lab, {}), 'get_eeg_montage:mixed_reference');
verifyEqual(tc, rep.reference_suffixes, {'a1', 'a2'});
% a 19-channel subset (for any montage)
sub19 = {'Fp1','Fp2','F7','F3','Fz','F4','F8','T7','C3','Cz','C4','T8','P7','P3','Pz','P4','P8','O1','O2'};
[Y, labels] = get_eeg_montage(X, lab_file, lab, sub19);
verifyEqual(tc, numel(labels), 19);
verifyEqual(tc, Y(:, 1), find(ismember(lab, sub19)));
end

function test_recordings_found_in_subfolders(tc)
% a pattern may name subfolders (BIDS: sub-*/eeg/): the files come back
% with their path relative to the data folder, companions left out; two
% recordings with the same name in different folders are an error
d = fullfile(tc.TestData.tmp, 'bids');
for f = {'sub-01/eeg/sub-01_task-rest_eeg.set', 'sub-01/eeg/sub-01_task-rest_eeg.fdt', ...
         'sub-02/eeg/sub-02_task-rest_eeg.set', 'top.set'}
    file = fullfile(d, f{1});
    if ~isfolder(fileparts(file)), mkdir(fileparts(file)); end
    writelines("x", file);
end
verifyEqual(tc, get_subs(d, 'sub-*/eeg/*_eeg.set'), ...
    {fullfile('sub-01', 'eeg', 'sub-01_task-rest_eeg.set'); fullfile('sub-02', 'eeg', 'sub-02_task-rest_eeg.set')});
verifyEqual(tc, get_subs(d, '*.set'), {'top.set'});
verifyEqual(tc, numel(get_subs(d, '**/*.set')), 3);
mkdir(fullfile(d, 'sub-03'));
writelines("x", fullfile(d, 'sub-03', 'top.set'));
verifyError(tc, @() get_subs(d, '**/*.set'), 'get_subs:duplicate');
verifyError(tc, @() get_subs(d, '*.edf'), 'get_subs:none');
% EGI recordings are folders <name>.mff: listed; other folders never
mkdir(fullfile(d, 'egi.mff'));  writelines("x", fullfile(d, 'egi.mff', 'signal1.bin'));
mkdir(fullfile(d, 'folder.set'));
verifyEqual(tc, get_subs(d, '*.mff'), {'egi.mff'});
verifyEqual(tc, get_subs(d, 'egi.mff'), {'egi.mff'});              % named in full: not its files
verifyEqual(tc, get_subs(d, '*.set'), {'top.set'});
verifyError(tc, @() get_subs(d, '*/*.bin'), 'get_subs:none');       % the files inside are not recordings
% its input key: the files in the folder (not '', which would take any
% recording of that name as up to date)
[~, k1] = settings_key(tc.TestData.S, fullfile(d, 'egi.mff'));
writelines("changed", fullfile(d, 'egi.mff', 'signal1.bin'));
[~, k2] = settings_key(tc.TestData.S, fullfile(d, 'egi.mff'));
verifyNotEmpty(tc, k1);
verifyNotEqual(tc, k1, k2);
end

function test_duplicate_subject_ids_stop_stage1(tc)
% two recordings with the same subject ID (BIDS sessions with the default
% S.id_regexp) stop stage 1 before anything is computed (stage 3 would stop
% on them), and the message gives the expression that keeps the session
S = tc.TestData.S;
d = fullfile(tc.TestData.tmp, 'sessions');
mkdir(d);
for ses = {'1', '2'}
    copyfile(tc.TestData.set, fullfile(d, ['sub-01_ses-' ses{1} '_task-rest_eeg.set']));
end
S.data = d;  S.file_pattern = {'*.set'};  S.id_regexp = '^([^_]+)';
S.results = fullfile(tc.TestData.tmp, 'results_sessions');
S.parallel = false;
try
    evalc('run_all(S)');
    verifyFail(tc, 'no error');
catch err
    verifyEqual(tc, err.identifier, 'run_all:ids');
    verifySubstring(tc, err.message, '^(sub-[^_]+_ses-[^_]+)');
end
verifyFalse(tc, isfolder(fullfile(S.results, 'Connectivity', 'cmats', 'sub-01_ses-1_task-rest_eeg')));
S.id_regexp = '^(sub-[^_]+_ses-[^_]+)';
verifyEqual(tc, subject_ids(S, {'sub-01_ses-1_task-rest_eeg', 'sub-01_ses-2_task-rest_eeg'})', ...
    ["sub-01_ses-1", "sub-01_ses-2"]);
end

function test_few_channels_warn(tc)
% fewer than 32 channels: outside what the pipeline is validated on, a warning
S = tc.TestData.S;
S.results = fullfile(tc.TestData.tmp, 'results_19');
S.core_duration = 20;  S.stop_on_error = true;
S.bands = struct('name', {'beta1'}, 'fmin', {13}, 'fmax', {20});
S.channel_subset = {'Fp1','Fp2','F7','F3','Fz','F4','F8','T7','C3','Cz','C4','T8','P7','P3','Pz','P4','P8','O1','O2'};
qc = verifyWarning(tc, @() run_pipeline(tc.TestData.name, tc.TestData.data, ...
    fullfile(S.results, 'Connectivity'), S), 'run_pipeline:few_channels');
verifyEqual(tc, qc.n_channels, 19);
end

function test_template_montage_has_standard_labels(tc)
S = tc.TestData.S;
el = get_ftElec('ASA_10-05_343');
verifyEqual(tc, numel(el.label), 343);
verifyTrue(tc, all(ismember({'Fp1', 'T3', 'T7', 'POz', 'Iz', 'M1'}, el.label)));
[~, lf] = get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', S);
verifyEqual(tc, numel(lf.leadfield), 15002);
verifyEqual(tc, size(lf.leadfield{1}), [343, 1]);
end

%% Inverse solutions
function test_inverse_methods_localise_single_sources(tc)
% single dipoles normal to the cortex (one signed filter per source).
% eLORETA: the source of largest |F g| is the true one (exact localisation
% of eLORETA); wMNE: median error under 3 cm (2.2 cm with 61 channels, as
% expected of a minimum-norm method); LCMV (data-dependent): the noise-
% normalised power of simulated data peaks within 2 cm. The source's own
% filter output reproduces its signal with the right sign. eLORETA's
% convergence is returned (FieldTrip's iterations and last change).
S = tc.TestData.S;
[~, lf] = get_ftHeadmodel_and_ftLeadfield('EEGLAB_61', 'Desikan_Killiany_68', S);
el = get_ftElec('EEGLAB_61');
C = load(fullfile(S.root, '1- EEG source connectivity', 'inputs', 'tess_cortex_pial_low.mat'), 'VertNormals', 'Vertices');
n = numel(lf.leadfield);
G = zeros(61, n);
for i = 1:n
    G(:, i) = lf.leadfield{i} * C.VertNormals(i, :)';
end
G = G - mean(G, 1);
rng(11);
X = randn(61, 5000);
[F, conv] = get_inverse_solution(X, 512, eye(61), [], lf, el, C.VertNormals, {'eloreta', 'wmne'}, S);
verifyGreaterThanOrEqual(tc, conv.eloreta_iterations, 2);              % read from FieldTrip's lines
verifyLessThanOrEqual(tc, conv.eloreta_iterations, 21);
verifyLessThan(tc, conv.eloreta_reldef, 1e-4);                         % converged (about 3e-6 after 21)
[~, conv] = get_inverse_solution(X, 512, eye(61), [], lf, el, C.VertNormals, {'wmne'}, S);
verifyTrue(tc, isnan(conv.eloreta_iterations) && isnan(conv.eloreta_reldef));
v = randperm(n, 200);
for iv = 1:2
    K = squeeze(F(iv, :, :));
    [~, peak] = max(abs(K * G(:, v)), [], 1);
    err = vecnorm(C.Vertices(peak, :) - C.Vertices(v, :), 2, 2);
    if iv == 1
        verifyGreaterThan(tc, mean(peak == v), 0.95, 'eLORETA: exact localisation');
    else
        verifyLessThan(tc, median(err), 0.03, 'wMNE: localisation error');   % 2.2 cm: depth-weighted minimum norm
    end
    verifyTrue(tc, all(diag(K(v, :) * G(:, v)) > 0), 'sign kept');
end
s = filter(1, [1 -0.9], randn(1, 512 * 30));
for v0 = v(1:3)
    X = G(:, v0) * s;
    X = X + 0.2 * std(X(:)) * randn(size(X));
    X = X - mean(X, 1);
    F = get_inverse_solution(X, 512, eye(61), [], lf, el, C.VertNormals, {'lcmv'}, S);
    K = squeeze(F(1, :, :));
    nai = var(K * X, 0, 2) ./ sum(K .^ 2, 2);          % power over noise gain
    [~, peak] = max(nai);
    verifyLessThan(tc, norm(C.Vertices(peak, :) - C.Vertices(v0, :)), 0.02, 'LCMV: localisation error');
    verifyGreaterThan(tc, corr((K(v0, :) * X)', s'), 0.9, 'LCMV: signal and sign');
end
end

%% Connectivity
function test_free_orientation(tc)
% S.orientation = 'free': three filters per source; eLORETA localises a
% dipole of any orientation exactly, while the normal-orientation model
% misplaces tangential ones (6-20 mm); each region is the first principal
% component of its sources' orientations and follows a single source;
% wMNE and LCMV give three filters per source too
S = tc.TestData.S;
[~, lf] = get_ftHeadmodel_and_ftLeadfield('EEGLAB_61', 'Desikan_Killiany_68', S);
el = get_ftElec('EEGLAB_61');
C = load(fullfile(S.root, '1- EEG source connectivity', 'inputs', 'tess_cortex_pial_low.mat'), 'VertNormals', 'Vertices');
A = load(fullfile(S.root, '1- EEG source connectivity', 'inputs', 'scout_Desikan-Killiany_68.mat'));
n = numel(lf.leadfield);
lf.leadfield = cellfun(@(g) g - mean(g, 1), lf.leadfield, 'UniformOutput', false);
G3 = cell2mat(lf.leadfield);
rng(4);  T = 2000;
X0 = randn(61, T);
F = get_inverse_solution(X0, 256, eye(61), [], lf, el, C.VertNormals, {'eloreta', 'wmne', 'lcmv'}, struct('orientation', 'free'));
verifyEqual(tc, size(F), [3, 3 * n, 61]);
Ff = squeeze(F(1, :, :));
Fn = squeeze(get_inverse_solution(X0, 256, eye(61), [], lf, el, C.VertNormals, {'eloreta'}, struct('orientation', 'normal')));
err_free = zeros(1, 6);  err_normal = err_free;
in_roi = [A.Scouts.Vertices];                                   % vertices of a region (not the medial wall)
for i = 1:6
    v = in_roi(randi(numel(in_roi)));
    nv = C.VertNormals(v, :) / norm(C.VertNormals(v, :));
    t = null(nv);  g = G3(:, 3 * v + (-2:0)) * t(:, 1);           % tangential dipole
    [~, vf] = max(sum(reshape(Ff * g, 3, []) .^ 2, 1));
    [~, vn] = max(abs(Fn * g));
    err_free(i) = norm(C.Vertices(vf, :) - C.Vertices(v, :));
    err_normal(i) = norm(C.Vertices(vn, :) - C.Vertices(v, :));
    s = randn(1, T);
    X = g * s + 0.02 * norm(g) / sqrt(61) * randn(61, T);  X = X - mean(X, 1);
    Cx = X * X' / T;
    P = get_scouts_timeseries(Ff, 'Desikan_Killiany_68', Cx);
    r = find(arrayfun(@(sc) any(sc.Vertices == v), A.Scouts));
    verifyGreaterThan(tc, abs(corr((P(r, :) * X)', s')), 0.99);
    % Brainstorm's scaling: the region's power is at most the mean over its
    % sources of their power summed over the three orientations
    rows = reshape(3 * A.Scouts(r).Vertices(:)' + (-2:0)', 1, []);
    verifyLessThanOrEqual(tc, P(r, :) * Cx * P(r, :)', ...
        (1 + 1e-9) * trace(Ff(rows, :) * Cx * Ff(rows, :)') / numel(A.Scouts(r).Vertices));
end
verifyEqual(tc, err_free, zeros(1, 6));
verifyGreaterThan(tc, mean(err_normal), 0.005);
verifyError(tc, @() get_scouts_timeseries(Ff, 'Desikan_Killiany_68'), 'get_scouts_timeseries:free');
% a leadfield with the normal orientation only cannot give free filters
[~, lfn] = get_ftHeadmodel_and_ftLeadfield('ASA_10-05_343', 'Desikan_Killiany_68', S);
verifyError(tc, @() get_inverse_solution(randn(343, 10), 256, eye(343), [], lfn, get_ftElec('ASA_10-05_343'), ...
    C.VertNormals, {'eloreta'}, struct('orientation', 'free')), 'get_inverse_solution:orientation');
end

function test_windowed_plv_wpli_equal_direct_formulas(tc)
% plv_wpli_sliding_window equals the definitions of PLV (Lachaux et al.
% 1999) and wPLI (Vinck et al. 2011) applied to each window of the
% recording's analytic signal
rng(1);
fs = 256;
x = randn(4, fs * 20);
x(2, :) = x(2, :) + 0.7 * circshift(x(1, :), 3);
Z = hilbert(x.').';
[plv, ~, wpli, ~, full_plv, full_wpli, win] = connectivity.plv_wpli_sliding_window(Z, fs, 1, 0.5);
for w = [1, 7, numel(win.first_sample)]
    idx = win.first_sample(w):win.first_sample(w) + win.samples - 1;
    E = exp(1i * angle(Z(:, idx)));                 % PLV: |mean of exp(1i (phase_i - phase_j))|
    P = abs(E * E') / numel(idx);
    P(1:5:end) = 0;
    verifyEqual(tc, double(squeeze(plv(w, :, :))), P, 'AbsTol', 1e-5);
    for i = 1:4
        for j = i + 1:4
            c = imag(Z(i, idx) .* conj(Z(j, idx)));
            verifyEqual(tc, double(wpli(w, i, j)), abs(mean(c)) / mean(abs(c)), 'AbsTol', 1e-5);
        end
    end
    verifyEqual(tc, double(diag(squeeze(wpli(w, :, :)))), zeros(4, 1));          % zero diagonal
end
c = imag(Z(1, :) .* conj(Z(2, :)));
verifyEqual(tc, full_wpli(1, 2), abs(sum(c)) / sum(abs(c)), 'AbsTol', 1e-10);
verifyEqual(tc, full_plv(1, 2), abs(mean(exp(1i * (angle(Z(1, :)) - angle(Z(2, :)))))), 'AbsTol', 1e-10);
end

function test_pli_and_ciplv(tc)
rng(2);
fs = 256;
nb = @(n) bandpass(randn(1, n), [8 12], fs);         % narrow-band (alpha) signals
n = fs * 20;
s1 = nb(n);
x = [s1; 0.5 * nb(n) + circshift(s1, 6); 0.5 * nb(n) + s1];   % 6 samples = a quarter cycle at 10 Hz; zero lag
Z = hilbert(x.').';
[~, ~, full_ci] = connectivity.ciplv_sliding_window(Z, fs, 2, 1);
ref = connectivity.compute_ciPLV(Z);
verifyEqual(tc, full_ci, ref, 'AbsTol', 1e-10);
verifyLessThan(tc, full_ci(1, 3), 0.1);              % zero-lag coupling ignored
verifyGreaterThan(tc, full_ci(1, 2), 0.3);
[pli, ~, full_pli] = connectivity.pli_sliding_window(Z, fs, 2, 1);
c = sign(imag(Z(1, :) .* conj(Z(2, :))));
verifyEqual(tc, full_pli(1, 2), abs(mean(c)), 'AbsTol', 1e-10);
verifyEqual(tc, size(pli, 2), 3);
end

function test_dwpli_windows_of_60_cycles_hold_10_epochs(tc)
% dwPLI's default windows, 60 cycles of the band centre, hold 10 epochs of
% 6 cycles in every band at the usual rates, although each epoch is rounded
% to whole samples (beta1 at 1000 Hz: 363.6 to 364 samples; a window of
% 3637 samples would hold only 9, so no windows); the check of
% the settings agrees with stage 1
rng(2);
bands = [1 4; 4 7; 7 13; 13 20; 20 30; 30 45];
for fs = [250, 256, 500, 512, 1000, 2048]
    Z = hilbert(randn(4 * fs, 3));
    for b = 1:size(bands, 1)
        [~, ~, ~, info] = get_all_connectivity_mats(Z.', fs, bands(b, 1), bands(b, 2), [], ...
            struct('conn', {{'dwpli'}}, 'dynamic', false, 'static_matrices', {{'window_mean'}}));
        e = connectivity.dwpli_epoch(fs, bands(b, 1), bands(b, 2));
        w = info.windows{1};
        verifyEqual(tc, w.epochs, 10, sprintf('%g Hz, %g-%g Hz', fs, bands(b, :)));
        verifyEqual(tc, w.samples, max(ceil(60 / mean(bands(b, :)) * fs), 10 * e.samples));
        verifyLessThanOrEqual(tc, w.samples - ceil(60 / mean(bands(b, :)) * fs), 5);   % a few samples longer at most
    end
end
S = setup_toolboxes(dev_settings());
S.conn = {'wpli', 'dwpli'};
S.bands = struct('name', {'delta', 'theta', 'alpha', 'beta1', 'beta2', 'gamma'}, ...
    'fmin', num2cell(bands(:, 1)'), 'fmax', num2cell(bands(:, 2)'));
S.srate = 1000;
verifyWarningFree(tc, @() check_settings(S));
end

function test_aec_keeps_sign_and_orthogonalisation_removes_leakage(tc)
rng(3);
fs = 128;
n = fs * 60;
e1 = 1 + 0.5 * sin(2 * pi * 0.1 * (1:n) / fs) + 0.2 * rand(1, n);
e2 = 1 + 0.5 * cos(2 * pi * 0.07 * (1:n) / fs) + 0.2 * rand(1, n);
s1 = e1 .* cos(2 * pi * 10 * (1:n) / fs + cumsum(0.1 * randn(1, n)));
s2 = e2 .* cos(2 * pi * 10 * (1:n) / fs + cumsum(0.1 * randn(1, n)));
X = [s1; s2 + 1.5 * s1];                             % signal 2 contains a copy of signal 1 (leakage)
[~, ~, full_aec] = connectivity.aec_sliding_window(X, fs, 6, 0.5);
[~, ~, full_orth] = connectivity.aec_sliding_window_corrected_pairwise(X, fs, 6, 0.5);
verifyGreaterThan(tc, full_aec(1, 2), 0.5);           % leakage inflates AEC
verifyLessThan(tc, abs(full_orth(1, 2)), 0.25);       % removed by the correction
% from the analytic signal (as run_pipeline passes it, computed before the
% edges are trimmed) the corrections give the values of the real signals:
% the Hilbert transform is linear
Zx = connectivity.analytic_signal(X, [1 n]);
[~, ~, f_cplx] = connectivity.aec_sliding_window_corrected_pairwise(Zx, fs, 6, 0.5);
verifyEqual(tc, f_cplx, full_orth, 'AbsTol', 1e-10);
X3 = [X; randn(1, n)];
L = ROInets.closest_orthogonal_matrix(X3')';           % orthogonalised, then Hilbert (the other order)
[~, ~, f_old] = connectivity.aec_sliding_window(L, fs, 6, 0.5);
[~, ~, f_new] = connectivity.aec_sliding_window_corrected(connectivity.analytic_signal(X3, [1 n]), fs, 6, 0.5);
verifyEqual(tc, f_new, f_old, 'AbsTol', 1e-8);
[~, ~, ~, ~, p_old] = connectivity.plv_wpli_sliding_window(L, fs, 1, 0.5);   % whole-recording PLV
[~, ~, p_new] = connectivity.plv_sliding_window_corrected(X3, fs, 1, 0.5);
verifyEqual(tc, p_new, p_old, 'AbsTol', 1e-8);
Z = [e1; 3 - e1] .* exp(1i * 2 * pi * 10 * (1:n) / fs);
[aec, ~, full_aec] = connectivity.aec_sliding_window(Z, fs, 6, 0.5);
verifyLessThan(tc, full_aec(1, 2), -0.8);            % anti-correlated envelopes stay negative
verifyLessThan(tc, max(aec(:, 1, 2)), 0);
end

function test_connectivity_respects_pieces(tc)
% two pieces: same values as computing each piece alone
rng(4);
fs = 128;
x = randn(3, fs * 20);
seg = [1, fs * 8; fs * 8 + 1, fs * 20];
[~, ~, w, ~, ~, ~, win] = connectivity.plv_wpli_sliding_window(x, fs, 1, 0.5, seg);
[~, ~, w1] = connectivity.plv_wpli_sliding_window(x(:, 1:fs * 8), fs, 1, 0.5);
verifyEqual(tc, w(1:size(w1, 1), :, :), w1, 'AbsTol', 1e-6);
verifyTrue(tc, all(diff(win.first_sample) > 0));
verifyEqual(tc, numel(win.first_sample), numel(1:64:(fs * 8 - 128 + 1)) + numel(1:64:(fs * 12 - 128 + 1)));
end

function test_outputs_of_equivalent_earlier_code_are_accepted(tc)
% settings_key accepts the key of other stage 1 code when equivalent_code.txt
% lists it for the current code, and only then (a copy of the stage 1 code);
% each code's keys come with the key the same settings had before 1.4.0
S = tc.TestData.S;
root = fullfile(tc.TestData.tmp, 'root');
d = dir(fullfile(S.root, '1- EEG source connectivity', '**', '*.m'));
for i = 1:numel(d)
    to = strrep(d(i).folder, S.root, root);
    if ~isfolder(to), mkdir(to); end
    copyfile(fullfile(d(i).folder, d(i).name), to);
end
for f = {'band_edges.m', 'file_tag.m', 'subject_ids.m'}, copyfile(fullfile(S.root, f{1}), root); end
S.root = root;
[old_key, ~, old_accepted] = settings_key(S, '', S.inv{1}, S.bands(1).name);
verifyEqual(tc, numel(old_accepted), 2);                            % this code: its key, the key before 1.4.0
verifyEqual(tc, old_accepted{1}, old_key);
[~, old_code] = code_fingerprint(S, 'stage1');
fid = fopen(fullfile(root, '1- EEG source connectivity', 'run_pipeline.m'), 'a');
fprintf(fid, '\n%% a change of the stage 1 code\n');
fclose(fid);
[key, ~, accepted] = settings_key(S, '', S.inv{1}, S.bands(1).name);
verifyNotEqual(tc, key, old_key);
verifyEqual(tc, numel(accepted), 2);
verifyEqual(tc, accepted{1}, key);
verifyEmpty(tc, intersect(accepted, old_accepted));                 % not listed: stale
[~, code] = code_fingerprint(S, 'stage1');
writelines(["% comment " + code + " " + old_code, code + " " + old_code + " a note", ...
    "0123456789abcdef " + old_code + " another current code"], ...
    fullfile(root, '1- EEG source connectivity', 'equivalent_code.txt'));
[key2, ~, accepted] = settings_key(S, '', S.inv{1}, S.bands(1).name);
verifyEqual(tc, key2, key);                                         % the key of new outputs is unchanged
verifyEqual(tc, accepted(1:2), {key, old_key});                     % each code's key, then the keys before 1.4.0
verifyEqual(tc, numel(accepted), 4);
verifyTrue(tc, all(ismember(old_accepted, accepted)));
S.bands(2).name = 'theta';  S.bands(2).fmin = 4;  S.bands(2).fmax = 8;   % a second band
[~, ~, other] = settings_key(S, '', S.inv{1}, 'theta');
verifyNotEqual(tc, other{2}, old_key);                              % per output: the band's own key
end

function test_keys_follow_the_leadfield_and_the_scouts(tc)
% the key follows the shipped head's leadfield of a cap given as a file
% (whose name makeValidName changes: a space, a leading digit): the file
% the run reads, kept with the results and named by the cap's content and
% orientation, so another cap of the same name, or the other orientation,
% has a file of its own; an earlier file of the cap's name in inputs/ is
% read while its labels and positions are the cap's. Outputs are not up
% to date without the region time series asked for (S.save_scouts:
% otherwise a run without them would make none, and later runs would skip
% the recording)
S = tc.TestData.S;
S.results = fullfile(tc.TestData.tmp, 'results_leadfield');
in = fullfile(S.root, '1- EEG source connectivity', 'inputs');
cap = fullfile(tc.TestData.tmp, '1 cap.csv');
writelines(["label,x,y,z"; "Cz,0,0,1"], cap);
lf = cap_leadfield_file(cap, false, S);
lf_free = cap_leadfield_file(cap, true, S);
old = fullfile(in, ['ftLeadfield_' matlab.lang.makeValidName('1 cap') '_normal.mat']);
folder = fullfile(S.results, 'Connectivity', 'leadfields');
verifyTrue(tc, startsWith(lf, fullfile(folder, 'ftLeadfield_x1Cap_')) && endsWith(lf, '_normal.mat'));
verifyEqual(tc, strrep(lf_free, '_free.mat', '_normal.mat'), lf);
verifyFalse(tc, isfile(lf) || isfile(lf_free) || isfile(old));
c = onCleanup(@() delete_existing({lf, lf_free, old}));
mkdir(folder);
x = 1;  save(lf, 'x');
S1 = S;  S1.montages = {cap};
k1 = settings_key(S1, '', S.inv{1}, S.bands(1).name);
x = 2;  save(lf, 'x');
k2 = settings_key(S1, '', S.inv{1}, S.bands(1).name);
verifyNotEqual(tc, k2, k1);
S2 = S1;  S2.orientation = 'free';                                 % its own file
x = 3;  save(lf_free, 'x');
kf = settings_key(S2, '', S.inv{1}, S.bands(1).name);
x = 4;  save(lf, 'x');
verifyEqual(tc, settings_key(S2, '', S.inv{1}, S.bands(1).name), kf);
k4 = settings_key(S1, '', S.inv{1}, S.bands(1).name);
% another cap of the same name, other positions: another file
other = fullfile(tc.TestData.tmp, 'elsewhere', '1 cap.csv');
mkdir(fileparts(other));
writelines(["label,x,y,z"; "Cz,0,0,0.9"], other);
verifyNotEqual(tc, cap_leadfield_file(other, false, S), lf);
% an earlier file of the cap's name in inputs/: read while it fits the cap
labels = {'Cz'};  elec_pos = [0 0 1];  G_normal = single(1);
save(old, 'G_normal', 'labels', 'elec_pos');
verifyEqual(tc, cap_leadfield_file(cap, false, S), old);
verifyEqual(tc, cap_leadfield_file(cap, true, S), lf_free);        % without the three orientations
verifyNotEqual(tc, cap_leadfield_file(other, false, S), old);      % other positions
k_old = settings_key(S1, '', S.inv{1}, S.bands(1).name);
verifyNotEqual(tc, k_old, k4);
x = 5;  save(lf, 'x');                                             % not read: no effect
verifyEqual(tc, settings_key(S1, '', S.inv{1}, S.bands(1).name), k_old);
% the region time series
S.results = fullfile(tc.TestData.tmp, 'results_scouts');
S.dynamic = false;  S.conn = {'wpli'};  S.static_matrices = {'full'};  S.core_duration = 30;
S.bands = struct('name', 'alpha', 'fmin', 7, 'fmax', 13);
S.save_scouts = false;
conn = fullfile(S.results, 'Connectivity');
evalc('qc = run_pipeline(tc.TestData.name, tc.TestData.data, conn, S);');
verifyEqual(tc, qc.status, "ok", qc.message);
[~, rec] = fileparts(tc.TestData.name);
scouts = fullfile(conn, 'Scouts time-series', rec, ['Scouts_' S.inv{1} '_' S.montages{1} '_Desikan_Killiany_68.mat']);
verifyFalse(tc, isfile(scouts));
S.save_scouts = true;
evalc('qc = run_pipeline(tc.TestData.name, tc.TestData.data, conn, S);');
verifyEqual(tc, qc.status, "ok", qc.message);                       % computed again, not skipped
verifyTrue(tc, isfile(scouts));
evalc('qc = run_pipeline(tc.TestData.name, tc.TestData.data, conn, S);');
verifyEqual(tc, qc.status, "skipped (up to date)");
% region time series of earlier code with the same outputs (an accepted
% key), kept by a recording computed again without S.save_scouts: given
% the current key, that of the outputs made now, so check_scouts reads
% them with these outputs
[~, ~, acc] = settings_key(S, '', S.inv{1}, '', 'scouts');
verifyGreaterThan(tc, numel(acc), 1);
scouts_key = acc{end};  save(scouts, 'scouts_key', '-append');      % as earlier code saved them
out = fullfile(conn, 'cmats', rec, ['static_cmats_' S.inv{1} '_' S.montages{1} '_Desikan_Killiany_68_alpha.mat']);
delete(out);
S.save_scouts = false;
evalc('qc = run_pipeline(tc.TestData.name, tc.TestData.data, conn, S);');
verifyEqual(tc, qc.status, "ok", qc.message);
verifyTrue(tc, isfile(scouts));
w = load(scouts, 'scouts_key');
verifyEqual(tc, w.scouts_key, acc{1});
M = load(out, 'info');
verifyEqual(tc, M.info.scouts_key, acc{1});
verifyNotEmpty(tc, check_scouts(scouts, M.info, {'src_data'}).src_data);
end

function test_keys_do_not_depend_on_the_order_of_band_fields(tc)
% a band written with its fields in another order has the same key; the
% key of the order given (an earlier version's key) is accepted too
S = tc.TestData.S;
S.bands = struct('name', 'alpha', 'fmin', 8, 'fmax', 13);
R = S;  R.bands = struct('fmax', 13, 'name', 'alpha', 'fmin', 8);
[k, ~, acc] = settings_key(S, tc.TestData.set, S.inv{1}, 'alpha');
[kr, ~, accr] = settings_key(R, tc.TestData.set, S.inv{1}, 'alpha');
verifyEqual(tc, kr, k);
verifyTrue(tc, all(ismember(acc, accr)));
verifyGreaterThan(tc, numel(accr), numel(acc));                    % and those of the order given
end

function test_input_key_follows_brainvision_data_file(tc)
% a BrainVision header whose DataFile and MarkerFile have another name:
% those files enter the input key (a changed data file is seen); a header
% naming files of its own name has the key of those files only
S = tc.TestData.S;
d = fullfile(tc.TestData.tmp, 'vhdr_key');  mkdir(d);
write = @(f, t) fileWrite(fullfile(d, f), t);
write('rec.vhdr', sprintf('Brain Vision Data Exchange Header File Version 1.0\n[Common Infos]\nDataFile=data_1.eeg\nMarkerFile=data_1.vmrk\n'));
write('data_1.eeg', 'a');  write('data_1.vmrk', 'm');
[~, k1] = settings_key(S, fullfile(d, 'rec.vhdr'));
write('data_1.eeg', 'b');
[~, k2] = settings_key(S, fullfile(d, 'rec.vhdr'));
verifyNotEqual(tc, k2, k1);
write('data_1.vmrk', 'n');
[~, k3] = settings_key(S, fullfile(d, 'rec.vhdr'));
verifyNotEqual(tc, k3, k2);
write('own.vhdr', sprintf('[Common Infos]\nDataFile=own.eeg\nMarkerFile=own.vmrk\n'));
write('own.eeg', 'a');  write('own.vmrk', 'm');
[~, k4] = settings_key(S, fullfile(d, 'own.vhdr'));
verifyEqual(tc, k4, file_fingerprint(fullfile(d, {'own.eeg', 'own.vhdr', 'own.vmrk'})));   % as before
end

function test_input_key_leaves_out_sidecars_and_copies(tc)
% a BIDS sidecar (.json, .tsv) or a backup copy (.bak, a name ending in ~)
% next to a recording does not change its input key; a companion the
% reader reads (EEGLAB .fdt) does
S = tc.TestData.S;
d = fullfile(tc.TestData.tmp, 'sidecar_key');  mkdir(d);
write = @(f, t) fileWrite(fullfile(d, f), t);
write('r_eeg.set', 'a');  write('r_eeg.fdt', 'x');
[~, k1] = settings_key(S, fullfile(d, 'r_eeg.set'));
verifyEqual(tc, k1, file_fingerprint(fullfile(d, {'r_eeg.fdt', 'r_eeg.set'})));
write('r_eeg.json', '{"PowerLineFrequency": 50}');  write('r_eeg.tsv', 'x');
write('r_eeg.set.bak', 'old');  write('r_eeg.set~', 'old');  write('r_eeg.orig', 'old');
[~, k2] = settings_key(S, fullfile(d, 'r_eeg.set'));
verifyEqual(tc, k2, k1);
write('r_eeg.fdt', 'y');
[~, k3] = settings_key(S, fullfile(d, 'r_eeg.set'));
verifyNotEqual(tc, k3, k1);
end

function fileWrite(f, t)
fid = fopen(f, 'w');  fprintf(fid, '%s', t);  fclose(fid);
end

function test_measures_and_halves_that_cannot_be_computed_are_nan(tc)
% the symmetric orthogonalisation of 68 regions from 60 channels (fewer
% independent signals than regions): that measure NaN for this recording,
% with a warning naming it, the other measures computed; a split half too
% short for dwPLI (fewer than 10 epochs): dwPLI NaN in that half; a half without
% samples: NaN. None of them stops the recording
S = tc.TestData.S;
S.results = fullfile(tc.TestData.tmp, 'results_nan');
S.dynamic = false;  S.conn = {'plv', 'dwpli', 'aec_symorth'};  S.static_matrices = {};   % no window mean
% the alpha filter's trim at each edge (its transient)
fs = tc.TestData.fs;
[~, ~, trim] = bandpass_pieces(randn(2, fs * 12), fs, 7, 13, [1, fs * 12], 0, S);
S.bands = struct('name', {'alpha'}, 'fmin', {7}, 'fmax', {13});
S.core_duration = 10.2 + trim;  S.stop_on_error = true;   % analysed trim-10.2 s: the even half 0.2 s
conn = fullfile(S.results, 'Connectivity');
qc = verifyWarning(tc, @() run_pipeline(tc.TestData.name, tc.TestData.data, conn, S), ...
    'run_pipeline:not_computed');
verifyEqual(tc, qc.status, "ok", qc.message);
verifyEqual(tc, qc.measures_nan, "aec_symorth");
[~, rec] = fileparts(tc.TestData.name);
file = fullfile(conn, 'cmats', rec, ['static_cmats_eloreta_' S.montages{1} '_Desikan_Killiany_68_alpha.mat']);
w = load(file);
off = ~eye(68);
verifyTrue(tc, all(isfinite(w.static_full_cmats(1:2, :, :)), 'all'));
verifyTrue(tc, all(isnan(w.static_full_cmats(3, off))));
verifySubstring(tc, w.info.not_computed.aec_symorth, 'independent signals');
L = round(6 / 10 * fs);                            % dwPLI epochs: 6 cycles of the band centre
verifyGreaterThan(tc, w.info.halves_s(2), 0);
verifyLessThan(tc, w.info.halves_s(2), 10 * L / fs);
verifyTrue(tc, all(isfinite(w.static_halves(:, 1, :, :)), 'all'));   % PLV in both halves
verifyTrue(tc, all(isfinite(w.static_halves(1, 2, :, :)), 'all'));   % dwPLI in the odd half
verifyTrue(tc, all(isnan(w.static_halves(2, 2, off))));              % not in the even half
% analysed trim-9 s: the even half is empty
S.core_duration = 9 + trim;  S.conn = {'plv'};
S.results = fullfile(tc.TestData.tmp, 'results_half');
qc = run_pipeline(tc.TestData.name, tc.TestData.data, fullfile(S.results, 'Connectivity'), S);
verifyEqual(tc, qc.status, "ok", qc.message);
w = load(strrep(file, conn, fullfile(S.results, 'Connectivity')));
verifyEqual(tc, w.info.halves_s(2), 0);
verifyTrue(tc, all(isnan(w.static_halves(2, :, :, :)), 'all') && all(isnan(w.static_power_halves(:, 2))));
verifyTrue(tc, all(isfinite(w.static_halves(1, :, :, :)), 'all'));
end

function test_band_too_narrow_counts_as_done(tc)
% a band anchored on the IAF that is too narrow for this recording's IAF is
% left out, and counts as done: a second run skips the recording
S = tc.TestData.S;  S.montages = {'EEGLAB_61'};
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'simulation'));
p = sim.default_params(S);
p.out_dir = fullfile(tc.TestData.tmp, 'sim_alpha');
p.n_per_group = [1, 0];  p.duration_s = 40;  p.alpha_rms = 2;  p.seed = 5;
evalc('sim.simulate_dataset(S, p);');
S.results = fullfile(tc.TestData.tmp, 'results_narrow');
S.dynamic = false;  S.conn = {'wpli'};  S.core_duration = [];  S.stop_on_error = true;
S.individual_bands = true;  S.static_matrices = {};
S.bands_individual = struct('name', {'alpha', 'narrow_iaf'}, 'fmin', {7, 'iaf'}, 'fmax', {13, 'iaf+0.5'});
evalc('S = setup_toolboxes(S);');                  % restingIAF
conn = fullfile(S.results, 'Connectivity');
evalc('qc = run_pipeline(''control_001_sim.set'', fullfile(p.out_dir, ''eeg''), conn, S);');
verifyEqual(tc, qc.status, "ok", qc.message);
verifyFalse(tc, isnan(qc.iaf));
verifyEqual(tc, qc.bands_skipped, "narrow_iaf");
printed = evalc('qc = run_pipeline(''control_001_sim.set'', fullfile(p.out_dir, ''eeg''), conn, S);');
verifyEqual(tc, qc.status, "skipped (up to date)", printed);
verifyEqual(tc, qc.bands_skipped, "narrow_iaf");
end

function test_iaf_edge_check_at_any_rate(tc)
% the edge check compares bins, channel by channel: a recording without
% alpha (beta states: a "peak" at the 13 Hz edge) is rejected at 250, 500,
% 512 and 1000 Hz, with an even and an odd number of channels (also when
% exactly half of an even number of channels have their maximum on the
% edge bin); a recording with alpha keeps
% its IAF
S = tc.TestData.S;  S.montages = {'EEGLAB_61'};
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'simulation'));
opt = S.iaf;  opt.checks = {'irasa'};
for alpha = [0 2]
    p = sim.default_params(S);
    p.out_dir = fullfile(tc.TestData.tmp, sprintf('sim_iaf_%d', alpha));
    p.n_per_group = [1, 0];  p.duration_s = 60;  p.alpha_rms = alpha;  p.seed = 5;
    evalc('truth = sim.simulate_dataset(S, p);');
    E = get_eeg_data(fullfile(p.out_dir, 'eeg', 'control_001_sim.set'), setfield(S, 'core_duration', [])); %#ok<SFLD>
    for nch = [10 11]
        chans = opt.channels(1:nch);
        [~, r] = ismember(lower(chans), lower(E.label));
        X = E.data(r, :) - mean(E.data, 1);
        for fs = [250 500 512 1000]
            [up, down] = rat(fs / 512);
            Xr = resample(X', up, down)';
            evalc('R = individual_alpha_frequency(Xr, chans, fs, [1, size(Xr, 2)], opt);');
            what = sprintf('alpha %g, %d channels, %d Hz', alpha, nch, fs);
            if alpha == 0
                verifyTrue(tc, isnan(R.value), what);
                verifySubstring(tc, R.flag, 'not an alpha peak', what);
                verifyGreaterThanOrEqual(tc, R.irasa_edge, 0.5, what);
                if fs == 250 && nch == 10               % the CoG fallback, on the same flank, fails too: named
                    oc = opt;  oc.no_peak = 'cog';
                    evalc('Rc = individual_alpha_frequency(Xr, chans, fs, [1, size(Xr, 2)], oc);');
                    verifyTrue(tc, isnan(Rc.value));
                    verifySubstring(tc, Rc.flag, 'nor a CoG: left out of the anchored bands');
                end
            else
                verifyLessThan(tc, abs(R.value - truth.subjects(1).iaf), 0.5, what);   % 10.52-10.56 for 10.28
            end
        end
    end
end
end

function test_iaf_of_pieces(tc)
% resting_iaf_pieces: restingIAF exactly on one piece; with several pieces,
% each channel's Welch spectrum is the mean of the pieces' spectra weighted
% by their numbers of 4 s segments, so no segment crosses a join
S = tc.TestData.S;
S.individual_bands = true;
evalc('S = setup_toolboxes(S);');                  % restingIAF
o = S.iaf;
fs = 250;  rng(7);
t = (0:60 * fs - 1) / fs;
X = randn(6, numel(t)) + 2 * sin(2 * pi * 10.3 * t + 2 * pi * rand(6, 1));
args = {o.cmin, [1 40], fs, o.search, o.sgf_frame, o.sgf_order};
[s0, c0] = restingIAF(X, 6, args{:});
[s1, c1] = resting_iaf_pieces(X, [1, size(X, 2)], args{:});
verifyEqual(tc, s1, s0);
verifyEqual(tc, [c1.pxx], [c0.pxx]);
% a second piece with the same spectrum (the first, sign-flipped): the same
% spectra as the first piece alone; joined, the step at the join enters them
A = X(:, 1:30 * fs);
[sa, ca] = resting_iaf_pieces(A, [1, size(A, 2)], args{:});
J = [A, -A];
[sj, cj] = resting_iaf_pieces(J, [1, 30 * fs; 30 * fs + 1, 60 * fs], args{:});
verifyEqual(tc, [cj.pxx], [ca.pxx], 'RelTol', 1e-10);
verifyEqual(tc, sj.paf, sa.paf, 'AbsTol', 1e-10);
[~, cx] = resting_iaf_pieces(J, [1, 60 * fs], args{:});
verifyGreaterThan(tc, max(abs([cx.pxx] ./ [ca.pxx] - 1), [], 'all'), 1e-3);
% pieces of 20 and 40 s: weighted by their segments (9 and 19)
B = [X(:, 1:20 * fs), 3 * X(:, 20 * fs + 1:end)];
pieces = [1, 20 * fs; 20 * fs + 1, 60 * fs];
[~, cb] = resting_iaf_pieces(B, pieces, args{:});
[p1, f] = pwelch(B(1, 1:20 * fs), hamming(4 * fs), [], [], fs);
p2 = pwelch(B(1, 20 * fs + 1:end), hamming(4 * fs), [], [], fs);
p = (9 * p1 + 19 * p2) / 28;
p = p(dsearchn(f, 1):dsearchn(f, 40));
verifyEqual(tc, cb(1).pxx, p / mean(p), 'RelTol', 1e-10);
end

function test_anchored_bands_keep_windows_and_filter(tc)
% a band anchored on the IAF takes its windows, dwPLI epochs and filter
% transition from the band at IAF 10 Hz (S.band_ref, cycles_centre), the
% same at every IAF (following each recording's edges, the 'brainstorm'
% transition would jump from 0.5 to 1 Hz where the lower edge crosses
% 5 Hz). A fixed band (S.band_ref empty) uses its own edges
S = tc.TestData.S;
fs = 250;  rng(8);
x = randn(3, fs * 40);  seg = [1, size(x, 2)];
theta = struct('name', 'theta_iaf', 'fmin', 'iaf-6', 'fmax', 'iaf-4');
[r1, r2] = band_edges(theta, 10, S.iaf);
verifyEqual(tc, [r1, r2], [4, 6]);
for ft = {'brainstorm', 'window', 'eeglab'}
    S.filter_transition = ft{1};
    T = nan(1, 3);  W = nan(3, 2);
    for k = 1:3
        iaf = [9.2, 10, 11.6];
        [lo, hi] = band_edges(theta, iaf(k), S.iaf);
        Sb = S;  Sb.band_ref = [r1, r2];
        [y, sg, ~, T(k)] = bandpass_pieces(x, fs, lo, hi, seg, 0, Sb);
        Sb.conn = {'wpli', 'dwpli'};  Sb.dynamic = true;  Sb.static_matrices = {};
        [~, ~, ~, info] = get_all_connectivity_mats(y, fs, lo, hi, sg, Sb);
        W(k, :) = [info.windows{1}.samples, info.windows{2}.samples];
        verifyEqual(tc, connectivity.dwpli_epoch(fs, lo, hi, Sb).seconds, 6 / 5);
    end
    verifyEqual(tc, T, repmat(T(1), 1, 3), ft{1});
    if strcmp(ft{1}, 'brainstorm'), verifyEqual(tc, T(1), 0.5); end   % Brainstorm's rule at the lower edge at IAF 10
    verifyEqual(tc, W, repmat(W(2, :), 3, 1), ft{1});
    verifyEqual(tc, W(1, 1), round(6 / 5 * fs), 'AbsTol', 1, ft{1});
end
S.filter_transition = 'brainstorm';
[~, ~, ~, t0] = bandpass_pieces(x, fs, 5.6, 7.6, seg, 0, S);
verifyEmpty(tc, t0);                                % a fixed band: Brainstorm's own default
S.band_ref = [];
verifyEqual(tc, cycles_centre(5.6, 7.6, S), 6.6, 'AbsTol', 1e-12);
end

function test_channels_matching_no_cap_name_the_cap_files(tc)
% labels that are not 10-20 names (EGI E1..E61): the error says to give the
% cap's channel file and where Brainstorm keeps them
S = tc.TestData.S;  S.core_duration = 20;  S.stop_on_error = true;
EEG = load(tc.TestData.set, '-mat');
for k = 1:numel(EEG.chanlocs), EEG.chanlocs(k).labels = sprintf('E%d', k); end
d = fullfile(tc.TestData.tmp, 'egi_labels');
mkdir(d);
save(fullfile(d, 'egi_labels.set'), '-struct', 'EEG', '-mat');
S.results = fullfile(tc.TestData.tmp, 'results_egi');
try
    evalc('run_pipeline(''egi_labels.set'', d, fullfile(S.results, ''Connectivity''), S)');
    verifyFail(tc, 'no error');
catch err
    verifyEqual(tc, err.identifier, 'run_pipeline:channels');
    verifySubstring(tc, err.message, 'channel_GSN_HydroCel_128_E1.mat');
    verifySubstring(tc, err.message, fullfile('brainstorm3', 'defaults', 'eeg', 'ICBM152'));
end
end

function test_stage1_on_one_recording(tc)
% the whole stage on 30 s of one recording, five measures, two inverses;
% the stored windows and whole-recording matrices equal
% get_all_connectivity_mats of the stored region time series after
% bandpass_pieces, so run_pipeline passes every measure the signal, band,
% pieces and windows, and keeps their order (tools/compare_with_brainstorm.m
% compares the measures with Brainstorm)
S = tc.TestData.S;
S.results = fullfile(tc.TestData.tmp, 'results');
S.core_duration = 30;  S.stop_on_error = true;  S.save_scouts = true;
S.inv = {'eloreta', 'wmne'};
S.conn = {'plv', 'wpli', 'aec', 'ciplv', 'dwpli'};
S.bands = struct('name', {'beta1'}, 'fmin', {13}, 'fmax', {20});   % trimmed by S.edge_trim (1 s), below
qc = run_pipeline(tc.TestData.name, tc.TestData.data, fullfile(S.results, 'Connectivity'), S);
verifyEqual(tc, qc.status, "ok");
verifyEqual(tc, qc.n_channels, tc.TestData.nchan);
[~, rec] = fileparts(tc.TestData.name);
tag = ['eloreta_' S.montages{1} '_Desikan_Killiany_68'];
L = load(fullfile(S.results, 'Connectivity', 'cmats', rec, ['cmats_' tag '_beta1.mat']));
verifyEqual(tc, numel(L.cmats), 5);
verifyEqual(tc, size(L.cmats{2}, 2:3), [68 68]);
verifyEqual(tc, numel(L.info.roi_labels), 68);
w = L.info.windows{2};
verifyEqual(tc, size(w.centre_s), size(w.first_sample));            % one time per window
verifyEqual(tc, w.centre_s(1), 1 + (w.samples - 1) / 2 / tc.TestData.fs, 'AbsTol', 1e-9);   % after the 1 s trimmed edge
sc = load(fullfile(S.results, 'Connectivity', 'Scouts time-series', rec, ['Scouts_' tag '.mat']));
F = load(fullfile(S.results, 'Connectivity', 'cmats', rec, ['static_cmats_' tag '_beta1.mat']));
[Zf, seg] = bandpass_pieces(sc.src_data, sc.srate, 13, 20, sc.segments, sc.onset_s, S);
[c, ~, f] = get_all_connectivity_mats(Zf, sc.srate, 13, 20, seg, S);
for k = 1:5
    verifyEqual(tc, double(L.cmats{k}), double(c{k}), 'AbsTol', 1e-12, S.conn{k});
end
verifyEqual(tc, F.static_full_cmats, f, 'AbsTol', 1e-12);
verifyTrue(tc, all(L.cmats{4}(:) >= 0 & L.cmats{4}(:) <= 1));      % ciPLV in [0, 1]
verifyTrue(tc, all(L.cmats{5}(:) <= 1) && any(L.cmats{5}(:) < 0)); % dwPLI: at most 1, can be negative
end

function delete_existing(files)
% the files of the list that exist
for i = 1:numel(files)
    if isfile(files{i}), delete(files{i}); end
end
end
