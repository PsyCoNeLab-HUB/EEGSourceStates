function Sc = check_scouts(file, info, vars)
%CHECK_SCOUTS Read region time series of stage 1, checked against an output of the same recording.
%   Sc = check_scouts(file, info) loads Scouts_<inv>_<cap>_<atlas>.mat (stage
%   1 with S.save_scouts) and stops (check_scouts:other_run) unless it holds
%   the region signals of the stage 1 output whose info is given (a
%   cmats_*.mat or static_cmats_*.mat of the same recording, inverse
%   method, cap and atlas). The steps that read them (the surrogate test of
%   the states, the window measures, the surrogate variability) filter and
%   cut them as stage 1 did, so region signals of another run (a recording
%   or settings changed since) would give values that do not belong to the
%   windows they are compared with.
%   Since 1.4.0 both carry the key of the settings that shape the region
%   signals (scouts_key, settings_key 'scouts') and the recording's
%   input_key: they must be equal. Files of earlier versions: their
%   channels, regions and sampling rate must be those of the output (the
%   steps that read them also check the pieces and windows they give).
%   Sc = check_scouts(file, info, vars) loads only the variables vars (the
%   ones checked are added).
if nargin < 3, vars = {}; end
if ~isfile(file)
    error('check_scouts:missing', '%s not found: stage 1 with S.save_scouts = true saves the region time series', file);
end
have = who('-file', file);
checked = {'scouts_key', 'input_key', 'channels', 'roi_labels', 'srate'};
if isempty(vars)
    Sc = load(file);
else
    Sc = load(file, vars{:}, checked{ismember(checked, have)});
end
if isfield(Sc, 'scouts_key') && isfield(info, 'scouts_key')
    same = strcmp(Sc.scouts_key, info.scouts_key) && isfield(Sc, 'input_key') && isfield(info, 'input_key') && ...
        strcmp(Sc.input_key, info.input_key);
    what = 'their settings or recording (keys)';
else
    same = (~isfield(Sc, 'channels') || ~isfield(info, 'channels') || isequal(cellstr(Sc.channels(:)), cellstr(info.channels(:)))) && ...
        (~isfield(Sc, 'roi_labels') || ~isfield(info, 'roi_labels') || isequal(cellstr(Sc.roi_labels(:)), cellstr(info.roi_labels(:)))) && ...
        (~isfield(Sc, 'srate') || ~isfield(info, 'srate') || abs(Sc.srate - info.srate) < 1e-9);
    what = 'their channels, regions or sampling rate';
end
if ~same
    error('check_scouts:other_run', ['%s: these region time series are not those of the stage 1 outputs (%s ' ...
        'differ): stage 1 recomputed the recording without saving them. Remove this file and run stage 1 ' ...
        'again with S.save_scouts = true: it recomputes the recording'], file, what);
end
end
