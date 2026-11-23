function check_cap_labels(name, left_out, labels, montage, S, id)
%CHECK_CAP_LABELS Stop when a recording's labels are those of another cap system, matched by coincidence.
%   check_cap_labels(name, left_out, labels, montage, S, id)
%   name      the recording (for the message)
%   left_out  the file's channels that the montage does not know
%             (get_eeg_montage, report.left_out)
%   labels    the channels matched (and used) by name
%   montage   the montage (S.montages{1})
%   S         the settings (S.channel_subset)
%   id        the error identifier of the caller (e.g. 'run_pipeline:cap_labels')
%   Labels of another cap system (BioSemi A1..H32, EGI E1..E256, numbered
%   channels) left out in larger number than the channels matched: the
%   matches are coincidences (a BioSemi 256-channel cap has F1-F10, C1-C6,
%   A1 and A2 at other places than their 10-20 namesakes), and their
%   positions would be wrong. Not checked when S.channel_subset names the
%   channels to use. The same rule in every stage that reads recordings
%   (stage 1, the PSD analysis, the spectral profile, the window measures),
%   so that a recording stage 1 refuses enters no other analysis either.
other = left_out(~cellfun(@isempty, regexpi(cellstr(left_out), ...
    '^(eeg)?[\s_-]*([a-h]\d{1,2}|e\d{1,3}|ch[\s_-]*\d{1,3}|\d{1,3})$', 'once')));
if isempty(S.channel_subset) && numel(other) > numel(labels)
    labels = cellstr(labels);
    error(id, ['%s: %d of its channels have labels of another cap system (%s, ...) ' ...
        'and only %d match montage %s by name (%s), probably by coincidence: their positions would be ' ...
        'wrong. Set S.montages to the cap''s own channel file (docs/settings.md, Caps), or S.channel_subset ' ...
        'to the matched channels if they are right'], name, numel(other), strjoin(other(1:min(4, end)), ', '), ...
        numel(labels), montage, strjoin(labels(1:min(8, end)), ', '));
end
end
