function guard_outputs(S, where, old, new, advice)
%GUARD_OUTPUTS Stop before outputs made with other settings are replaced.
%   guard_outputs(S, where, old, new, advice): old and new are the settings
%   of the outputs in WHERE and of this run (settings_snapshot, or the
%   settings part of a stage 1 key). When they differ (settings_changes),
%   the outputs are kept and the run stops with the settings that differ
%   and ADVICE (how to keep both); with S.replace_outputs = true they are
%   replaced, with a line in the log. The same settings: nothing to say
%   (a run again with the same settings, or with newer code, replaces its
%   own outputs).
d = settings_changes(old, new);
if isempty(d), return; end
list = strjoin(d(1:min(12, end)), ', ');
if numel(d) > 12, list = sprintf('%s and %d more', list, numel(d) - 12); end
if isfield(S, 'replace_outputs') && S.replace_outputs
    fprintf('%s: made with other settings (%s); replaced (S.replace_outputs = true)\n', where, list);
    return
end
error('guard_outputs:other_settings', ['%s holds outputs made with other settings (%s); they are kept ' ...
    'and nothing was run. %s Or set S.replace_outputs = true to replace them.'], where, list, advice);
end
