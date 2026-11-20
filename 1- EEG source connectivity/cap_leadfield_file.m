function file = cap_leadfield_file(cap, free, S)
%CAP_LEADFIELD_FILE The cached leadfield of a cap given as a file, on the shipped head.
%   file = cap_leadfield_file(cap, free, S): the file that holds the
%   leadfield of the cap file cap, for S.orientation = 'free' (free true)
%   or 'normal':
%   - <S.results>/Connectivity/leadfields/ftLeadfield_<name>_<content>_normal.mat,
%     or _free.mat for the three orientations, with <name> the cap's file
%     name (makeValidName) and <content> 10 characters of the cap file's
%     fingerprint (file_fingerprint): another cap of the same name, or the
%     cap edited, gets a file of its own, and the 'free' leadfield does not
%     replace the 'normal' one. A file is never written again once
%     complete, so the key of the stage 1 outputs made with it
%     (settings_key, which includes the file's content) stays the same.
%     Kept with the results, not in the code's folder (which may be read
%     only, or shared by several studies); in inputs/ of this folder
%     without S.results;
%   - a leadfield made by an earlier version in inputs/ of this folder,
%     ftLeadfield_<name>_normal.mat, as long as its labels and positions
%     are the cap's (within 1e-6 m) and, for 'free', it holds the three
%     orientations: the outputs made with it stay up to date. Files of
%     that name are no longer written.
%   The file may not exist yet: get_ftHeadmodel_and_ftLeadfield computes it.
%   Used by get_ftHeadmodel_and_ftLeadfield and by settings_key, so that
%   the key includes the file the run reads.
in = fullfile(fileparts(mfilename('fullpath')), 'inputs');
folder = in;
if nargin > 2 && isfield(S, 'results') && ~isempty(S.results)
    folder = fullfile(char(S.results), 'Connectivity', 'leadfields');
end
persistent fits
if isempty(fits), fits = containers.Map(); end
[~, stem] = fileparts(cap);
name = matlab.lang.makeValidName(stem);
content = file_fingerprint({cap});
kind = 'normal';
if free, kind = 'free'; end
file = fullfile(folder, sprintf('ftLeadfield_%s_%s_%s.mat', name, content(1:10), kind));
old = fullfile(in, ['ftLeadfield_' name '_normal.mat']);
d = dir(old);
if isempty(d), return; end
key = sprintf('%s|%s|%d|%.10f|%d', content, old, d(1).bytes, d(1).datenum, free);
if ~isKey(fits, key), fits(key) = old_fits(cap, old, free); end
if fits(key), file = old; end
end

function ok = old_fits(cap, old, free)
% the earlier file holds this cap's leadfield (and the three orientations
% when asked for); a file it cannot read does not fit (a new one is made)
ok = false;
try
    w = whos('-file', old);
    if ~all(ismember({'labels', 'elec_pos'}, {w.name})) || (free && ~ismember('G_free', {w.name}))
        return
    end
    L = load(old, 'labels', 'elec_pos');
    elec = BS_to_ft_channels(cap, []);
    ok = isequal(lower(cellstr(L.labels(:))), lower(elec.label(:))) && ...
        isequal(size(L.elec_pos), size(elec.chanpos)) && max(abs(L.elec_pos(:) - elec.chanpos(:))) <= 1e-6;
catch
end
end
