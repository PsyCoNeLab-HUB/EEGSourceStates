function [ftHeadmodel, ftLeadfield] = get_ftHeadmodel_and_ftLeadfield(montage, atlas, S, A)
%GET_FTHEADMODEL_AND_FTLEADFIELD Head model and leadfield (FieldTrip format), cached (inputs/; a cap file's with the results).
%   [ftHeadmodel, ftLeadfield] = get_ftHeadmodel_and_ftLeadfield(montage, atlas, S)
%   Loads the cached leadfield of the montage, or computes it (BEM of the
%   ICBM152 head: scalp, outer and inner skull,
%   conductivities 1 / 0.0125 / 1; sources = the 15,002 vertices of
%   tess_cortex_pial_low, on which every atlas of inputs/ is defined).
%   Montages (get_ftElec):
%     'EEGLAB_61'      ftLeadfield_EEGLab_61_corrected.mat: the corrected
%                      electrode positions, average-referenced
%     'ASA_10-05_343'  ftLeadfield_ASA_10-05_343_normal.mat: 343 standard
%                      positions, normal orientation only (single, 20 MB);
%                      ftLeadfield_ASA_10-05_343_tangential.mat: the gain
%                      along two tangents (single, 39 MB), read for wMNE
%     a channel file   ftLeadfield_<file name>_<content>_normal.mat in
%                      <S.results>/Connectivity/leadfields/ (cap_leadfield_file:
%                      named by the file's content, so another cap of the
%                      same name or an edited cap gets its own file),
%                      computed the first time (see below)
%   ftLeadfield.leadfield{i} is nChannels x 3 (x, y, z) or, for the normal
%   files, nChannels x 1 (dipole along the cortical normal, ftLeadfield.ori
%   = 'normal'); get_inverse_solution handles both. With wMNE in S.inv and
%   the normal orientation, a normal file's leadfield also gets
%   ftLeadfield.leadfield_free{i}, nChannels x 3, each source's gain in
%   three orientations, from which wMNE weights depth (as Brainstorm's
%   minimum norm): for 'ASA_10-05_343' from the shipped normal gain and
%   ftLeadfield_ASA_10-05_343_tangential.mat (the gain along two tangents of
%   each source, single precision: x, y, z = normal n, tangents t1, t2 as
%   G_n n + G_t1 t1 + G_t2 t2), for a cap given as a file from its
%   three-orientation file (computed the first time, below), on another
%   head from its leadfield file (computed again with G_free when it has
%   none). With S.orientation =
%   'free', a cap given as a file gets its three-orientation leadfield
%   (G_free) in a file of its own, ftLeadfield_<file name>_<content>_free.mat;
%   the ASA_10-05_343 file has the normal orientation only. The average reference
%   is applied in run_pipeline to the channels actually used.
%   Computing a leadfield needs OpenMEEG: FieldTrip's 'openmeeg' method
%   when the OpenMEEG programs are installed, or the
%   Python OpenMEEG package through tools/build_leadfield_openmeeg.py
%   (S.openmeeg_python = the Python executable). Files are found from this
%   folder, whatever the current directory. The head model (177 MB)
%   is only needed by FieldTrip's route.
%   [ftHeadmodel, ftLeadfield] = get_ftHeadmodel_and_ftLeadfield(montage, atlas, S, A)
%   on another head A (get_anatomy; S.anatomy): the same BEM (conductivities,
%   OpenMEEG) on that head's surfaces and cortex, with its cap
%   channel_<montage>.mat, cached in its folder as ftLeadfield_<montage>_normal.mat
%   (computed the first time, and again when the surfaces or the cap change:
%   their fingerprint is kept in the file, anatomy_key).
if nargin < 3, S = struct(); end
if nargin < 4 || isempty(A), A = get_anatomy(struct()); end
free = isfield(S, 'orientation') && strcmp(S.orientation, 'free');
in = fullfile(fileparts(mfilename('fullpath')), 'inputs');
if ~strcmp(atlas, 'Desikan_Killiany_68') && ~isfile(atlas)
    get_atlas(atlas, A);                            % an atlas of the cortex, by name (else an error)
end
if ~A.shipped
    [ftHeadmodel, ftLeadfield] = other_head(montage, A, S, free);
    return
end
cortex_file = fullfile(in, 'tess_cortex_pial_low.mat');
switch montage
    case 'EEGLAB_61'
        file_channel = fullfile(in, 'channel_EEGLab_61_corrected_bs.mat');
        file_leadfield = fullfile(in, 'ftLeadfield_EEGLab_61_corrected.mat');
    case 'ASA_10-05_343'
        file_channel = fullfile(in, 'channel_ASA_10-05_343_bs.mat');
        file_leadfield = fullfile(in, 'ftLeadfield_ASA_10-05_343_normal.mat');
    otherwise
        if ~isfile(montage)
            error('get_ftHeadmodel_and_ftLeadfield:montage', 'No inputs defined for montage %s', montage);
        end
        file_channel = montage;
        file_leadfield = cap_leadfield_file(montage, free, S);    % never written again once complete
end
file_headmodel = fullfile(in, 'ftHeadmodel_EEGLab_61.mat');     % same BEM for every montage
ftHeadmodel = [];                     % not needed: ft_sourceanalysis uses the precomputed leadfield

if ~isfile(file_leadfield)
    if ~isfolder(fileparts(file_leadfield)), mkdir(fileparts(file_leadfield)); end
    compute_leadfield(file_channel, file_leadfield, file_headmodel, A, S);
end
ftLeadfield = load_leadfield(file_leadfield, free);
elec = get_ftElec(montage);
if ~isequal(lower(elec.label(:)), lower(ftLeadfield.label(:)))
    error('get_ftHeadmodel_and_ftLeadfield:labels', '%s: the leadfield channels differ from the montage''s', file_leadfield);
end
if wmne_depth(S, ftLeadfield)                       % wMNE's depth weights: each source's gain in three orientations
    switch montage
        case 'ASA_10-05_343'
            ftLeadfield.leadfield_free = asa_free_gain(in, ftLeadfield, cortex_file);
        otherwise                                   % a cap given as a file: its three-orientation file
            file_free = cap_leadfield_file(montage, true, S);
            if ~isfile(file_free)
                S_free = S;  S_free.orientation = 'free';
                compute_leadfield(file_channel, file_free, file_headmodel, A, S_free);
            end
            L3 = load_leadfield(file_free, true);
            if ~isequal(lower(L3.label(:)), lower(ftLeadfield.label(:)))
                error('get_ftHeadmodel_and_ftLeadfield:labels', '%s: its channels differ from %s''s', file_free, file_leadfield);
            end
            % the same forward model as the normal file (which eLORETA and
            % LCMV use): an earlier normal file is reused while its labels
            % and positions fit (cap_leadfield_file), the free one may be
            % computed now, with another OpenMEEG or head model
            gap = free_normal_gap(L3.leadfield, ftLeadfield.leadfield, A.cortex);
            if gap > 1e-5
                error('get_ftHeadmodel_and_ftLeadfield:free_gain', ['%s and %s are not the same forward ' ...
                    'model: the three-orientation gain projected on the cortex normals differs from the normal ' ...
                    'gain by %.2g of its largest value (another OpenMEEG version or head model?). Move both ' ...
                    'away to compute them again'], file_free, file_leadfield, gap);
            end
            ftLeadfield.leadfield_free = L3.leadfield;
    end
end
end

function gap = free_normal_gap(G3, G1, cortex_file)
% the largest difference between the three-orientation gain projected on
% the unit normals and the normal gain, over the largest normal gain (both
% stored as single: about 1e-7 for the same forward model)
C = load(cortex_file, 'VertNormals');
n = C.VertNormals ./ vecnorm(C.VertNormals, 2, 2);
Gn = double(cell2mat(G1(:)'));
if numel(G3) ~= size(Gn, 2) || size(n, 1) ~= size(Gn, 2)
    gap = Inf;
    return
end
P = zeros(size(Gn));
for i = 1:numel(G3)
    P(:, i) = double(G3{i}) * n(i, :)';
end
gap = max(abs(P - Gn), [], 'all') / max(abs(Gn), [], 'all');
end

function tf = wmne_depth(S, L)
% wMNE with the normal orientation, on a leadfield of the normal orientation only
tf = isfield(S, 'inv') && any(strcmp(cellstr(S.inv), 'wmne')) && ...
    ~(isfield(S, 'orientation') && strcmp(S.orientation, 'free')) && size(L.leadfield{1}, 2) == 1;
end

function G3 = asa_free_gain(in, L, cortex_file)
% the ASA cap's gain in three orientations (x, y, z) of each source, from
% its gain along the normal (L, the shipped file) and along two tangents
% (ftLeadfield_ASA_10-05_343_tangential.mat): G_n n + G_t1 t1 + G_t2 t2,
% n, t1, t2 orthonormal (the file's normals: those of the cortex)
T = load(fullfile(in, 'ftLeadfield_ASA_10-05_343_tangential.mat'), 'G_t1', 'G_t2', 'normals', 't1', 't2', 'labels');
if ~isequal(lower(cellstr(T.labels(:))), lower(L.label(:)))
    error('get_ftHeadmodel_and_ftLeadfield:labels', 'ftLeadfield_ASA_10-05_343_tangential.mat: its channels differ from the cap''s');
end
C = load(cortex_file, 'VertNormals');
if max(abs(C.VertNormals ./ vecnorm(C.VertNormals, 2, 2) - T.normals), [], 'all') > 1e-9
    error('get_ftHeadmodel_and_ftLeadfield:normals', ...
        'ftLeadfield_ASA_10-05_343_tangential.mat was not made on the normals of %s', cortex_file);
end
Gn = cell2mat(L.leadfield(:)');
G1 = double(T.G_t1);  G2 = double(T.G_t2);
G3 = zeros(size(Gn, 1), 3, size(Gn, 2));
for k = 1:3
    G3(:, k, :) = reshape(Gn .* T.normals(:, k)' + G1 .* T.t1(:, k)' + G2 .* T.t2(:, k)', size(Gn, 1), 1, []);
end
G3 = reshape(num2cell(G3, [1, 2]), 1, []);
end


function [ftHeadmodel, ftLeadfield] = other_head(montage, A, S, free)
% another head (S.anatomy): its cap and leadfield, in its folder (with
% G_free also when wMNE needs it: wmne_depth)
ftHeadmodel = [];
need_free = free || wmne_depth(S, struct('leadfield', {{0}}));
if need_free, S.orientation = 'free'; end            % compute_leadfield then keeps G_free
file_channel = fullfile(A.dir, ['channel_' file_tag(montage) '.mat']);
file_leadfield = fullfile(A.dir, ['ftLeadfield_' file_tag(montage) '_normal.mat']);
if ~isfile(file_channel)
    error('get_ftHeadmodel_and_ftLeadfield:anatomy', 'No cap %s on the head %s: make_anatomy(S, ''caps'', ''%s'') places it', ...
        montage, A.dir, A.dir);
end
elec = get_ftElec(montage);                         % labels and order of the montage (run_pipeline's channels)
on_head = BS_to_ft_channels(file_channel, []);
if ~isequal(lower(elec.label(:)), lower(on_head.label(:)))
    error('get_ftHeadmodel_and_ftLeadfield:labels', '%s: its channels differ from montage %s''s (labels or order)', ...
        file_channel, montage);
end
anatomy_key = file_fingerprint({A.head, A.outerskull, A.innerskull, A.cortex, file_channel});
if isfile(file_leadfield)
    w = whos('-file', file_leadfield);
    stale = ~ismember('anatomy_key', {w.name});
    if ~stale
        L = load(file_leadfield, 'anatomy_key');
        stale = ~strcmp(L.anatomy_key, anatomy_key);
    end
    if stale
        fprintf('%s: the head''s surfaces or cap changed, leadfield recomputed\n', file_leadfield);
    elseif need_free && ~ismember('G_free', {w.name})
        fprintf('%s: no three-orientation leadfield (S.orientation = ''free'', or wMNE''s depth weights): recomputed\n', ...
            file_leadfield);
        stale = true;
    end
    if stale
        compute_leadfield(file_channel, file_leadfield, fullfile(A.dir, 'ftHeadmodel.mat'), A, S, ...
            struct('anatomy_key', anatomy_key));
    end
end
if ~isfile(file_leadfield)
    compute_leadfield(file_channel, file_leadfield, fullfile(A.dir, 'ftHeadmodel.mat'), A, S, ...
        struct('anatomy_key', anatomy_key));
end
ftLeadfield = load_leadfield(file_leadfield, free);
if ~isequal(lower(elec.label(:)), lower(ftLeadfield.label(:)))
    error('get_ftHeadmodel_and_ftLeadfield:labels', '%s: the leadfield channels differ from the montage''s', file_leadfield);
end
if need_free && ~free
    L3 = load_leadfield(file_leadfield, true);
    ftLeadfield.leadfield_free = L3.leadfield;
end
end


function ftLeadfield = load_leadfield(file_leadfield, free)
w = whos('-file', file_leadfield);
if ismember('ftLeadfield', {w.name})
    load(file_leadfield, 'ftLeadfield');
elseif free && ismember('G_free', {w.name})              % compact file, three orientations
    L = load(file_leadfield, 'G_free', 'labels', 'src_pos');
    G = double(L.G_free);                                % x, y, z of each source
    ftLeadfield = compact_leadfield(L);
    ftLeadfield.leadfield = mat2cell(G, size(G, 1), 3 * ones(1, size(G, 2) / 3));
else                                                     % compact normal-orientation file
    L = load(file_leadfield, 'G_normal', 'labels', 'src_pos');
    G = double(L.G_normal);
    ftLeadfield = compact_leadfield(L);
    ftLeadfield.leadfield = num2cell(G, 1);
    ftLeadfield.ori = 'normal';
end
end


function lf = compact_leadfield(L)
% FieldTrip fields of a compact leadfield file (G_normal or G_free)
lf.pos = L.src_pos;
lf.inside = true(size(L.src_pos, 1), 1);
lf.unit = 'm';
lf.label = cellstr(L.labels(:));
lf.leadfielddimord = '{pos}_chan_ori';
end


function compute_leadfield(file_channel, file_leadfield, file_headmodel, A, S, extra)
% FieldTrip + OpenMEEG programs, else Python OpenMEEG;
% A: the head (get_anatomy), its surfaces and cortex; extra: variables
% saved with the leadfield (anatomy_key). The leadfield is written to a
% temporary file of the same folder and renamed to file_leadfield when
% complete: runs that share the cache (two at once) read the
% previous file or the new one, never a file being written or deleted
if nargin < 6, extra = struct(); end
final = file_leadfield;
file_leadfield = temporary_name(final);
cleanup = onCleanup(@() delete_if_there(file_leadfield));
cortex_file = A.cortex;
if ispc, [st, ~] = system('where om_assemble'); else, [st, ~] = system('which om_assemble'); end
if st == 0
    % the BEM, cached with the fingerprint of the surfaces it was made from:
    % reused only for the same surfaces (a head model of other surfaces, or
    % of a version without the fingerprint, is computed again)
    surfaces_key = file_fingerprint({A.head, A.outerskull, A.innerskull});
    ftHeadmodel = [];
    if isfile(file_headmodel)
        if ismember('surfaces_key', who('-file', file_headmodel))
            H = load(file_headmodel, 'ftHeadmodel', 'surfaces_key');
            if strcmp(H.surfaces_key, surfaces_key), ftHeadmodel = H.ftHeadmodel; end
        end
        if isempty(ftHeadmodel)
            fprintf('%s: not made from these surfaces (or without their fingerprint): computed again\n', file_headmodel);
        end
    end
    if isempty(ftHeadmodel)
        ftGeometry = BS_to_ft_tess({A.head; A.outerskull; A.innerskull});
        cfg = [];
        cfg.method = 'openmeeg';
        cfg.conductivity = [1, 0.0125, 1];          % scalp, skull, brain: the order of the meshes (Brainstorm default)
        ftHeadmodel = ft_prepare_headmodel(cfg, ftGeometry);
        tmp = temporary_name(file_headmodel);
        save(tmp, 'ftHeadmodel', 'surfaces_key');
        movefile(tmp, file_headmodel, 'f');
    end
    ftElec = BS_to_ft_channels(file_channel, []);
    check_cap_positions(ftElec.label, ftElec.chanpos, A.head);   % as the Python route: units, distance
    C = load(cortex_file, 'Vertices', 'VertNormals');               % to the scalp, landmarks
    % cortex points outside the inner skull (a few of the template's pial
    % vertices poke through it): moved 2 mm inside, from the nearest inner
    % skull vertex towards the inner skull's centre, as the Python route
    % (tools/build_leadfield_openmeeg.py), so both routes give the same
    % leadfield; inside: FieldTrip's ft_inside_headmodel
    pos = C.Vertices;
    out = find(~ft_inside_headmodel(pos, ftHeadmodel));
    if ~isempty(out)
        I = load(A.innerskull, 'Vertices');
        near = dsearchn(I.Vertices, pos(out, :));
        inward = mean(I.Vertices, 1) - I.Vertices(near, :);
        pos(out, :) = I.Vertices(near, :) + 0.002 * inward ./ vecnorm(inward, 2, 2);
        fprintf('  %d cortical vertices moved inside the inner skull: %s\n', numel(out), mat2str(out(:)'));
    end
    cfg = [];
    cfg.elec = ftElec;
    cfg.sourcemodel = struct('pos', pos, 'inside', true(size(pos, 1), 1), 'unit', 'm');
    cfg.headmodel = ftHeadmodel;
    cfg.reducerank = 'no';
    lf = ft_prepare_leadfield(cfg);
    n = C.VertNormals ./ vecnorm(C.VertNormals, 2, 2);
    G_normal = zeros(numel(ftElec.label), numel(lf.leadfield), 'single');
    for i = 1:numel(lf.leadfield)
        G_normal(:, i) = lf.leadfield{i} * n(i, :)';
    end
    check_leadfield_physics(G_normal, ftElec.label, ftElec.chanpos, C.Vertices, n, ...   % sign and
        fullfile(fileparts(mfilename('fullpath')), 'inputs', 'channel_ASA_10-05_343_bs.mat'));   % localisation, as Python's
    labels = ftElec.label; src_pos = C.Vertices; elec_pos = ftElec.chanpos;
    note = sprintf('FieldTrip ft_prepare_leadfield, OpenMEEG BEM, %s, conductivities 1/0.0125/1, normal orientation', A.name);
    save(file_leadfield, 'G_normal', 'labels', 'src_pos', 'elec_pos', 'note');
    if isfield(S, 'orientation') && strcmp(S.orientation, 'free')
        G_free = single(cell2mat(lf.leadfield));    % x, y, z of each source
        save(file_leadfield, 'G_free', '-append');
    end
    finish(file_leadfield, final, extra);
    return
end
py = 'python3';
if ispc, py = 'python'; end                         % the name of the Windows installers
if isfield(S, 'openmeeg_python') && ~isempty(S.openmeeg_python), py = S.openmeeg_python; end
tool = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'tools', 'build_leadfield_openmeeg.py');
cmd = sprintf('"%s" "%s" --channel-file "%s" --out "%s"', py, tool, file_channel, file_leadfield);
if ~A.shipped, cmd = sprintf('%s --anatomy "%s" --cortex "%s"', cmd, A.dir, A.cortex); end
if isfield(S, 'orientation') && strcmp(S.orientation, 'free'), cmd = [cmd ' --free']; end
fprintf('Computing the leadfield of %s with OpenMEEG (a few minutes):\n  %s\n', file_channel, cmd);
if ispc, cmd = ['"' cmd '"']; end                  % cmd.exe /c removes the first and the last quote of a
[st, out] = system(cmd);                           % line that starts with one: these, not the path's
disp(out);
if st ~= 0 || ~isfile(file_leadfield)
    stopped = regexp(out, '(RuntimeError|AssertionError): [^\n]*', 'match', 'once');
    if ~isempty(stopped)                           % the builder ran and stopped at one of its checks
        error('get_ftHeadmodel_and_ftLeadfield:openmeeg', 'No leadfield for %s: %s (the builder''s output above)', ...
            file_channel, stopped);
    end
    error('get_ftHeadmodel_and_ftLeadfield:openmeeg', ['No leadfield for %s, and OpenMEEG is not available.\n' ...
        'Install the OpenMEEG programs (FieldTrip route) or the Python package (pip install openmeeg scipy)\n' ...
        'and set S.openmeeg_python to that Python (README, section 1: What you need).'], file_channel);
end
finish(file_leadfield, final, extra);
end

function finish(tmp, final, extra)
% the extra variables added, then the complete file renamed to its name
if ~isempty(fieldnames(extra)), save(tmp, '-struct', 'extra', '-append'); end
movefile(tmp, final, 'f');
end

function t = temporary_name(file)
% a file of the same folder (renaming is then atomic), unique to this call
[d, name] = fileparts(file);
t = fullfile(d, sprintf('%s_partial_%s.mat', name, char(java.util.UUID.randomUUID)));
end

function delete_if_there(file)
if isfile(file), delete(file); end
end
