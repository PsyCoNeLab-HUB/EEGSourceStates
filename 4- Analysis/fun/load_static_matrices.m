function [W, ids, roi_labels] = load_static_matrices(S, inv, band, which_static)
%LOAD_STATIC_MATRICES Static connectivity matrix of every recording of the groups (stage 1).
%   [W, ids, roi_labels] = load_static_matrices(S, inv, band, which_static)
%   which_static  'full': the measure over the whole recording (wPLI of all
%                 samples; static_full_cmats), or 'window_mean': the mean of
%                 the windows (static_cmats),
%                 dominated by the short-window bias of wPLI
%   W   nROI x nROI x nSubjects of the measure S.state_conn, zero
%       diagonal; ids: subject IDs; roi_labels: region labels.
%   Subjects: the recordings of S.data with stage 1 outputs made with the
%   current settings, in the groups (stage1_outputs).
[~, ids, ~, files] = stage1_outputs(S, inv, band);      % checked: same settings, measure order
if strcmp(which_static, 'window_mean') && ~S.dynamic
    error('load_static_matrices:which', 'A static-only run (S.dynamic = false) has no windows, so no window mean');
end
W = [];
for s = 1:numel(files)
    [folder, name] = fileparts(files{s});
    if ~startsWith(name, 'static_'), name = ['static_' name]; end   % the static file of cmats_*.mat
    D = load(fullfile(folder, [name '.mat']));
    switch which_static
        case 'full',        M = D.static_full_cmats;
        case 'window_mean', M = D.static_cmats;
        otherwise, error('load_static_matrices:which', 'which_static is full or window_mean');
    end
    A = squeeze(M(S.co, :, :));
    A(1:size(A, 1) + 1:end) = 0;
    W(:, :, s) = A; %#ok<AGROW>
    roi_labels = D.info.roi_labels;
end
end
