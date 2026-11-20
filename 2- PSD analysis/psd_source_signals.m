function [src, roi_labels, A, filt, vert, spread] = psd_source_signals(X, idx, srate, recording, S)
%PSD_SOURCE_SIGNALS The regions' time series of one recording, as stage 1 computes them.
%   [src, roi_labels, A, filt, vert, spread] = psd_source_signals(X, idx, srate, recording, S)
%   X          the recording's channels used, average-referenced: rows idx
%              of the cap S.montages{1} (get_eeg_montage, flat channels
%              left out), as psd_recording reads them
%   recording  its file name (the subject's head with S.anatomy_individual)
%   src        1 x numel(S.inv) cell: regions x samples for each inverse
%              method of S.inv, on the atlas S.atlases{1}
%   roi_labels the regions; A the head (get_anatomy)
%   The steps of stage 1 (run_pipeline), with its functions and settings:
%   the head (get_anatomy), head model and leadfield of the cap
%   (get_ftHeadmodel_and_ftLeadfield, computed once and kept), the
%   electrodes and leadfield rows of the channels used with the leadfield
%   average-referenced over them, the inverse filters (get_inverse_solution:
%   eLORETA, LCMV or wMNE with S.eloreta_lambda, S.lcmv_lambda, S.wmne and
%   S.orientation; identity noise covariance), and each region's signal
%   (get_scouts_timeseries with S.scout_function: the sign-flipped mean by
%   default). The same as stage 1's Scouts_<inverse>_<cap>_<atlas>.mat
%   (src_data; tests/test_psd.m checks it), without its band-pass filters.
%   filt       1 x numel(S.inv) cell: the inverse filters of the sources
%              (sources x channels; with S.orientation = 'free' three rows
%              per source, its x, y and z), so source j's signal is
%              filt{iv}(j, :) * X
%   vert       1 x number of regions cell: the sources (vertices of the
%              cortex) of each region, in the order of roi_labels (get_atlas)
%   spread     1 x numel(S.inv) cell: how much of each region's signal comes
%              from its own sources (psd_point_spread, from the regions'
%              operators and the leadfield along the normals); empty cells
%              with a scout function that is not linear ('max', 'power')
%   The cortex normals are normalised, with a warning, when they are not of
%   unit length, as in stage 1 (run_pipeline: the leadfield of three
%   orientations is projected on them; get_scouts_timeseries normalises
%   them for the regions' sign flip).
montage = S.montages{1};
atlas = S.atlases{1};
S_ma = S;
S_ma.montages = {montage};
S_ma.atlases = {atlas};
A = get_anatomy(S_ma, recording);
ftElec = get_ftElec(montage);
[ftHeadmodel, ftLeadfield] = get_ftHeadmodel_and_ftLeadfield(montage, atlas, S, A);
C = load(A.cortex, 'VertNormals');
N = C.VertNormals;
nn = vecnorm(N, 2, 2);                                % a leadfield of three orientations is projected on
if any(abs(nn - 1) > 1e-6)                            % them: normalised, as run_pipeline does (else a
    warning('psd:normals', '%s: %d normals of %s not of unit length (%.3g to %.3g): normalised', ...
        recording, nnz(abs(nn - 1) > 1e-6), A.cortex, min(nn), max(nn));   % source's gain would differ
    N = N ./ nn;                                      % from stage 1's)
end
[ftElec, ftLeadfield] = keep_channels(ftElec, ftLeadfield, idx);
filters = get_inverse_solution(X, srate, eye(numel(idx)), ftHeadmodel, ftLeadfield, ftElec, N, S.inv, S);
Xc = double(X) - mean(double(X), 2);
Cx = Xc * Xc' / size(X, 2);                           % channel covariance (PCA, free orientation)
clear Xc
src = cell(1, numel(S.inv));
ops = cell(1, numel(S.inv));                          % the regions' operators (linear scout functions)
for iv = 1:numel(S.inv)
    if ismember(S.scout_function, {'mean', 'pca'})
        [ops{iv}, roi_labels] = get_scouts_timeseries(squeeze(filters(iv, :, :)), atlas, Cx, S.scout_function, [], A);
        src{iv} = ops{iv} * X;
    else
        [src{iv}, roi_labels] = get_scouts_timeseries(squeeze(filters(iv, :, :)), atlas, Cx, S.scout_function, X, A);
    end
end
if nargout > 3
    filt = arrayfun(@(iv) reshape(filters(iv, :, :), size(filters, 2), size(filters, 3)), 1:numel(S.inv), ...
        'UniformOutput', false);
    Sc = get_atlas(atlas, A);                     % the regions as get_scouts_timeseries reads them
    if ~isequal({Sc.Label}, cellstr(roi_labels(:)'))
        error('psd_source_signals:regions', 'The atlas regions are not in the order of the region signals');
    end
    vert = arrayfun(@(s) s.Vertices(:)', Sc(:)', 'UniformOutput', false);
end
if nargout > 5
    spread = cell(1, numel(S.inv));
    if ~isempty(ops{1})                           % a linear scout function: the region signals' resolution
        P = load(A.cortex, 'Vertices');
        Ln = normal_leadfield(ftLeadfield, N);
        for iv = 1:numel(S.inv)
            spread{iv} = psd_point_spread(ops{iv}, Ln, vert, P.Vertices);
        end
    end
end
end

function Ln = normal_leadfield(ftLeadfield, N)
% the leadfield of every source along its normal (channels x sources), as
% get_inverse_solution projects it (a leadfield with the normal orientation
% only is that already)
lf = ftLeadfield.leadfield;
Ln = zeros(size(lf{1}, 1), numel(lf));
for i = 1:numel(lf)
    if size(lf{i}, 2) == 3, Ln(:, i) = lf{i} * N(i, :)'; else, Ln(:, i) = lf{i}; end
end
end

function [ftElec, ftLeadfield] = keep_channels(ftElec, ftLeadfield, idx)
% electrodes and leadfield rows of the channels used, leadfield average-
% referenced over these channels (also the gain in three orientations
% that wMNE weights depth with, leadfield_free): the same as in run_pipeline
ftElec.label = ftElec.label(idx);
ftElec.chanpos = ftElec.chanpos(idx, :);
ftElec.elecpos = ftElec.elecpos(idx, :);
ftElec.tra = eye(numel(idx));
ftLeadfield.label = ftLeadfield.label(idx);
for f = intersect({'leadfield', 'leadfield_free'}, fieldnames(ftLeadfield)')
    for i = 1:numel(ftLeadfield.(f{1}))
        g = ftLeadfield.(f{1}){i}(idx, :);
        ftLeadfield.(f{1}){i} = g - mean(g, 1);
    end
end
end
