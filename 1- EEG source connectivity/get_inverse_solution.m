function [filters, conv] = get_inverse_solution(eeg, srate, noiseCov, ftHeadmodel, ftLeadfield, ftElec, VertNormals, inv, opts)
%GET_INVERSE_SOLUTION Inverse filters (sources x channels): eLORETA, LCMV, wMNE.
%   filters = get_inverse_solution(eeg, srate, noiseCov, ftHeadmodel,
%   ftLeadfield, ftElec, VertNormals, inv, opts) returns nInv x nSources x
%   nChannels, one slice per method in INV ({'eloreta', 'lcmv', 'wmne'}).
%   eeg and ftLeadfield must have the same channels, in
%   the same order (run_pipeline), both average-referenced.
%   opts: eloreta_lambda (0.05), lcmv_lambda ('5%'), lcmv_kappa ([]: see
%   below), wmne (weightExp 0.5,
%   weightLimit 10, SNR 3): the values of var-EEG-FC (Allouch et al.
%   2023); orientation 'normal'
%   (default: one filter per source, along the cortical normal) or 'free'
%   (three filters per source, x/y/z, rows 3i-2..3i; needs a leadfield with
%   three orientations, e.g. EEGLAB_61; get_scouts_timeseries then takes
%   one principal component per region).
%   Calls: ft_timelockanalysis, ft_sourceanalysis with 'eloreta' and
%   'lcmv'; wmne.ComputeWMNE. Further:
%   - each source's leadfield is projected on its cortical normal
%     (VertNormals), so every method returns one signed filter per source
%     (the RMS of free-orientation filters would remove every sign); the
%     scout sign flip of get_scouts_timeseries is then meaningful.
%     Leadfields stored with the normal orientation only (ftLeadfield.ori =
%     'normal') are used as they are;
%   - data and leadfield are average-referenced (by the caller);
%   - LCMV and wMNE are computed only when listed in INV (S.inv). LCMV uses
%     the covariance of this recording (broadband); eLORETA and wMNE do not
%     depend on the data (noiseCov = identity);
%   - wMNE along the normals weights each source's depth by its gain in
%     three orientations, as Brainstorm's minimum norm
%     (bst_inverse_linear_2018) and MNE-Python do for fixed orientations:
%     the leadfield itself when it has three orientations, else
%     ftLeadfield.leadfield_free (get_ftHeadmodel_and_ftLeadfield adds it
%     when S.inv includes 'wmne'; average-referenced as the leadfield).
%     Before 1.4.0 the depth weights came from the gain along the normal.
%   LCMV inverts the covariance C regularised by lcmv_lambda (FieldTrip's
%   ft_inv, 'lavrentiev': the first kappa components of C, each 1 / (s +
%   lambda)). With lcmv_kappa = [] (default) kappa is FieldTrip's:
%   every component above 10 x channels x eps of the largest, so the exact
%   zero of the average reference is dropped but components of rounding
%   noise are kept (data with fewer independent signals than channels:
%   ICA components removed, interpolated channels, stored as 32-bit
%   floats), each weighted by about 1 / lambda. lcmv_kappa = 'rank' keeps
%   only the components within the data rank of the average-referenced
%   recording (opts.data_rank when given: run_pipeline's, which does not
%   count the rounding of files of integers; else connectivity.signal_rank
%   of eeg, MNE-Python's rule), as
%   MNE-Python's beamformers invert the regularised covariance within its
%   rank (make_lcmv, rank); a number keeps that many. With fixed
%   orientations (the cortical normals, the default) and the covariance of
%   the same data, kappa changes each source's unit-gain scale only: the
%   recording lies in its rank subspace, so the components beyond the rank
%   multiply data of about zero. Measures of phase and of amplitude
%   correlation do not change with a source's scale; a region's signal
%   changes only through the weights of its sources in the region mean
%   (region matrices with and without 'rank': r >= 0.9998 in a test).
%   kappa matters with free orientations, or with a covariance of other data.
%   [filters, conv] = get_inverse_solution(...) also returns eLORETA's
%   convergence (conv.eloreta_iterations, conv.eloreta_reldef: the number
%   of iterations of FieldTrip's mkfilt_eloreta and the relative change of
%   the weights at the last one; NaN without eLORETA). FieldTrip stops after
%   21 iterations or below a change of 1e-6, and prints each change. On the
%   shipped caps (61 and 343 channels, lambda 0.01 and 0.05) the change
%   halves at each iteration and ends at about 3e-6 after 21, so the weights
%   are within about that of their limit; a last change above 1e-4 means
%   they had not converged, and gives a warning
%   (get_inverse_solution:eloreta_convergence).
%   This code was originally developed by Sahar Allouch.
if nargin < 8, inv = {'eloreta'}; end
if nargin < 9, opts = struct(); end
if ~isfield(opts, 'eloreta_lambda'), opts.eloreta_lambda = 0.05; end
if ~isfield(opts, 'lcmv_lambda'), opts.lcmv_lambda = '5%'; end
if ~isfield(opts, 'lcmv_kappa'), opts.lcmv_kappa = []; end
if ~isfield(opts, 'wmne'), opts.wmne = struct('weightExp', 0.5, 'weightLimit', 10, 'SNR', 3); end
if ~isfield(opts, 'orientation'), opts.orientation = 'normal'; end
free = strcmp(opts.orientation, 'free');
nb_sources = size(VertNormals, 1);
nb_chan = size(eeg, 1);
if numel(ftLeadfield.leadfield) ~= nb_sources || size(ftLeadfield.leadfield{1}, 1) ~= nb_chan
    error('get_inverse_solution:size', 'Leadfield (%d sources x %d channels) does not match the data (%d channels) or the cortex (%d)', ...
        numel(ftLeadfield.leadfield), size(ftLeadfield.leadfield{1}, 1), nb_chan, nb_sources);
end
if free && size(ftLeadfield.leadfield{1}, 2) ~= 3
    error('get_inverse_solution:orientation', ['S.orientation = ''free'' needs a leadfield with three ' ...
        'orientations per source (this one has the normal orientation only); for a cap of your own, ' ...
        'build it with tools/build_leadfield_openmeeg.py --free']);
end
n_ori = 1 + 2 * free;                              % filters per source
filters = zeros(numel(inv), n_ori * nb_sources, nb_chan);
conv = struct('eloreta_iterations', NaN, 'eloreta_reldef', NaN);

% leadfield projected on the normals (fixed orientation), or kept (free)
lf = ftLeadfield;
if size(ftLeadfield.leadfield{1}, 2) == 3 && ~free
    for i = 1:nb_sources
        lf.leadfield{i} = ftLeadfield.leadfield{i} * VertNormals(i, :)';
    end
end
for f = intersect(fieldnames(lf)', {'mom', 'ori', 'cfg', 'leadfield_free'}), lf = rmfield(lf, f{1}); end
lf.label = ftElec.label(:);

ftData.trial = {eeg};
ftData.time = {(0:size(eeg, 2) - 1) / srate};
ftData.elec = ftElec;
ftData.label = ftElec.label(:);
ftData.fsample = srate;
ftData.sampleinfo = [1, size(eeg, 2)];

cfg = [];
cfg.covariance = 'yes';
cfg.covariancewindow = 'all';
cfg.keeptrials = 'no';
[~, timelock] = evalc('ft_timelockanalysis(cfg, ftData)');

for iv = 1:numel(inv)
    switch inv{iv}
        case 'eloreta'
            cfg = [];
            cfg.method = 'eloreta';
            cfg.sourcemodel = lf;
            if ~isempty(ftHeadmodel), cfg.headmodel = ftHeadmodel; end
            cfg.eloreta.keepfilter = 'yes';
            cfg.eloreta.keepmom = 'no';
            cfg.eloreta.lambda = opts.eloreta_lambda;
            [txt, src] = evalc('ft_sourceanalysis(cfg, timelock)');   % FieldTrip prints every eLORETA iteration
            filters(iv, :, :) = reshape(cell2mat(src.avg.filter(:)), [1, n_ori * nb_sources, nb_chan]);
            conv = eloreta_convergence(txt);
        case 'lcmv'
            cfg = [];
            cfg.method = 'lcmv';
            cfg.sourcemodel = lf;
            if ~isempty(ftHeadmodel), cfg.headmodel = ftHeadmodel; end
            cfg.lcmv.keepfilter = 'yes';
            cfg.lcmv.keepmom = 'no';
            cfg.lcmv.fixedori = 'no';            % orientation fixed by the leadfield (normals), or free
            cfg.lcmv.lambda = opts.lcmv_lambda;
            by_rank = any(strcmp(string(opts.lcmv_kappa), "rank"));   % false for [] (the default) and numbers
            if by_rank && isfield(opts, 'data_rank') && ~isempty(opts.data_rank)
                cfg.lcmv.kappa = opts.data_rank;                  % run_pipeline's data rank (rounding of integer files not counted)
            elseif by_rank
                cfg.lcmv.kappa = connectivity.signal_rank(eeg);   % the data rank (after the average reference)
            elseif ~isempty(opts.lcmv_kappa)
                cfg.lcmv.kappa = opts.lcmv_kappa;
            end
            cfg.lcmv.projectnoise = 'no';
            cfg.keepleadfield = 'no';
            [~, src] = evalc('ft_sourceanalysis(cfg, timelock)');
            filters(iv, :, :) = reshape(cell2mat(src.avg.filter(:)), [1, n_ori * nb_sources, nb_chan]);
        case 'wmne'
            if free
                Gain = cell2mat(lf.leadfield(:)');               % nChan x 3 nSources, every orientation kept
                orient = [];
            else                                                 % along the normals, depth weighted by each
                Gain = cell2mat(three_orientations(ftLeadfield, nb_chan)');   % source's gain in three orientations
                orient = VertNormals;
            end
            filters(iv, :, :) = reshape(wmne.ComputeWMNE(noiseCov, Gain, lf.pos, orient, ...
                opts.wmne.weightExp, opts.wmne.weightLimit, opts.wmne.SNR), [1, n_ori * nb_sources, nb_chan]);
        otherwise
            error('get_inverse_solution:method', 'Unknown inverse method %s', inv{iv});
    end
end
end

function G3 = three_orientations(ftLeadfield, nb_chan)
% each source's gain in three orientations (x, y, z): the leadfield itself,
% or, for one of the normal orientation only, ftLeadfield.leadfield_free
% (get_ftHeadmodel_and_ftLeadfield adds it when S.inv includes 'wmne')
if size(ftLeadfield.leadfield{1}, 2) == 3
    G3 = ftLeadfield.leadfield(:);
elseif isfield(ftLeadfield, 'leadfield_free')
    G3 = ftLeadfield.leadfield_free(:);
else
    error('get_inverse_solution:wmne_gain', ['wMNE weights each source''s depth by its gain in three ' ...
        'orientations (as Brainstorm''s minimum norm), which this leadfield of the normal orientation lacks: ' ...
        'get_ftHeadmodel_and_ftLeadfield adds it (leadfield_free) when S.inv includes ''wmne''']);
end
if numel(G3) ~= numel(ftLeadfield.leadfield) || size(G3{1}, 1) ~= nb_chan || size(G3{1}, 2) ~= 3
    error('get_inverse_solution:wmne_gain', 'The gain in three orientations does not match the leadfield');
end
end

function conv = eloreta_convergence(txt)
% the iterations of mkfilt_eloreta and the last relative change of its
% weights, from the lines it prints (disp(reldef): a number alone on its line)
tok = regexp(txt, '(?m)^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*$', 'tokens');
r = cellfun(@(t) str2double(t{1}), tok);
conv = struct('eloreta_iterations', numel(r), 'eloreta_reldef', NaN);
if isempty(r), return; end
conv.eloreta_reldef = r(end);
if r(end) > 1e-4
    warning('get_inverse_solution:eloreta_convergence', ['eLORETA had not converged after %d iterations ' ...
        '(last relative change of the weights %.2g, above 1e-4; about 3e-6 on the shipped caps): its ' ...
        'filters are not yet those of eLORETA; check the leadfield and S.eloreta_lambda'], numel(r), r(end));
end
end
