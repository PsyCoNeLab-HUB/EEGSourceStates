function [cmat_all, index, sub_trials, cmat_time, pieces, deltat] = load_and_concatenate(opt)
%LOAD_AND_CONCATENATE Windowed connectivity of all subjects, one row per window.
%   [cmat_all, index, sub_trials, cmat_time, pieces, deltat] = load_and_concatenate(opt)
%   opt.data       cell of cmats file paths (one per subject)
%   opt.n_parcels  number of ROIs
%   opt.conn       which cmats{} to use (2 = wPLI)
%   cmat_all   nWindowsTotal x nEdges (single), subjects one after the other
%   index      linear indices of the lower triangle (the edge order)
%   sub_trials nWindows of each subject
%   cmat_time  window numbers of the last subject
%   pieces     cell, per subject: continuous piece of each window (1 for a
%              recording without cuts); runs of states never span two pieces
%   deltat     per subject: step between windows in seconds
%   The edge index is the fixed lower triangle (find(tril(first window,
%   -1)) would drop edges whose first-window value is exactly 0 and could
%   differ between subjects). Single precision; rows preallocated. Every
%   file must have opt.n_parcels regions.
n_subs = numel(opt.data);
index = find(tril(true(opt.n_parcels), -1));
parts = cell(n_subs, 1);
pieces = cell(1, n_subs);
deltat = zeros(1, n_subs);
sub_trials = zeros(1, n_subs);
fprintf('Loading and concatenating connectomes: ');
for ii = 1:n_subs
    C = load(opt.data{ii}, 'cmats', 'info');
    connmat = C.cmats{opt.conn};                      % nWindows x n x n
    [nw, n1, n2] = size(connmat);
    if n1 ~= opt.n_parcels || n2 ~= opt.n_parcels
        error('load_and_concatenate:size', '%s has %d regions, expected %d', opt.data{ii}, n1, opt.n_parcels);
    end
    cmat_2d = reshape(connmat, nw, opt.n_parcels * opt.n_parcels);
    parts{ii} = single(cmat_2d(:, index));
    sub_trials(ii) = nw;
    [pieces{ii}, deltat(ii)] = window_pieces(C.info, opt.conn, nw);
    fprintf('%d ', ii);
end
fprintf('done\n');
cmat_all = vertcat(parts{:});
cmat_time = 1:sub_trials(end);
end

function [p, dt] = window_pieces(info, conn, nw)
% piece of each window, and window step in seconds, from the stage 1 info
p = ones(1, nw);
if isfield(info, 'windows')
    w = info.windows{conn};
else
    w = info.plv_wpli_windows;                        % stage 1 files with the older field name
end
dt = w.step / info.srate;
if isfield(info, 'segments') && size(info.segments, 1) > 1
    p = arrayfun(@(s) find(info.segments(:, 1) <= s, 1, 'last'), w.first_sample);
end
end
