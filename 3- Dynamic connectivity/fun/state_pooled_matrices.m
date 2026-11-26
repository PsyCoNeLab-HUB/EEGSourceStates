function [P, check] = state_pooled_matrices(cmats_file, scouts_file, labels, n_states, S, co)
%STATE_POOLED_MATRICES Each state's connectivity over all the samples of its windows, for one recording.
%   [P, check] = state_pooled_matrices(cmats_file, scouts_file, labels, n_states, S, co)
%   cmats_file  the recording's stage 1 output (its windows: info.windows{co})
%   scouts_file its region signals (S.save_scouts = true in stage 1)
%   labels      windows x L: the state of every window, one column per label
%               set (raw and smoothed labels); other values (0) belong to no state
%   n_states    the number of states
%   S, co       the settings; S.conn{co} is the measure of the states
%   P           regions x regions x n_states x L, zero diagonal; NaN for a
%               state without windows
%   check       the largest difference between stage 1's first window and the
%               same window recomputed here (an error above 1e-4)
%   S.state_matrix = 'pooled' (compute_modkmeans_states_meta_crit). The
%   window estimators of phase measures are biased upwards when a window
%   holds few cycles (0.6 s, 6 alpha cycles): positive without coupling and
%   following band power (docs/static_mode.md). Averaging the windows of a
%   state keeps that bias; pooling the samples of all its windows into one
%   estimate removes most of it, as the whole-recording matrix does for the
%   static analyses. Here each state's matrix uses the estimators of stage
%   1's windows and whole recording (+connectivity), with the sums taken
%   over the union of the samples of the state's windows (a sample in two
%   overlapping windows counts once):
%     wPLI  |sum Im(Sxy)| / sum |Im(Sxy)| (Vinck et al. 2011): the
%           absolute value of FieldTrip's ft_connectivity_wpli (which keeps
%           the sign) over 'trials' made of each sample's cross-spectrum
%           (tests/test_state_pooled.m)
%     PLV   |mean exp(i (phi_x - phi_y))|
%     PLI   |mean sign(Im(Sxy))| (Stam et al. 2007)
%     ciPLV |Im(PLV)| / sqrt(1 - Re(PLV)^2) of the complex mean (Bruna et
%           al. 2018)
%   The region signals are band-passed as in stage 1 (bandpass_pieces with
%   the recording's band edges and filter anchor) and must give stage 1's
%   pieces and first window again, so that the states' windows are the
%   samples used here.
M = load(cmats_file, 'cmats', 'info');
Sc = check_scouts(scouts_file, M.info, {'src_data', 'srate', 'segments', 'onset_s'});   % of these windows
measure = lower(S.conn{co});
if ~ismember(measure, {'wpli', 'plv', 'pli', 'ciplv'})
    error('state_pooled_matrices:measure', ['S.state_matrix = ''pooled'' is for the phase measures wpli, plv, ' ...
        'pli and ciplv, not %s'], measure);
end
Sb = S;  Sb.band_ref = [];                            % anchored bands: stage 1's filter
if isfield(M.info, 'band_ref'), Sb.band_ref = M.info.band_ref; end
[y, seg] = bandpass_pieces(double(Sc.src_data), Sc.srate, M.info.band_hz(1), M.info.band_hz(2), Sc.segments, ...
    Sc.onset_s, Sb);
if ~isequal(seg, M.info.segments)
    error('state_pooled_matrices:pieces', '%s: the band-passed pieces differ from stage 1''s', cmats_file);
end
Z = connectivity.analytic_signal(y, seg);              % as get_all_connectivity_mats
clear y
w = M.info.windows{co};
first = double(w.first_sample(:));
L = double(w.samples);
[n, ns] = size(Z);
nw = numel(first);
if size(labels, 1) ~= nw
    error('state_pooled_matrices:labels', '%s: %d labels for %d windows', cmats_file, size(labels, 1), nw);
end
nsets = size(labels, 2);
% sample masks, samples x (window 1, then n_states per label set): union of the windows' samples
Mk = zeros(ns, 1 + n_states * nsets);
Mk(first(1):first(1) + L - 1, 1) = 1;
for q = 1:nsets
    for c = 1:n_states
        f = first(labels(:, q) == c);
        d = accumarray([f; f + L], [ones(numel(f), 1); -ones(numel(f), 1)], [ns + L + 1, 1]);
        Mk(:, 1 + (q - 1) * n_states + c) = cumsum(d(1:ns)) > 0;
    end
end
cnt = sum(Mk, 1);
[ii, jj] = find(tril(true(n), -1));
ne = numel(ii);
V = zeros(ne, size(Mk, 2));
if ismember(measure, {'plv', 'ciplv'})
    U = Z ./ abs(Z);
    U(abs(Z) == 0) = 0;                                % no phase: adds nothing (as stage 1)
end
chunk = max(1, min(256, floor(2e8 / (8 * ns))));     % edges per pass, as stage 1
for c0 = 1:chunk:ne
    e = c0:min(c0 + chunk - 1, ne);
    switch measure
        case 'wpli'
            a = imag(Z(ii(e), :) .* conj(Z(jj(e), :)));
            num = a * Mk;
            den = abs(a) * Mk;
            v = min(abs(num) ./ den, 1);               % as stage 1's wpli_ratio
            v(den == 0) = 0;
        case 'plv'
            v = abs((U(ii(e), :) .* conj(U(jj(e), :))) * Mk) ./ cnt;
        case 'ciplv'
            p = ((U(ii(e), :) .* conj(U(jj(e), :))) * Mk) ./ cnt;
            v = abs(imag(p)) ./ sqrt(max(1 - real(p) .^ 2, eps));
        case 'pli'
            v = abs(sign(imag(Z(ii(e), :) .* conj(Z(jj(e), :)))) * Mk) ./ cnt;
    end
    V(e, :) = v;
end
A = double(M.cmats{co}(1, :, :));                     % stage 1's first window
A = reshape(A, n, n);
check = max(abs(V(:, 1) - A(sub2ind([n, n], ii, jj))));
if check > 1e-4
    error('state_pooled_matrices:window', ['%s: the first window recomputed from the region signals differs ' ...
        'from stage 1''s by %.2g'], cmats_file, check);
end
P = zeros(n, n, n_states, nsets);
for q = 1:nsets
    for c = 1:n_states
        col = 1 + (q - 1) * n_states + c;
        B = zeros(n);
        if cnt(col) == 0
            B(:) = NaN;  B(1:n + 1:end) = 0;           % a state without windows
        else
            B(sub2ind([n, n], ii, jj)) = V(:, col);
            B = B + B';
        end
        P(:, :, c, q) = B;
    end
end
end
