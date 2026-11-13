function [lab, seg] = state_sequence(n, fs, occ, p, rs)
%STATE_SEQUENCE Sample-wise state labels: segments of random length.
%   Each segment's state is drawn from OCC (consecutive segments may share a
%   state and then merge); lengths are exponential with mean
%   p.mean_segment_s, at least p.min_segment_s.
lab = zeros(n, 1, 'uint8');
t = 0;
seg = zeros(0, 2);
cdf = cumsum(occ(:)) / sum(occ);
while t < n
    k = find(rand(rs) <= cdf, 1);
    d = max(p.min_segment_s, -p.mean_segment_s * log(rand(rs)));
    m = max(1, round(d * fs));
    lab(t + 1:min(n, t + m)) = k;
    seg(end + 1, :) = [k, min(m, n - t)]; %#ok<AGROW>
    t = t + m;
end
end
