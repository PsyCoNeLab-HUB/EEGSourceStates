function A = top_edges(A, frac, mode)
%TOP_EDGES Keep the strongest fraction of the edges of a connectivity matrix.
%   A = top_edges(A, frac, mode), A symmetric (the diagonal is set to 0):
%   mode 'positive' keeps the strongest FRAC of all edges among the positive
%   ones (BCT threshold_proportional ranks signed weights, so a matrix with
%   negative values would keep the wrong tail); 'absolute' keeps the FRAC with
%   the largest absolute values, with their signs (a difference map). The
%   others, and edges that are not numbers, are set to 0.
n = size(A, 1);
A(isnan(A)) = 0;
A(1:n + 1:end) = 0;
w = A(triu(true(n), 1));
switch mode
    case 'positive', w = w(w > 0);
    case 'absolute', w = abs(w(w ~= 0));
    otherwise, error('top_edges:mode', 'mode: ''positive'' or ''absolute''');
end
if isempty(w), A(:) = 0; return; end
w = sort(w, 'descend');
thr = w(min(numel(w), max(1, round(frac * n * (n - 1) / 2))));
if strcmp(mode, 'positive')
    A = A .* (A >= thr & A > 0);
else
    A = A .* (abs(A) >= thr);
end
end
