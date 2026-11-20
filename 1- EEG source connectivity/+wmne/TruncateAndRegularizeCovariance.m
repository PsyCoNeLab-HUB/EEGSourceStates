function [C, iW] = TruncateAndRegularizeCovariance(Cov)
%TRUNCATEANDREGULARIZECOVARIANCE The noise covariance cut to its rank and to its diagonal, and its whitener.
%   [C, iW] = TruncateAndRegularizeCovariance(Cov), Cov channels x channels:
%   Cov made symmetric; its singular vectors whose singular value (the
%   square root of the eigenvalue) exceeds n eps(single(largest)), n
%   channels, kept (the rank in single precision) and the covariance
%   rebuilt from them; C its diagonal (the 'diag' regularisation) and iW =
%   C^(-1/2), the whitener of the channels. Brainstorm's
%   truncate_and_regularize_covariance with the method 'diag'
%   (bst_inverse_linear_2018.m; Tadel et al. 2011), written here with its
%   steps in the same order, so that the results are the same to the bit.
%   Used by ComputeWMNE.
C = (Cov + Cov') / 2;
[U, S2] = svd(C, 'econ');
s = sqrt(diag(S2));                                  % singular values, largest first
r = sum(s > numel(s) * eps(single(s(1))));          % rank in single precision
U = U(:, 1:r);
C = U * diag(s(1:r) .^ 2) * U';
C = diag(diag(C));
iW = diag(1 ./ sqrt(diag(C)));
end
