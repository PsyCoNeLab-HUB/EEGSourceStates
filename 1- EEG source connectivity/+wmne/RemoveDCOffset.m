function X = RemoveDCOffset(X)
%REMOVEDCOFFSET Each channel minus its mean over the samples.
%   X = RemoveDCOffset(X), channels x samples, in double precision.
%   Used by CalculateNoiseCovarianceTimeWindow.
X = double(X);
X = X - mean(X, 2);
end
