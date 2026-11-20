function C = CalculateNoiseCovarianceTimeWindow(X)
%CALCULATENOISECOVARIANCETIMEWINDOW Covariance of the channels over a stretch of data.
%   C = CalculateNoiseCovarianceTimeWindow(X), X channels x samples: each
%   channel's mean removed (RemoveDCOffset), then X X' / samples (channels
%   x channels).
Xc = wmne.RemoveDCOffset(X);
C = (Xc * Xc') / size(X, 2);
end
