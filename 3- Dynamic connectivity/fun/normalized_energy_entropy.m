function [energy,entropy,R] = normalized_energy_entropy(t, num_subjects,start,stop,entropy_dir)
% PURPOSE: plot boxplots for normalize entropy of temporal coefficients
% across the young and old subject groups
%
% INPUT:
% t: matrix of temporal coefficients
%       ROWS: number of subgraphs
%       COLUMNS: number of subjects x number of time windows per subject
%
% num_subjects: number of subjects
%
% start: a 1 x num_subjects vector containing the start index within the
% timeseries matrix of the expression for each subject
%
% stop: a 1 x num_subjects vector containing the stop index within the
% timeseries matrix of the expression for each subject
%
% entropy_dir (optional): folder of signal_entropy.m (NMF_neurodevelopment
% toolbox), put on the path only while this function runs, because the
% histogram.m next to it shadows MATLAB's histogram
%
% OUTPUT:
% energy: normalized energy for each subgraph and subject
% entropy: normalized entropy for each subgraph and subject
% R.r1: correlation between energy and entropy
% R.p: pvalue of the correlation
%
% From the NMF subgraph analyses (Khambhati et al. 2018), applied to the
% modkmeans activations of the states (Res.Z_all: projection of every window
% on every state map). Details:
% - the magnitude of the activations is used: modkmeans ignores polarity, so
%   the sign of a projection is arbitrary (the NMF coefficients this was
%   written for are non-negative); a signed time course can have a mean
%   near zero, and dividing by it would make the normalised values explode;
% - a state whose activation is zero for a subject gives NaN;
% - the energy is the MEAN of the squared normalised activations (a sum
%   would grow with the number of windows and differ between recordings of
%   different lengths; for equal lengths the two differ by a constant
%   factor);
% - start/stop are given by the caller for each subject, so the recordings
%   can have different numbers of windows.
%--------------------------------------------------------------------------
if nargin >= 5 && ~isempty(entropy_dir)
    old_path = addpath(entropy_dir, '-begin');
    restore = onCleanup(@() path(old_path)); %#ok<NASGU>
end
if isempty(which('signal_entropy'))
    error('normalized_energy_entropy:missing', 'signal_entropy.m (NMF_neurodevelopment toolbox) is not available');
end
t = abs(double(t));
num_components = size(t, 1);

% compute average time coefficient over the time windows for each of the
% subgraphs for each subject
t_average = zeros(size(t));
for ii = 1:num_subjects
    num_windows = stop(ii)-start(ii) + 1;
    average = mean(t(:, start(ii):stop(ii)),2);
    average_rep = repmat(average,1,num_windows);
    t_average(:,start(ii):stop(ii))= average_rep;
end

% normalize the temporal coefficients
normalized_t = t ./ t_average;
normalized_t(t_average == 0) = NaN;

%compute normalized entropy
entropy = nan(num_components,num_subjects);
for ii = 1:num_subjects
    for jj = 1:num_components
        timeseries = normalized_t(jj, start(ii):stop(ii));
        if all(isfinite(timeseries)) && max(timeseries) > min(timeseries)
            entropy(jj,ii) = signal_entropy(timeseries);
        end
    end
end

% compute normalized energy
energy = nan(num_components,num_subjects);
for ii = 1:num_subjects
    for jj = 1:num_components
        timeseries = normalized_t(jj, start(ii):stop(ii));
        energy(jj,ii) = mean(timeseries.^2);
    end
end

% energy and entropy relationship
mean_energy = log10(mean(energy, 2, 'omitnan')); % average across subjects
mean_entropy = mean(entropy, 2, 'omitnan'); % average across subjects

R.rho = NaN; R.p = NaN;
if num_components > 2
    [r1,p] = corr(mean_energy, mean_entropy, 'type', 'pearson', 'rows', 'complete');
    R.rho = r1;
    R.p = p;
end

end
