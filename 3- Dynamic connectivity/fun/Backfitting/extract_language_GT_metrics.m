function [res] = extract_language_GT_metrics(opt, ind_tw, state_maps, cmat_allstr, n_subs, roi_labels)
%EXTRACT_LANGUAGE_GT_METRICS Language-network strength, share and laterality per state.
%   res = extract_language_GT_metrics(opt, ind_tw, state_maps, cmat_allstr, n_subs, roi_labels)
%   opt.cCAT          number of kept states
%   opt.language_file the DK language spreadsheet (ROI/parcel + 0/1 columns)
%   opt.networks      n x 2 cell {tag, column}: default Lang = 'language
%                     network_enlarged', ExtLang = 'extended language
%                     network_enlarged',
%                     LangRestricted, ExtLangRestricted (both lists are
%                     analysed)
%   roi_labels        the 68 DK labels in the order of the matrices
%   For each network <tag>, fields (one cell per subject,
%   1 x cCAT): MeanStr<tag>, StrStdDev<tag>, StrCoeffVar<tag>,
%   MeanPercStr<tag>, PercStrStdDev<tag>, PercStrCoeffVar<tag>,
%   MeanLI<tag>, LIStdDev<tag>, LICoeffVar<tag>; and MapsStr<tag>,
%   MapsPercStr<tag>, MapsLI<tag> for the state maps.
%   Definitions: Str = mean within-network node strength;
%   PercStr = within-network strength as % of all strength. Details:
%   - the spreadsheet rows are matched to the atlas by region name
%     ("l.bankssts" = "bankssts L"), not assumed to be in the atlas order;
%   - every window of the state enters; NaN for a state without windows;
%   - opt.pooled (S.state_matrix = 'pooled'): one cell per subject, the
%     state matrices pooled over all the samples of each state's windows
%     (regions x regions x cCAT, state_pooled_matrices); the Mean* values
%     are then those of that matrix, the SDs and CVs still the spread of
%     the windows' values;
%   - laterality uses the MEAN edge weight in each hemisphere, so
%     left and right lists of different sizes do not bias it.
if ~isfield(opt, 'networks')
    opt.networks = {'Lang', 'language network_enlarged'; 'ExtLang', 'extended language network_enlarged'; ...
        'LangRestricted', 'language network_restricted'; 'ExtLangRestricted', 'extended language network_restricted'};
end
T = readtable(opt.language_file, 'VariableNamingRule', 'preserve');
tl = string(T.('ROI/parcel'));
key = @(l) lower(regexprep(regexprep(string(l), '^([lr])\.(.*)$', '$2 $1'), '\s+', ' '));
[found, loc] = ismember(key(roi_labels), key(tl));
if ~all(found)
    error('extract_language_GT_metrics:labels', 'No spreadsheet row for: %s', strjoin(roi_labels(~found), ', '));
end
n = numel(roi_labels);
isL = endsWith(string(roi_labels(:)), " L");
isR = endsWith(string(roi_labels(:)), " R");
nClasses = opt.cCAT;
for k = 1:size(opt.networks, 1)
    tag = opt.networks{k, 1};
    m = double(T.(opt.networks{k, 2})(loc)) == 1;
    for s = 1:n_subs
        MSClass = ind_tw{s}(:);
        [str, perc, li] = network_values(max(double(cmat_allstr{s}), 0), m, isL, isR);   % positive part, as the graph metrics
        vals = {str, 'Str'; perc, 'PercStr'; li, 'LI'};
        pooled = isfield(opt, 'pooled') && ~isempty(opt.pooled);
        if pooled                                     % the values of each state's pooled matrix
            Pm = opt.pooled{s};
            has = squeeze(all(isfinite(Pm), [1 2]));
            vp = repmat({nan(nClasses, 1)}, 1, 3);
            if any(has)
                [vp{1}(has), vp{2}(has), vp{3}(has)] = network_values(max(Pm(:, :, has), 0), m, isL, isR);
            end
        end
        for v = 1:3
            x_all = vals{v, 1};
            mu = nan(1, nClasses); sd = mu;
            for c1 = 1:nClasses
                x = x_all(MSClass == c1);
                x = x(~isnan(x));
                if ~isempty(x), mu(c1) = mean(x); end
                if numel(x) > 1, sd(c1) = std(x); end       % a SD needs two windows
            end
            cv = coeff_var(sd, mu);                     % the spread of the windows (relative to their mean)
            if pooled, mu = vp{v}'; end
            res.(['Mean' vals{v, 2} tag]){s} = mu;
            res.([vals{v, 2} 'StdDev' tag]){s} = sd;
            res.([vals{v, 2} 'CoeffVar' tag]){s} = cv;
        end
        res.MSClass{s} = MSClass;
    end
    [res.(['MapsStr' tag]), res.(['MapsPercStr' tag]), res.(['MapsLI' tag])] = ...
        network_values(max(double(state_maps(:, :, 1:nClasses)), 0), m, isL, isR);
    res.(['Nodes' tag]) = roi_labels(m);
end
res.n_rois = n;
end

function [str, perc, li] = network_values(W, m, isL, isR)
% W: n x n x nWindows
nw = size(W, 3);
str = zeros(nw, 1);  perc = str;  li = str;
n = size(W, 1);
for i = 1:nw
    A = W(:, :, i);
    A(1:n + 1:end) = 0;
    total = sum(strengths_und(A));
    within = sum(strengths_und(A(m, m)));
    str(i) = within / nnz(m);                    % mean within-network node strength
    perc(i) = 100 * within / total;
    l = A(m & isL, m & isL);  r = A(m & isR, m & isR);
    ml = mean(l(tril(true(size(l)), -1)));  mr = mean(r(tril(true(size(r)), -1)));
    li(i) = (ml - mr) / (ml + mr);
end
end

function cv = coeff_var(sd, m)
% coefficient of variation in %, NaN when undefined (one window, zero mean)
cv = 100 * sd ./ m;
cv(~isfinite(cv)) = NaN;
end
