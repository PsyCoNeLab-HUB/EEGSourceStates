function [res] = extract_microfeatures(opt, ind_tw, state_maps, cmat_allstr, n_subs)
%EXTRACT_MICROFEATURES Temporal features of the states for each subject.
%   res = extract_microfeatures(opt, ind_tw, state_maps, cmat_allstr, n_subs)
%   opt.cCAT    number of kept states
%   opt.deltat  window step in seconds (scalar, or one value per subject)
%   opt.pieces  (optional) cell, per subject: continuous piece of each
%               window; segments end at a cut and no transition crosses it
%   opt.method  (optional) clustering_method of the states: the similarity
%               of the explained variance (default modkmeans; with
%               opt.polarity = 1, signed)
%   ind_tw{s}   1 x nWindows labels; state_maps nROI x nROI x cCAT;
%   cmat_allstr{s} nROI x nROI x nWindows
%   Output fields (one cell per subject): TotalTime,
%   TotalExpVar, IndExpVar, MeanDuration, MeanDurationAll, MeanOccurrence,
%   MeanOccurrenceAll, Coverage, MeanGFP, IndGEV, OrgTM, DeltaTM,
%   DurationStdDev, GFPStdDev, DurationCoeffVar, GFPCoeffVar,
%   DurationDist, GFPDist, MSClass, GFP.
%   Durations and occurrences use complete segments only
%   (the first and the last segment are cut by the recording's edges), GFP
%   is the spatial SD of the window's edges, transitions are counted
%   between consecutive segments. Details:
%   - durations in seconds and occurrences per second;
%   - explained variance (IndGEV, IndExpVar, TotalExpVar) with the
%     clustering's own similarity and norm (explained_variance: uncentred
%     cosine for modkmeans, correlation for kmeans_correlation), so the
%     states are scored by what assigned the windows to them; a state never
%     visited explains 0;
%   - the edges are those of the lower triangle; a state never visited
%     gets NaN;
%   - recordings with cuts: each continuous piece has its own first and
%     last (incomplete) segments, and transitions are counted within pieces;
%   - a SD from fewer than two segments or windows, and a coefficient of
%     variation with a zero mean, are NaN; so is MeanDurationAll without
%     any complete segment;
%   - DeltaTM: the expected transitions use the share of ALL segments, like
%     the observed ones.
nClasses = opt.cCAT;
n_rois = size(state_maps, 1);
index = find(tril(true(n_rois), -1));
M = reshape(state_maps, n_rois * n_rois, []);
M = M(index, 1:nClasses);
if isfield(opt, 'method')
    method = opt.method;
else
    method = clustering_method('modkmeans');
    if isfield(opt, 'polarity') && opt.polarity, method.polarity = 'signed'; end
end
fields = {'TotalTime', 'TotalExpVar', 'IndExpVar', 'MeanDuration', 'MeanDurationAll', 'MeanOccurrence', ...
    'MeanOccurrenceAll', 'Coverage', 'MeanGFP', 'IndGEV', 'OrgTM', 'DeltaTM', 'DurationStdDev', ...
    'GFPStdDev', 'DurationCoeffVar', 'GFPCoeffVar', 'DurationDist', 'GFPDist', 'MSClass', 'GFP'};
for f = fields, res.(f{1}) = cell(1, n_subs); end

for s = 1:n_subs
    MSClass = ind_tw{s}(:);
    X = double(reshape(cmat_allstr{s}, n_rois * n_rois, []));
    X = X(index, :);
    gfp = std(X, 1, 1);                                     % normalised by N
    IndGEV = explained_variance(M, X, MSClass, method);

    pc = ones(numel(MSClass), 1);
    if isfield(opt, 'pieces') && numel(opt.pieces) >= s, pc = opt.pieces{s}(:); end
    dt = opt.deltat(min(s, numel(opt.deltat)));
    change = [true; diff(MSClass) ~= 0 | diff(pc) ~= 0];
    starts = find(change);
    lens = diff([starts; numel(MSClass) + 1]);
    Class = MSClass(starts);
    seg_piece = pc(starts);
    complete = [false; seg_piece(2:end) == seg_piece(1:end - 1)] & ...   % not the first or last
               [seg_piece(1:end - 1) == seg_piece(2:end); false];       % segment of a piece
    dur = lens * dt;                                        % seconds
    TotalTime = sum(dur(complete));

    sumDuration = zeros(1, nClasses); numHits = sumDuration; numPoints = sumDuration;
    durations = cell(1, nClasses); gfps = cell(1, nClasses);
    MeanGFP = nan(1, nClasses); GFPStdDev = MeanGFP;
    for c1 = 1:nClasses
        hits = complete & Class == c1;
        durations{c1} = dur(hits)';
        sumDuration(c1) = sum(dur(hits));
        numHits(c1) = nnz(hits);
        in = MSClass == c1;
        numPoints(c1) = nnz(in);
        gfps{c1} = gfp(in);
        if any(in)
            MeanGFP(c1) = mean(gfp(in));
            GFPStdDev(c1) = std(gfp(in));
        end
    end
    MeanDuration = sumDuration ./ numHits;
    MeanDuration(numHits == 0) = NaN;
    DurationStdDev = cellfun(@std, durations);
    DurationStdDev(numHits < 2) = NaN;                      % a SD needs two segments
    GFPStdDev(numPoints < 2) = NaN;

    % transitions between consecutive segments
    OrgTM = zeros(nClasses);
    same = seg_piece(1:end - 1) == seg_piece(2:end);       % consecutive segments of one piece
    if any(same)
        OrgTM = accumarray([Class([same; false]), Class([false; same])], 1, [nClasses, nClasses]);
    end
    orgTM = OrgTM / max(sum(OrgTM(:)), 1);
    nseg = accumarray(Class, 1, [nClasses, 1])';           % all segments, as the observed transitions
    p = nseg / max(sum(nseg), 1);
    expTM = zeros(nClasses);
    for c1 = 1:nClasses
        for c2 = 1:nClasses
            if c1 ~= c2 && p(c1) < 1, expTM(c1, c2) = p(c1) * p(c2) / (1 - p(c1)); end
        end
    end
    DeltaTM = 100 * (orgTM - expTM) ./ expTM;
    DeltaTM(~isfinite(DeltaTM)) = NaN;

    res.TotalTime{s} = TotalTime;
    res.TotalExpVar{s} = sum(IndGEV);
    res.IndExpVar{s} = IndGEV;
    res.IndGEV{s} = IndGEV;
    res.MeanDuration{s} = MeanDuration;
    res.MeanDurationAll{s} = sum(sumDuration) / sum(numHits);   % NaN without complete segments
    res.MeanOccurrence{s} = numHits / TotalTime;
    res.MeanOccurrenceAll{s} = sum(numHits) / TotalTime;
    res.Coverage{s} = 100 * numPoints / numel(MSClass);
    res.MeanGFP{s} = MeanGFP;
    res.OrgTM{s} = 100 * orgTM;
    res.DeltaTM{s} = DeltaTM;
    res.DurationStdDev{s} = DurationStdDev;
    res.GFPStdDev{s} = GFPStdDev;
    res.DurationCoeffVar{s} = coeff_var(DurationStdDev, MeanDuration);
    res.GFPCoeffVar{s} = coeff_var(GFPStdDev, MeanGFP);
    res.DurationDist{s} = durations;
    res.GFPDist{s} = gfps;
    res.MSClass{s} = MSClass;
    res.GFP{s} = gfp;
end
end

function cv = coeff_var(sd, m)
cv = 100 * sd ./ m;
cv(~isfinite(cv)) = NaN;
end
