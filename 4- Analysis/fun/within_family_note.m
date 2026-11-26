function within_family_note(folder, kind, alpha, fams)
%WITHIN_FAMILY_NOTE The README.txt of a within_family figure folder, or the folder removed when it holds no figure.
%   within_family_note(folder, kind, alpha, fams): folder a
%   figures/within_family folder (S.figures_within_family); kind
%   'statistics' (run_statistics) or 'psd' (psd_figures); alpha S.alpha;
%   fams the families of the adjustment over families (family_adjust: its
%   column F, the number of families tested). With figures (.png) in the
%   folder, writes its README.txt: the rule by which they are there and why
%   they are exploratory (about alpha x F families reach p <= alpha within
%   the family by chance when none has an effect). Without any, deletes
%   README.txt, and the folder when nothing else is in it. kind '': only
%   that (S.figures_within_family false: a folder left by an earlier run).
if ~isfolder(folder), return; end
readme = fullfile(folder, 'README.txt');
if isempty(dir(fullfile(folder, '*.png')))
    if isfile(readme), delete(readme); end
    left = dir(folder);
    if all(ismember({left.name}, {'.', '..'})), rmdir(folder); end
    return
end
if isempty(kind), return; end
F = NaN;
if istable(fams) && height(fams) && ismember('F', fams.Properties.VariableNames), F = fams.F(1); end
switch kind
    case 'statistics'
        rule = sprintf(['The figures in this folder are those of tests significant within their family only: ' ...
            'their family-wise p within the family (p_maxT_family) is at most %g, but they are not significant ' ...
            'after the adjustment over the families of the run (Benjamini-Bogomolov: significant = ' ...
            'p_maxT_family x F / R <= %g, F families tested, R selected). The figures of the significant tests ' ...
            'are in the folder above.'], alpha, alpha);
    otherwise
        rule = sprintf(['The maps and figures in this folder mark what is significant within its family only: ' ...
            'a channel or region whose p_maxT_family is at most %g (filled dot), and a cluster whose p times ' ...
            'the maps of its family (1 for a comparison, the scales of a correlation set) is at most %g (open ' ...
            'circles; cluster_<level>_<n>.png, n its row of clusters.csv), when it is not significant after the ' ...
            'adjustment over the families of the PSD analysis (p_bb and cluster_p_bb: the same times F / R, F ' ...
            'families tested, R selected). A map is here when it has such channels, regions or clusters beyond ' ...
            'its significant ones. The maps and figures of the significant results are in the folder above, ' ...
            'with the same names.'], alpha, alpha);
end
if isnan(F)
    chance = sprintf(['Where no family has an effect, about alpha x F of the F families tested still reach ' ...
        'p <= %g within the family by chance.'], alpha);
else
    chance = sprintf(['This run tested F = %d families. Where no family has an effect, about alpha x F = %.1f ' ...
        'of them still reach p <= %g within the family by chance.'], F, alpha * F, alpha);
end
txt = [wrap('Significant within their family only: exploratory'), newline, wrap(rule), newline, ...
    wrap([chance ' What is shown here is therefore exploratory: a lead to test in new data, not a result.'])];
fid = fopen(readme, 'w');
if fid < 0
    warning('within_family_note:write', 'Could not write %s', readme);
    return
end
fprintf(fid, '%s', txt);
fclose(fid);
end

function out = wrap(s)
% one paragraph in lines of at most 78 characters, then a blank line
w = strsplit(strtrim(s));
out = '';  line = '';
for i = 1:numel(w)
    if isempty(line)
        line = w{i};
    elseif numel(line) + 1 + numel(w{i}) <= 78
        line = [line ' ' w{i}]; %#ok<AGROW>
    else
        out = [out line newline]; %#ok<AGROW>
        line = w{i};
    end
end
out = [out line newline];
end
