function [kept, removed, moved] = prune_family_figures(T, out_dir, alpha, within)
%PRUNE_FAMILY_FIGURES Keep the figures of the significant tests; move or remove the others.
%   [kept, removed, moved] = prune_family_figures(T, out_dir, alpha, within),
%   T a family's table after family_adjust (columns p_maxT_family,
%   significant) and out_dir the folder it was written to:
%   permu_ttest_permu_corr_BNS drew a figure in out_dir/figures for every
%   test with p_maxT_family <= alpha (significant within its family: the
%   tests that can be significant). The figures of the tests significant
%   after the selection of families stay there; the others are moved to
%   out_dir/figures/within_family with the same name (within true,
%   S.figures_within_family: significant within their family only, an
%   exploratory result) or deleted (within false or not given).
%   family_figure_name gives the files. Called by run_statistics, which
%   writes the README.txt of within_family (within_family_note).
if nargin < 4, within = false; end
kept = 0;  removed = 0;  moved = 0;
if isempty(T) || height(T) == 0 || ~all(ismember({'p_maxT_family', 'significant'}, T.Properties.VariableNames))
    return
end
for r = find(T.p_maxT_family <= alpha)'
    name = family_figure_name(T, r);
    f = fullfile(out_dir, 'figures', name);
    if ~isfile(f), continue; end
    if T.significant(r)
        kept = kept + 1;
    elseif within
        wf = fullfile(out_dir, 'figures', 'within_family');
        if ~isfolder(wf), mkdir(wf); end
        movefile(f, fullfile(wf, name), 'f');
        moved = moved + 1;
    else
        delete(f);
        removed = removed + 1;
    end
end
end
