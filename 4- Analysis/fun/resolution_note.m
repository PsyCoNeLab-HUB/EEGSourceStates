function [s, e] = resolution_note(n_perm, alpha, F, label)
%RESOLUTION_NOTE What the number of permutations allows once families are selected (max-statistic, Benjamini-Bogomolov).
%   s = resolution_note(n_perm, alpha) states the rule, before the families
%   are known (start of the statistics).
%   s = resolution_note(n_perm, alpha, F) gives the numbers for F families
%   (end of the statistics); resolution_note(n_perm, alpha, F, label) adds a word
%   on F (start of the statistics and of the PSD statistics, an upper
%   bound: "at most").
%   A permutation p is at least p_min = 1 / (n_perm + 1), and so are a
%   family's p (family_p, its largest statistic against the permutations'
%   largest) and a test's family-wise p (p_maxT_family), whatever the size
%   of the family. When one family has signal and the others none,
%   Benjamini-Hochberg over the F families selects it when its family_p <=
%   alpha / F, and its strongest test is then significant (p_bb =
%   p_maxT_family F / R <= alpha, with R = 1): a family is selected alone
%   when at most e = alpha (n_perm + 1) / F - 1 permutations reach its
%   largest statistic, and that test's p_bb is then at least F / (n_perm + 1)
%   (stated too). With e < 0 no family can be selected (n_perm + 1 <
%   F / alpha); about 10 F / alpha permutations leave room (e = 9).
%   e: that number (NaN without F); e < 9 (fewer than about 10 F / alpha
%   permutations: a family near the threshold is decided by a few
%   permutation counts; e < 0: none can be selected): the callers warn
%   (run_statistics:resolution, psd:resolution).
%   (family_adjust; docs/validation.md, "Permutation resolution".)
pmin = 1 / (n_perm + 1);
e = NaN;
if nargin < 3
    s = sprintf(['Permutation resolution: the smallest p is 1/(n_perm + 1) = %.2g, whatever the size of a ' ...
        'family. Among F families, a family is selected, and its strongest test significant, only when its p is ' ...
        'at most alpha / F: n_perm >= F / alpha - 1 at the least, about 10 F / alpha to leave room. The numbers ' ...
        'of this run are given at the end.'], pmin);
    return
end
if nargin < 4, label = ""; end
if strlength(string(label)) > 0, label = " (" + string(label) + ")"; end
need = ceil(F / alpha - 1);
room = ceil(10 * F / alpha - 1);
e = floor(alpha * (n_perm + 1) / F - 1 + 1e-9);
if e < 0
    s = sprintf(['Permutation resolution: %d families%s; the smallest p (%.2g) is above alpha / F = %.2g: no ' ...
        'family can be selected. n_perm >= %d is needed, about %d to leave room.'], F, label, pmin, alpha / F, need, room);
    return
end
s = sprintf(['Permutation resolution: %d families%s; a family is selected alone, and its strongest test ' ...
    'significant, when at most %d of the %d permutations reach its largest statistic (p <= alpha / F = %.2g; ' ...
    'that test''s p_bb is then at least F / (n_perm + 1) = %.2g)'], F, label, e, n_perm, alpha / F, F * pmin);
if e < 9
    s = [s sprintf('; n_perm = %d would allow 9', room)];
end
s = [s '.'];
end
