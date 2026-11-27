function [i, alternatives, above] = choose_k(stability, NCs, margin, k_fixed, stable, beats)
%CHOOSE_K Number of states from the split-half stability, and the other numbers nearly as stable.
%   [i, alternatives] = choose_k(stability, NCs, margin, k_fixed, stable)
%   stability     median split-half ARI of each number of states (k_stability)
%   NCs           the numbers of states, in the order of stability
%   margin        S.k_alternatives (0.1 by default; 0 = none)
%   k_fixed       S.k_fixed ([] = chosen by stability)
%   stable        the stability below which no number of states is stable
%                 (0.6 by default, the threshold of stage 3's warning)
%   i             index in NCs of the number of states analysed: k_fixed when
%                 given, otherwise the largest k whose stability is within
%                 0.02 of the best (merging two states consistently is as
%                 reproducible as keeping them apart: with 3 planted states,
%                 k = 2 and 3 both reach ARI 1.00). When the best is below
%                 STABLE, the most stable k: with stabilities of about 0.1 a
%                 tolerance of 0.02 takes in most numbers of states, and the
%                 largest of them would be set by the top of NCs, not by the
%                 data
%   [i, alternatives, above] = choose_k(..., beats): the rule 'null_excess'
%   (S.k_rule): beats (logical, one per NCs) tells which numbers of states
%   are more stable than every null of the continuum test (continuum_test:
%   its real windows' split-half stability above the largest of each kind
%   of null's, at that k); i is the smallest of them (the fewest states
%   whose reproducibility the nulls, which have no clusters, do not reach:
%   the drift of the stability towards 1 at every k with many windows
%   compared at equal size, Ben-David et al. 2006); above true. When none
%   beats the nulls, above is false and i is the rule above (tolerance).
%   S.k_fixed still wins.
%   alternatives  the other numbers of states whose stability is within
%                 MARGIN of the best, for stage 3 to flag as solutions worth
%                 analysing too (S.k_fixed). On real recordings the
%                 stability of one k can change by several hundredths
%                 between two seeds, so small differences cannot be told
%                 apart
if nargin < 4, k_fixed = []; end
if nargin < 5 || isempty(stable), stable = 0.6; end
if nargin < 6, beats = []; end
above = false;
stability = stability(:)';
NCs = NCs(:)';
best = max(stability);
if isempty(k_fixed) && any(beats)
    i = find(beats, 1);
    above = true;
elseif isempty(k_fixed) && best >= stable
    i = find(stability >= best - 0.02, 1, 'last');
elseif isempty(k_fixed)
    i = find(stability == best, 1);
else
    i = find(NCs == k_fixed, 1);
    if isempty(i)
        error('choose_k:k_fixed', 'S.k_fixed = %d is not among the numbers of states tested (S.NCs = %s)', k_fixed, mat2str(NCs));
    end
end
near = stability >= best - margin & margin > 0;
near(i) = false;
alternatives = NCs(near);
end
