function [i, alternatives] = choose_k(stability, NCs, margin, k_fixed, stable)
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
%   alternatives  the other numbers of states whose stability is within
%                 MARGIN of the best, for stage 3 to flag as solutions worth
%                 analysing too (S.k_fixed). On real recordings the
%                 stability of one k can change by several hundredths
%                 between two seeds, so small differences cannot be told
%                 apart
if nargin < 4, k_fixed = []; end
if nargin < 5, stable = 0.6; end
stability = stability(:)';
NCs = NCs(:)';
best = max(stability);
if isempty(k_fixed) && best >= stable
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
