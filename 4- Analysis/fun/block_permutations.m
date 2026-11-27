function P = block_permutations(U, blocks)
%BLOCK_PERMUTATIONS Permutations of the subjects within exchangeability blocks.
%   P = block_permutations(U, blocks) with U n x nPerm uniform draws and
%   blocks n x 1 block numbers (1, 2, ...): P (n x nPerm) holds one
%   permutation per column, each moving subjects only within their block
%   (Winkler et al. 2014, NeuroImage 92:381, "Exchangeability blocks";
%   PALM's -eb with permutations within blocks): the subjects of a block
%   sorted by their draws take, in that order, the places of that block.
%   Without blocks (all in block 1) it is sort(U), as the tests draw
%   permutations otherwise. Used by perm_ancova_maxT,
%   perm_partial_corr_maxT and compute_NBS_analysis (S.exchangeability_blocks).
P = zeros(size(U));
for k = 1:max(blocks)
    in = find(blocks == k);
    [~, o] = sort(U(in, :), 1);
    P(in, :) = in(o);
end
end
