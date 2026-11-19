function c = edge_colours()
%EDGE_COLOURS The colours of the edges in the connectograms and brain views, and in their legends.
%   c = edge_colours(): rows 0-1 of
%   c.positive  a positive edge of a signed map (red: stronger in the state,
%               or z > 0 in an NBS component)
%   c.negative  a negative edge (blue)
%   c.weight    the legend's line for the edges of an unsigned map (drawn
%               grey, darker and wider when stronger)
%   circular_graph and glass_brain draw with them, and every legend key
%   takes them from here, so the two cannot differ.
c = struct('positive', [0.80 0.12 0.15], 'negative', [0.10 0.35 0.75], 'weight', [0.25 0.25 0.25]);
end
