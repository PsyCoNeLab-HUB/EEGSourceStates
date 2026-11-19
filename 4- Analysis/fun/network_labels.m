function lab = network_labels(lab)
%NETWORK_LABELS The network names the figures draw: a region without a network as "Other".
%   lab = network_labels(lab): a string column of the names, trimmed; an
%   empty or missing cell of the network table, and "other" written in any
%   case, become "Other", which the connectograms, brain views and legends
%   draw grey and last (network_colours, circular_graph, network_legend).
lab = strtrim(string(lab(:)));
lab(ismissing(lab) | lab == "" | strcmpi(lab, "other")) = "Other";
end
