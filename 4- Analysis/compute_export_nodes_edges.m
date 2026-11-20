function compute_export_nodes_edges(S, tag)
%COMPUTE_EXPORT_NODES_EDGES BrainNet Viewer files of every state (no threshold and top 5%).
%   compute_export_nodes_edges(S, tag) reads CAT_IC_dyn_<tag>.mat (stage 3)
%   and writes, in Analysis/Network visualization/<tag>/{No thresholding,
%   Top 5percent edges}/:
%     CAT_IC_states_<kk>_<tag>.edge           state map
%     CAT_IC_states_<kk>_strength_<tag>.node  coordinates (MNI), colour =
%       network, size = node strength (S.network_table: the network of
%       network_assignment, Yeo-7 for DK-68, its code <column>_code when the
%       table has it, else its position among the networks, 0 for "Other";
%       the name short_label, else label without spaces; no .node files
%       when the table has no x_mni, y_mni, z_mni)
%   for the state maps (kept_maps), as *_mean<measure>_* (e.g. _meanwpli_),
%   the mean connectivity of each state's windows (S.state_conn) and, as *_deviation_*, that mean
%   minus the mean of all windows (state_deviation_maps: signed, what is
%   specific to the state; its node size is the summed absolute weight).
%   Figures of the same maps: plot_state_networks. Details: the top 5%
%   are the strongest positive edges (BCT threshold_proportional ranks
%   signed weights, so with negative values it would keep the wrong tail),
%   and for the deviation the 5% largest in absolute value (top_edges); state
%   numbers are zero-padded so that files sort in state order;
%   outputs are rebuilt on every run, nothing is left over from another run;
%   regions matched to the table by label; paths from the settings.
R = load(fullfile(bns_run_dir(S), 'Results', ['CAT_IC_dyn_' tag '.mat']), 'results');
results = R.results;
nodes = load_network_table(S, results.roi_labels);
if isempty(nodes), return; end
% what the .node files show: each region's network (a code), name and position
v = string(nodes.Properties.VariableNames);
[lab, nets, column] = network_assignment(nodes);
colour = zeros(height(nodes), 1);
if ismember(column + "_code", v)
    colour = nodes.(column + "_code");
elseif ~isempty(lab)
    [~, colour] = ismember(lab, nets);
end
if ismember("short_label", v), names = string(nodes.short_label); else, names = string(nodes.label); end
names = regexprep(names(:), '\s+', '_');
xyz = [];
if all(ismember(["x_mni", "y_mni", "z_mni"], v))
    xyz = [nodes.x_mni, nodes.y_mni, nodes.z_mni];
else
    fprintf('Network table %s has no x_mni, y_mni, z_mni: BrainNet .node files skipped (.edge files written)\n', ...
        S.network_table);
end
base = fullfile(analysis_dir(S), 'Network visualization', tag);
sets = {'No thresholding', 1; 'Top 5percent edges', 0.05};
maps = {'', results.kept_maps, 'positive'; ['_mean' S.conn{S.co}], results.mean_wpli_maps, 'positive'; ...
        '_deviation', state_deviation_maps(results), 'absolute'};
for k = 1:size(sets, 1)
    out = fullfile(base, sets{k, 1});
    if ~isfolder(out), mkdir(out); end
    for f = [dir(fullfile(out, '*.edge')); dir(fullfile(out, '*.node'))]', delete(fullfile(f.folder, f.name)); end
    for m = 1:size(maps, 1)
        M = maps{m, 2};
        for i = 1:size(M, 3)
            A = M(:, :, i);
            A(1:size(A, 1) + 1:end) = 0;
            if sets{k, 2} < 1
                A = top_edges(A, sets{k, 2}, maps{m, 3});
            end
            stem = sprintf('CAT_IC_states_%02d%s', i, maps{m, 1});
            writematrix(A, fullfile(out, sprintf('%s_%s.edge', stem, tag)), 'FileType', 'text', 'Delimiter', ' ');
            if isempty(xyz), continue; end
            if strcmp(maps{m, 3}, 'absolute'), strength = sum(abs(A), 2); else, strength = sum(max(A, 0), 2); end
            fid = fopen(fullfile(out, sprintf('%s_strength_%s.node', stem, tag)), 'w');
            for r = 1:height(nodes)
                fprintf(fid, '%.4f %.4f %.4f %d %.6g %s\n', xyz(r, 1), xyz(r, 2), xyz(r, 3), ...
                    colour(r), strength(r), names(r));
            end
            fclose(fid);
        end
    end
end
end
