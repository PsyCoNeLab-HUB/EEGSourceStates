function compute_export_nodes_edges(S, tag)
%COMPUTE_EXPORT_NODES_EDGES BrainNet Viewer files of every state (no threshold and top 5%).
%   compute_export_nodes_edges(S, tag) reads CAT_IC_dyn_<tag>.mat (stage 3)
%   and writes, in Analysis/Network visualization/<tag>/{No thresholding,
%   Top 5percent edges}/:
%     CAT_IC_states_<kk>_<tag>.edge           state map
%     CAT_IC_states_<kk>_strength_<tag>.node  coordinates (MNI), colour =
%       Yeo-7 network, size = node strength (S.network_table)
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
            if strcmp(maps{m, 3}, 'absolute'), strength = sum(abs(A), 2); else, strength = sum(max(A, 0), 2); end
            fid = fopen(fullfile(out, sprintf('%s_strength_%s.node', stem, tag)), 'w');
            for r = 1:height(nodes)
                fprintf(fid, '%.4f %.4f %.4f %d %.6g %s\n', nodes.x_mni(r), nodes.y_mni(r), nodes.z_mni(r), ...
                    nodes.rsn_yeo7_code(r), strength(r), nodes.short_label(r));
            end
            fclose(fid);
        end
    end
end
end
