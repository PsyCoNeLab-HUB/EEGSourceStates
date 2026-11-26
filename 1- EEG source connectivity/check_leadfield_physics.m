function n_checked = check_leadfield_physics(G, labels, elec, vertices, normals, asa_file)
%CHECK_LEADFIELD_PHYSICS Sign and localisation of a leadfield: a dipole facing an electrode is maximal there.
%   n_checked = check_leadfield_physics(G, labels, elec, vertices, normals, asa_file)
%   G         channels x sources, normal orientation (V per A m)
%   labels    the channels' labels; elec: their positions (channels x 3, m)
%   vertices, normals  the sources (sources x 3; normals of any length)
%   asa_file  Brainstorm's ASA 10-05 cap (inputs/channel_ASA_10-05_343_bs.mat),
%             to find the electrodes near Cz, Fpz, Oz, T7 and T8 in a cap
%             without these labels
%   The check of tools/build_leadfield_openmeeg.py, so that both routes of
%   a new cap's leadfield run it: for the electrodes Cz, Fpz, Oz, T7 and T8
%   (by label, or the electrode within 2 cm of their position on the ASA
%   cap), the nearest source within 3.5 cm whose normal points at the
%   electrode (cosine above 0.9) must give a positive average-referenced
%   potential there, maximal at that electrode or at one within 2 cm (one
%   step of the 10-05 system: the nearest source facing an electrode can
%   be off-centre). A wrong sign, a rotated or misplaced cap stop the run.
labels = cellstr(labels(:));
elec = double(elec);
vertices = double(vertices);
normals = double(normals) ./ vecnorm(double(normals), 2, 2);
Gn = double(G) - mean(double(G), 1);                 % average reference
lower_labels = lower(labels);
A = load(asa_file, 'Channel');
asa_labels = lower({A.Channel.Name});
n_checked = 0;
for lab = {'Cz', 'Fpz', 'Oz', 'T7', 'T8'}
    ie = find(strcmp(lower_labels, lower(lab{1})), 1);
    name = lab{1};
    if isempty(ie)                                   % the electrode nearest to it, within 2 cm
        p = A.Channel(strcmp(asa_labels, lower(lab{1}))).Loc(:, 1)';
        [ie, dmin] = dsearchn(elec, p);
        if dmin > 0.02, continue; end
        name = sprintf('%s (at %s, %.0f mm)', labels{ie}, lab{1}, dmin * 1e3);
    end
    dist = vecnorm(vertices - elec(ie, :), 2, 2);
    u = (elec(ie, :) - vertices) ./ dist;
    cand = find(dist < 0.035 & sum(normals .* u, 2) > 0.9);
    if isempty(cand), continue; end
    [~, j] = min(dist(cand));
    v = cand(j);
    [~, best] = max(Gn(:, v));
    ok = Gn(ie, v) > 0 && (best == ie || norm(elec(best, :) - elec(ie, :)) < 0.020);
    verdict = 'ok';
    if ~ok, verdict = 'FAILED'; end
    fprintf('  check %s: V = %+.3g, maximal at %s -> %s\n', name, Gn(ie, v), labels{best}, verdict);
    n_checked = n_checked + 1;
    if ~ok
        error('check_leadfield_physics:failed', ['Sign/localisation check of the leadfield failed at %s: a ' ...
            'source facing it gives %+.3g there and its maximum at %s (cap positions, orientation or head)'], ...
            name, Gn(ie, v), labels{best});
    end
end
if n_checked == 0
    warning('check_leadfield_physics:none', 'No electrode near Cz, Fpz, Oz, T7 or T8: sign/localisation not checked');
end
end
