function [problems, d] = check_cap_positions(labels, pos, head_file, force)
%CHECK_CAP_POSITIONS Stop when electrode positions do not fit the head: units, distance to the scalp, orientation.
%   [problems, d] = check_cap_positions(labels, pos, head_file, force)
%   labels     electrode labels (cell)
%   pos        n x 3 positions (m, the head's coordinates: Brainstorm's SCS,
%              x to the nose, y to the left ear)
%   head_file  the head's scalp surface (tess_head.mat: Vertices, Faces)
%   force      true: the problems are warnings (default false: an error)
%   problems   the problems found (cell of text); d: each electrode's
%              distance to the scalp (m)
%   The checks of tools/build_leadfield_openmeeg.py (check_positions), so
%   that both routes of a new cap's leadfield (FieldTrip with the OpenMEEG
%   programs, or OpenMEEG's Python package) stop on the same caps:
%   - coordinates above 1 in absolute value: not metres (mm or cm given);
%   - median distance to the scalp above 1 cm (coordinates of another
%     space, e.g. MNI instead of the head's, or another head); the
%     distance is to the scalp surface, sampled by a grid of 6 steps per
%     edge on each triangle (within about a millimetre), not to its
%     vertices (about 1.5 cm apart on the template's scalp);
%   - landmarks (Fpz, T7, Oz, T8, when the cap has them) more than 30
%     degrees from their azimuth (0, 90, 180, -90: a rotated cap).
%   FieldTrip and OpenMEEG project every electrode on the scalp, which
%   hides such errors (a cap in mm lands on the head's support points).
if nargin < 4, force = false; end
labels = cellstr(labels(:));
pos = double(pos);
problems = cell(1, 0);
m = max(abs(pos(:)));
if m > 1
    problems{end + 1} = sprintf('coordinates up to %.3g: expected metres (mm or cm given?)', m);
end
H = load(head_file, 'Vertices', 'Faces');
pts = surface_points(double(H.Vertices), double(H.Faces), 6);
[~, d] = dsearchn(pts, pos);
fprintf('%d electrodes: distance to the scalp median %.1f mm, max %.1f mm\n', numel(labels), ...
    median(d) * 1e3, max(d) * 1e3);
if median(d) > 0.01
    problems{end + 1} = sprintf('electrodes %.0f mm (median) from the scalp of the head', median(d) * 1e3);
end
lower_labels = lower(labels);
landmarks = {'Fpz', 0; 'T7', 90; 'Oz', 180; 'T8', -90};
az = atan2d(pos(:, 2), pos(:, 1));
found = false;
for k = 1:size(landmarks, 1)
    i = find(strcmp(lower_labels, lower(landmarks{k, 1})), 1);
    if isempty(i), continue; end
    found = true;
    off = mod(az(i) - landmarks{k, 2} + 180, 360) - 180;
    fprintf('  %s: azimuth %.0f deg (expected about %d)\n', landmarks{k, 1}, az(i), landmarks{k, 2});
    if abs(off) > 30
        problems{end + 1} = sprintf('%s at azimuth %.0f deg, expected about %d (rotated cap?)', landmarks{k, 1}, ...
            az(i), landmarks{k, 2}); %#ok<AGROW>
    end
end
if ~found
    fprintf(['  no Fpz, T7, Oz or T8 label: the orientation of the cap cannot be checked from its labels ' ...
        '(check that x points to the nose and y to the left ear)\n']);
end
if isempty(problems), return; end
msg = ['electrode positions do not fit the head: ' strjoin(problems, '; ')];
if force
    warning('check_cap_positions:positions', '%s', msg);
else
    error('check_cap_positions:positions', '%s (check the coordinates)', msg);
end
end

function P = surface_points(V, F, n)
% the vertices and a barycentric grid of n steps per edge on each triangle
% (as surface_points of tools/build_leadfield_openmeeg.py)
P = {V};
for i = 0:n
    for j = 0:n - i
        k = n - i - j;
        if nnz([i, j, k] == 0) >= 2, continue; end      % the vertices themselves
        P{end + 1} = (i * V(F(:, 1), :) + j * V(F(:, 2), :) + k * V(F(:, 3), :)) / n; %#ok<AGROW>
    end
end
P = vertcat(P{:});
end
