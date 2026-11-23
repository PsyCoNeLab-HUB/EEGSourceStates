function tests = test_tangential_gain
%TEST_TANGENTIAL_GAIN The shipped gain of the 343-electrode cap along two tangents of each source, against OpenMEEG.
%   From the pipeline folder:  results = runtests('tests/test_tangential_gain.m')
%   ftLeadfield_ASA_10-05_343_tangential.mat holds each source's gain along
%   two tangents t1, t2 of the cortex (G_t1, G_t2); with the gain along the
%   normal (ftLeadfield_ASA_10-05_343_normal.mat) they give the gain in three
%   orientations that wMNE's depth weights use. The gain of eight sources in
%   x, y and z is computed again here with OpenMEEG, by the functions of
%   tools/build_leadfield_openmeeg.py (the BEM of the shipped head, the
%   electrodes of the normal file), projected on t1, t2 and the normal, and
%   compared with both files. Needs the environment variable OPENMEEG_PYTHON
%   naming a Python with OpenMEEG's package (pip install openmeeg numpy
%   scipy; the Linux runs of .github/workflows/tests.yml set it); skipped
%   otherwise.
tests = functiontests(localfunctions);
end

function test_tangential_gain_against_openmeeg(tc)
py = getenv('OPENMEEG_PYTHON');
assumeNotEmpty(tc, py, 'OPENMEEG_PYTHON not set: the tangential gain is not computed again');
cmd = sprintf('"%s" -c "import openmeeg, numpy, scipy"', py);
if ispc, cmd = ['"' cmd '"']; end
[st, out] = system(cmd);
assertEqual(tc, st, 0, sprintf('OPENMEEG_PYTHON = %s cannot import openmeeg, numpy and scipy:\n%s', py, out));
root = fileparts(fileparts(mfilename('fullpath')));
in = fullfile(root, '1- EEG source connectivity', 'inputs');
T = load(fullfile(in, 'ftLeadfield_ASA_10-05_343_tangential.mat'), 'G_t1', 'G_t2', 'normals', 't1', 't2', 'labels');
N = load(fullfile(in, 'ftLeadfield_ASA_10-05_343_normal.mat'), 'G_normal', 'labels', 'elec_pos', 'src_pos', ...
    'src_moved_idx');
assertEqual(tc, lower(cellstr(T.labels(:))), lower(cellstr(N.labels(:))));
% eight sources spread over the cortex, none of the few that the BEM moved
% inside the inner skull (src_moved_idx)
v = round(linspace(1000, 14000, 8));
v = v + ismember(v, N.src_moved_idx);
assertFalse(tc, any(ismember(v, N.src_moved_idx)));
tmp = tempname;
mkdir(tmp);
c = onCleanup(@() rmdir(tmp, 's'));
dipoles = N.src_pos(v, :);  %#ok<NASGU>
elec = N.elec_pos;          %#ok<NASGU>
save(fullfile(tmp, 'sources.mat'), 'dipoles', 'elec');
script = fullfile(tmp, 'gain_of_sources.py');
writelines(["# the OpenMEEG gain (channels x 3 sources: x, y, z of each) of a few dipoles, with the"
    "# head model of tools/build_leadfield_openmeeg.py (its own functions)"
    "import sys"
    "import numpy as np"
    "import scipy.io as sio"
    "sys.path.insert(0, sys.argv[1])"
    "import build_leadfield_openmeeg as b"
    "a = sio.loadmat(sys.argv[2])"
    "dipoles = np.atleast_2d(np.asarray(a['dipoles'], dtype=float))"
    "elec = np.asarray(a['elec'], dtype=float)"
    "surfaces = []"
    "for name, label in [('tess_innerskull.mat', 'inner skull'), ('tess_outerskull.mat', 'outer skull'), ('tess_head.mat', 'head')]:"
    "    V, F, _ = b.load_surface(name)"
    "    surfaces.append((V, b.orient_for_openmeeg(V, F, label)))"
    "if not b.points_inside(dipoles, *surfaces[0]).all():"
    "    raise RuntimeError('a dipole outside the inner skull')"
    "G = b.gain(surfaces, dipoles, elec)"
    "if not np.isfinite(G).all():"
    "    surfaces = [(b.as_brainstorm_writes(V), F) for V, F in surfaces]"
    "    G = b.gain(surfaces, dipoles, elec)"
    "sio.savemat(sys.argv[3], {'G': G})"], script);
cmd = sprintf('"%s" "%s" "%s" "%s" "%s"', py, script, fullfile(root, 'tools'), fullfile(tmp, 'sources.mat'), ...
    fullfile(tmp, 'gain.mat'));
if ispc, cmd = ['"' cmd '"']; end
[st, out] = system(cmd);
assertEqual(tc, st, 0, sprintf('OpenMEEG gain of the sources failed:\n%s', out));
R = load(fullfile(tmp, 'gain.mat'), 'G');
assertSize(tc, R.G, [numel(N.labels), 3 * numel(v)]);
for j = 1:numel(v)
    g = R.G(:, 3 * j + (-2:0));                         % x, y, z of source v(j)
    k = v(j);
    expected = [double(T.G_t1(:, k)), double(T.G_t2(:, k)), double(N.G_normal(:, k))];
    got = g * [T.t1(k, :)', T.t2(k, :)', T.normals(k, :)'];
    msg = sprintf('source %d', k);
    verifyLessThan(tc, vecnorm(got - expected) ./ vecnorm(expected), 1e-4 * [1 1 1], msg);
end
end
