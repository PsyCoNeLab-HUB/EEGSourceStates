# Tests and validation


## Tests

```matlab
results = runtests('tests');  table(results)
```

`test_stage1`, `test_stage3`, `test_stage4` check every corrected function
against its definition, the toolboxes or planted effects (file formats,
cuts, channel matching, localisation by the three inverse methods,
connectivity measures, leakage correction, smoothing, temporal features,
criteria, the clustering methods and `modkmeans_fast` against
`modkmeans`, graph metrics, network profiles, statistics). wMNE equals
Brainstorm's minimum norm (`bst_inverse_linear_2018`, the same depth
weighting, SNR and noise covariance) to 1e-12, with free orientations and
with the normals as stage 1 runs it, on the 61-channel cap and on 61
channels of the 343-electrode cap
(`test_reference_connectivity/test_wmne_equals_brainstorm_minnorm`). With
the normals, each source's depth weight comes from its gain in three
orientations, as in Brainstorm and MNE-Python: the 343-electrode cap's
leadfield is shipped along the normals, so its gain along two tangents of
each source is shipped too (`ftLeadfield_ASA_10-05_343_tangential.mat`,
single precision; with the normal gain it gives the three orientations of
a new BEM computation to 3e-8; `test_tangential_gain` computes eight
sources again with OpenMEEG, when `OPENMEEG_PYTHON` is set). Before 1.4.0 the depth weights came from
the gain along the normal alone (on the 61-channel cap they correlated
0.88 with Brainstorm's, and each source's scale was 0.44 to 1.34 times
Brainstorm's).
`test_simulation` checks the simulator and the surrogates.
`test_integration` runs the three stages (`run_full_pipeline`) on a
"foreign" dataset built from the tests' eight recordings (a BIDS layout of `sub-XX/eeg/`
folders; BrainVision, EDF and EEGLAB files, two sampling rates, missing,
renamed and flat channels, a rejected stretch, an epoched file, a
`participants.tsv` with other column names), with the surrogate test and
both clustering methods. `test_ground_truth` simulates six
recordings with three planted states and runs stages 1 and 3 on the
files (without the continuum test, which `test_stage3` and
`test_integration` check): at the planted number of states most windows
must get their planted state, that number must be stable across split
halves, and stability must choose it or one fewer (two states merged),
never more; the same files with shuffled channel labels must fail (near
chance, no stable number of states). The margins come from ten seeds
(below). `test_settings` checks the validation of
the settings and the toolbox versions; `test_surrogate_variability` that
coupling switched on and off is more variable than its stationary
surrogates and stationary coupling is not; `test_window_measures`,
`test_duration_checks` and `test_compare_runs` the window measures, the
split-half reliability, the duration checks and the comparison of runs on
synthetic data with known answers; `test_sequence_features` the sequence
features of the states against a Python reference, eeg_microstates and mstsa, on
planted structure and under the null (below, "Sequence features"); `tests/python` the checks of the
leadfield tool. `test_guards` and `test_state_guards` make the situation
each stop and warning is there for and check that it is raised: a
subject table as a tab-separated file with decimal commas, numbers read
as missing values; a stage-1 output without its summary computed again,
eLORETA's convergence read from FieldTrip and a warning when it had not
converged; the PSD analysis with little data in its segments, a share of
data used or of poor fits that differs between the groups, a fit range
above the sampling rate allows; negative amplitude-correlation edges; a
toolbox without a licence; Brainstorm's own specparam (`process_fooof`)
before FieldTrip's copy on the path; states or static matrices made from other
stage-1 outputs, which stop the statistics; groups with unequal numbers
of windows; an unreadable stage-3 cache computed again; the language
networks left out with dwPLI.

The static-only mode has its own tests, on simulated recordings only
(`tests/static_test_settings.m`, `tests/static_test_recordings.m`):
`test_static_estimators` every whole-recording measure against its direct
formula and against the windowed functions over the whole stretch, the
split halves; `test_static_settings` the static settings, the outputs
folder, the cache keys and the scout function's checks; `test_static_stage1` stage 1 without windows
(outputs, cache, the same recording in EEGLAB, BrainVision, EDF and BDF
formats, the individual bands of a recording without alpha, flat channels, channel subsets, the data rank (recordings with 20 and 50 of their 64 dimensions removed; added to reused outputs that lack it), boundary events, seven measures
against the stored region time series; the five scout functions against
their definitions and through stage 1, with and without windows; a cortex whose
normals have random lengths gives the same regions as with unit normals); `test_static_statistics` the
features against their definitions, the graph metrics against the Brain
Connectivity Toolbox (when installed), the reliability, the enrichment,
the NBS and its figures on matrices with a planted network, temporal
channels named T3/T4, groups from the IDs, the sample-size report and the
channel sets of a cap without 10-20 names; `test_static_decisions` the
adjustment over families (selection, `p_bb`, a test without a p, the
Simes branch, the Monte Carlo interval) and the NBS q over a run by hand,
the families counted before the tests, the spin permutations (against
the brute-force matching), the coding and choice of covariates, the NBS
component size `'intensity'`, and the default static configuration end
to end;
`test_static_integration` both steps and the PSD analysis on a BIDS dataset, run by
`run_full_pipeline` (the order of the stages, stage 3 skipped, `'from'`
and `'to'`, its errors), and that stage 3 refuses a static run; `test_static_ground_truth` the recovery of planted
DMN coupling, and a null dataset (**Validation**, below).

`test_psd` checks the PSD analysis (stage 2, `docs/psd.md`): Welch's
scaling and cuts (and `pwelch` itself on one piece), specparam and the
band measures on synthetic spectra, the cluster test on a planted
cluster, on noise and against FieldTrip's `clusterstat`, the neighbours of
channels and regions, the region signals against stage 1's saved scouts,
the region signals' point spread (`psd_point_spread`: values worked out by
hand; on the template head, with eLORETA, LCMV and free orientation, the
rank of each region's own signal for a source at its centre, simulated
through the region signals' code, and the other values from the regions'
operators and the leadfield along the normals; a head whose normals have
random lengths gives the same region signals, with a warning), the
settings' checks, and the whole step on 8 + 8 simulated recordings
with a planted occipital alpha increase that a score follows (found at
the occipital channels and regions and in a cluster; the score
correlation found; nothing in absolute or periodic beta2; a second run
recomputes nothing), and a covariate from the spectral profile on a fresh
run (computed before the tests; an error with `S.spectral_profile = false`).
The channels' cross-spectra (their diagonal is `pwelch`'s, to 1e-12) give
the power of every source point: equal to the spectrum of each source's
own signal (to 1e-9) for eLORETA, wMNE and LCMV, normal and free
orientation (the sum of the three); equal to FieldTrip's eLORETA source
power from the same cross-spectra (`ft_inverse_eloreta`, to 1e-10; with
free orientation FieldTrip keeps the dominant orientation, between a third
of the sum and the sum) and to Brainstorm's PSD of the source map and of a
scout (`process_psd` on the imaging kernel); a region's signal never has
more power than the mean of its sources'.
`test_static_integration` also runs it inside `run_full_pipeline`.

`test_anatomy` checks the other head models (`docs/anatomy.md`), on two
of the simulated recordings of the static tests: a head folder holding
the shipped ICBM152's files gives exactly the shipped results; individual
heads, the fallback, a missing folder or file; atlases by name and their
order; the settings; a leadfield made again when its head changes; a
cap given as a CSV of 21 of the ASA 10-05 positions gets the shipped
cap's leadfield at these positions, computed with OpenMEEG (only with
`OPENMEEG_PYTHON`: below); and
`make_anatomy` with Brainstorm's ICBM152 template gives the shipped
cortex, scalp, atlas and cap (skipped without Brainstorm's ICBM152
template, which a git copy of Brainstorm lacks: below).

`test_reference_connectivity` checks stage 1's connectivity measures
against verified toolboxes, on simulated region signals (10 regions, 90 s
at 250 Hz; lagged, zero-lag and envelope coupling in alpha) and one
analytic signal for both (10 tests, about 1.5 minutes; Brainstorm runs
headless with a temporary user folder, as `tools/compare_with_brainstorm.m`).
PLV, ciPLV, wPLI and PLI over the whole recording and in the 299 windows
of 0.6 s against Brainstorm's `process_plv1n` (`bst_connectivity`,
Hilbert); AEC against Brainstorm's `bst_henv` (`penv`, whole recording and
169 windows of 6 s) and FieldTrip's `ft_connectivityanalysis` `amplcorr`;
`aec_orth` against ROInets' `do_pairwise_calculation` (Brookes et al.
2012), and its windows against ROInets' orthogonalised envelopes (and,
with `S.aec_orth_regression = 'window'`, against ROInets'
`householder_orthogonalise` of each window's samples);
`aec_symorth` and `plv_symorth` (whole recording and windows) against
ROInets' `remove_source_leakage(..., 'closest')` (Colclough et al. 2015)
with its `aec` and `plv`, and plain PLV, PLI and AEC against its `plv`,
`pli` and `aec` (ROInets as used in var-EEG-FC, Allouch et al. 2023; the
pipeline's own copy of the six ROInets functions it uses is byte-identical
to it). All equal:
largest difference 7 × 10⁻¹⁴ over the whole recording, 3 × 10⁻⁸ in the
windows (stored in single precision). Brainstorm's
orthogonalised envelope correlation (`oenv`, Hipp et al. 2012) is another
estimator: it is `aec_orth`'s formula with the regression coefficient
taken at every sample of the complex analytic signals,
Re(z_y z_x*) / |z_x|², instead of once over the real signals of the
recording, and the absolute values of the two directions averaged
(equal to 4 × 10⁻¹⁵ with that formula). The two agree in what they are
for (r 0.986 over the edges, largest difference 0.14): a zero-lag mixture
gives plain AEC 0.72 and both corrected values 0.05; envelope coupling
with independent phases keeps 0.95 and 0.94. The same test file checks
the wMNE kernel against Brainstorm's minimum norm (above).

The debiased wPLI (`dwpli`) is computed by FieldTrip, with epochs of 6
cycles of the band centre as trials: `ft_freqanalysis` mtmfft
with a Hanning taper at the Fourier frequencies of the epochs inside the
band, `ft_connectivity_wpli` with `debias`, the mean over those
frequencies. Against FieldTrip's own entry points on the same epochs of
the band-passed signals (`ft_freqanalysis`, `ft_connectivityanalysis`
`wpli_debiased`): equal over the whole recording (largest difference 0)
and in each of the 8 windows of 20 s (3 × 10⁻⁸: single precision).
Against Vinck et al.'s (2011) formula written directly, without FieldTrip
(each epoch demeaned and tapered, X_e = Im(F_i F_j*) per frequency,
((ΣX)² − ΣX²) / ((Σ|X|)² − ΣX²)): equal to 10⁻¹⁰ over the whole
recording, with 2 s or 10-cycle epochs, and in windows
(`test_static_estimators`). FieldTrip's usual dwPLI takes the broadband
signals; this pipeline gives it the band-passed ones, which at a
frequency inside the band changes both signals' Fourier coefficients by
the same factor: on the simulation (10–80 s, 116 epochs) r 1.000 over the
edges, largest difference 0.027, lagged pairs 0.77–0.87 against
0.74–0.87, the others within 0.047 and 0.045 of 0. Without coupling it is
about 0 (simulated 8–12 Hz noise, 200 s: 0.000, SD 0.005; in 20 s windows
the mean over pairs and windows below 0.02, where wPLI of the 6-cycle
windows is above 0.3: `tests/test_static_estimators.m`, `test_debiased_wpli`). A window holds at least 10
epochs; an estimate with fewer is NaN with a note.

The tests that read recordings use eight recordings of the OpenNeuro
dataset ds003944 (the first four controls and the first four patients by
ID; `tests/dev_settings.m`, `tests/example_recordings.m`) when cleaned
copies of them are found where `tests/dev_settings.m` expects them.
Otherwise, or with the environment variable
`EEGSOURCESTATES_TESTS_SIMULATED=1`, they use eight simulated recordings
with the same names, channels and sampling rate. No private data are
needed.

`.github/workflows/tests.yml` runs the suite on GitHub (Linux, Windows,
macOS; R2024b and the latest release), fetching the toolboxes with
`tools/fetch_toolboxes.sh`, and a second job runs `tests/python` (the
checks of the leadfield tool, with OpenMEEG's Python package from PyPI, on
Linux). On Linux the suite also computes the leadfield of a new cap
(`test_anatomy/test_leadfield_of_a_new_cap`: 21 positions of the ASA 10-05
cap given as a CSV file, through `tools/build_leadfield_openmeeg.py`, must
give the shipped cap's leadfield at these positions) and, with Brainstorm's
ICBM152 template downloaded from Brainstorm's site (not in its git copy;
the step may fail without stopping the job, the test is then skipped),
`test_anatomy/test_make_anatomy_template`. One more job (Linux, latest
release) runs the suite without the Parallel Computing Toolbox. Most of the time goes to `test_ground_truth`,
`test_integration` and `test_static_ground_truth`. A test whose reference
is missing is skipped (reported as incomplete, not failed):
the reference checks of `test_reference_connectivity`,
`test_reference_states` and `test_reference_statistics` without the code
they compare with (FieldTrip, ROInets as used in var-EEG-FC, which
`tools/fetch_toolboxes.sh` does not fetch, Brainstorm, the microstate
toolbox of Poulsen et al., PALM, Python with statsmodels or the other
modules they name);
`test_psd/test_cluster_test_equals_fieldtrip` without FieldTrip;
`test_static_statistics/test_graph_metrics_equal_bct` without BCT;
`test_static_decisions/test_fdr_bh_equals_mafdr` without the Bioinformatics
Toolbox; `test_anatomy/test_make_anatomy_template` without Brainstorm's
ICBM152 template, `test_anatomy/test_leadfield_of_a_changed_head` when
OpenMEEG's programs are installed (the other route is then taken),
`test_anatomy/test_leadfield_of_a_new_cap` and `test_tangential_gain`
unless the environment variable `OPENMEEG_PYTHON` names a Python with
OpenMEEG's package (minutes and about 7 GB of memory for the first);
`test_static_stage1/test_lcmv_kappa` when FieldTrip's own limit would
keep the same components; `test_stage3/test_energy_entropy` without the
optional NMF toolbox; and
`test_stage3/test_cvik_index_rule_equals_the_validated_copy` without a
version of CVIK whose index functions take the number of clusters as a
third argument (the test checks that `cvi_index` gives the same value
with either signature).

On GitHub, a skip is not a pass: after the suite, `tools/check_test_skips`
lists every skipped test with its reason and stops the job when a reason
is not one of those it expects there (the references above, which the
workflow does not install, and the checks that depend on the computer).
A test that stops running because a toolbox is no longer found, or
because Brainstorm cannot start headless on the runner, then fails the
job.

The reference toolboxes are optional and `tools/fetch_toolboxes.sh` does
not fetch them. To run those checks, put each one in
`<Toolboxes>/GitHub resources/` under the folder name below (the
repository's zip unpacked there), or put its folder on the MATLAB path:

| Reference | Folder | Tests | Source (version checked) |
|---|---|---|---|
| PERMUTOOLS (Crosse et al. 2024) | `PERMUTOOLS-master` | `test_reference_statistics`: the max-statistic t tests (`permuttest2`, paired `permuttest`), correlations (`permucorr`), Hedges' g and g_av (`booteffectsize`) | github.com/mickcrosse/PERMUTOOLS |
| PALM (Winkler et al. 2014) | `PALM-master` | `test_reference_statistics`: `perm_ancova_maxT` (`palm`; blocks `-eb`, `-vg`), `perm_paired_maxT` (`-ise`), `t_to_z` (`palm_gtoz`); `tools/validation/palm_comparison.m` | github.com/andersonwinkler/PALM (commit 7c00e18) |
| NBS 1.2, the whole toolbox (Zalesky et al. 2010) | `<Toolboxes>/NBS1.2` (only `NBSstats` and `get_components` are shipped), or its folder on the path | `test_static_statistics`: the paired NBS against `NBSglm` with `GLM.exchange` | nitrc.org/projects/nbs |
| ROInets, as in var-EEG-FC (Allouch et al. 2023) | `var-EEG-FC-main/var-EEG-FC-main/+ROInets` | `test_reference_connectivity`: AEC-orth, symmetric orthogonalisation; `test_reference_states`: phase surrogates | github.com/sahar-allouch/var-EEG-FC |
| Microstate EEGlab toolbox, the whole repository (Poulsen et al. 2018) | `Microstate-EEGlab-toolbox-master` (its `MST1.0` inside) | `test_reference_states`: the state features (`MicroStats`) | github.com/atpoulsen/Microstate-EEGlab-toolbox (commit a46ddd9) |
| `rand_index` (C. McComb) | `ClusteringPD-main`, or any folder on the path | `test_reference_statistics`: the adjusted Rand index of `k_stability` | github.com/cmccomb/rand_index (the copy checked came with ClusteringPD, Yassine et al.) |
| statsmodels, wildboottest 0.3.2 (Python) | a virtual environment `<Toolboxes>/python-references` (`python3 -m venv python-references`, then `python-references/bin/pip install wildboottest==0.3.2 statsmodels`), else `python3` with them | `test_reference_statistics`: the HC3 t, the wild bootstrap | PyPI |

Five other tests need files that a fresh install may lack:
- `test_anatomy/test_leadfield_of_a_new_cap` and `test_tangential_gain`
  need a Python with
  OpenMEEG's package (`pip install openmeeg numpy scipy`) named by the
  environment variable `OPENMEEG_PYTHON` (e.g.
  `setenv('OPENMEEG_PYTHON', '/path/to/python')` before `runtests`);
  the new cap's leadfield takes minutes and about 7 GB of memory, the
  eight sources of the tangential gain about a minute.
- `test_anatomy/test_make_anatomy_template` needs Brainstorm's ICBM152
  anatomy template (`brainstorm3/defaults/anatomy/ICBM152`). Brainstorm's
  zip (neuroimage.usc.edu/brainstorm) has it; its git repository, which
  `tools/fetch_toolboxes.sh` fetches, does not. Copy that folder from the
  zip of the same version. `tools/make_anatomy.m` needs it too. The
  Brainstorm tests of `test_reference_connectivity` do not: they create
  their protocol without a default anatomy.
- `test_stage3/test_energy_entropy` needs the optional NMF_neurodevelopment
  toolbox (`docs/toolboxes.md`).
- `test_stage3/test_cvik_index_rule_equals_the_validated_copy` needs an
  edited copy of CVIK whose index functions take the number of clusters
  as a third argument (the copy the pipeline was first validated with).
  With the published CVIK, which `tools/fetch_toolboxes.sh` fetches, this
  test is skipped; the other tests check `cvi_index` with the published
  functions.

## Simulated data

```matlab
addpath('simulation');
rep = run_simulation_study('sim_states');   % 16 + 16 recordings, 3 planted states
```

simulates recordings on the pipeline's own forward model (cap, cortex,
atlas): three states, each a Yeo-7 network (DMN, VIS, SAL) whose regions
share a phase-lagged beta1 driver while the state is on; a group
difference in the time spent in state 2; a correlation of that time with
a symptom score in patients. It then runs the three stages and writes
`simulated/<name>/results/recovery_report_<run>.md`: number of states
found, windows labelled correctly (against chance), maps and time in
each state against the truth, the surrogate test, the planted effects in
stage 4 and the false-positive rate of the null correlations.
`'sim_null'` has no effects (every significant result is a false
positive), `'sim_weak'` coupling without amplitude change (the hard
case). The recordings are analysed in the band of the planted states
(beta1, 13–20 Hz), whatever `S.bands` says. Any change of method can be checked this way, e.g. another
clustering method on the same recordings:
`S = pipeline_settings(); S.montages = {'EEGLAB_61'}; S.clustering = 'kmeans_correlation';
run_simulation_study('sim_states', {'pipeline', 'evaluate'}, [], S)` (the
recordings are simulated on every position of the cap: the 61-channel
cap, not the 343 positions of the template).

For the static-only mode, `run_static_demo` (or
`run_static_simulation(name, over, S)`) simulates 16 + 16 recordings in
which the DMN regions share a lagged alpha driver, more strongly in the
patients, with a score correlated with that coupling in the patients
(`simulation/+sim/static_params.m`); runs stage 1 and the statistics with
`S.dynamic = false` over the whole recording (`S.static_matrices =
{'full'}`, which the report reads) on the files; and writes
`simulated/<name>/results/recovery_report.md` (the planted coupling
against the measured one, the group difference of the DMN block and of
the other blocks, the enrichment, the NBS components and the share of
their regions in the DMN, the score correlation). `over` changes the
simulation, e.g. `struct('coupling', [0.3 0.3], 'planted_r', 0)` for a
null dataset.

### The number of states: the tolerance rule and the null-excess rule

`T = k_rule_calibration()` (`simulation/`) compares the two rules of
`S.k_rule` on simulated windows (25 regions, 300 edges; 400 windows per
recording; 16, 40 and 120 recordings; k from 3 to 7). Each recording's
windows are one of three or five planted state patterns, a mixture of
three patterns with random weights (`continuum`: no clusters, a triangle
whose corners the nulls do not reproduce) or a Gaussian cloud in the
space of three patterns (`gaussian`: no clusters, the case the nulls
model), each with a component stretched along one direction and noise
(SD 0.3; 1 for `three_noisy`). The stability over all windows (10
split-halves × 10 restarts) gives the tolerance rule; the continuum test
with its defaults (19 nulls of each kind) the stabilities that the null
rule compares (real, and the largest null of either kind).

The number of states each rule chose (tolerance; null-excess), with the
numbers of states whose stability exceeded every null in brackets (one
dataset per case, seed 1; about 2.5 hours with 6 workers):

| Windows | N = 16 | N = 40 | N = 120 |
|---|---|---|---|
| three states | 3; 3 (3) | 3; 3 (3) | 3; 3 (3) |
| three states, noise SD 1 | 3; 3 (3) | 3; 3 (3) | 3; 3 (3) |
| five states | 5; 5 (5-7) | 5; 5 (5-7) | 5; 5 (5-7) |
| continuum (triangle) | 3; 3 (3, 7) | 3; 3 (3, 6) | 4; 3 (3, 4, 6) |
| Gaussian cloud | 6; 6 (none) | 4; 4 (none) | 4; 4 (none) |

Both rules found the planted three or five states at every N. On the
continuum the tolerance rule moved from 3 to 4 states at 120 recordings
(the stability of every k grows with N); the null-excess rule stayed at
3, as its baseline, the nulls' stability at the same N, grows too. The
Gaussian cloud beat the nulls at no k and N: the null-excess rule fell
back on the tolerance rule's k with its warning (`stage3:k_null_excess`),
and every k was below 0.6, the tolerance rule's own warning. The
continuum beat the nulls as clusters do (at k = 3, its three corners):
the nulls keep each edge's distribution and the dependence between
edges, not the shape of the cloud, so a k above the nulls is no evidence
of discrete states. The same holds for the continuum test's gain, which
exceeded every null at every k for the planted states, for the continuum
and for the Gaussian cloud at 40 and 120 recordings (each recording
stretched along its own direction, which one copula for all the
recordings does not keep): a gain above the nulls shows structure that
the copula does not keep, clusters or not; a gain within the nulls shows
none. With 19 nulls of each kind, windows without clusters beat them all
at a given k with a probability of up to 1/20, and at one of the five k
of `S.NCs` with a probability of up to about 1/4: the warning is then
missed, and the k is the fewest that beat the nulls by chance.

## Validation

- **Tests** (`runtests('tests')`, above): every corrected function
  against its definition, the toolboxes or planted effects; the three
  stages end to end on a deliberately unlike dataset; and the ground-truth
  run below. They need no private data.
- **Simulations** (`simulation/`). Six recordings (3 + 3, 90 s) with
  three planted states, seeds 1–10 (`test_ground_truth`): at three
  states 84–92% of the windows got their planted state
  (chance 35%; adjusted Rand index 0.57–0.77), the stability of three
  states was 0.70–0.93, and stability chose three in six seeds and two
  (two states merged) in four, never more; with the channel labels
  shuffled, 39–47% of the windows (ARI 0.01–0.05) and no stable number of
  states (at most 0.09). 16 + 16 recordings of 182 s on the 61-channel
  cap (`run_simulation_study`): stability chose three states (0.95; four
  nearly as stable, 0.93), 89% of the windows got their planted state
  (chance 34%; ARI 0.69), time in each state r 0.98–0.99 with the truth,
  the surrogate and continuum tests gave their smallest p (0.05 with 19
  nulls), and the planted group difference in time spent in state 2 was
  found (g = 1.43, q = 0.002); the planted correlation with a score
  (r = 0.60, 16 patients) was estimated at r = 0.61 (p = 0.035) but did
  not survive the correction (q = 0.67), and correlations null by
  construction had p < 0.05 in 4.4% of 520 tests. The recovered maps
  resembled the planted networks weakly (r 0.08–0.32 per state); the same
  files with their channel labels shuffled gave r −0.21 to 0.03, 36% of
  the windows (chance 33%; ARI 0.003) and a stability of 0.19. A grid
  of 180 simulated datasets (8 + 8 recordings): the
  stability and the surrogate test's relative excess tracked how well the
  states were recovered (r 0.92 and 0.91); without states, a number of
  states was still chosen, which the stability warning (below 0.6)
  flagged in every such dataset and in none whose states were recovered;
  null correlations had p < 0.05 in 4.8% of tests, and the adjustment
  over families removed every discovery made in data without effects.
- **Static-only mode** (`test_static_ground_truth`).
  16 + 16 recordings of 60 s, DMN coupling 0.30 against 0.45: the
  measured within-DMN wPLI followed each recording's planted coupling
  (r = 0.77); the group difference was found (g = 1.78, family-wise
  p = 0.0025; 0.005 after the selection of families), but not confined to
  the DMN: the salience–DMN block differed more (g = 2.29), 8 other blocks
  were significant, and the NBS component (37 edges, in the planted
  direction, none in the other) had 31% of its regions in the DMN (source
  leakage, `docs/static_mode.md`). The score correlated r = 0.67 with
  within-DMN wPLI in the patients (0.60 planted; p = 0.002 by the wild
  bootstrap) but not after the correction over its family of 28 network
  blocks (family-wise p = 0.55): with 16 subjects the bootstrap's null
  differs between blocks, and blocks with a wider null set the maximum
  (the max-statistic stays valid but loses power). The three global
  graph metrics, which follow the same coupling, did correlate (|r|
  0.62–0.68, family-wise p ≤ 0.008). The null dataset (equal coupling, no
  correlation): within-DMN g = 0.47 (family-wise p = 0.98), no
  significant test in the run (0 of 214), no NBS component. The
  whole-recording matrices equal the windowed functions over the whole
  stretch (`test_static_estimators`, 1e-10).
- **The OpenNeuro example** (`examples/settings_openneuro.m`). The release
  code runs it end to end. This shows that the code runs on real
  recordings; it does not validate the methods, which the tests, the
  simulations and the comparisons with reference software do.
- **Same as Brainstorm.** `tools/compare_with_brainstorm.m` gives
  Brainstorm's connectivity process (`process_plv1n`, `bst_connectivity`,
  Hilbert transform) and this pipeline's measures the same analytic
  signal: on three recordings of the OpenNeuro example (120 s, 24 regions,
  alpha 8–13 Hz) PLV, ciPLV, wPLI and PLI were equal over the whole
  stretch (largest difference 1e-14) and in 479 windows of 0.5 s (3e-8:
  the windows are stored in single precision). dwPLI has no usable
  Brainstorm counterpart on a continuous recording: Brainstorm's Hilbert
  dwPLI (not offered in its interface) gave 1.2 to 2.0 over the stretch
  and 1 to 14 in windows, above the largest possible value, 1, because
  its sums are averaged before the debiasing. The tool also computes this
  pipeline's dwPLI on Brainstorm's 1 s epochs taken as trials, beside
  Brainstorm's Fourier dwPLI on the same epochs (Vinck et al. 2011).
  Stage 1 passes every measure the right signal (`test_stage1`).
- **Scout functions** (`S.scout_function`, `docs/settings.md`). The five
  functions are checked against their definitions and through stage 1
  (`test_static_stage1`). `'pca'` and `'max'` keep the regions'
  oscillations, but each takes a region's signal from other sources than
  the mean, so a recording's edges can differ from the mean's.
  `'power'` and `'rms'` do not keep the oscillations: their wPLI measures
  the coupling of the regions' power fluctuations within the band (the
  warning says so); PLV and AEC keep part of the mean's pattern through
  the leakage they share.
- **Regularisation and the PCA.** eLORETA's λ of 0.05 (the default) lies
  in a flat range: 0.01 and 0.1 change the matrices little, 0.5
  regularises too much. The mean stays the default scout function, the
  PCA a sensitivity analysis. Each of these choices changes the edges of
  a recording more than its overall connectivity.
- **Caps and subject tables** (`docs/settings.md`: "Caps", "Channels",
  `spectral_profile`; `test_static_statistics`). A cap may be a CSV of
  positions on the ICBM152 head and may have no 10-20 names (e.g. an
  equidistant cap labelled Z1 … RR14): stage 1 builds its leadfield with
  OpenMEEG and checks its sign and localisation at the electrodes nearest
  to the positions of Cz, Fpz, Oz, T7 and T8, and the posterior, frontal,
  frontopolar and temporal channel sets (the IAF, the alpha, muscle and
  eye measures) are matched by position. The old names T3–T6 are
  recognised; without a channel file, positions come from the ASA 10-05
  cap by label. The groups can be taken from the IDs (e.g. their first
  letter) and named in comparisons. A comparison or correlation with too
  few recordings is reported as not testable, in the log before the
  families. Two FieldTrip messages are harmless: "rounding sample index"
  (fractional event latencies in an EEGLAB file) and its adding its own
  copy of a few Brainstorm functions for specparam (none of them on the
  pipeline's path otherwise).
- **To know when reading the outputs**: the band power of a region is not
  comparable between regions: with eLORETA and the mean of the region's
  sources, small medial temporal regions (parahippocampal, entorhinal,
  temporal pole) have the largest power and large frontal ones the
  smallest; compare a region between recordings or groups.
- **Data rank** (`stage1_summary.csv`, `data_rank`):
  the number of independent signals in the channels used, after the
  average reference (as the inverse solutions see them), from the
  eigenvalues of their covariance, by MNE-Python's
  rule for data stored as 32-bit floats (`connectivity.signal_rank`:
  singular values above n × eps(single) times the largest, eigenvalues
  above 5 × 10⁻¹¹ of the largest for 60 channels, 2.4 × 10⁻¹⁰ for 129),
  so that the rounding of 32-bit floats is not counted as signal. Files
  of integers round each value to a step q (16-bit EDF, 24-bit BDF,
  BrainVision INT_16: the step is in the header; a file of integers
  converted to floats without further processing: the values sit on a
  step, which is found), a noise of variance q²/12 in every channel, far
  above that rule for 16-bit files, which fills the dimensions that
  cleaning removed; eigenvalues up to twice that variance are not counted
  either (`get_eeg_data`, `quantisation_step` in `stage1_summary.csv`).
  Eight cleaned recordings of 60 channels (rank 24–44) saved as 16-bit
  EDF: rank 44–59 with MNE's rule alone, the rank of the float file in
  all eight with the step (their smallest eigenvalue 112 to 39,000 times
  the limit); as 24-bit BDF: the rank of the float file with either rule
  (`test_stage1/test_quantisation_step`,
  `test_static_estimators/test_signal_rank_of_integer_files`,
  `test_static_stage1/test_data_rank`). Channels of different steps (an
  auxiliary channel of a wider range labelled as EEG) are counted each
  against its own step (`connectivity.channel_rank`): the covariance is
  whitened by the rounding noise's covariance after the average
  reference, P diag(q²/12) P, and its eigenvalues above 2 are counted (one
  step for all: the rule above exactly). Rank 40 on 64 channels, one of
  them on a 30 times larger step: 40, as many as MATLAB's generalised
  eigenvalues `eig(A, B)` above 2; the largest step for every channel
  counts fewer (`test_static_estimators/test_channel_rank_of_channels_of_different_steps`). The symmetric orthogonalisation
  counts the regions' rank with MNE's rule, at most the data rank; LCMV's
  `lcmv_kappa = 'rank'` is the data rank. A rank below `S.min_channels` gives a
  warning. Reused outputs keep the rank stored with them (before version
  1.4.0, taken before the average reference: one more for a recording
  that was not average-referenced); outputs without one get it added,
  nothing recomputed (`test_static_stage1`). The
  simulated recordings have rank 63 of 64 (average-referenced), in EDF
  files too, and a recording of rank 44 saved as EDF has rank 44 (52 with
  MNE's rule alone).
- **Other head models** (`docs/anatomy.md`). Three heads
  made by `tools/make_anatomy.m` with Brainstorm 3.250107 (with its fix
  952475b) and compared with the shipped head through their leadfields
  (the 343 electrodes of the ASA 10-05 cap, the 68 Desikan-Killiany
  regions; for each region the topography of its sources' summed gain,
  whose overall sign is arbitrary: |r| between heads, and the ratio of
  its norms).
  - **ICBM152 from Brainstorm** (its current template; 9 minutes with the
    leadfield): the cortex, scalp, atlas and cap of the shipped head
    exactly (`test_anatomy`); its skulls have 1922 vertices instead of 642
    and are another segmentation (inner skull 2007 against 2198 cm³, skull
    4.9 against 4.1 mm, scalp 9.8 against 8.9 mm), hence a gain about 9%
    lower (sources: r median 0.999; amplitude ratio 0.91, 5–95% 0.83–1.00).
  - **Colin27_2016** (a Brainstorm template, downloaded; 1.4 minutes): the
    cap moved by 1.3 mm (median; max 6.0) onto its scalp.
  - **CAT12 on Colin27's T1** (`'t1'`: an individual head as made for a
    subject, from the template's own MRI, so that it can be set against
    the Colin27_2016 head; CAT12 12.9; 29 minutes, the caps and leadfield
    5 more): cortex = CAT12's central surface (15,002 vertices), atlases
    from CAT12 (Desikan-Killiany, Destrieux, Schaefer, HCP_MMP1, ...),
    non-linear MNI normalization, BEM of 1922 vertices per surface. Its
    scalp has two bumps on top of the head (57 vertices standing out by
    more than 8 mm, up to 39 mm; none on the other heads: at most 7 mm),
    which `make_anatomy` reports: the four electrodes on them moved by
    12 to 34 mm (FCC3h, FCC4h, FCC2, FCC1); the cap otherwise by 2.0 mm
    (median). The cap goes through the linear part of the MNI
    normalization: through CAT12's non-linear deformation (fitted to the
    brain) the electrodes moved by 3.7 mm (median), nine by more than 10
    mm.

  | Heads | Regions: \|r\| median (min) | Regions with \|r\| < 0.9 | Norm ratio median (range) |
  |---|---|---|---|
  | ICBM152 (Brainstorm) vs shipped | 0.999 (0.926) | 0 of 68 | 0.91 |
  | Colin27_2016 vs shipped | 0.924 | 33 | 0.95 |
  | CAT12 on Colin27 vs shipped | 0.910 | 32 | 0.83 |
  | CAT12 on Colin27 vs Colin27_2016 | 0.969 (0.411) | 22 | 0.87 (0.68–1.14) |
  | CAT12 on Colin27 vs ICBM152 (Brainstorm) | 0.909 | 32 | 0.92 |

  The 60 electrode positions of the OpenNeuro example give the same (0.999,
  0.920, 0.914, 0.967, 0.908). Another template changes the topographies
  of about half of the regions (|r| < 0.9) more than another segmentation
  of the same template does; CAT12 on the same MRI comes closer to that
  template than to the ICBM152, as it should. Edge-level results are
  specific to the head model, and a study should report which one it
  used.

## Statistics of stage 4 and of the PSD analysis

Simulations with the pipeline's own functions (`perm_ancova_maxT`,
`perm_partial_corr_maxT`, `cluster_perm_test`, `family_adjust`) check the
tests of stage 4 and of the PSD analysis (stage 2). The simulations
behind the tables of this section are in
`tools/validation/`, one MATLAB function per table (its README lists them;
the first argument of each is the number of simulations).

- **Calibrated.** Partial correlations with permutations of the score
  residualised on the covariates (Smith's method, Winkler et al. 2014):
  p < 0.05 in 4.5–5.3% of null tests. Max-T over states with missing
  values per state (the permutations restricted to each state's
  recordings by cycle walking, which gives each state uniform
  permutations): family-wise error 5.4%. The cluster mass test over
  neighbouring channels, with FieldTrip's rules: family-wise error 5.1%
  with groups of equal size and spread ("Where the methods come from";
  unequal spread: "Sign flips and permutations under the null"). Group comparisons with balanced or moderately unequal
  groups, with or without covariates: p < 0.05 in 4.7–5.8% of null tests.
- **Guards** (each covered by a test in `tests/`). A measure is never a
  covariate of itself (the IAF with `S.covariates = {'age', 'IAF'}`):
  adjusted for itself it fits perfectly, and its rounding-level residuals
  give a p-value (G 1.92, p 0.044 on identical values; 23% of null tests
  p < 0.05 when the covariate is the outcome); a perfect fit gives NaN. A
  categorical covariate enters as indicators
  (`S.categorical_covariates`): a numeric code of 3 sites entered as one
  straight line gave 45% of null tests p < 0.05 when the middle site
  differed and held most patients, indicators 5%. A covariate fixed at
  one value in a group (a dose of 0 in every control) is left out: with
  it, power fell from 0.84 to 0.20 (d = 1, 15 + 25). The duration beyond
  coverage is an ANCOVA: d 0.79 for a planted 0.80 (power 0.63), where
  residuals fitted without the group give 0.60 (0.54). A split-half r ≤ 0
  is given without the Spearman–Brown correction, which would take it
  below −1 (−3 for r = −0.6). With columns of different N, the maximum is
  taken over |z|, each column's t as z on its own degrees of freedom (as
  PALM), so that columns with fewer recordings do not weigh more, as they
  would with the maximum over |r|. The sample-size check counts only the
  covariates that the test uses.

### Unequal groups

With one group much larger than the other and the smaller group more
variable, the groups are not exchangeable under the null, and permutation
p-values of the raw Welch t or Welch-type G are somewhat too small in
the far tail. The statistic of the data and of
every permutation is therefore turned into z on its own degrees of freedom before
counting, as PALM does (below), which removes the excess. 8 against 30
recordings, the smaller group with 3 times the SD, no difference; 8,000
simulations, 1,999 permutations each, the same datasets for every row;
share of p below each level:

| Test | p < 0.05 | p < 0.01 | p < 0.005 | p < 0.001 |
|---|---|---|---|---|
| Welch t, group labels permuted, z on its df (the pipeline) | 0.041 | 0.0070 | 0.0045 | 0.0006 |
| ANCOVA (Welch-type G, Freedman–Lane, age), z on its df (the pipeline) | 0.044 | 0.0070 | 0.0045 | 0.0008 |
| Welch t, raw | 0.059 | 0.018 | 0.0099 | 0.0026 |
| ANCOVA, raw G | 0.062 | 0.020 | 0.011 | 0.0026 |
| Welch t, sign flips (`S.group_test = 'sign_flip'`), z on its df | 0.048 | 0.013 | 0.0085 | 0.0035 |
| ANCOVA, sign flips, z on its df | 0.048 | 0.014 | 0.0084 | 0.0027 |

(`tools/validation/unequal_groups_table.m` gives the rows with z, with
permutations and with sign flips; the raw rows are alternatives the
pipeline does not use.) The check of sample sizes notes every comparison
whose larger group is at least 3 times the smaller, with the group SDs
in the tables.

### Sign flips and permutations under the null

`S.group_test` sets the null of every group comparison: the feature
families, the PSD clusters and the NBS.

- `'permutation'` (the default): the residuals of the model without the
  group are permuted between the recordings (Freedman–Lane; without
  covariates, the group labels). Exact when the recordings are
  exchangeable: the two groups' values differ at most in their mean,
  whatever their shape, skewed or not. A group more variable than the
  other breaks this. The z of each draw on its own degrees of freedom
  (above) repairs one test, but not quite the maximum over a family, and
  not the NBS, whose components grow from many edges at once.
- `'sign_flip'`: the same residuals times random signs, one per
  recording and draw, the same for every column (PALM's `-ise`,
  independent and symmetric errors; Winkler et al. 2014). Valid when each
  recording's residual is symmetric around zero, whatever its variance: a
  more variable group does no harm, skewed values do. n recordings give
  2^(n − 1) distinct draws (up to their sign); stage 4 warns when these
  are fewer than `S.n_perm` (`run_statistics:sign_flip_draws`).

`perm_ancova_maxT` with sign flips agrees with PALM's `-ise`
(`test_reference_statistics`: G and df equal, p_unc and p_maxT within
Monte Carlo error, with and without a covariate, and for a column with
missing values); the NBS draws its signs the same way
(`compute_NBS_analysis`). Both nulls on the same datasets, no group
difference:

| Test (normal values) | Permutations (default) | Sign flips |
|---|---|---|
| One test, 8 + 30, the 8 with 3 × the SD: p < 0.05, < 0.01, < 0.005, < 0.001 | 0.041, 0.0070, 0.0045, 0.0006 | 0.048, 0.013, 0.0085, 0.0035 |
| The same, age as covariate | 0.044, 0.0070, 0.0045, 0.0008 | 0.048, 0.014, 0.0084, 0.0027 |
| Max-T over 5 columns, 10 + 25, the 10 with 3 × the SD: family-wise error at 0.05 | 0.072 | 0.053 |
| The same, age as covariate | 0.070 | 0.050 |

(8,000 and 2,000 datasets; "Unequal groups" above and "Where the methods
come from" below.)

The PSD cluster test (`cluster_perm_test`, FieldTrip's rules) and the
max-T over the channels, on 54 spatially correlated channels of the
default cap (FieldTrip's neighbours), 4,000 datasets per case, 1,000
draws: family-wise error at 0.05 (95% CI about ± 0.007;
`tools/validation/cluster_test_null.m`; skewed: standardised chi-square
with 4 degrees of freedom, skewness 1.41):

| Case | Clusters: permutations (default) | Clusters: sign flips | Max-T over channels: permutations | Max-T: sign flips |
|---|---|---|---|---|
| 25 + 25, normal | 0.051 | 0.052 | 0.052 | 0.052 |
| 10 + 30, the 10 with 3 × the SD, normal | 0.097 | 0.054 | 0.093 | 0.048 |
| 10 + 30, the 10 with 3 × the SD, age as covariate, normal | 0.089 | 0.051 | 0.092 | 0.045 |
| 25 + 25, skewed | 0.050 | 0.052 | 0.050 | 0.050 |
| 10 + 30, skewed | 0.050 | 0.061 | 0.047 | 0.066 |
| 10 + 30, the 10 with 1.5 × the SD, skewed | 0.065 | 0.077 | 0.086 | 0.079 |
| 10 + 30, the 10 with 3 × the SD, skewed | 0.107 | 0.090 | 0.185 | 0.099 |

Both hold 0.05 with groups of equal spread, normal or skewed, equal in
size or not, except sign flips with skewed values in unequal groups
(0.061 and 0.066). With a smaller group three times as variable,
permutations gave 0.09–0.10 and sign flips about 0.05 with normal
values; with skewed values and unequal spread both exceeded 0.05, the
max-T of permutations most (0.185).

The NBS (`compute_NBS_analysis`: primary threshold 3.1 on z, component
extent, 999 draws; 68 regions, the edges of a recording correlated), 400
datasets per case: share of datasets with a component of p_both ≤ 0.05
(Monte Carlo SE 0.011; `tools/validation/nbs_null.m`):

| Case | Permutations (default) | Sign flips |
|---|---|---|
| 20 + 20, normal | 0.037 | 0.040 |
| 20 + 20, age as covariate, normal | 0.072 | 0.065 |
| 20 + 20, A with 3 × the SD, normal | 0.077 | 0.045 |
| 10 + 30, the 10 with 3 × the SD, normal | 0.185 | 0.033 |
| 10 + 30, the 10 with 3 × the SD, age as covariate, normal | 0.152 | 0.048 |
| 20 + 20, skewed | 0.065 | 0.062 |
| 20 + 20, A with 3 × the SD, skewed | 0.223 | 0.145 |
| 10 + 30, skewed | 0.045 | 0.120 |
| 10 + 30, the 10 with 1.5 × the SD, skewed | 0.085 | 0.182 |
| 10 + 30, the 10 with 3 × the SD, skewed | 0.295 | 0.195 |

The NBS is the most sensitive to a group more variable than the other:
its components grow from many edges at once. Sign flips hold it with
normal values whatever the spread, but with skewed values they reject
too often even when the two groups are equally variable (0.120 for
10 + 30, where permutations give 0.045). With a covariate that differs
between the groups (age, 5 years more in one group, with an effect on
every edge) both were slightly above 0.05 (0.065 and 0.072).

Paired comparisons (`pair_by`; `perm_paired_maxT`): the one-sample t of
each subject's difference, its null from sign flips of the differences,
the same signs for every column. They are exact when a subject's two
recordings are exchangeable under the null (then the difference is
symmetric, whatever the shape of the values), and approximate when the
difference itself is skewed or with covariates. n subjects recorded
twice, 5 columns, no change on average, 4,000 datasets per case, 999
sign flips (with 8 subjects all 2^8 patterns): share with p_unc ≤ 0.05
in one column and family-wise error of p_maxT at 0.05 (95% CI about
± 0.007; `tools/validation/paired_null.m`):

| Case | n = 8 | n = 12 | n = 20 | n = 40 |
|---|---|---|---|---|
| normal: one test; family-wise | 0.045; 0.054 | 0.051; 0.052 | 0.051; 0.048 | 0.051; 0.056 |
| skewed values (each recording a standardised chi-square, 4 df) | 0.054; 0.050 | 0.053; 0.053 | 0.050; 0.055 | 0.046; 0.049 |
| second recording 3 × as variable | 0.050; 0.049 | 0.049; 0.050 | 0.051; 0.054 | 0.051; 0.052 |
| skewed differences (the change a standardised chi-square, mean 0) | 0.067; 0.129 | 0.071; 0.132 | 0.069; 0.112 | 0.068; 0.095 |
| a covariate that changes (its uncentred change; Freedman–Lane) | 0.052; 0.049 | 0.048; 0.047 | 0.054; 0.052 | 0.057; 0.052 |

Skewed values do no harm as long as both recordings come from the same
distribution, nor does a second recording more variable than the first.
A change that is itself skewed (a few subjects changing much, most
little, in the opposite direction) breaks the symmetry the sign flips
rest on: one test rejected at 0.07 and the family's maximum at 0.10–0.13,
decreasing with more subjects. The paired t and its sign-flip p agree
with PALM's one-sample test with `-ise`, PERMUTOOLS' `permuttest` and
FieldTrip's `depsamplesT`, and in the NBS with NBS 1.2's `GLM.exchange`
(`test_reference_statistics`, `test_static_statistics`).

Exchangeability blocks (`S.exchangeability_blocks`; permutations within
each block, a variance group per group × block, PALM's `-eb` and `-vg`):
two sites of 20 recordings, no group difference within either, 5
columns, 2,000 datasets, 999 permutations (95% CI about ± 0.01;
`tools/validation/blocks_null.m`): one test; family-wise error at 0.05:

| Case | Permutations over all recordings (1.4.0) | Site as covariate | Blocks | Blocks and site as covariate |
|---|---|---|---|---|
| 10 + 10 per site; site 2 higher by 1 SD and 2 × as variable | 0.024; 0.037 | 0.035; 0.054 | 0.037; 0.057 | 0.037; 0.053 |
| 15 A + 5 B, then 5 A + 15 B; site 2 higher by 1 SD | 0.267; 0.411 | 0.057; 0.057 | 0.047; 0.052 | 0.056; 0.054 |
| the same, site 2 also 2 × as variable | 0.147; 0.212 | 0.059; 0.053 | 0.049; 0.056 | 0.059; 0.052 |

When the groups are spread unevenly over sites that differ, a
comparison over all recordings tests the sites as much as the groups
(0.41); the site as covariate or the blocks remove it, the blocks
without assuming that the site shifts every value by the same amount,
and with each site's own variance. The blocks' G, df and p agree with
PALM's `-eb` and `-vg` (`test_reference_statistics`).

Real connectivity edges are skewed. In the whole-recording matrices of
real resting-state recordings (two groups, 60 and 78 recordings,
eLORETA, six bands), each edge's values over the recordings of a group
had a median skewness (over the edges) of 1.1 to 1.7 for wPLI and 0.4 to
1.7 for the orthogonalised AEC, by band and group, and the two groups
were about equally variable: the median ratio of their SDs was 0.87 to
1.14, its 10th and 90th percentiles within 0.68 and 1.52. The PSD
measures of the same recordings: absolute (log) power about symmetric
(median skewness −0.10 to 0.08, channels and regions), relative and
periodic power skewed (0.22 to 0.99), the groups again about equally
variable (median SD ratio 0.92 to 1.05). That is the case in which
permutations are exact and sign flips are not, hence the default. Sign
flips are the better choice when one group is clearly more variable and
the values are about symmetric.

### Correlations: the studentised slope

A permutation test of r (or partial r) tests that feature and score are
independent, not that they are uncorrelated (DiCiccio & Romano 2017).
When the spread of the feature changes with the score but r is 0, it
rejects too often. `perm_partial_corr_maxT` therefore tests, in place
of r, the slope of the feature on the score (covariates and intercept in
the model) over its HC3 standard error (MacKinnon & White 1985; Long &
Ervin 2000), then z on N − 2 − q degrees of freedom before p_unc, p_maxT
and the family test. r is still reported, and `t_hc3` beside it.

Its null distribution comes, by default (`S.correlation_test =
'wild_bootstrap'`), from a restricted wild bootstrap (the model without
the score fitted, its residuals multiplied by Rademacher signs, one per
subject and the same in every column, the full model refitted; Davidson
& Flachaire 2008; MacKinnon 2013), which keeps the link between the
score and the spread of the feature. `S.correlation_test = 'permutation'`
takes it from the permutations of a test of r instead (the score, or its
residuals on the covariates added back to their fitted values), each
permutation studentised in the same way; a permutation breaks that link.

Rejection at p < 0.05 under the null (correlation 0), age and sex as
covariates, 499 permutations or draws, 2,000 datasets per row (Monte
Carlo SE 0.005); the last column permutes r itself on the same
datasets:

| n | SD of the feature | studentised slope, permutations | studentised slope, wild bootstrap (default) | r, permutations |
|---|---|---|---|---|
| 20 | 0.2 + 2\|x\| | 0.102 | 0.057 | 0.207 |
| 40 | 0.2 + 2\|x\| | 0.084 | 0.054 | 0.238 |
| 60 | 0.2 + 2\|x\| | 0.078 | 0.055 | 0.215 |
| 120 | 0.2 + 2\|x\| | 0.051 | 0.042 | 0.235 |
| 20 | 1 + 0.5\|x\| | 0.073 | 0.057 | 0.100 |
| 40 | 1 + 0.5\|x\| | 0.065 | 0.059 | 0.120 |
| 60 | 1 + 0.5\|x\| | 0.064 | 0.052 | 0.121 |
| 120 | 1 + 0.5\|x\| | 0.048 | 0.046 | 0.107 |
| 20–120 | constant | 0.045–0.059 | 0.047–0.060 | 0.045–0.055 |

The excess of the permutation test of r does not shrink with n. The studentised
permutation test's does, as the theory says, but below about 100
recordings a strongly heteroscedastic feature still gives 6–10% at 0.05;
the wild bootstrap stays within 0.042–0.060 at every n. With a constant
spread both lose a little power: a slope of 0.4 SD was found in 0.30,
0.60, 0.80 and 0.98 of the datasets at n = 20, 40, 60 and 120 with
permutations, 0.28, 0.58, 0.79 and 0.98 with the wild bootstrap, against
0.34, 0.64, 0.83 and 0.99 for r. Hence the wild bootstrap is the
default: it costs at most 2 points of power, and the permutations' excess
matters at the numbers of recordings usual here. A draw and its opposite
signs give the same |t|, so n recordings give 2^(n − 1) distinct draws
(32 at 6, 2,048 at 12): with very few recordings its p values are coarse,
and stage 4 warns when these draws are fewer than `S.n_perm`
(`run_statistics:wild_bootstrap_draws`); permutations, exact when feature
and score are independent, are then finer. Plot the feature against the
score when a correlation matters. (`tools/validation/correlation_test_table.m`; the permutation
test of r is also in `tools/validation/`.)

Checks (`tests/test_reference_statistics.m`, `tests/test_stage4.m`):
`t_hc3` equals statsmodels' `OLS(...).fit(cov_type='HC3')` t (1e-10;
statsmodels 0.14.5, with and without covariates, Pearson and Spearman);
the permutation statistics, p_unc and p_maxT equal those of the
permutations redone one at a time with the textbook sandwich of the full
model, a column with missing values included; 400 null datasets of 120
recordings with SD 0.2 + 2|x|: within 0.03 of 5%. The wild bootstrap:
its draws, p_unc and p_maxT equal those redone one at a time with the
same signs; its p equals that of wildboottest 0.3.2's `WildboottestHC`
(Python port of fwildclusterboot and Stata's boottest, Roodman et al.
2019; Rademacher, null imposed, type 11) within Monte Carlo error, 20,000
draws each, three columns (with the HC0 statistic, whose p is that of
wildboottest's HC1, and whose t times sqrt((N − k)/(N − 1)) equals its t
to 1e-10); 400 null datasets of 40 recordings, heteroscedastic and not:
within 0.03 of 5%.

### Effect size with covariates

With covariates the group comparison tests the adjusted difference b1,
and `g` is the effect size of that difference: b1 over the pooled within-group
SD of the raw values, times Hedges' exact J on nA + nB − 2 degrees of
freedom, as the What Works Clearinghouse handbook defines the effect size
of an ANCOVA (version 5.0, 2022, appendix E: the covariate-adjusted
difference, the unadjusted SD, Hedges' small-sample factor), with a
bias-corrected and accelerated (BCa) bootstrap CI (2,000 resamples
within each group, the model refitted on each; the acceleration from the
jackknife, each subject left out in turn, within its group:
`bca_interval`, the formulas of MATLAB's `bootci`, Efron 1987; DiCiccio &
Efron 1996; Davison & Hinkley 1997); `g_unadjusted` is the raw g with
its CI. Both are on
the scale of the raw values; over the residual SD instead, g grows
without bound as the covariates explain more of the feature (1.08 for a
difference the covariate mostly explained, in a test). Without
covariates both are Hedges' g. Checks: `g` equals `hedges_g`
times `fitlm`'s b1 over the raw difference of the means (1e-10);
`bca_interval` equals `bootci`'s BCa interval on the same resamples
(1e-12) and, with the groups as strata, uses the exact acceleration of a
difference of means. Simulation (age as covariate, uniform over 30
years, group B 5 years older on average, age raising the feature by
0.05 SD per year, 1,000 datasets, 1,000 resamples each; the target is δ
over the within-group SD of the raw values, 1.09):

| Groups | true δ (target) | adjusted g, mean (SD) | 95% CI covers the target | CI width, mean | raw g, mean |
|---|---|---|---|---|---|
| 20 + 20 | 0.5 (0.459) | 0.464 (0.316) | 0.951 | 1.27 | 0.684 |
| 10 + 30 | 0.8 (0.734) | 0.742 (0.374) | 0.942 | 1.46 | 0.963 |
| 30 + 30 | 0 (0) | 0.006 (0.257) | 0.956 | 0.99 | 0.232 |

The raw g mixes the group difference with the age difference between the
groups; the adjusted g does not. The percentile CI that the pipeline gave
before version 1.4.0 covered 0.932, 0.923 and 0.941 on the same
resamples (`tools/validation/adjusted_g_coverage.m`).

Without covariates, three 95% intervals of Hedges' g on the same
resamples (`tools/validation/g_interval_coverage.m`; 2,000 datasets per
case, 2,000 resamples; Monte Carlo SE of a coverage 0.005); the
noncentral t interval is exact for normal values with equal variances
(`tools/validation/nct_g_interval.m`, a reference only):

| Groups | δ (target) | values | percentile | BCa (the pipeline) | noncentral t | CI width, mean: percentile, BCa, noncentral t |
|---|---|---|---|---|---|---|
| 20 + 20 | 0.5 | normal | 0.928 | 0.950 | 0.947 | 1.29, 1.28, 1.24 |
| 10 + 30 | 0.8 | normal | 0.919 | 0.940 | 0.953 | 1.47, 1.46, 1.46 |
| 30 + 30 | 0 | normal | 0.946 | 0.958 | 0.954 | 1.03, 1.03, 1.00 |
| 10 + 30 | 0.5 (0.382) | normal, the group of 10 twice as variable | 0.903 | 0.934 | 0.849 | 2.02, 2.01, 1.43 |
| 20 + 20 | 0.5 | skewed (χ² with 4 df) | 0.920 | 0.942 | 0.941 | 1.29, 1.28, 1.24 |

The percentile interval covered less than 95% in small or unequal groups
(0.90–0.93); BCa came closest to 95% in every case (0.934–0.958). The
noncentral t interval assumes equal variances: with the smaller group
twice as variable it was too narrow and covered 0.849. It also has no
form with covariates, so the pipeline gives BCa with and without them.

### Multiple testing: the max-statistic family test

A family is one feature family and one comparison or correlation set (for
one band, inverse and measure). Every test of a family runs on the same
permutations (the same seed and subjects; missing values by restricted
permutations), and each test enters as a |z|: a group comparison's Welch
t or G turned into z on its own Welch–Satterthwaite or Aspin–Welch
degrees of freedom, in the data and in every permutation (as PALM), the
t of a partial r into the |z| of the same tail probability on its
degrees of freedom, so that tests of different N weigh the same. The
family's largest |z| is compared with the
largest of each permutation (Westfall & Young 1993): `family_p`, the family
as a whole. `p_maxT_family` is each test's step-down max-T p
(`stepdown_maxT.m`; Westfall & Young 1993; Ge et al. 2003): the strongest
test against the family's maximum in each permutation (its p is
`family_p`), each next one against the maximum over the tests not
stronger than it, the p-values kept in the order of the |z|. It controls
the family-wise error as the single-step test does (each test against the
family's maximum: the pipeline's `p_maxT_family` before 1.5.0, and
PERMUTOOLS' and PALM's correction), with p-values equal or smaller: it is
the closed testing (Marcus et al. 1976) of the max-T tests of every subset
of the family, which `test_reference_statistics` checks by enumerating the
subsets. `p_maxT`, over the states, channels or regions of one feature, is
the step-down over that feature's tests. The families are selected by Benjamini–Hochberg over `family_p`, and a test
of a selected family is significant when `p_bb` = `p_maxT_family` × F / R
≤ alpha (Benjamini & Bogomolov 2014, with family-wise error within the
families). Family and test agree: a selected family has at least one
significant test, and both p-values reach 1 / (n_perm + 1) whatever the
size of the family. `q_fdr` stays in the tables as a description. The
decision inside a family is family-wise: an effect spread thinly over
many tests, none strong, is found less often than with FDR inside the
family (table below). The PSD's cluster tests help only inside a family
that the max-statistic selected (`docs/psd.md`): a thin spread effect
whose strongest test does not select its family is not found by them
either.

A rule built on the tests' own permutation p-values instead (each family
tested by the Simes combination of its p-values, the families selected by
Benjamini–Hochberg, the tests of a selected family judged by their
within-family FDR q times F / R) has a floor at both steps: a family p
and a q of m tests cannot go below m / (n_perm + 1), so a family whose
only signal is one strong test can be selected only when n_perm ≥ m F /
alpha (about 30,000 permutations for families of 100 tests among 15;
millions for an analysis with hundreds of families of hundreds of
tests). The max-statistic test has no such floor.

Checks (`tools/validation/family_maxT_checks.m`, with PERMUTOOLS' folder as
its second argument for the first check):

- **Against PERMUTOOLS** (Crosse et al. 2024, `permuttest2`, Welch t, max
  correction; complete data, no covariates, where both compute the same
  thing on different random permutations): 5 datasets of 2 features × 10
  states, 19,999 permutations: family p 0.2051 / 0.2019, 0.0044 / 0.0045,
  0.1881 / 0.1909, 0.0391 / 0.0397, 0.0001 / 0.0001 (ours / PERMUTOOLS);
  the 20 tests' single-step p-values (PERMUTOOLS' correction) correlate
  r ≥ 0.9999, largest difference 0.008 (Monte Carlo SD of a p of 0.05:
  0.0015 per estimate). The step-down `p_maxT_family` is never above the
  single-step p, and below it for 93 of the 100 tests.
- **Calibration, no effect anywhere** (1000 simulated studies each, 499
  permutations): group comparison of 20 against 30 subjects, the smaller
  group twice as variable, age as covariate, 10% missing values in one
  feature, 2 features × 8 states correlated 0.5: family p ≤ 0.05 in 4.4%
  (≤ 0.01 in 1.0%; Monte Carlo SD 0.7%) with the z of each permutation on
  its own degrees of freedom, as PALM (6.1% and 1.4% with the raw t or
  G); partial correlations (the studentised slope), N 40, two
  scores with 10% missing values, age partialled out: 4.5% (0.9%). The
  whole adjustment (`family_adjust`) over 10 null families of 5 tests, 400
  runs, 199 permutations: a significant test in 6.0% of runs (the
  Simes–FDR rule: 0%, its floor 5 / 200 being above alpha / F = 0.005).
  The family p, and so these shares, are the same with the step-down
  `p_maxT_family` (a null run has a significant test only when a family is
  selected, and the strongest test of a selected family is significant
  with either).
- **Simes–FDR rule against max-statistic**: 15 families of 10 features × 10 states
  (correlated 0.3), 40 + 40 subjects, 9,999 permutations, 20 datasets per
  scenario; share of the planted tests found significant, and datasets
  with at least one false positive anywhere in the run, with the
  single-step `p_maxT_family` (before 1.5.0) and the step-down:

  | Signal (all in one family) | Found, Simes–FDR | Found, single-step | Found, step-down | Runs with a false positive, Simes–FDR | single-step | step-down |
  |---|---|---|---|---|---|---|
  | one strong test, d = 1.5 | 0.00 | 1.00 | 1.00 | 0 / 20 | 1 / 20 | 1 / 20 |
  | 30 tests, d = 0.6 | 0.07 | 0.04 | 0.04 | 0 / 20 | 3 / 20 | 3 / 20 |
  | 30 tests, d = 0.8 | 0.51 | 0.26 | 0.27 | 4 / 20 | 2 / 20 | 2 / 20 |

  The Simes–FDR rule can never find a lone strong test; the max-statistic
  test finds about half as many tests of an effect spread over a third of
  a family, the step-down slightly more than the single-step (0.27 against
  0.26 at d = 0.8), with no more false positives. Neither controls the chance of any false positive in a run:
  Benjamini–Bogomolov controls the error averaged over the selected
  families (a null family selected with the true one brings its
  strongest test along).

### Permutation resolution

A permutation p is at least 1 / (n_perm + 1), and so are `family_p` and
`p_maxT_family`, whatever the size of the family. With F families of
which one has signal, Benjamini–Hochberg selects it when its `family_p` ≤
alpha / F, and its strongest test is then significant: a family is
selected alone when at most alpha (n_perm + 1) / F − 1 permutations reach
its largest statistic. So

    n_perm ≥ F / alpha − 1

at the least, and about 10 F / alpha leaves room (9 permutations); the
strongest test of a family selected alone then has `p_bb` ≥ F / (n_perm +
1). Stage 4 counts its families before any test, at most (the feature
families of the settings times the comparisons and correlation sets with
scores: `run_statistics.m`, `family_units.m`), gives these numbers and
warns when they leave fewer than 9 (`run_statistics:resolution`), so a
run with too few permutations can be stopped before its tests; at its
end it gives the numbers for the families tested. The PSD statistics
count theirs at their start (`resolution_note.m`); the PSD has its own
`S.psd.n_perm`. With 300 families (an analysis of several bands,
measures and comparisons), 10,000 permutations allow none (the family's
largest statistic must beat every permutation) and 50,000 allow 7. A study
with one comparison and a few feature families (10–20 families) is well
served by 10,000 (24–49).

### Where the methods come from

The PSD analysis and the family test are taken from published toolboxes,
called where they fit and adapted where they do not, and checked against
them:

| Step | Source | Here | Check |
|---|---|---|---|
| Welch spectra | MATLAB `pwelch` (Signal Processing Toolbox) | called on each continuous piece (`psd_welch.m`) | one piece gives `pwelch` itself (`test_psd`) |
| specparam (1/f fit, peaks) | Brainstorm's `process_fooof` (FieldTrip's `external/brainstorm`), as `ft_freqanalysis` uses it | called (`psd_specparam.m`) | synthetic spectra (`test_psd`) |
| Channel neighbours | FieldTrip `ft_prepare_neighbours` (triangulation) | called (`psd_adjacency.m`) | |
| Region neighbours | Brainstorm's vertex adjacency of the cortex (`VertConn`, `tess_vertconn`) | read (`psd_adjacency.m`) | the same pairs as the cortex triangles (`test_psd`) |
| Cluster test | FieldTrip `clusterstat` (commit 0beabe6) as `ft_statistics_montecarlo` calls it: `maxsum`, parametric threshold per column, `correcttail = 'prob'` (Maris & Oostenveld 2007) | adapted to take every permutation at once (`cluster_perm_test.m`); FieldTrip's own loop is 3.5 times slower | the same clusters, masses and p as FieldTrip's `clusterstat` on 3 maps × 3,000 permutations (`test_psd`); null below |
| Family max-statistic | PERMUTOOLS `permuttest2` max correction (Crosse et al. 2024; lines 208–221), FieldTrip `correctm = 'max'` (Westfall & Young 1993) | adapted to tests of different N, covariates and missing values on shared permutations (`permu_ttest_permu_corr_BNS.m`) | against `permuttest2` (above) |
| Step-down max-T (`p_maxT`, `p_maxT_family`) | Westfall & Young 1993; Ge et al. 2003 (the step-down maxT procedure) | `stepdown_maxT.m`, on the same permutations | equal to the closed testing of the max-T tests of every subset (Marcus et al. 1976), enumerated; its smallest p equal to the single-step p, which equals PERMUTOOLS' and PALM's (`test_reference_statistics`) |
| t to z before the maximum | PALM `palm_gtoz` (Winkler et al. 2014), as for maxima over contrasts (Alberton et al. 2020) | its formula (`t_to_z.m`) | equal to `palm_gtoz` (`test_reference_statistics`) |
| Group test statistic and its df, z per permutation | PALM's v statistic with variance groups (`fastv`, `-vg`, `-twotail`; Winkler et al. 2014) | adapted (`welch_G.m`, `perm_ancova_maxT.m`): the same statistic, df and z, on the pipeline's shared permutations | against PALM itself (below) |
| Benjamini–Hochberg | Benjamini & Hochberg 1995; MATLAB `mafdr(p, 'BHFDR', true)` | `fdr_bh.m` | equal to `mafdr` (`test_static_decisions`) |
| Selection over families | Benjamini & Bogomolov 2014 | `family_adjust.m` | by hand (`test_stage4`, `test_static_decisions`); null runs above |
| Scalp maps | FieldTrip `ft_prepare_layout`, `ft_plot_topo` | called (`psd_figures.m`) | |

The cluster test with FieldTrip's rules (cluster masses are sums of z),
under the null (spatially correlated channels on 54 positions of the
default cap, FieldTrip's neighbours, 25 + 25 recordings, 1,000
permutations, 4,000 datasets): a cluster with p ≤ 0.05 in 5.1% of the
datasets (95% CI 4.4–5.8%): calibrated (`tools/validation/cluster_test_null.m`,
which also runs unequal groups, skewed values and sign flips: "Sign flips
and permutations under the null").

The other statistics of the pipeline (stage 4, the state checks) are
checked against verified implementations in
`tests/test_reference_statistics.m`:

| Method | Reference | Result |
|---|---|---|
| Welch t (`perm_ancova_maxT`, no covariates) | MATLAB `ttest2`, Vartype unequal | equal (1e-10) |
| Its permutation p, uncorrected and max-T | PERMUTOOLS `permuttest2` (Welch t, max correction), 20,000 permutations each | within 0.02 (Monte Carlo) |
| Welch t and Welch-type G with a covariate, their degrees of freedom, Freedman–Lane permutation p (`perm_ancova_maxT`, `welch_G`) | PALM (commit 7c00e18): v statistic, groups as variance groups, `-twotail`, `-savedof`, 10,000 permutations; a column with missing values against PALM on its subjects | G and df equal (PALM writes 4 decimals); p_unc and p_maxT within 4.5 Monte Carlo SD |
| Sign flips (`S.group_test = 'sign_flip'`): p_unc and p_maxT of `perm_ancova_maxT`, without and with a covariate, a column with missing values | PALM (commit 7c00e18) with `-ise` (independent and symmetric errors), the options above | G and df equal; p within 4.5 Monte Carlo SD |
| `t_to_z` | PALM `palm_gtoz` | equal (1e-10) |
| Paired t (`perm_paired_maxT`, no covariates) | MATLAB `ttest`; PERMUTOOLS `permuttest` (paired); FieldTrip `ft_statfun_depsamplesT` | equal (1e-10); p within Monte Carlo error of `permuttest` |
| Its sign-flip p when every pattern is drawn (2^n − 1 ≤ draws) | all 2^n sign patterns counted by brute force | equal |
| Paired t with covariates (a constant one centred, a changing one as its uncentred change), its Freedman–Lane sign-flip p | PALM with `-ise`, the intercept contrast and the covariates as nuisance (random and exhaustive draws); MATLAB `fitlm` | t equal (`fitlm`, 1e-9; PALM's 4 decimals); p within 4.5 Monte Carlo SD |
| g_av of a paired comparison | PERMUTOOLS `booteffectsize` (paired, Cohen, bias-corrected) | equal (1e-12) |
| Exchangeability blocks and variance groups (`perm_ancova_maxT` with `blocks`, `welch_G` with labelled groups): G, df, p_unc, p_maxT, permutations and sign flips, with and without a covariate | PALM with `-eb` (within-block permutations) and `-vg` (a variance group per group × block) | G and df equal; p within 4.5 Monte Carlo SD; without blocks identical to 1.4.0 |
| Paired NBS (`compute_NBS_analysis` with `pair_by`) | NBS 1.2 `NBSglm`, a dummy per subject, `GLM.exchange` = the subject (`test_static_statistics`) | edge t equal (1e-9); the same component; its p within Monte Carlo error (with a change and without) |
| ANCOVA group difference (with covariates, a missing value) | MATLAB `fitlm` | equal (1e-10) |
| Partial r, Pearson and Spearman (`perm_partial_corr_maxT`) | MATLAB `corr`, `partialcorr`; PERMUTOOLS `permucorr` (no covariates) | equal (1e-12); Spearman ranks the covariates too, as `partialcorr` |
| Its statistic, the slope over its HC3 standard error (`t_hc3`) | statsmodels 0.14.5 `OLS(...).fit(cov_type='HC3')` | equal (1e-10) |
| Its permutation statistics, p_unc and p_maxT | the permutations redone one at a time, the textbook HC3 sandwich of the full model | equal |
| Adjusted g (`perm_ancova_maxT` with covariates) | MATLAB `fitlm`'s coefficient and `hedges_g` | equal (1e-10) |
| Wild bootstrap p of the correlation (`S.correlation_test = 'wild_bootstrap'`) | wildboottest 0.3.2 `WildboottestHC` (Rademacher, null imposed, type 11), 20,000 draws; the draws redone one at a time | within Monte Carlo error; equal |
| Hedges' g (`hedges_g`) | PERMUTOOLS `booteffectsize` (Cohen, pooled SD, bias-corrected) | equal (1e-12); with the exact small-sample correction |
| Duration rank test, Cliff's δ, Hodges–Lehmann shift (`duration_rank_summary`, one stratum) | MATLAB `ranksum` (exact), `booteffectsize` 'cliff', the median of the pairwise differences | within 0.02; equal; equal |
| Adjusted Rand index (`k_stability`, the choice of the number of states) | `rand_index(..., 'adjusted')` (C. McComb; ClusteringPD) | equal (1e-12) |
| State features: coverage, occurrence, mean duration, GEV (correlation geometry), transition probabilities, mean GFP (`extract_microstates`: every segment; `extract_microfeatures`: complete segments) | Poulsen's `MicroStats` (Microstate EEGlab toolbox, MST1.0, commit a46ddd9), on the whole recording or without its first and last segment | equal (1e-12; GFP: ours normalised by N, Lehmann's GFP, `MicroStats` by N − 1) (`test_reference_states`) |
| Explained variance in the modkmeans geometry (uncentred cosine, energy weights) | the R2 of Poulsen's `modkmeans` for its own maps and labels | equal (1e-9) |
| Smoothing (`MicroSmoothConn`) | Poulsen's `MicroSmooth` 'reject segments' | equal where its rule is unambiguous (two states, each short segment between long ones or at an edge); elsewhere it departs on purpose (order-independent) |
| Phase-randomised surrogate (`phase_randomise`: the state null test, `surrogate_variability`) | ROInets' `generate_phase_surrogates` with `preserve_correlation` (OHBA MEG-ROI-nets, as used in var-EEG-FC; Allouch et al. 2023) | equal (1e-12) for the same random numbers, odd and even length |

Like PALM, `perm_ancova_maxT` turns the statistic of the data and of
every permutation into z on its own degrees of freedom before counting,
rather than counting the raw t or G. Under the null with
unequal groups (10 against 25 recordings, the smaller group 3 times the
SD, 5 columns, 2 with missing values, 2,000 datasets, 499 permutations):

| | Family-wise error (p_maxT ≤ 0.05) | p_unc < 0.05, per column |
|---|---|---|
| raw t, no covariates | 0.114 (95% CI 0.100–0.128) | 0.054–0.069 |
| z, no covariates (the pipeline) | 0.072 (0.061–0.084) | 0.042–0.050 |
| raw G, age as covariate | 0.115 (0.101–0.129) | 0.059–0.071 |
| z, age as covariate (the pipeline) | 0.070 (0.059–0.081) | 0.045–0.054 |
| z, no covariates, sign flips (`S.group_test = 'sign_flip'`) | 0.053 (0.044–0.064) | 0.045–0.053 |
| z, age as covariate, sign flips | 0.050 (0.041–0.060) | 0.041–0.052 |

Each column's p holds its level; with permutations the family-wise error
of the max-statistic, on which `p_maxT`, `family_p` and the selection of
families rest, does not quite (0.07); sign flips hold it, for values
symmetric around their group's mean ("Sign flips and permutations under
the null"). One permutation of the subjects
is shared by every column, so the permuted columns keep the pooled
covariance of the two groups, not the covariance the smaller, more
variable group gives the real statistics: when the groups differ in
both variance and the correlation of their columns, the max-statistic
can be liberal, and more so in larger families (not simulated here).
On the same data PALM and the pipeline agree: G and df equal, p_maxT of
the strongest column 0.040 and 0.042 (20,000 permutations each). Scripts:
`tools/validation/palm_comparison.m` (PALM's folder as its second
argument) and `tools/validation/maxT_unequal_groups_null.m` (the rows
with z, both nulls; the raw rows are alternatives the pipeline does not
use).

### Sequence features

`sequence_measures.m` computes the sequence features of the states
(`S.sequence_features`, `docs/settings.md`) as defined by von Wegner et
al. 2017, 2018, 2025, and as an unpublished Python implementation of these
definitions computes them (the Python reference below). `tests/test_sequence_features.m` compares it on seven
synthetic sequences of known structure (first order with 3 and 5 states,
second-order switches, an irreversible cycle, two halves with other
transitions, pieces with a cut, long runs) with values written by the
reference packages (`tests/data/sequence_reference.json`):

| Measure | Reference | Result |
|---|---|---|
| G of the first-order Markov, detailed balance and conditional homogeneity tests; return enrichment, entropy rate, coverage entropy, dwell CoV | the Python reference | equal (1e-10; 1e-12) |
| The same three G (through their p with the nominal df) | von Wegner's eeg_microstates (commit 0cca43f: `testMarkov1`, `symmetryTest`, `conditionalHomogeneityTest`) and mstsa (commit 4b45c7a: `test_markov1`, `test_symmetry`, `test_cond_homogeneity`) | equal (1e-8, relative); the symmetry where every pair goes both ways (theirs leave out a one-way pair) |
| Syntax test: G of the words of 3 switches; z against 200 first-order surrogates | the Python reference's syntax test | G equal (1e-10); z within Monte Carlo error |

Under the null, on 150 first-order sequences of 600 switches (3 states,
100 surrogates each), the syntax z had mean 0.03 and SD 1.06, with p ≤ 0.05
in 4.7% and p ≤ 0.01 in 1.3%.

Three changes from the references, made after simulating their effect
sizes under the null (reversible first-order chains of 990 windows,
3 states, 400 per switching rate):

- **Detailed balance (`Irreversibility`).** Its degrees of freedom are the
  cycles of the pairs of states seen: pairs − states + connected parts,
  (K − 1)(K − 2)/2 with every pair. This is the df of the likelihood-ratio
  test of reversibility of a Markov chain (Billingsley 1961): a sequence
  enters each state as often as it leaves it, so the differences
  i→j − j→i balance at every state and only the cycles are free. The
  references count every pair, K(K − 1)/2, the symmetry of a table of
  independent pairs. On 1,000 reversible chains per setting (3–5 states,
  300–2,000 windows, one or four pieces), their df gave a mean G of 1.0,
  3.1 and 6.2 for 3, 4 and 5 states (the cycles: 1, 3, 6), rejected 0.3–1.0%
  at 0.05, and biased the effect size by about −(K − 1)/(2n), correlated
  with 1/switches (r −0.14 to −0.37). With the cycles: 3.5–6.7%, no bias, no
  correlation.
- **Memory and NonStationarity.** Their effect sizes subtract G's mean in
  first-order Markov surrogates with the recording's transitions (G0), not
  df: with few switches the chi-square approximation fails. With df, the
  homogeneity test gave +0.0012, +0.0030 and +0.0040 (0.8 SD) with about
  400–500, 150 and 70 switches, and rejected 8.3%, 13.3% and 14.7%; with G0,
  0.0001, −0.0004 and 0.0005, rejecting 4.3–5.0%. Memory moved from
  +0.0029 to 0.0005 with 70 switches; every test rejected 3.7–6.8%.
  `test_null_effect_sizes` repeats a smaller version.
- **Random numbers.** The surrogates are MATLAB's, seeded from `S.seed`
  and the recording's ID.

Then four corrections for the number of switches and runs, which the
references do not make. On first-order chains of 990 windows with equal
transitions (200 per setting, 100 surrogates each; a mean run of 1.6 or 14
windows, or runs of at least 6 windows as the smoothing leaves), the
plug-in estimates fell with fewer switches:

| States, shortest run, switches | `SwitchEntropy` plug-in → corrected (true) | `ReturnEnrichment` plug-in → corrected (true 0) | `DwellCoVRatio` plug-in → corrected (true 1) | `CoverageEntropy` (true 1) |
|---|---|---|---|---|
| 3, 1, 620 | 0.997 → 1.000 (1) | −0.002 → +0.001 | 0.995 → 0.999 | 0.999 |
| 3, 1, 70 | 0.968 → 1.000 (1) | −0.019 → +0.009 | 0.963 → 1.002 | 0.984 |
| 3, 6, 123 | 0.980 → 0.998 (1) | −0.023 → −0.008 | 0.987 → 1.009 | 0.997 |
| 3, 6, 70 | 0.964 → 0.996 (1) | −0.020 → +0.006 | 0.950 → 0.988 | 0.990 |
| 5, 1, 618 | 1.982 → 2.000 (2) | −0.007 → +0.003 | 0.993 → 1.001 | 0.998 |
| 5, 1, 71 | 1.834 → 2.002 (2) | −0.094 → −0.022 | 0.945 → 1.005 | 0.974 |
| 5, 6, 123 | 1.911 → 2.003 (2) | −0.052 → −0.005 | 0.966 → 1.002 | 0.994 |
| 5, 6, 70 | 1.828 → 1.995 (2) | −0.101 → −0.025 | 0.933 → 0.993 | 0.983 |

- **Entropy and returns.** Each is corrected by the parametric bootstrap
  (Efron & Tibshirani 1994): the plug-in value minus its mean in the
  first-order surrogates (the chain fitted to the recording), plus that
  chain's own value (its entropy rate; 0 returns). The SDs of the
  corrected values across the 200 chains were 0.003–0.07 bits and
  0.05–0.33.
- **Dwell ratio.** The reference is a memoryless (geometric) dwell above
  the shortest run the labels can have, f windows: SD sqrt((m − f)(m − f + 1))
  for a mean m. For smoothed labels f is the smoothing's `minTime` + 1,
  since runs of up to `minTime` windows are absorbed; on memoryless
  dwells above 6 windows (mean runs of 8, 14 and 20 windows) the reference
  from 1 gave ratios of 0.34, 0.64 and 0.74, the reference from 6 gave
  0.99–1.00. The ratio is
  then corrected as above, with as many memoryless runs as the state has
  (SD 0.04–0.09).
- **NonStationarity of smoothed labels.** Not computed: the first-order
  surrogates have runs of one window, which the smoothed labels cannot
  have, so the surrogates' G is no null for them (on stationary sequences
  with runs of at least 6 windows the effect size was −0.011 to −0.005 and
  moved with the mean run). For raw labels it is computed but not tested,
  for the same reason in a weaker form: the runs of overlapping windows
  are not geometric (one-window runs are rare), so the first-order
  surrogates do not centre it, and its excess follows the regularity of
  the dwell times (`DwellCoVRatio`).
- **No test without degrees of freedom.** `Irreversibility` is NaN when
  the pairs of states seen form no cycle, and `Memory` when no state is
  entered from two states and left to two (both always with 2 states),
  rather than a chi-square p for a G with no freedom.

`CoverageEntropy` is not corrected: its bias, at most 0.016 with 3 states
and 0.026 with 5 at 70 switches, is small beside its usual spread across
recordings, and in real recordings it can follow the number of switches
for a reason of its own: recordings that switch more cover their states
more evenly. `test_bias_corrections` and `test_smoothed_labels_floor` repeat
smaller versions, `test_degenerate_sequences` the cases without degrees of
freedom.
