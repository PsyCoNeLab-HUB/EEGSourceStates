# Static-only mode


## Static-only mode (`S.dynamic = false`)

For group differences in static connectivity (inverse solution, one
connectivity matrix per recording, measure and band: the mean of short
windows, the default, or the whole recording; the edges with the
network-based statistic, graph metrics) without states:

```matlab
S = pipeline_settings();  S.dynamic = false;     % in a settings function, with the study's fields
S.conn = {'wpli', 'aec_orth'};                   % for example: every measure of S.conn is analysed
S = setup_toolboxes(S);
run_all(S);            % stage 1: one matrix per recording, measure and band
run_statistics(S);     % the static analyses, in results/Statistics/<S.run_name, or main>/
% or all at once: run_full_pipeline(S) (stage 1, the PSD analysis, the statistics; stage 3 skipped: S.dynamic = false)
```

- **Stage 1** writes no `cmats_*.mat` (the windows are not saved). For
  each recording, inverse method and band, `static_cmats_*.mat` holds
  `static_full_cmats` (measures × regions × regions over the whole
  recording, `static_connectivity.m`; the same values as the whole
  recording of a run with windows), `static_power` (band power of each
  region: the mean squared envelope |z|², twice the band-passed variance)
  and the same on the odd and on the even blocks of
  `S.reliability_block` seconds (`static_halves`, `static_power_halves`;
  `split_halves.m`). With the window mean (`S.static_matrices` with
  `'window_mean'`, below) stage 1 also
  computes the windows, saves their mean as `static_cmats` and the mean
  of the windows inside each half as `static_halves_window`
  (`window_mean_halves.m`): each measure in blocks of
  max(`S.reliability_block`, 3 × its window), saved as
  `static_halves_block`. A window then lies wholly
  inside one block, so no window is in both halves, and about 2/3 of the
  windows are used: AEC's 6 s windows in 18 s blocks, dwPLI's windows
  of 60 cycles in blocks of three (18 s in alpha 7–13 Hz), the phase
  measures' short windows in 10 s
  blocks. With 10 s blocks for every measure, AEC would keep under
  a quarter of its windows in each half and dwPLI none. With
  `S.static_matrices = {'full'}` (the default) it computes no windows and
  `static_cmats` is empty. Stage 3 refuses to run.
- **Statistics** (`run_statistics` → `static_analysis.m`), for every
  band, inverse method and measure of `S.static_measures` (every measure
  of `S.conn` by default):
  - the feature families of `S.static_families`, each tested between the
    groups (Welch t, or ANCOVA with the Welch-type G and Freedman–Lane
    permutations, `S.covariates`; or sign flips, `S.group_test`) and against clinical scores
    (`S.correlations`): `global` (`Strength`, the mean node strength;
    `ClustCoeff`, the mean weighted clustering coefficient; `CPL`, the
    characteristic path length with lengths 1/weight; BCT's definitions on
    the positive part of a signed measure such as AEC,
    `gt_window_metrics.m`; dwPLI, centred on 0 without coupling: `Strength`
    only, from its signed weights, BCT's `strengths_und_sign`, since its
    positive part is biased upwards by the noise),
    `networks` (mean connectivity inside each network and between each
    pair of networks of `S.network_table`: Yeo-7 for DK-68), `regions`
    (node strength of every region; dwPLI: of its signed weights), `power`
    (log10 band power over all regions and each network; it does not
    depend on the measure, so it is tested once per band and inverse
    method, in the folder of the first measure). Each group comparison
    gives both groups' means and SDs (`mean_A`, `sd_A`, `mean_B`, `sd_B`,
    raw values on the subjects of the test), the difference (adjusted with
    covariates), and its effect size `g` with a bootstrap CI: Hedges' g,
    or with covariates the adjusted difference over the pooled SD of the
    raw values (Hedges' J); `g_unadjusted`, the raw values' g, with its CI. A recording
    for which a measure could not be computed (NaN matrix, `measures_nan`
    of `stage1_summary.csv`) has missing connectivity features and is
    left out of the NBS, with a warning naming it. Each measure keeps its own
    recordings: a recording with fewer windows of `S.state_conn` than
    states, or for which `S.state_conn` could not be computed, is left
    out of the states but not of the static analyses. `S.static_families = {}`
    tests the edges only (NBS, enrichment, edge tables) and their
    reliability, with a warning;
  - the edges (`compute_NBS_analysis.m`): the network-based statistic of
    every comparison (NBS 1.2's `NBSstats` on the Welch-type G of every
    edge as z on its own degrees of freedom, as PALM, with Freedman–Lane
    permutations (or sign flips, `S.group_test`), primary threshold `S.nbs.thresh` on z, both
    directions; p = (1 + b)/(1 + permutations), and `p_both` = 2p, the one
    to compare with alpha), where the edge differences concentrate
    (network enrichment against random and rotated (spin) network labels,
    `S.enrichment`), every edge's group means, difference, G and z, and
    figures of the edge statistics and of each component with `p_both` <
    alpha (connectogram and brain view, with a legend: each network's
    colour and name, the edges' signs, the key of the region labels);
  - the split-half reliability of every feature and of the edges
    (`static_reliability.m`, `S.reliability`): r and Spearman–Brown r of
    the odd and even blocks across recordings (r ≤ 0 left unchanged), and the share of
    recordings identified from their other half; a group difference in a
    feature with r_SB below about 0.5 is attenuated. It is computed only
    when at least max(3, half of the recordings) have both halves (NaN
    otherwise, with the count in `note` and a warning). The log gives the
    block length, how many recordings have both halves and why the others
    have none (a half too short, the measure not computed, outputs
    without halves). The halves are interleaved
    blocks of one session: within-session consistency, an upper bound of
    test-retest reliability, with the groups pooled. They share no samples
    but are not wholly independent: both are cut from signals band-passed
    over the whole piece (and, for the window mean, the leakage correction
    of `aec_orth` and the symmetric orthogonalisation is fitted on the
    whole recording; the whole-recording halves fit it on each half), so
    the reliability is a little inflated, most in the low bands
    (`split_halves.m`);
  - the group mean matrices, the spectral profile (`S.spectral_profile`)
    and, with individual bands, the IAF, as in a full run.

  A step that fails (a family, the features, the reliability, the NBS, a
  figure) does not stop the others: it is named on the console and in
  `Statistical analysis/failures.csv` (a family also in the column
  `status` of `summary.csv`), and the run ends "Done with errors"; when
  only figures failed, it ends "every result written, but N figure
  step(s) failed" (`S.stop_on_error = true` stops at the first one
  instead). The adjustment over families covers the families that ran.

  Multiple testing as in a full run: each family (one band × inverse
  method × measure × feature family × comparison or correlation set)
  tested as a whole by its largest statistic (max-statistic permutation
  test), families selected by Benjamini–Hochberg over all the families of
  the run, every band included (`families.csv`), and a test of a selected
  family significant when its family-wise p × F / R ≤ alpha
  (Benjamini–Bogomolov). The NBS p of a component is
  corrected over the edges by its permutation test (largest component),
  not over measures and bands.
- **Toolboxes**: FieldTrip and Brainstorm (restingIAF for individual bands
  or the spectral profile): not modkmeans, CVIK or BCT.
- **Settings** of the windows (when the window mean is not asked for:
  the default, `S.static_matrices = {'full'}`) and the states (`window_cycles`, `aec_window`, `state_conn`, the stage 3
  fields, `label_sets`,
  `state_free`, `window_measures`, `surrogate_variability`, `sequence_features`,
  `duration_checks`, `network_tests`) are not used, and a warning
  (`check_settings:not_used`) names those set to other values than their
  defaults; `filter_transition = 'window'` still chooses each band's filter from its window length
  (`'brainstorm'`: sharp bands, long filters, whose transients are trimmed
  with `edge_trim`). Settings not given keep the values of this
  `pipeline_settings.m`. EEGSourceFC's template (the static-only
  defaults) differs in `save_scouts = false`, the four feature families,
  `filter_transition = 'brainstorm'` and `min_segment = 6` (s), against
  `'window'` and 4 s here: set them for the same results as EEGSourceFC
  (`run_static_demo.m` does).
- **Source leakage.** After the inverse solution neighbouring regions
  share signal, so a coupling difference in one network spreads to the
  regions around it. In the ground-truth test (`test_static_ground_truth`),
  a stronger coupling planted within the default mode network made most
  network blocks differ too, salience–DMN more than DMN itself, and the
  NBS component spanned several networks: read network and edge results
  as "around these regions", and prefer measures that ignore zero-lag
  coupling (wPLI, orthogonalised AEC) to PLV or AEC.
- **EEGSourceFC** (<https://github.com/PsyCoNeLab-HUB/EEGSourceFC>) is
  this mode as a separate pipeline:
  its stage 1, static analyses and shared files are copies of these,
  with a template set up
  for static analyses (six bands with the individual-band option, wPLI and
  orthogonalised AEC, the four families).

## Whole recording or windows (`S.static_matrices`)

Each measure can be estimated in two ways:

- `'full'` (the default, `S.static_matrices = {'full'}` or `{}`, in both
  modes): over all the samples of the recording at once (below).
- `'window_mean'`: in windows, then averaged. Phase measures
  (PLV, wPLI, PLI, ciPLV): windows of `S.window_cycles` cycles of
  the band centre (6: 0.6 s in alpha) or of `S.window_length` seconds in
  every band, overlapping by `S.window_overlap` (0.5); AEC: windows of
  `S.aec_window` seconds (6) every `S.aec_step` seconds (0.5), as
  O'Neill et al. (2017); dwPLI: windows of 60 cycles of the band centre
  every 30 cycles, each cut into 10 epochs of 6 cycles, the trials of its
  debiased estimate (`docs/settings.md`, `conn`).
- `'full'` in detail: over all the samples of the recording at once
  (`static_connectivity.m`), as Brainstorm (time resolution "none"),
  FieldTrip and MNE estimate static connectivity of continuous data.
  The windows do not enter it: `S.window_overlap`, `S.aec_window`,
  `S.aec_step` and `S.measure_windows` leave the `'full'` matrices of
  PLV, wPLI, PLI, ciPLV, AEC and AEC-orth unchanged (wPLI, ciPLV and
  AEC-orth bit-identical in a test). Two settings do change them: with `S.filter_transition =
  'window'` (the default with states) the band-pass filter's transition
  follows `S.window_cycles` or `S.window_length`; and the `'full'`
  dwPLI is estimated over epochs of `S.dwpli_epoch_cycles` cycles, its
  trials.
- Both: `{'full', 'window_mean'}`; each is analysed and reported on its
  own (`features_full.csv`, `features_window_mean.csv`,
  `static_reliability.csv`, `static_reliability_window_mean.csv`, NBS
  folders per matrix).

**Which matrix for phase measures.** For wPLI, ciPLV, PLV and PLI the
whole recording (`'full'`) is the default and is recommended. The mean of
short windows is biased upwards (in a
window of 0.6 s even independent signals give a clearly positive wPLI)
and follows band power more than coupling (below, "What to expect"), so
it can be several times the whole-recording value and rank the
recordings differently. On real resting-state recordings of two
studies, the window mean of alpha wPLI (median 0.55, against 0.49 expected
without coupling, below) followed log alpha power across recordings
(Spearman ρ 0.67 and 0.71) more than the whole-recording wPLI did (0.48
and 0.47), and a group difference in its window mean (g −0.32 in both)
shrank in the whole-recording value (g −0.13 and −0.03), the
groups also differing in alpha power. The window mean (made of the
windows the states use) is kept as an option,
`S.static_matrices = {'window_mean'}` or `{'full', 'window_mean'}`;
stage 4 warns once per run
when it analyses the window mean of a phase measure
(`run_statistics:window_mean`, kept in `analysis_log.txt`). With it, give band power (stage 2, `docs/psd.md`) as a
covariate. AEC (6 s windows) and dwPLI (debiased, windows of 60 cycles) are not
part of the warning.

**Size of the bias.** A window of T seconds of a band B Hz wide holds
about T·B independent phase differences, and without coupling the phase
measures of N independent phase differences are of the order of 1/√N
(PLV: E[PLV²] = 1/N; the sample-size bias of Vinck et al. 2011), so the
bias of the window mean falls about as 1/√(T·B): 6 cycles of alpha 7–13
Hz (0.6 s, T·B = 3.6) gave about 0.5 without coupling, a band of 4 Hz in
the same window (T·B = 2.4) more, 2 s windows (T·B = 12) or 6 s (36)
much less, the whole recording (minutes) almost none. A narrow band in a
short window is the worst case. With bands anchored on the IAF
(`S.individual_bands`) the windows and the filter of every recording are
those of the band at IAF 10 Hz (windows following each recording's band
centre would be shorter at a higher IAF, and the bias would rise with
it), so the bias does not change with the IAF in a band of constant
width (theta and alpha, both edges anchored). A band with one fixed edge
changes width with the IAF (delta, 1 Hz to IAF − 6; beta1, IAF + 2 to
20 Hz), and its window mean's bias with it (T·B 2.4 in delta at IAF 8
against 7.2 at IAF 10): for those bands use the whole-recording
matrices or fixed bands (the statistics warn).

**Expected values without coupling, per band.** Independent 1/f signals
(16 regions, 250 Hz, 300 s, four repetitions), through the pipeline's own
band-pass filter and connectivity code with the defaults of a static-only
run (windows of 6 cycles of the band centre, half overlapping; Brainstorm's
filter): the mean over the 120 pairs of the window mean, and of the
whole-recording value (`'full'`). Standard errors are below 0.0015. With
the `'window'` filter transition (the default of a run with states) every
value is within 0.02 of these.

| Band (Hz) | Window (s) | T·B | PLV | ciPLV | wPLI | PLI | Whole recording, 300 s: PLV / ciPLV / wPLI / PLI |
|---|---|---|---|---|---|---|---|
| delta 1–4 | 2.4 | 7.2 | 0.29 | 0.19 | 0.39 | 0.24 | 0.028 / 0.018 / 0.039 / 0.023 |
| theta 4–7 | 1.09 | 3.3 | 0.40 | 0.27 | 0.51 | 0.34 | 0.025 / 0.016 / 0.036 / 0.021 |
| alpha 7–13 | 0.6 | 3.6 | 0.38 | 0.26 | 0.49 | 0.32 | 0.018 / 0.011 / 0.025 / 0.015 |
| beta1 13–20 | 0.36 | 2.5 | 0.45 | 0.31 | 0.56 | 0.38 | 0.017 / 0.010 / 0.023 / 0.014 |
| beta2 20–30 | 0.24 | 2.4 | 0.47 | 0.33 | 0.58 | 0.40 | 0.014 / 0.009 / 0.019 / 0.012 |
| gamma 30–45 | 0.16 | 2.4 | 0.48 | 0.33 | 0.58 | 0.40 | 0.012 / 0.008 / 0.017 / 0.010 |

These are the values the window mean takes when no two regions are
coupled: real coupling adds to them, and they change with anything that
changes the effective width of the band. In delta the 1/f slope gathers
the power near the lower edge, so the band acts narrower than its 3 Hz
(wPLI 0.39, where its T·B of 7.2 alone would give about 0.35); a sharp rhythm (an alpha
peak) does the same, so a group with a stronger or sharper rhythm can
have a higher window mean without more coupling. The window values do
not depend on the duration of the recording; the whole-recording values
fall about as 1/√duration (a 5-minute recording keeps a few hundredths).

**Reliability is not validity.** A stable bias is reliable too: the
window mean of a phase measure follows band power, which is stable within
a recording, so its split-half reliability can be high without coupling,
and a high reliability does not show that a matrix measures coupling or
choose between matrices. The groups are pooled in the split-half r, so a
group difference raises it: `r_within_groups` (`static_reliability.csv`)
is r with each group's mean removed from both halves.

**Windows of one measure** (`S.measure_windows`). A
measure can have windows of its own instead of the common ones: a field
named after the measure holds its settings (phase measures:
`window_cycles`, `window_length`, `window_overlap`; AEC: `aec_window`,
`aec_step`), e.g.

```matlab
S.measure_windows = struct('wpli', struct('window_length', 2), ...         % wPLI in 2 s windows, 50% overlap
                           'aec_orth', struct('aec_window', 10, 'aec_step', 1));   % AEC in 10 s windows every 1 s
```

The other measures keep the common windows (PLV and wPLI are computed in
one pass only when their windows are the same). `window_cycles` given
alone means cycles even when `S.window_length` is set. With the states
the clustered measure's windows are its own too (stage 3 reads each
measure's windows, `info.windows`). The band-pass filter's `'window'`
rule (`S.filter_transition`) keeps the common windows. Several window
settings for the same measure are separate runs, each with its own
`S.results` (stage 1 is computed again for each).

What to expect. The window mean of a phase measure carries the bias of
a short estimate: without any coupling, wPLI of 0.6 s windows of
alpha-band noise is about 0.5, whereas over minutes it is near 0. That
bias is larger where the rhythm is stronger, so it follows band power.
Longer windows (`S.window_length = 2`: 2 s, or more) reduce the bias;
dwPLI has none (its expectation without coupling is 0 in every window,
so its window mean is near 0 too: simulated alpha noise, 20 s windows,
mean over pairs and windows below 0.02). The window
mean does capture a coupling whose lead and lag change over time (the
sign of the phase difference flips, or it drifts round the circle),
which the whole recording averages out; the whole recording is the
better estimate of a stable coupling. A short stretch of much larger
amplitude weighs more in the whole recording than in the window mean
(in simulated noise, a 5 s burst ten times larger and coupled in two
regions raised their whole-recording wPLI from 0.04 to 0.77 and AEC from
0 to 0.86, their window means hardly): mark such stretches as bad
(`S.bad_events`) before either. On the simulated recordings of
`run_static_demo` (stronger lagged alpha coupling within the default mode
network in the patients), wPLI over the whole recording found the planted
difference (within-DMN g 2.17, family-wise p 0.0005); its window mean did
not with 0.6 s windows (g 0.42) or 2 s windows (g 0.93), and did with 6 s
windows (g 1.58, p 0.004): in a short window a weak coupling is small
against the noise of the window's sum, whose absolute value wPLI takes, so
it raises the window's expected value only to second order. The results of
one matrix also depend on the other analysed with it, through the
adjustment over families (12 of the 28 network blocks of the whole
recording significant next to the 0.6 s window mean, 15 next to the 2 s or
6 s one). The window settings (with `S.measure_windows`) are part of the
stage 1 key: the outputs with and without the window mean are kept apart,
and a run that asks only for `'full'` reuses outputs made with the window
mean. `S.dynamic` is part of the key too: a static-only run does not reuse
the outputs of a run with states (and stops rather than replace them in
the same `S.results`): give it its own results folder. A
warning (`check_settings:window_vs_segment`) says when the windows are
longer than `S.min_segment`: pieces between them add nothing to the
window mean, and a recording made only of such pieces has none (NaN, and
a warning naming the recording).

`run_static_demo` runs it on 16 + 16 simulated recordings with a planted
coupling difference, over the whole recording (`S.static_matrices =
{'full'}`: the planted coupling is weak and stable, and the report reads
the whole-recording results; `simulation/run_static_simulation.m`,
`docs/validation.md`, Simulated data).
