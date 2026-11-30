# PSD analysis (stage 2)

Band power of every channel and every cortical region, compared between
the groups and correlated with clinical scores, with scalp and cortex
maps. Code: `2- PSD analysis/` (main function `run_psd_analysis.m`);
settings: `S.psd` (`pipeline_settings.m`, section "PSD analysis").

```matlab
run_full_pipeline(S);        % stage 1, the PSD analysis, then the states (if any) and the statistics
run_psd_analysis(S);         % the PSD analysis alone (it does not need stage 1's outputs)
run_full_pipeline(S, 'from', 2, 'to', 2);         % the same, through the runner
```

`S.psd.run = false` switches it off in `run_full_pipeline`.

## What it computes

**1. Spectra** (`psd_spectra.m`). Each recording is read as stage 1 reads
it (`get_eeg_data`: the analysed stretch `S.core_start`/`S.core_duration`,
its continuous pieces; the channels of the first cap `S.montages{1}`,
`S.channel_subset`, flat channels left out, at least `S.min_channels`;
average reference). Then:

- `'sensor'`: the PSD of each channel by Welch's method: MATLAB's
  `pwelch` on each continuous piece, its mean removed (`psd_welch.m`),
  with Hann segments of `S.psd.segment` s (4 s: bins 0.25 Hz apart; the
  Hann window's main lobe spans ± 0.5 Hz, so a peak near the 10 Hz border
  of alpha1 and alpha2 leaks into both: bands anchored on the IAF avoid
  that) and
  `S.psd.overlap` (50%), so no segment crosses a cut; the pieces averaged
  with their number of segments as weight (the mean over all segments;
  pieces shorter than a segment, and the end of each piece after its last
  segment, are not used: `used_s` and `used_share` in `recordings.csv`,
  with a warning, `psd:data_used`, below half of the analysed seconds or
  30 segments, and when the groups differ in that share). Only each
  piece's mean is removed, not a drift within a segment: use high-pass
  filtered data (`check_settings` warns when `S.psd.freq_range` starts
  below 2 bins);
  one-sided, in µV²/Hz, over `S.psd.freq_range` (1–45 Hz) on a common
  grid. Always computed: it also gives the IAF.
- `'source'`: the same for each region of the first atlas
  (`S.atlases{1}`), for every inverse method of `S.inv`. The region
  signals are made exactly as in stage 1 (`psd_source_signals.m`: the
  same head model, the leadfield restricted to the channels used and
  average-referenced over them, the same inverse operator and scout
  function); the test `test_source_signals_as_stage1` checks that they
  equal stage 1's saved scouts.
- with the regions, the PSD of **every source** (vertex) of the cortex:
  P(f) = w′ C(f) w, from the channels' cross-spectra C
  (`psd_cross_spectra.m`: the same Welch segments and weights as the
  channels' PSD, which is its diagonal; MATLAB's `cpsd` of each piece) and
  the source's inverse filter w (`psd_vertex_spectra.m`; with
  `S.orientation = 'free'` the sum over its three orientations, the power
  of the current density). This is how LORETA makes its band images, from
  the cross-spectral matrix (Frei et al. 2001), and what Brainstorm's PSD
  of a full source map and FieldTrip's eLORETA on cross-spectra
  (`ft_inverse_eloreta`) give. Each region's **mean of its sources'
  PSDs** is kept beside the PSD of its signal; with `S.psd.vertex_maps`
  (default) every source's PSD is kept too, about 10 MB per recording and
  inverse (15,002 sources, 1–45 Hz at 0.25 Hz).
- the **specparam fit** of every spectrum over `S.psd.fit_range` (2–40 Hz;
  `psd_specparam.m`: Brainstorm's `process_fooof('FOOOF_matlab')`, the
  'fixed' aperiodic mode, Brainstorm's default peak settings (at most 3
  peaks of 0.5–12 Hz width, the lower limit raised to 2 frequency bins
  with segments shorter than 4 s); the mains
  frequency `S.psd.power_line` (50 Hz) and its harmonics ± 2 Hz left out
  where they lie in the fit range, which with 2–40 Hz they do not), as the
  spectral profile of the statistics (`S.spectral_profile`). A spectrum
  that rises over the fit range gets a negative exponent (specparam's
  MATLAB code returns the exponent's absolute value; the sign is taken
  from its aperiodic curve). It is Brainstorm's MATLAB port of specparam:
  its peaks are fitted by `fmincon` within their bounds when the
  Optimization Toolbox is there (otherwise by `fminsearch`, with the
  bounds checked after the fit), so exponents, peaks and R² are close to
  but not identical with those of the Python package. Its peak heights
  are those of the fitted Gaussians (fitted on the spectrum flattened by
  the first aperiodic fit), not the model's height above the final fit
  that the Python package reports; they differ only for overlapping
  peaks. The optimiser used is part of the spectra's key. The fit's
  quality is reported, and by default not acted on: every unit's
  exponent, offset, periodic power and alpha frequency are tested
  whatever its R² (per recording in `recordings.csv`:
  `fit_r2_low_<level>`, the share of fits with R² below 0.9, and
  `peaks_at_limit_<level>`, the share with 3 peaks, beyond which peaks
  stay in the aperiodic fit; a warning, `psd:fit_groups`, when the groups
  differ in the first; per unit in `values_<level>_fit_r2.csv` and
  `_n_peaks.csv`). `S.psd.min_r2` (e.g. 0.8; default `[]`, off) leaves
  out the fits below it: their exponent, offset, periodic power, alpha
  frequency and alpha centre of gravity become NaN (and their alpha peak
  absent), so each test uses the recordings whose fit there passes;
  absolute and relative power, which do not depend on the fit, are kept.
  The share left out is in `recordings.csv` (`fit_excluded_<level>`), with
  a warning (`psd:fit_excluded_groups`) when the groups differ in it: a
  group with poorer fits then loses more values, a selection to weigh
  against the noise the poor fits would add. A sampling rate below
  `S.psd.fit_range(2)` / 0.35 gives a warning (`psd:fit_range_rate`): its
  anti-alias filter bends the top of the fit.
- **Muscle activity.** Scalp EMG has most of its power above about 20 Hz,
  largest at the edge of the cap near the temporal and frontal muscles,
  and can mimic beta peaks (Goncharova et al. 2003; Whitham et al. 2007):
  it raises beta power, relative power above 20 Hz and flattens the 1/f
  exponent. `recordings.csv` gives each recording's muscle index,
  `hf_temporal` (as the spectral profile of the statistics, from these
  spectra; the temporal channels FT7 … TP10, or the nearest on a cap with
  other names), with a warning (`psd:muscle_groups`) when the groups
  differ in it (rank-sum p < 0.05). It is descriptive: nothing is left
  out, and a group difference in beta power or the exponent that comes
  with one in `hf_temporal` may be muscle; the spectral profile can enter
  it as a covariate (`S.covariates`).

The spectra are kept in `results/PSD/spectra/<sensor|source>/` with a key
(the recording's file content, the settings each level depends on, the
code of stage 1 and of this step): a level is recomputed only when its
key changes; changing a band, a measure or a test recomputes nothing. A
recording that fails (too few channels, no piece as long as a segment) is
reported in `recordings.csv` and left out with a warning; a failure of
the regions keeps the channels.

**2. Measures** (`psd_measures.m`), for each channel or region:

| Measure | What | Unit |
|---|---|---|
| `absolute` (per band) | log10 of the band power (band power is skewed): the integral of the PSD from the band's lower to its upper edge (trapezoids with interpolated edges, so that adjacent bands add up exactly) | log10 µV² at the scalp |
| `relative` (per band) | the band power in % of the power over `S.psd.total` (1–30 Hz), tested on that scale (a bounded, skewed share: the permutations keep the error rate; g and its CI are on the % scale) | % |
| `periodic` (per band) | the power above the 1/f background: mean of log10 PSD minus the specparam aperiodic fit over the band's part inside the fit range, from edge to edge (its trapezoid integral over its width, so a band is the width-weighted mean of its halves, whatever grid points an anchored band's edges fall between); NaN when less than 1 Hz of the band is inside | log10 (0.3 = twice the background) |
| `aperiodic` | exponent and offset of the aperiodic fit (log10 P = offset − exponent · log10 f) | |
| `alpha_frequency` | the centre of the specparam peak with the largest Gaussian height inside `S.iaf.search` (7–13 Hz); NaN without one. The centre of gravity of the power above the fit in that range (when that power is at least 5% of the range's power) is reported in `values_<level>_alpha_cog.csv`, not tested: on spectra without alpha it lies near the middle of the range, so a group with weaker alpha would move toward it | Hz |

The bands are the PSD's own (`S.psd.bands`, not the connectivity bands of
`S.bands`): delta 1–4, theta 4–7, alpha 7–13, alpha1 7–10, alpha2 10–13,
beta 13–30, beta1 13–20, beta2 20–30 Hz. An
edge can be anchored on each recording's IAF as in `S.bands_individual`
(e.g. `'fmin', 'iaf-2'`; `band_edges.m`, `S.iaf`); the IAF is then
computed at the scalp as in stage 1 and listed in `recordings.csv`.
Channels: those present in every recording (a warning names those left
out), or, with `S.psd.channel_share` below 1 (e.g. 0.9), also those
present in at least that share of the recordings, as when a few bad
channels were removed, not interpolated: their values are NaN in the
recordings that lack them, so their tests and maps use the others, and a
warning names them with the number of recordings that have them. The
cluster test keeps to the channels of every recording, with their
neighbours among them, so its clusters are those of `channel_share = 1`;
the other channels' tests are those of 1 too (their max-T p can differ:
the family has more tests). A different share is a different analysis
of the same spectra (another `S.run_name` or `S.analysis_name`).
A channel missing more often in one group (removed for artefacts that
come with the condition) is compared on the recordings that kept it,
which may not be like the others: the warning gives how many recordings
have each such channel, and `psd.present` which ones.
Regions: the atlas's.

**3. Statistics** (`psd_statistics.m`): the methods of the statistics
(`permu_ttest_permu_corr_BNS.m`). Each level × measure × band is a family
(`psd_<level>_<measure>_<band>`, e.g. `psd_sensor_relative_alpha`), whose
tests are the channels or regions (none with `S.statistical_analysis =
false`, features only: the spectra and measures, `values_*.csv`, and steps
4 to 6 without tests; the log says "Features only"):

- every comparison of `S.comparisons`: Welch t, or ANCOVA with
  `S.covariates` and Freedman-Lane permutations (or sign flips,
  `S.group_test`), the statistic of the data
  and of every permutation turned into z on its own Welch-Satterthwaite
  (Aspin-Welch with covariates) degrees of freedom, as PALM does (its
  `fastv` and `palm_gtoz`; Winkler et al. 2014); the effect size `g` and
  its CI (Hedges' g, adjusted with covariates) and `g_unadjusted`;
- every correlation set of `S.correlations` and `S.covariate_sets`:
  (partial) Pearson or Spearman r (`S.correlation_type`), tested with the
  slope over its HC3 standard error and a restricted wild bootstrap
  (`S.correlation_test`, the default) or permutations;
- `S.psd.n_perm` permutations (`S.n_perm` when empty); `p_unc`, `p_maxT`
  (step-down max-T over the channels or regions of the measure),
  `p_maxT_family` (step-down max-T over the family: the comparison, or the
  correlation set with all its scores) and `family_p` (the family's
  largest statistic against the largest of each permutation), `q_fdr` (Benjamini-Hochberg within
  the family, a description), and `p_bb`, `significant`: the families of
  the PSD selected by Benjamini-Hochberg over their `family_p`, and
  `p_bb` = `p_maxT_family` × F / R ≤ `S.alpha` inside them, over the PSD
  families only (`family_adjust.m`; the PSD is its own question, not
  adjusted with the connectivity families of the statistics);
- with `S.psd.cluster.run` (default), a **cluster test** on the same
  permutations (wild bootstrap draws for the correlations by default): FieldTrip's (`ft_statistics_montecarlo` with `correctm =
  'cluster'`, `clusterstatistic = 'maxsum'`, a parametric threshold, two
  tails with `correcttail = 'prob'`; Maris & Oostenveld 2007), adapted in
  `cluster_perm_test.m` from FieldTrip's `clusterstat` to take every
  permutation at once. Neighbouring channels or regions whose statistic
  passes the two-sided `S.psd.cluster.alpha` (0.05) critical value form
  clusters of one sign (group comparisons: their z, |z| ≥ 1.96, PALM's
  cluster-forming threshold on the z scale; correlations: the slope over
  its HC3 standard error, as z on its degrees of freedom, |z| ≥ 1.96 too);
  a cluster's mass is the sum
  of its statistics; a positive cluster's p is the share
  of permutations whose largest positive cluster is larger (a negative
  one's, whose most negative one is smaller), doubled for the two tails.
  `tests/test_psd.m` checks the clusters, masses and p against FieldTrip's
  own `clusterstat`. Neighbours: channels by FieldTrip's triangulation of
  the cap (`ft_prepare_neighbours`), regions with adjacent vertices on the
  cortex (Brainstorm's `VertConn` of the cortex surface), never across
  hemispheres (`psd_adjacency.m`; listed in `neighbours_<level>.csv`).
  On a sparse or irregular cap the triangulation can still join distant
  channels at its edge (links up to the mean + 3 SD of the link lengths
  are kept): check `neighbours_sensor.csv`, or use the regions. A cluster
  is decided inside the selection of the families, as the tests of the
  channels and regions: in a family selected by Benjamini-Hochberg over the
  F families (R selected), `cluster_p_bb` = `cluster_p` × the family's maps
  (1 for a comparison, the number of scales of a correlation set:
  Bonferroni over them, since `cluster_p` is family-wise over one map) ×
  F / R, and `cluster_significant` = `cluster_p_bb` ≤ `S.alpha`; in a
  family not selected, `cluster_p_bb` is NaN and no cluster is significant.
  The families are selected on their max-T p, so the cluster test
  confirms and localises effects in the families max-T selects; a weak
  effect spread over many channels, which a cluster test can find when
  max-T does not, is not decided in a family max-T leaves out.
  The figures mark these clusters. `cluster_q`, Benjamini-Hochberg over
  every cluster of every level, measure, band and test, is kept as a
  description: over the thousands of maps of a run with many correlation
  sets it guarantees nothing, and it decides nothing. The cluster test is
  a second test of the family's maps, at the same level as its channels or
  regions.
  A cluster says that the effect is spread over neighbouring channels or
  regions; it does not locate it at any single one of them.

The subjects are those of the subject table with a usable recording; a
subject with two recordings stops the statistics (as it stops run_statistics). Without
comparisons and correlations only the spectra and measures are written.
Before the tests the log gives the sample size of every comparison and
correlation set with the covariates each can use (`check_sample_sizes.m`,
as run_statistics) and the permutation resolution (`resolution_note.m`): a
family can be selected only when 1 / (n_perm + 1) ≤ alpha / families,
whatever its size. The PSD has many families (levels × measures × bands ×
comparisons and correlation sets: 324 families, for instance, need at
least 6,479 permutations at `S.alpha` = 0.05), hence its own
`S.psd.n_perm` when run_statistics needs fewer; the line says how many permutations may reach a family's
largest statistic for it to be selected, and how many permutations would
allow 9 (`docs/validation.md`, "Permutation resolution"); with fewer
than 9 a warning (`psd:resolution`). The counts of
each family's line are `q_fdr` < alpha within the family; the last line
gives the tests significant after the adjustment over the PSD families,
and the figures mark only those. A
covariate that is a measure of the spectral profile (e.g.
`alpha_pw_post`), which run_statistics computes later, is computed first
(`prepare_spectral_covariates.m`, the same cache as run_statistics); with
`S.spectral_profile = false` the statistics stop with a message naming it.
A covariate that measures what the tested feature measures is left out
of that feature's tests (`own_covariates`): the IAF measures for
`alpha_frequency`, the aperiodic measures for the exponent and offset,
the alpha power measures for a band covering at least 2 Hz of 8–12 Hz,
and the temporal high-frequency index for bands above 30 Hz (adjusting
alpha power for alpha power leaves nothing to interpret).

**4. Figures** (`psd_figures.m`, `S.figures`), per level and comparison,
of the recordings the tests use (a row in the subject table and a group of
`S.groups`):

- `spectra_<level>_<cmp>.png`: each group's mean spectrum (± 95% CI) over
  the channels or regions, absolute and above the 1/f fit, the bands
  marked (a group × change comparison: each group in each condition);
- `boxplots_<level>_<measure>_<cmp>.png`: each band's measure averaged
  over the channels or regions, per group, with Hedges' g (a paired
  comparison: each subject's two recordings joined by a line, `g_av`; a
  group × change comparison: what was tested, each subject's change
  C1 − C0, one box per group, the g of the changes); and
  `boxplots_<level>_aperiodic_alpha_<cmp>.png`: exponent, offset, alpha
  frequency (those of `S.psd.measures`);
- `map_<level>_<measure>_<cmp>.png`: maps of the tests' g (Hedges' g,
  `g_av` for a paired comparison, the g of the changes for a group ×
  change comparison; "adjusted" when the test used covariates, named in
  the title from its `StatisticalTest`, and a band whose test used others,
  e.g. a measure's own covariate left out, says so in its panel) for every
  band,
  on the scalp (FieldTrip topography of the cap) or on the cortex (six
  views: left lateral and medial, right medial and lateral, the whole
  cortex from above and from below, where the left is on the right; each
  region coloured by its g, those neither significant nor in a
  significant cluster paler, as the note under the title says),
  significant channels or regions
  (`significant`) marked with a filled dot, those in a significant cluster
  with an open circle; the same for the exponent, offset and alpha frequency
  (`map_<level>_aperiodic_alpha_<cmp>.png`); maps of r for a correlation
  set and score when something is significant (partial r when the test
  used covariates, named; Spearman r with `S.correlation_type =
  'spearman'`);
- `map_source_<inverse>_<measure>_<cmp>.fig` (and for the correlation
  maps): the same cortex maps in 3-D, one brain per band, to turn with the
  mouse in MATLAB (double-click the file, or `openfig`); the light follows
  the view. About 5 MB each;
- `cluster_<level>_<n>.png`: each significant cluster's values, per group
  (a comparison; group × change: each subject's change, per group), or
  against the score (a correlation set): the cluster's
  mean and the score, both adjusted for the covariates its test used (the
  `Covariates` column of the correlation table: those of the set, less the
  measure's own and same-quantity ones and any left out as unusable) and
  their means added back (each axis in its units), on
  the set's subjects, so the partial r drawn is the one tested; the title
  names the mean effect as tested and the p that decides the cluster
  (`cluster_p_bb`; in `within_family/`, `cluster_p` × the maps of its
  family).

With `S.figures_within_family` (the default), `figures/within_family/`
holds what is significant within its family only, under the same file
names, with a `README.txt` that gives the rule: a map is drawn again there,
its filled dots on the channels or regions with `p_maxT_family` ≤ alpha
and its open circles on the clusters whose `cluster_p` times the maps of
their family (1 for a comparison, the scales of a correlation set) is
≤ alpha, when it has such channels, regions or clusters beyond its
significant ones (a correlation map also when nothing in it is
significant); and each cluster significant within its family only gets its
`cluster_<level>_<n>.png` there. These are `p_bb` and `cluster_p_bb`
without the F / R of the selection of families. When no family has an
effect, about alpha × F of the F families reach it by chance, so these
figures are exploratory: a lead to test in new data. `S.figures_within_family = false` draws none.

**5. A region's signal against its sources' power** (`psd_region_check.m`,
always with the regions). A region's signal is the sign-flipped mean of
its sources (stage 1's scout function `'mean'`): sources whose activity is
out of phase cancel in it, and its power is at most the mean of its
sources' power (Cauchy-Schwarz; equal when they act together). The
bound holds for the scout functions `'mean'` and `'pca'`, whose weights
have a norm of at most 1/√n for n sources (Brainstorm's PCA is scaled by
1/√n, with the free orientation too); with `'max'`, `'power'` or `'rms'`
the region's signal is no weighted sum of its sources, and the ratio
below can exceed 1.
`region_power_check.csv` gives, per inverse, region and band, the ratio of
the two band powers over the recordings (`ratio_median`, `ratio_q1`,
`ratio_q3`), their correlation over the recordings for the absolute,
relative and periodic power (`r_absolute`, ...), and for each comparison
the unadjusted Hedges' g with each (`g_<measure>_signal`,
`g_<measure>_vertex_mean`; descriptive). `figures/region_power_check_<inverse>.png`
maps the median ratio (from 0 to 1; with `'max'`, `'power'` or `'rms'` up
to the largest ratio); the log names the five lowest regions. A low ratio
is not an error: the region's signal is what the connectivity of stage 1
uses, and it keeps the part of the activity common to the region. A
region whose g differs between the two holds sources that do not act
together; its power is then better read from the mean of its sources'
power. `S.psd.region_spectra = 'vertex_mean'` runs the regions' measures,
statistics, clusters and figures on that mean instead (levels
`source_<inverse>_vertexmean`); the default `'signal'` keeps the PSD of
the signal stage 1 uses. The kept spectra hold both, so switching
recomputes no spectrum.

*Leakage: how much of a region's signal is its own.* An inverse solution
spreads every source over the cortex, so a region's signal holds activity
of other regions too, and a region's own sources can cancel in it (the
two walls of a sulcus point in opposite directions). With a linear scout
function (`'mean'`, `'pca'`) the step computes the resolution matrix of the
region signals, R = (regions' operators) × (leadfield along the normals):
row r is region r's cross-talk function, R(r, v) its signal for a unit
source at v along its normal, and column v source v's point-spread
function (Liu et al. 2002; Hauk et al. 2011, 2022; for atlas regions
Farahibozorg et al. 2018). It depends on the head, the inverse and the
scout function, not on the activity (with LCMV or `'pca'`, also on the
recording's covariance). Only sources along the normals are counted: with
`S.orientation = 'free'` the region signals also pass activity across the
normals, which R leaves out. `region_point_spread.csv` gives per inverse
and region, over the recordings:

- `own_share` (median, quartiles): the share of the region's signal that
  comes from its own sources when every source of the cortex is active,
  independently and with the same variance (1: nothing from elsewhere);
- `rank_focal`: one source at the region's centre (the source nearest the
  mean position of its sources): the rank of the region's own signal
  power among all regions' (1: its own region shows it most);
- `rank_whole`: all the region's sources active together, in phase: the
  same rank;
- `kept_whole` (median, quartiles): that activity in the region's own
  signal over what it would be without cancellation (1: nothing cancels);
- `n_sources`.

`figures/region_point_spread_<inverse>.png` maps `own_share` and
`kept_whole`; the log gives the median share, the five lowest regions,
the number of regions whose central source shows most in another region,
the regions whose whole-region activity does, and the five that cancel
most. These are **descriptive**: they say how to
read the regions' power and the regions named in results (a focal source
can show most in a neighbouring region; a large folded region active as
a whole can almost vanish from its own signal), not where the activity
is. A second inverse (`S.inv`) or the sources' maps (step 6) help to
check a regional result. They describe the region signals of stage 1;
with `S.psd.region_spectra = 'vertex_mean'` the analysed power is the
mean of the sources' power, in which the sources' signs cannot cancel
(`kept_whole` does not apply) and the leakage is each source's.

**6. Maps of every source's power** (`psd_vertex_maps.m`,
`S.psd.vertex_maps`, default true): from every source's PSD, its
`absolute` and `relative` power per band (as in 2, each recording's band
edges), in `vertex_values_<inverse>.mat` (recordings × sources × bands),
with each comparison's group means and Hedges' g (unadjusted) and each
correlation's r (`S.correlation_type`, no covariates), as LORETA's maps.
They are **descriptive, not tested**: the tests are on the channels and
regions. Figures: `vertex_<measure>_<inverse>_<cmp>.png` (each group's
mean and g per band, `g_av` for a paired comparison; a group × change
comparison: each group's mean change, blue-white-red about 0, and the g of
the changes; left, top and right views), the g maps in 3-D
(`.fig`), and `vertex_<measure>_<inverse>_r_<set>_<score>.png` (up to 10
scores). Only the recordings the tests use. They need one cortex for everyone (the shipped head, or
`S.anatomy` without `S.anatomy_individual`); otherwise they are skipped
with a message, and steps 1 to 5 are unchanged.

## Outputs (`results/PSD/<S.run_name, or main>/`)

| File | Content |
|---|---|
| `psd_log.txt`, `provenance_psd.mat` | the log (channels left out, failures, the tests, a line as each part of the figures and each map of every source is drawn), the settings, recordings, families and summary |
| `recordings.csv` | one row per recording: status, rate, seconds analysed, seconds and share inside the Welch segments (`used_s`, `used_share`), pieces, Welch segments, channels, IAF (and its flag), the strongest narrow line (`line_hz`, `line_ratio`, `line_channels`: see Line noise), the bands whose periodic power starts less than 2 Hz above the start of the fit (`near_fit_start`: see Reading the measures), and per level the median specparam R², the shares of fits with R² below 0.9 and with 3 peaks (`fit_r2_low_<level>`, `peaks_at_limit_<level>`) and, with `S.psd.min_r2`, of fits left out (`fit_excluded_<level>`), the share of channels/regions with an alpha peak and the number whose spectrum rises over the fit range (`rising_<level>`); the muscle index `hf_temporal` (log10 of the share of 30–45 Hz in the 1–45 Hz power of the temporal channels' mean spectrum, as the spectral profile's; descriptive) |
| `values_<level>_<measure>.csv` | the measures: one row per recording, a column per band and channel or region (`alpha__O1`) or per channel or region (exponent, offset, alpha frequency, `alpha_cog` (not tested), fit R²) |
| `psd_values.mat` | the same and the spectra (recording × channel/region × frequency), for other plots |
| `Statistical analysis/summary.csv`, `families.csv`, `clusters.csv` | tests and significant results per family; the families selected; every cluster (family, test, sign, size, mass, p, q, mean effect, its channels or regions) |
| `Statistical analysis/<level>/<family>_group_comparison.csv`, `_correlations.csv` (.xlsx too) | one row per channel or region and test, with `Level`, `Measure`, `Band`, `Unit`, the statistics above and the cluster columns |
| `Statistical analysis/neighbours_<level>.csv` | the neighbours used by the cluster test |
| `region_power_check.csv` | per inverse, region and band: the region signal's band power over the mean of its sources' (median, quartiles), their correlations, g with each (step 5) |
| `region_point_spread.csv` | per inverse and region: the share of the region's signal from its own sources, the rank of its own signal for a source at its centre and for the whole region, what is left of the whole region's activity after cancellation (step 5; descriptive) |
| `vertex_values_<inverse>.mat` | every source's absolute and relative band power per recording, group means, g and r (step 6) |
| `figures/` | the figures above (`.png`; the cortex maps also as rotatable `.fig`); `figures/within_family/`: what is significant within its family only, exploratory, with its `README.txt` (step 4, `S.figures_within_family`) |

`<level>` is `sensor` or `source_<inverse>` (e.g. `source_eloreta`;
`source_<inverse>_vertexmean` with `S.psd.region_spectra = 'vertex_mean'`).

## Reading the measures

- `relative` power is a share: a band can change in relative power
  because another band changed (more alpha lowers every other band's
  share). Read it with `absolute` and `periodic`. A band outside
  `S.psd.total` (gamma with the default 1–30 Hz) gets a ratio to that
  total, not a share of it (a warning, `check_settings:psd_total`).
- `absolute` power depends on the 1/f background too: a change of the
  exponent or offset moves every band. `periodic` is the part above the
  background.
- At the regions, `absolute` power and the aperiodic offset are on one
  scale only when every recording has the same inverse operator: the
  shipped head (or one head for all), the same channels, and eLORETA or
  wMNE, whose filters depend on the leadfield alone. With individual
  heads (`S.anatomy_individual`) each head's leadfield gain (head size,
  skull and CSF thickness, electrode-to-cortex distance) rescales its
  filters: a leadfield c times larger gives source power 1/c² times
  smaller for the same scalp data. LCMV's filters follow each recording's
  covariance, and a recording with fewer channels (flat channels left
  out) has other filters and another average reference. A group
  difference in absolute regional power or in the offset can then come
  from the operators; the log warns (`psd:absolute_scale`). Relative and
  periodic power, the exponent and the alpha frequency do not depend on
  the scale.
- `periodic` power in the first hertz or two of the fit range depends on
  where the fit starts: the aperiodic fit ('fixed', no knee) is least
  constrained at its edge, and the data are often high-pass filtered not
  far below it. A band whose part inside the fit starts less than 2 Hz
  above `S.psd.fit_range(1)` (delta with the defaults; an anchored band
  such as IAF − 6 to IAF − 4 Hz in recordings with a low IAF) is named
  in a warning (`psd:fit_start`, with its number of recordings) and in
  `recordings.csv` (`near_fit_start`). Before reading a periodic result
  of such a band, repeat it with a later fit start (e.g.
  `S.psd.fit_range = [3 40]`) and check that the groups do not differ in
  the recordings concerned: an anchored band reaches the fit start only
  in recordings with a low IAF, which may be more frequent in one group.
  The periodic power of a band is taken over its part inside the fit
  range only: periodic delta (1–4 Hz) is its 2–4 Hz part with the
  defaults.
- The aperiodic offsets of the spectral profile of the statistics
  (`S.spectral_profile`, `offset_all`) are on another
  scale than those of this analysis: FieldTrip's `mtmfft` gives the
  power in each 0.25 Hz bin, the density times 0.25 Hz, so its offsets
  are log10(0.25) = 0.60 lower (checked on white noise: 0.599). The
  exponents are comparable.

## Checks before reading the results

- `recordings.csv`: every recording `ok`; `fit_r2_*` above about 0.9 (a
  poor fit makes `periodic`, the exponent and the offset unreliable);
  `alpha_peak_share_*` (eyes-closed rest: most channels; eyes open: fewer).
- the log: channels left out (missing in some recordings), recordings
  left out.
- `summary.csv`: how many tests each family had (e.g. `alpha_frequency`
  has fewer when some channels have no alpha).
- `line_ratio` and `rising_<level>` in `recordings.csv`, and the warnings
  `psd:line` and `psd:rising` in the log (next section).

## Line noise and other narrow lines

Removing lines belongs to preprocessing, before the pipeline: for example
spectrum interpolation (FieldTrip's `ft_preproc_dftfilter` with
`'neighbour_fft'`) or a notch on each continuous piece. The PSD step
does not remove them, but looks for them (`psd_line_check.m`): on the
mean of each recording's channel spectra, a narrow peak is a local
maximum whose excess over the background (the median power 4–8 bins, 1–2
Hz, away) falls to at most 10% of itself 2 bins (0.5 Hz) away, where a
sinusoid's spectrum in Hann segments has its first zero. `line_hz` is its
frequency and `line_ratio` its power over the background (1: none); a
ratio of 2 or more (the line at least doubles its bin) gives the warning
`psd:line`. `line_channels` counts the channels whose own spectrum has
such a line. Rhythms such as alpha are broader than a line: they keep
much of their excess 0.5 Hz away, so they are not taken for lines.

A line in the analysed range enters the band powers, the total of
relative power, the periodic power and the specparam fit, where it can
take one of the three peaks. Remove it, or compare the results without the
flagged recordings. `S.psd.power_line` (`'50'`, `'60'` or `'none'`) is the
mains frequency whose first three harmonics ± 2 Hz the fit leaves out when
they lie in the fit range (with the default 2–40 Hz none does); it does
not remove a line elsewhere.

## Validation

- `tests/test_psd.m` (16 tests): Welch scaling (the integral of white noise
  is its variance, a sine adds its power, segments never cross a cut,
  one piece gives `pwelch` itself);
  specparam on synthetic spectra (exponent, offset and peak recovered, no
  peak in a pure 1/f spectrum); the band measures (adjacent bands add up,
  relative powers sum to 100%); the cluster test (a planted cluster
  found, p ≈ 0.001; none in noise; the same clusters, masses and p as
  FieldTrip's `clusterstat` on the same permutations); the neighbours
  (sensor: symmetric, every channel with neighbours; regions: never
  across hemispheres, Brainstorm's `VertConn` and the cortex's triangles
  giving the same pairs);
  the region signals equal stage 1's; the settings' checks; and the whole
  step on 8 + 8 simulated recordings with a planted occipital alpha
  increase in the patients that a score follows: the occipital channels
  and regions found, the score correlation found, nothing in the
  absolute and periodic beta2 power (relative beta2 falls, correctly: it
  is a share of 1–30 Hz, which holds more alpha); a second run, even in a
  session that has not yet loaded Brainstorm's specparam, recomputes no
  spectrum. That test takes about 4 minutes. Also: a segment whose bins
  miss the grid (interpolated, no recording left out), anchored bands
  left out by stage 1's rule, and the members of region clusters read
  back from `clusters.csv`.
- Steps 5 and 6: the cross-spectra's diagonal
  equals the channels' PSD (1e-12) and the matrix MATLAB's `cpsd` of each
  piece; every source's PSD equals the PSD of its signal w′X (eLORETA,
  wMNE, LCMV; normal and free orientation; 1e-9), eLORETA's equals
  FieldTrip's `ft_inverse_eloreta` on the same cross-spectra (normal
  orientation; free: between its largest orientation's power and the sum
  of the three); each region's signal power is at most its sources' mean;
  in the simulated recordings the occipital sources have the largest g, g
  equals `hedges_g` at a source, and `'vertex_mean'` runs from the kept
  spectra.
- `tests/test_static_integration.m`: the step inside `run_full_pipeline`
  on the three file formats of the BIDS test dataset.
