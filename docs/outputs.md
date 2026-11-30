# Outputs, comparing runs, reproducibility


## Outputs (`results/`)

| Stage | Where | Content |
|---|---|---|
| 1 | `Connectivity/cmats/<recording>/cmats_<inv>_<cap>_<atlas>_<band>.mat` | `cmats{k}`: windows × regions × regions for each measure; `info`: windows (samples, times), channels, regions, file details (`info.file`: units of the file's EEG channels `unit`, factors to µV `unit_scale`, seconds removed `nan_s`, `flat_s`, `bad_s`), `info.not_computed` (each measure that could not be computed for this recording, NaN in its matrices, and why) |
| 1 | `.../static_cmats_*.mat` | `static_cmats` (mean of the windows; empty without windows), `static_full_cmats` (whole recording), `static_power` (band power of each region: the mean of the squared envelope \|z\|², which is twice the variance of the band-passed signal; in the units of the inverse solution, from data in µV), `static_halves` and `static_power_halves` (the same on the odd and on the even blocks, for the split-half reliability; NaN for a half without samples, and dwPLI NaN in a half of fewer than 10 of its epochs); with windows, `static_halves_window` (the window mean on each half: the windows wholly inside its blocks, each measure in blocks of `static_halves_block` s, max(`S.reliability_block`, 3 × its window)) |
| 1 | `Connectivity/Scouts time-series/`, `stage1_summary.csv` | region time series and operator; one row per recording (rate, duration, channels, flat channels, data rank, the step of the values of files of integers (`quantisation_step`, µV; NaN for other files), head model (`anatomy`), cuts, seconds of the analysed segment removed as non-finite, flat or marked bad by events (`nan_removed_s`, `flat_removed_s`, `bad_removed_s`), the unit of the EEG channels in the file (`unit`), windows, errors, the measures that could not be computed and are NaN (`measures_nan`), eLORETA's convergence (`eloreta_iterations`, `eloreta_reldef`); with individual bands its IAF, the checks, flags and the bands left out). `analysed_s`, `n_pieces` and `n_windows` are those of the band with the least data (each output's `info` has its own band's); `n_windows` counts the windows of the state measure (`S.state_conn`) of the run that made the outputs (a later run that reuses them with another state measure keeps that count), other measures have their own (`info.windows`) |
| 1 | `Connectivity/iaf.csv` (individual bands only) | the IAF of each recording, by subject ID (also joined to the subject table: columns `IAF`, `IAF_PAF`, ...) |
| 1 | `Connectivity/stage1_group_counts.csv` (only when recordings are left out) | per group of `S.groups`, the recordings that failed, and those without an IAF that the bands anchored on it leave out (`S.iaf.no_peak = 'exclude'`): `reason`, `group`, `recordings`, `left_out`, `share_left_out`, `p_unequal` (the smallest Fisher's exact p over the pairs of groups; below 0.05 the log warns, `group_counts:unequal`); also in `logs/provenance_stage1.mat` (`group_counts`); the PSD analysis's own count of recordings without an IAF is in its `provenance_psd.mat` |
| 1 | `Connectivity/leadfields/` (a cap given as a file) | its leadfield on the shipped ICBM152 head, `ftLeadfield_<cap>_<content>_normal.mat` (`_free.mat` with `S.orientation = 'free'`, or with wMNE for its depth weights), computed once and read by later runs; named by the cap file's content, so another cap of the same name, or the cap edited, gets its own file. A leadfield made by an earlier version in `inputs/` (`ftLeadfield_<cap>_normal.mat`) is still read while it fits the cap |
| 4 | `Connectivity/spectral_profile.csv`, `Connectivity/spectral_profile/` (`S.spectral_profile`) | the spectral measures of each recording, by subject ID (also joined to the subject table: columns `alpha_pw_post`, `exponent_all`, ...); each recording's spectra and specparam fits, with their key |
| 4 | `Connectivity/surrogate_variability/<tag>/` (`S.surrogate_variability`) | each recording's surrogate values (`<recording>.mat`, with their key), read by stage 4 run again; computed again when the recording's stage 1 outputs, the measure, the band edges, the seed, the number of surrogates or their code change |
| 2 | `PSD/<run_name or main>/` (`PSD/spectra/`: the spectra kept with their keys) | `recordings.csv`, `values_<level>_<measure>.csv`, `psd_values.mat`, `Statistical analysis/` (`summary.csv`, `families.csv`, `clusters.csv`, `<level>/<family>_group_comparison.csv`, `_correlations.csv`), `region_power_check.csv`, `region_point_spread.csv`, `vertex_values_<inverse>.mat`, `figures/` (spectra, box plots, scalp and cortex maps, clusters, the region check, the regions' point spread, the maps of every source's power; `figures/within_family/`: what is significant within its family only, exploratory, `S.figures_within_family`), `psd_log.txt`, `provenance_psd.mat` (`docs/psd.md`) |
| 3 | `Connectivity/BNS analysis/<run>/Results/` | `CAT_IC_dyn_*.mat` (maps, labels, criteria; `stage1`: the recordings and the keys of the stage 1 outputs the states were made from, which stage 4 and every family script check against the outputs there now: recordings added, gone or computed again since stop the run, `run_statistics:states_stage1`), `k_criteria_*.csv` (criteria and stability per number of states, `nearly_as_stable`), `null_test_*.csv` (real vs surrogates: the test of the mean fit with z, p, excess and relative excess; CH and DB descriptive), `continuum_test_*.csv` (real vs datasets without clusters: gain, stability, bimodality), `states_checks_*.csv` (the checks of the states in one row, also `results.checks` of `CAT_IC_dyn_*.mat`: k and its rule, `k_at_grid_max`, the stability at k and the best, `stable`, the surrogate test's p and relative excess, `above_surrogates`, `clusters` and `continuum_margin` of the continuum test, `recording_V` (Cramér's V of recording × state), `recordings_one_state` (share of recordings with 90% or more of their windows in one state), `follows_recordings`, `anticorrelated_windows` and `anticorrelated_max_state` (the share of windows anti-correlated with their state's map, over all states and in the state where it is largest, with a clustering that ignores polarity; each state's in `results.anticorrelated_by_state`; a warning, `states:anticorrelated`, above 5%), and `failed`, the checks that failed; checks not run are empty), `IC_net_*.xlsx`, `signal_energy_entropy_*.mat`, `backfitting_*`, `microparam_*`, `microfeatures_*`, `GT_metrics_*`, `language_GT_metrics_*`, `sequence_features_*` (each recording's sequence features, with the G, df and p of its tests, `S.sequence_features`) per group |
| 3 | `.../Results - smoothing/` | the same from the smoothed labels |
| 4 | `.../Analysis/Statistical analysis/<tag>/` | `<family>_group_comparison.csv/.xlsx`, `<family>_correlations.csv/.xlsx`, `state_free_features.csv` and `state_free_components.csv` (family `state_free`); `window_measures.csv` (family `window_measures`), `window_measures_by_state.csv` and `window_measures_by_state_regions.csv` (each region's band power in each state: z, t, n, eta², over all recordings and per group; descriptive; `described` is false, and z and t empty, for a state in which fewer than a quarter of the recordings with labels (at least 3) have `S.network_tests.min_windows` windows: the log gives n per state and a warning names such states); `surrogate_variability.csv` (family `surrogate_variability`); `state_pieces.csv` (per recording: its windows, the continuous pieces they lie in, `n_pieces`, and the median windows per piece; mean duration, occurrence and `DwellCoVRatio` count only the segments inside a piece, so they are shorter, occurrence higher, in recordings cut into more or shorter pieces with the same dynamics; a warning, `state_pieces:groups`, when two groups differ in either, rank-sum p < 0.05 or medians more than 10% apart); the families `sequence_raw` and `sequence_smoothed` (`sequence_<labels>_group_comparison.csv`, `_correlations.csv`: the sequence features of stage 3); `reliability.csv`; `durations_<labels>.csv` (with the difference beyond coverage: `diff_beyond_coverage`, `d_beyond_coverage`, `p_beyond_coverage`, ANCOVA on coverage and coverage²) and `durations_<labels>_outliers.csv`; in `spectral_profile/` the family `spectral` (every test with N, statistic and its degrees of freedom (`df`: Welch–Satterthwaite, or Aspin–Welch with covariates), p, max-T p, FDR q within its family, and after the adjustment over the run's families `family_q`, `family_selected`, `p_bb`, `significant`; in the group comparisons the effect size `g` with its CI, Hedges' g or with covariates the adjusted g, and `g_unadjusted`, the raw values' g, with its CI; in the correlations `r`, `t_hc3`, the slope over its HC3 standard error, whose null the test resamples (`S.correlation_test`: wild bootstrap by default, or permutations), and `StatisticalTest`, the type and test), figures of the tests significant after the adjustment over families (drawn for `p_maxT_family` ≤ alpha; at the end of the stage, those not significant after the adjustment over families are moved to `figures/within_family/`, with a `README.txt`: significant within their family only, exploratory (`S.figures_within_family`, the default), or removed; `<family>_<comparison>_<feature>_s<state>.png`, `<family>_<correlation set>_<feature>_<scale>_s<state>.png`); the group comparisons also give each group's mean and SD of the raw values (`mean_A`, `sd_A`, `mean_B`, `sd_B`, on the subjects of the test) and their N; `summary.csv` (one row per family: its tests and those with a within-family q below `S.alpha`, `group_q_below_alpha` and `corr_q_below_alpha`, strictly below, where `n_q_fdr` of `families.csv` counts q ≤ `S.alpha`; `status` "failed" for a family that failed; `code_fingerprint` and `subject_table_fingerprint`: the code of the statistics (the Analysis stage and the `.m` files at the top of the pipeline folder, so settings files of your own belong elsewhere) and the subject table, also in `provenance_stage4.mat` and the log; `states_checks`, on the rows of the families of the states (microfeatures, GT, sequence, language): "passed", or "failed: " and the checks of `states_checks_<tag>.csv` that failed, which do not stop or change their tests), `families.csv` (every family: its p (max-statistic, or Simes for tables made otherwise), family q, selected, F and R; `states_checks` as in `summary.csv`; `family_p_mc_low`, `family_p_mc_high`: the 95% Clopper–Pearson interval of a max-statistic `family_p` from the number of permutations), `failures.csv` (only when a step failed: what, message), `analysis_log.txt` (with the sample sizes, the covariates each comparison uses, and the permutation resolution: before the tests for the families counted then, at most, and at the end for the families tested) |
| 4 | `.../Analysis/Statistical analysis/<inv>_<band>_<measure>/` (static analyses) | `static_GT_<matrix>_*`, `static_networks_<matrix>_*`, `static_regions_<matrix>_*`, `static_power_*` (the families of `S.static_families`; power in the first measure's folder only), `features_<matrix>.csv` (every feature of every recording), `static_reliability.csv` (NaN, with the count in `note`, when fewer than max(3, half of the recordings) have both halves; `r_within_groups`: r with each group's mean removed from both halves), `group_matrices_<matrix>.png` (the mean matrix of each group and the differences of the comparisons; recordings without the measure left out, n in the titles) |
| 4 | `.../Analysis/NBS/<inv>_<band>_<measure>/` (and `NBS/components.csv`: every component of the run with `q_run`) | `NBS_<matrix>.csv/.mat` (components: comparison, contrast, edges, regions, p, `p_both`, `q_run`: Benjamini–Hochberg over the components of every NBS of the run, exploratory), `enrichment_<matrix>.csv` (networks against random and spin labels), `edges_<comparison>_<matrix>.csv` (every edge: group means, difference, G and its z, the NBS statistic), figures `<comparison>_<matrix>_edges.png` and `..._NBS_<direction>_component_<k>.png` (connectogram and brain view, with the legend of the networks, edge signs and region labels) |
| 3 static only | `Statistics/<run>/` (`S.dynamic = false`) | `Statistical analysis/` and `NBS/` as above, without the state families |
| 4 | `.../Analysis/Network visualization/` | language strength; per tag: `state_region_power_<tag>.png` (each region's band power in each state with windows, the z of `window_measures_by_state_regions.csv` on the cortex; descriptive), `BNS_circular_<tag>.png` (connectograms by network: strongest 5% of each state's mean, and the 5% of edges that differ most from the mean of all windows, red stronger, blue weaker; under them the legend: each network's colour, abbreviation and full name, the edge colours and dot sizes, and the key of the regions' labels; the edges are on one scale in every panel of a row, so a state with weaker edges looks weaker (the dot sizes stay relative within each panel); each half of a circle is one hemisphere, its regions grouped by their own network, so mirrored positions need not hold the same region), `BNS_brain_<tag>.png` and `BNS_brain_mean_<tag>.png` (the same edges inside the cortex, from the left, above (L on the left) and right, on one scale in every panel); `state_network_contrast_<tag>.csv` (every network and pair of networks per state: mean contrast, mean t, z and p against random and rotated labels, q, `boot_top`, `boot_same_sign`), `state_network_labels_<tag>.txt` (per state, the blocks with q < alpha against rotated labels), `BNS_network_blocks_<assignment>_<tag>.png` (z of every block in each state, * q < alpha; grey: not tested, e.g. a state in fewer than 3 recordings), `state_contrast_<tag>.mat`; `RSN_profile_<tag>.csv` and, with `S.figures`, `BNS_RSN_<assignment>_<tag>.png` (within-network connectivity of each state's mean: z of each network, the same axis in every panel, orange where q < alpha; an assignment without a network of 2 or more regions is left out; "Other", blank and "other" in any case are no network, in the tests as in the figures); BrainNet Viewer `.node`/`.edge` files of each state's map, mean and difference from the mean (`*_deviation_*`), all edges and top 5% |
| all | `logs/`, `provenance_*.mat` | settings, toolbox versions and summaries of each run; the PSD analysis, stage 3 and stage 4 write theirs when they start (`complete` false) and again when they end (`complete` true), so a folder of a run that stopped early still holds its settings; `provenance_stage3.mat`: `tags`, the recordings, IDs and groups of every band and inverse (stored as each finishes), and `subjects`, `ids`, `groups`, those of the last band and inverse, as earlier versions stored them (read `tags`) |

With `S.statistical_analysis = false` (features only) the folders of stage 4
hold, instead of the tables of the tests, `features_<family>.csv` in each
family's folder (id, feature, state, value: one row per recording, feature
and state; state 0 = a feature without states, and the covariate columns of
families that have them, e.g. `surrogate_variability`), `features_<matrix>.csv`
for the static families as always, the descriptive tables (e.g.
`state_free_features.csv`, `window_measures_by_state.csv`, `state_pieces.csv`,
`reliability.csv`, `static_reliability.csv`) and `summary.csv` (tag, family,
status "features only"; its columns are all text, so in MATLAB read it with
`readtable(file, 'Delimiter', ',')`: otherwise `readtable` can take `_` for
the delimiter); no `families.csv`, no `NBS/`. The PSD analysis writes
`values_*.csv` and no `Statistical analysis/`.

## Comparing two runs

`tools/compare_runs.m` asks whether the states of one run are those of
another: other settings, another band, measure, window length or atlas, or
another subset of the recordings. Each run's windows are those of its
measure `S.state_conn` (the debiased wPLI has windows of its own).

```matlab
A = struct('S', SA, 'band', 'alpha', 'name', 'main');      % SA, SB: each run's settings
B = struct('S', SB, 'band', 'alpha', 'name', '2 s windows');
T = compare_runs(A, B, 'comparison/2s');                    % add run_dir when the folder is not bns_run_dir(S)
```

Recordings are paired by name. **Maps**: B's states matched to A's by
|cos| (Hungarian assignment), with |cos| and the r of their state-specific
parts (map minus its run's mean map; whole maps all look alike when one
pattern dominates every window); when either run's maps are centred over
the edges (`S.clustering = 'kmeans_correlation'`), both runs' maps are
centred and normalised on the edges compared, so |cos| is the correlation
of the maps (column `centred`); with different atlases the finer run's
maps are averaged over the coarser regions when each lies inside one.
**Moments**: each window of A paired with the window of B that holds its
centre: adjusted Rand index and agreement of the matched states.
**Backfit**: A's maps applied to B's windows (same regions and measure).
**Recordings**: r of the coverage of the matched states. **Reliability**
of both runs (odd against even 10 s blocks). Writes `summary.txt`,
`maps.csv`, `windows.csv`, `coverage.csv`, `reliability.csv`. Two runs
can have close maps yet label the same moments differently, while the
coverage per recording stays reliable: ask the question at all three
levels (maps, moments, recordings).

To see whether the states replicate across sites or datasets: run stage 3
on each subset (a subject table of its recordings as `S.subs_info`, with
its own `S.run_name`), then `compare_runs(all, subset)` and
`compare_runs(subset 1, subset 2)`. Two subsets with no recording in
common are compared on the maps, the backfit (A's maps applied to B's
windows) and the mean coverage of the matched states over each run's own
recordings; the windows and the r of the coverage need recordings in
common and are left empty (NaN). When the maps cannot be compared either
(atlases that do not nest), there is nothing to match the states on and
`compare_runs` stops with `compare_runs:match`.

## Reproducibility

Every random step is seeded (`S.seed`; per-subject draws from the subject's
ID, so adding a recording does not change the others); parallel and serial
runs give the same results up to floating-point rounding (since 1.4.0 the
continuum test draws its sample of windows and each null from substreams of
their own, and the surrogates of `surrogate_variability` take theirs from
the recording's name, so these two differ from those of 1.3.0 with the same
seed); each stage saves
its settings, the toolbox versions and a summary (`provenance_*.mat`).
The keys hold the code and the toolboxes but not the MATLAB release or
its numerical libraries: outputs made under another release are reused.
The tests are run on R2026a for each release, and the GitHub workflow
(`.github/workflows/tests.yml`) runs them on R2024b, the oldest release
supported, and the latest.
Re-running is safe: stage 1 recomputes a recording when the recording
(with its .fdt/.eeg/.vmrk files), a stage 1 setting or the stage 1 code
changed, and skips it otherwise; stages 3 and 4 use the recordings of
`S.data` that have stage 1 outputs (a failed recording is left out with a
warning) and stop if those outputs were made with other settings or code;
the slow clustering is cached and redone only when the windows, the
settings or the clustering code (`3- Dynamic connectivity/fun/Clustering`)
change. When a change of the stage 1 code leaves its outputs unchanged
(a new measure, for instance), the fingerprints of the code before and
after it can be listed in `1- EEG source connectivity/equivalent_code.txt`,
so that outputs made with the former stay up to date; for a change of the
clustering code that clusters the same (a comment, for instance),
`3- Dynamic connectivity/fun/Clustering/equivalent_code.txt` does the same
for cached clusterings, with the stability, surrogate and continuum tests
cached with them (each file says how).

Outputs made with other settings are never replaced silently. Stage 1
stops when a recording's outputs in `S.results` were made with other
settings (a measure, the windows, the inverse, the head, ...; a change to
or from a default value counts too; outputs of another version of the
code or of the toolboxes, with the same settings, are recomputed as
before, and outputs of a version before 1.4.0, which stored no settings,
are recomputed with a warning): use one results folder (`S.results`) per
configuration of stage 1. A run with windows also stops before replacing
the outputs of a static-only run in the same folder. The PSD analysis, stage 3
with a `S.run_name`, and stage 4 store their settings with their outputs
(`provenance_*.mat`) and stop, naming the settings that differ, before
replacing outputs made with others. They store them when they start, so
this holds for the outputs of a run that stopped early too (the message
then says so), unless it stopped before writing any result (only its
settings and log: stage 3, no band's states finished): that folder is
replaced. Stage 4 warns when the states are those of a stage 3 run
that did not finish (`run_statistics:states_unfinished`). A variant of the statistics on the
same states and matrices (other covariates, comparisons or correlation
sets) goes next to them with `S.analysis_name` (`<run>/Analysis_<name>/`,
`Statistics/<run>_<name>/`, `PSD/<run>_<name>/`); `S.replace_outputs =
true` replaces them instead. A run again with the same settings replaces
its own outputs, as before. Stage 4 also stops when the states it would
test were made with other state settings than those of `S` (the run
folder of `S.run_name` holds another clustering).
