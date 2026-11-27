# Validation scripts

The simulations behind the tables of `docs/validation.md`, run against the
code of the repository they sit in (`validation_setup` puts the repository
root and the `fun` folder of its analysis stage, `4- Analysis` or
`3- Analysis`, at the top of the MATLAB path). Each script is a
MATLAB function whose help says which table it reproduces, its default
sizes (those of the documented numbers), its seeds, its run time and what
it prints. From any folder:

    addpath('<repository>/tools/validation')
    unequal_groups_table        % the documented sizes
    unequal_groups_table(50)    % a quick check: 50 simulations

The first argument of every script is the number of simulations
(`palm_comparison`, which has one dataset: the number of permutations).
The scripts print their results; nothing is written to disk.

Needs MATLAB with the Statistics and Machine Learning Toolbox;
`cluster_test_null` also needs the toolboxes of `setup_toolboxes`
(FieldTrip for the channel neighbours). The external references are
optional arguments: PALM for `palm_comparison`, PERMUTOOLS for check A of
`family_maxT_checks`; without them those parts are skipped with a note.
`correlation_test_table`, `adjusted_g_coverage`, `g_interval_coverage`, `cluster_test_null` and `nbs_null` use `parfor` on a
parallel pool that is already open (`parpool`); they never open one, and
without one (or without the Parallel Computing Toolbox) they run serially,
with the same results.

| Script | Reproduces (`docs/validation.md`) | Defaults | Run time (one core) |
|---|---|---|---|
| `unequal_groups_table.m` | "Unequal groups": the rows "z on its df" of the table, with permutations and with sign flips (`S.group_test`) | 8,000 datasets, 1,999 permutations or sign flips | about 2 min |
| `correlation_test_table.m` | "Correlations: the studentised slope": the table (null rejection, n 20–120) and the power figures after it | 2,000 datasets per row, 499 permutations or draws | about 3 min |
| `correlation_test_check.m` | the same section: the permutations of r against the studentised slope at n = 40, with and without a heteroscedastic feature and a covariate (no table) | 2,000 datasets per case, 499 permutations | under 1 min |
| `r_permutation_test_alternative.m` | the column "r, permutations" of that table: the permutation test of r, an alternative the pipeline does not use (called by the two scripts above) | | |
| `adjusted_g_coverage.m` | "Effect size with covariates": the table | 1,000 datasets per case, 1,000 bootstrap resamples | about 1 min |
| `g_interval_coverage.m` | "Effect size with covariates": the coverage of the percentile, BCa and noncentral t intervals of Hedges' g without covariates | 2,000 datasets per case, 2,000 bootstrap resamples | about 3 min |
| `family_maxT_checks.m` | "Multiple testing: the max-statistic family test": the checks A (against PERMUTOOLS), B1–B3 (calibration under the null) and C (the Simes–FDR rule against the max-statistic rule, single-step and step-down) | A 5 datasets, 19,999 permutations; B1, B2 1,000 studies, 499 permutations; B3 400 runs, 199 permutations; C 20 datasets per scenario, 9,999 permutations | about 25 min (C alone about 23) |
| `palm_comparison.m` | "Where the methods come from": G, df and p of `perm_ancova_maxT` against PALM ("On the same data PALM and the pipeline agree ...") | 20,000 permutations | about 5 min |
| `maxT_unequal_groups_null.m` | "Where the methods come from": the rows "z ..." of the table of family-wise error with unequal groups, with permutations and with sign flips | 2,000 datasets, 499 permutations or sign flips | about 2 min |
| `cluster_test_null.m` | "Sign flips and permutations under the null": the cluster test with FieldTrip's rules and the max-T over channels, equal and unequal groups, normal and skewed values, both nulls | 4,000 datasets per case, 1,000 permutations or sign flips | about 6 min with 6 workers |
| `nbs_null.m` | "Sign flips and permutations under the null": the family-wise error of the NBS (primary threshold 3.1, component extent, Freedman-Lane) with equal and unequal groups, with and without a covariate, normal and skewed values, both nulls | 400 datasets per case, 999 permutations or sign flips | about 1 hour with 6 workers |
| `paired_null.m` | "Sign flips and permutations under the null": the table of paired comparisons (normal, skewed values, a more variable second recording, skewed differences, a changing covariate; 8 to 40 subjects) | 4,000 datasets per case, 999 sign flips | about 2.5 min |
| `blocks_null.m` | "Sign flips and permutations under the null": the table of exchangeability blocks (two sites, balanced or confounded with the groups, with and without blocks and the site as covariate) | 2,000 datasets per case, 999 permutations | about 1.5 min |
| `validation_setup.m` | (helper: the paths, an open pool) | | |

The scripts run the pipeline's code. Rows of the documented tables that
describe alternatives the pipeline does not use (the raw t or G, sign
flips) are not reproduced, except the permutation test of r and the
Simes–FDR rule, which the scripts implement for the comparison. With the
defaults the scripts give the documented numbers.
