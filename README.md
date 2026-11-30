# EEGSourceStates — EEG source connectivity and brain network states

A MATLAB pipeline for resting-state EEG. From cleaned scalp recordings it
estimates the activity of cortical regions and measures their
connectivity, over the whole recording and in short sliding windows. It
groups the windows into recurring **brain network states**. It then
compares groups, or correlates with clinical scores, on:
- the states;
- how connectivity varies over time;
- the static connectivity;
- band power.

![From EEG recordings and a head model to sources in atlas regions, connectivity in sliding windows, brain network states (their networks descriptive), the labelled and smoothed states of each recording and their features (time, graph metrics, sequence), the static connectivity with its network measures, and power spectra, then group differences and correlations](docs/pipeline.svg)

| Stage | What it does | Main function |
|---|---|---|
| 1. Source connectivity | Each recording goes through eLORETA (or LCMV, wMNE) on the ICBM152 template head, giving 68 Desikan-Killiany regions (or another atlas). It is then band-passed. PLV, wPLI and AEC (also PLI, ciPLV, leakage-corrected AEC and PLV) are computed in sliding windows of 6 cycles and over the whole recording; the debiased wPLI by FieldTrip, with epochs of 6 cycles as trials, in windows of 60 cycles and over the whole recording. | `run_all` |
| 2. Power spectra | Welch spectra of every channel and region give absolute, relative and periodic (above the 1/f fit) power in eight bands, the 1/f exponent and offset, and the alpha peak frequency. These are compared between groups and correlated per channel and region, with cluster tests, and drawn as scalp and cortex maps. | `run_psd_analysis` |
| 3. Brain network states | The windows of all recordings go into modified k-means for 3–7 states. The number of states is chosen by split-half stability, then tested against phase-randomised surrogates and datasets without clusters. Every window is labelled. Per recording and state: duration, occurrence, coverage, transitions and graph metrics; per recording, the order of its states: memory, irreversibility, returns, entropy and syntax of the sequence (von Wegner et al.). | `compute_modkmeans_states_meta_crit` |
| 4. Statistics | Group comparisons (permutation ANCOVA) and correlations of the state features, the state sequences, the state-free variability of connectivity, the static connectivity (NBS on the edges, graph metrics, network blocks) and each recording's spectral profile. Each family is tested by its largest statistic (max-T) and the families of the run are adjusted over (Benjamini–Bogomolov). Figures show the states and the networks they change. | `run_statistics` |

`run_full_pipeline` runs the four stages in order. For static connectivity
only (no windows, no states), set `S.dynamic = false`. **EEGSourceFC**
(<https://github.com/PsyCoNeLab-HUB/EEGSourceFC>) is that mode packaged on
its own: the same code, with a template set up for static analyses.

**Contents:**
1 What you need · 2 Installation · 3 Try it · 4 Your study, step by step ·
5 Settings · 6 Outputs · 7 Limits · 8 Tests and validation ·
9 Reproducibility · More detail · How to cite · Licence

## 1. What you need

**Data**

- **Cleaned EEG recordings.** The pipeline does not remove artefacts or
  interpolate channels. Recordings must be continuous, with rejected
  stretches marked by boundary events, in any format FieldTrip reads.
  - Each continuous piece loses its edges to the filter. Pieces shorter
    than 6.6 s in alpha are dropped (theta 8.6 s, delta 16 s, other bands
    6 s).
  - An epoched file is cut at every epoch, so short epochs (e.g. 2 s)
    cannot be used: give the continuous recording.
- **Channel positions: usually nothing to provide.** Standard 10-20, 10-10
  and 10-05 labels are placed at their template positions. A cap with other
  labels (e.g. EGI's E1…E128) needs a channel file on the ICBM152 head; its
  leadfield is computed once, with OpenMEEG.
- **A subject table** (.csv, .tsv or .xlsx): one row per recording, with
  the ID, the group, the covariates and any scores to correlate. Without
  one, the table is built from the file names (`S.id_fields`; the groups
  from the start of the IDs).
- **Enough recordings.** In simulation, 16 per group found a planted
  group difference in the states after correction for multiple tests; 8
  per group did not.

**Software**

- MATLAB R2024b or later, with the Signal Processing and the Statistics and
  Machine Learning toolboxes.
  - Parallel Computing is optional: it gives the same results, faster.
  - The Optimization Toolbox is optional: with it the specparam fits (power
    spectra, spectral profile) use `fmincon`, without it `fminsearch` (as
    in Brainstorm and FieldTrip), and the fits can differ; the optimiser is
    part of the spectra's key.
  - On Windows, FieldTrip's compiled (MEX) files need Microsoft's Visual
    C++ 2010 Redistributable (x64); `setup_toolboxes` stops with this
    remedy when it is missing.
  - On Windows a path holds at most 259 characters. Stage 3's files lie
    up to about 180 characters below `S.results` (the run's folder alone
    is about 80, `S.run_name` replaces it), stage 4's up to about 260
    (figures named after long comparisons, correlation sets and features):
    keep `S.results` short (for example `C:\eeg`). Stage 3 stops before
    its clustering when one of its files would not fit.
  - Tested on macOS (Apple silicon) with R2026a; the GitHub workflow
    (`.github/workflows/tests.yml`) runs the tests on R2024b, the oldest
    release supported, and the latest, and once without the Parallel
    Computing Toolbox; a test skipped there for an unexpected reason
    fails the workflow (`docs/validation.md`).
  - Memory: each parallel worker held up to about 5.5 GB (resident
    memory, measured with 60 channels, 300 s at 1000 Hz, 15,002 sources
    and 68 regions), so `S.max_workers` × 5.5 GB, plus the MATLAB client,
    should fit in the free memory (about 12 workers on 96 GB; fewer
    during stage 3's surrogate test, below); stage 1 starts no more
    workers than the free memory holds at that size, and says so. The
    windows of a recording take windows × regions² × 8 bytes per measure
    while computed (fine atlases on long recordings: 360 regions over an
    hour need about 7 GB for the 6 s AEC windows alone); stage 1 warns
    (`connectivity:memory`) when they exceed half the free memory. Stage 3's continuum test
    starts as many workers as half the free memory allows at about 10
    copies of its sample each, and prints their memory.
  - Stage 3 keeps every window in memory and prints the most memory it
    needs, beside its workers, with a warning when that exceeds the free
    memory: about 24 GB for 136,000 windows of 68 regions (e.g. some 140
    recordings of 300 s at 1000 Hz in alpha), in the surrogate test,
    which holds about 14 GB of windows and 10.5 GB of region signals;
    9.4 GB without the test (`S.null_test.n_surrogates = 0`).
  - The statistics keep every test's statistic in each permutation for
    the step-down max-T of its family: 8 bytes × permutations × the
    family's tests, e.g. about 0.3 GB for 50,000 permutations × 68
    regions × 12 scores (a correlation set of the PSD analysis), about
    2 GB at 400 regions.
- Toolboxes (tested versions and details in `docs/toolboxes.md`):

| Toolbox | Used for | Needed for |
|---|---|---|
| [FieldTrip](https://www.fieldtriptoolbox.org) (commit 0beabe6, April 2023) | reading the files, eLORETA, LCMV | every run |
| [Brainstorm 3](https://neuroimage.usc.edu/brainstorm) (3.250107) | band-pass filters, region values | every run |
| [restingIAF](https://github.com/corcorana/restingIAF) (commit b25db38) | individual alpha frequency | the spectral profile (on by default), bands anchored on the IAF |
| modkmeans and calc_fitmeas ([Microstate EEGlab toolbox](https://github.com/atpoulsen/Microstate-EEGlab-toolbox)) | modified k-means, fit measures | stage 3 |
| [CVIK](https://github.com/adanjoga/cvik-toolbox) (commit 22382ec) | cluster validity indices | stage 3 |
| [Brain Connectivity Toolbox](https://sites.google.com/site/bctnet/) (2019-03-03) | graph metrics | stage 3 |
| *included:* [NBS](https://www.nitrc.org/projects/nbs) 1.2 (`4- Analysis/fun/NBS`, unchanged) | network-based statistic | stage 4 |

- Only for a cap with non-standard labels: [OpenMEEG](https://openmeeg.github.io). Install it either as
  command-line programs, or as the Python package (`pip install openmeeg
  scipy numpy`, then set `S.openmeeg_python` to that Python).
- Only for another head model: OpenMEEG, Brainstorm's whole folder and,
  for T1 MRIs, [SPM12](https://www.fil.ion.ucl.ac.uk/spm/) and
  [CAT12](https://neuro-jena.github.io/cat/) (Gaser et al. 2024);
  segmentations made by [FreeSurfer](https://surfer.nmr.mgh.harvard.edu/)
  (Fischl 2012) can be imported (see
  `docs/anatomy.md`).

## 2. Installation

1. **Folders.** Download or clone the repository
   (`git clone https://github.com/PsyCoNeLab-HUB/EEGSourceStates.git`),
   and put its folder and the toolboxes side by side:
   ```
   <project>/EEGSourceStates/    this folder
   <project>/Toolboxes/    fieldtrip-toolbox, brainstorm3, restingIAF, modkmeans,
                           BCT/2019_03_03_BCT, GitHub resources/cvik-toolbox-master
   ```
2. **Toolboxes.** From this folder, in a terminal (bash, git, curl, unzip,
   patch; on Windows, Git Bash):
   ```bash
   bash tools/fetch_toolboxes.sh            # all of them
   bash tools/fetch_toolboxes.sh --static   # only those of the static-only mode
   ```
   - The script puts the tested versions in `../Toolboxes`. FieldTrip is
     about 400 MB, so this can take up to half an hour.
   - Copies you already have can be used instead: put them on the MATLAB
     path, or set `S.toolbox_paths.<name>` to the toolbox's root folder
     (e.g. `S.toolbox_paths.brainstorm = '/apps/brainstorm3'`).
   - Brainstorm's whole folder must not be on the MATLAB path while the
     pipeline runs (Brainstorm started in that session, or its folders in
     the saved path): its own `process_fooof` would replace FieldTrip's
     copy, which the spectral fits use, and every fit would fail.
     `setup_toolboxes` stops when it finds it, with the remedy. The
     pipeline adds the two Brainstorm folders it uses itself.
3. **Check.** In MATLAB, from this folder:
   ```matlab
   addpath(pwd);  S = setup_toolboxes(pipeline_settings());
   ```
   This puts the code and the toolboxes on the path and stops with a list
   of anything missing. It also warns when a toolbox differs from the
   tested version (FieldTrip and Brainstorm: anywhere in the folders the
   pipeline uses).

## 3. Try it

```matlab
run_demo                                       % 16 + 16 simulated recordings, the four stages
run_static_demo                                % the same without states, over the whole recording
results = runtests('tests');  table(results)   % the tests (no data of yours needed)
```

`run_demo` simulates recordings with three planted states, a group
difference and a symptom correlation. It runs the pipeline on these files
and prints what was recovered (output in `simulated/demo/results/`). The
demo shows the states and the outputs; with 16 recordings per group it
does not show the power of a study.

## 4. Your study, step by step

### Step 1: recordings

Put the cleaned files in one folder (subfolders are fine, e.g. a BIDS
`sub-*/eeg/`).

| | |
|---|---|
| Files | EEGLAB, EDF, BDF and BrainVision (tested); FIF (read in a usability run, not in the tests); EGI `.mff` folders (found and keyed in the tests, not read from a recording). Data are converted to µV. Boundary events (EEGLAB `boundary`, BrainVision `New Segment`) and stretches of NaN cut a recording into pieces, which are filtered and windowed separately. Events marking bad data (`S.bad_events`, e.g. MNE's `BAD_` annotations) are removed. A band in which a recording keeps no piece long enough after the filter's edges are removed is left out of that recording (`bands_skipped`), not the recording (`docs/settings.md`, Files). EDF+D and BDF+D files (gaps between their data records) stop the run: export them as continuous data with each gap marked by a boundary event. |
| Channels | Matched by label (case, `EEG ` prefixes, `-REF` suffixes and T3/T4/T5/T6 = T7/T8/P7/P8 are handled). EOG, ECG, other and flat channels are left out. At least 16 channels (below 32: a warning). Re-reference recordings with mixed reference suffixes (C3-A2, C4-A1) first. |
| Caps | `'ASA_10-05_343'` takes any 10-20, 10-10 or 10-05 labels. Otherwise give a Brainstorm `channel_*.mat` or a CSV `label,x,y,z` in metres on the ICBM152 head (e.g. from `brainstorm3/defaults/eeg/ICBM152/`); positions that do not fit the head (mm or cm, off the scalp, a rotated cap) and a leadfield of the wrong sign or place stop the run before it is used. On a cap without 10-20 names, the channel sets named in 10-20 terms (posterior for the IAF, frontal, temporal) take the nearest electrodes. A recording whose labels are mostly of another system (BioSemi A1–H32, EGI E1…, numbers) stops with `'ASA_10-05_343'` rather than place its few 10-20 namesakes there: give its own channel file. |
| Head model | The ICBM152 template (default), another template, or one head per subject from T1 MRIs (`S.anatomy`, `tools/make_anatomy.m`, `docs/anatomy.md`). The cortex normals are taken as directions: normals not of unit length are normalised, with a warning, for the inverse and for the regions' sign flip. |
| Atlases | `'Desikan_Killiany_68'` (default), a Brainstorm scout file on the ICBM152 cortex, or an atlas by name (`'Destrieux'`, `'DKT'`, `'Schaefer_100_17net'`, ...). Network results need a region table such as `4- Analysis/DK68_networks.csv` (`S.network_table`). |
| Rates, lengths | Any. `S.core_start` and `S.core_duration` set the stretch of each file analysed; bad segments, flat or missing stretches and the trimmed edges of pieces are then removed from it, so the seconds analysed still differ between recordings (`analysed_s` in `stage1_summary.csv`). Connectivity estimates depend on the amount of data: compare it between groups. |
| IDs | One ID per recording, read from the file name (`S.id_regexp`). BIDS with sessions: put the session in the ID, e.g. `'^(sub-[^_]+_ses-[^_]+)'`, and the subject in a column of its own (paired comparisons). |

### Step 2: subject table

One row per recording. Any column names are allowed:

```
participant_id,group,age,sex,PANSS_pos
sub-01,control,24,f,n/a
sub-02,patient,27,m,18
```

- Any delimiter, and a decimal point or comma. `n/a` or an empty cell
  means missing.
- IDs are read as text (`001` stays `001`). An ID that matches no
  recording exactly is matched ignoring case, then leading zeros, then
  separators at the end (`sub-001_`), when the match is unambiguous; the
  matches are printed.
- Text columns used as covariates become indicators. List numeric codes
  of categories (site 1/2/3) in `S.categorical_covariates`; otherwise they
  enter as one linear covariate.
- Groups, subgroups and comparisons are conditions on the columns.
- Two recordings per subject (sessions, eyes open and closed): one row
  per recording, a column naming the subject and one naming the
  condition. A comparison with `pair_by` (the subject column) compares
  each subject's two recordings (below); a group comparison of such a
  table would count each subject twice (the table check warns when
  another comparison pairs the recordings by that column).
- One row per subject instead: `S.table_id_field` names the token of
  `S.id_fields` that holds the subject (each recording takes its
  subject's row), and `S.wide_by = 'time'` turns columns such as
  `MADRS T0` and `MADRS T1` into a column `MADRS` holding each
  recording's own value. Each run of the statistics and of the PSD
  analysis writes the table it used, one row per recording, to its
  folder (`subject_table_used.csv`; its fingerprint in the log and the
  provenance). Complete settings for
  one recording per subject (two groups compared) or two (one group,
  paired; or two groups, their changes compared), with one row per
  recording or per subject: [docs/subject_tables.md](docs/subject_tables.md),
  and as settings files in `examples/` (one per design).
- No table (`S.subs_info = ''`): `S.id_fields`, a regular expression
  with named tokens, reads the columns from the file names, e.g.
  `'(?<subject>sub-\d+)_ses-(?<time>\d)'` gives the columns `subject` and
  `time`. The groups come from the start of the IDs (or from a token
  named `S.group_column`); `S.groups = {}` puts every recording in one
  group. With a table, `S.id_fields` adds the columns it lacks.
- Sites or datasets with their own level and spread:
  `S.exchangeability_blocks` names their column. The group comparisons
  then permute the recordings within each block only, and each group in
  each block has its own variance (PALM's `-eb` and `-vg`). G then has
  PALM's degrees of freedom, fewer than without blocks (about 15 for two
  groups in two blocks of 35 recordings each, about 138 without), so
  each edge's z is lower and fewer edges pass the NBS threshold.

Paired and group × change comparisons:

```matlab
S.comparisons = struct('name', {'T1 - T0', 'patient - control'}, ...
    'A', {{'time', '==', 'T1'}, {'group', '==', 'patient'}}, ...
    'B', {{'time', '==', 'T0'}, {'group', '==', 'control'}}, ...
    'pair_by', {'subject', 'subject'}, ...                          % the subject column
    'change', {{}, {{'time', '==', 'T1'}, {'time', '==', 'T0'}}}, ...
    'covariates', {{}, {}});
```

- **Paired** (`pair_by`, no `change`): A − B within each subject. The
  differences are tested by sign flips (the one-sample t of the
  differences; every sign pattern when there are few subjects: exact).
  Effect sizes: `g` = g_av (the mean difference over the root mean square
  of the two conditions' SDs, Hedges-corrected, as the between-group g),
  and `d_z` (over the SD of the differences). `S.covariates` do not
  apply; the comparison's own `covariates` do (none by default). A
  covariate that changes between the two recordings enters as its
  change, not centred: `diff` is then the change at no change of the
  covariate, tested by Freedman–Lane sign flips (approximate). Subjects
  with one recording only are left out, and named. With 5 pairs or
  fewer no p can be below 0.05 (warned).
- **Group × change** (`pair_by` and `change`): each subject's change from
  the second condition to the first, compared between the subjects of A
  and of B as any group comparison (Welch-type G, `S.covariates`).
- The NBS, the PSD clusters, the group matrices and the figures follow
  the same units (pairs, or changes); the duration checks leave paired
  comparisons out.

### Step 3: settings

`pipeline_settings.m` is the template. Every value in it is the validated
default:
- alpha 7–13 Hz;
- windows of 6 cycles with 50% overlap;
- eLORETA, DK-68;
- PLV, wPLI and AEC, with states from wPLI;
- the number of states by stability;
- the surrogate and continuum tests;
- every stage-3 family.

The fields marked EDIT describe a study. Write a small function that
starts from the template and changes what differs. Save it in a folder of
your own, on the MATLAB path (kept apart from the pipeline, so that an
update replaces the pipeline's folder without it; the code fingerprint
that the statistics record counts only the pipeline's own files):

```matlab
function S = settings_mystudy()
S = pipeline_settings();
S.data          = '/data/mystudy/derivatives/cleaned';   % the recordings
S.file_pattern  = {'sub-*/eeg/*_eeg.set'};                % which files (may name subfolders)
S.id_regexp     = '^(sub-[^_]+)';                         % file name -> subject ID
S.core_duration = 300;                                    % seconds analysed per recording
S.montages      = {'ASA_10-05_343'};                      % standard labels
S.subs_info     = '/data/mystudy/participants.tsv';
S.id_column     = 'participant_id';
S.group_column  = 'group';
S.groups        = {'control', 'patient'};
S.comparisons   = struct('name', 'patient - control', ...
                         'A', {{'group', '==', 'patient'}}, 'B', {{'group', '==', 'control'}});
S.covariates    = {'age', 'sex'};
S.correlations  = struct('name', 'Symptoms', 'columns', '^PANSS_', ...
    'subjects', {{'group', '==', 'patient'}}, 'covariates', {{'age'}}, 'zero_as_missing', false);
end
```

A misspelled field stops the run and names the closest known field.
`examples/settings_openneuro.m` is a complete example on two public
OpenNeuro datasets of resting EEG
([doi:10.18112/openneuro.ds003944.v1.0.0](https://doi.org/10.18112/openneuro.ds003944.v1.0.0),
[doi:10.18112/openneuro.ds003947.v1.0.0](https://doi.org/10.18112/openneuro.ds003947.v1.0.0)):
recordings in two folders, two comparisons, and two sets of correlations
with clinical scores.

One example per design of the subject table, to copy and edit
([docs/subject_tables.md](docs/subject_tables.md) explains each
setting):

| File in `examples/` | Design | Subject table |
|---|---|---|
| `settings_bids.m` | one recording per subject (a BIDS dataset), two groups compared | one row per subject |
| `settings_one_row_per_recording_paired.m` | one group recorded at T0 and T1, paired: T1 − T0 | one row per recording |
| `settings_one_row_per_subject_paired.m` | one group recorded at T0 and T1, paired: T1 − T0 | one row per subject |
| `settings_no_subject_table.m` | one group recorded at T0 and T1, paired: T1 − T0 | none (from the file names) |
| `settings_group_by_change.m` | two groups recorded at T0 and T1, their changes compared (group × change) | one row per subject |

### Step 4: run

```matlab
addpath(pwd);  run_full_pipeline(settings_mystudy());
```

1. It checks the settings and toolboxes.
2. It reads the subject table and lists the recordings without a row, the
   rows without a recording, and the sample size of each comparison.
3. It runs stages 1 to 4 in order (connectivity, power spectra, states,
   statistics).

Results that are already up to date are reused, so after an interruption
the same command redoes only what is missing. Up to date means made by
the same code and settings from the same files (the content of every
input file is hashed, the leadfield and the specparam optimiser
included; not the sidecars and copies next to a recording that no reader
reads: `.json`, `.tsv`, `.bak`, `.orig`, `.old`, `.tmp`, `~`; BIDS sidecars
are not read: the rate, labels, units and events are the file's own), with every output asked for (the region time series of
`S.save_scouts` too); outputs of an earlier version of the code are
recomputed. A recording recomputed without `S.save_scouts` keeps the
region time series of an earlier run that belong to its new outputs,
without writing to them (they keep the record of the code that made
them), and removes the others. Outputs made with other settings are never replaced
silently: stage 1 stops (another configuration of stage 1 needs its own
`S.results`), the states of other settings go to a run folder of their
own (or, with the same `S.run_name`, stop), and the power spectra and the
statistics stop (`S.analysis_name` writes a variant next to them;
`S.replace_outputs = true` replaces them). The PSD analysis, stage 3 and
stage 4 store their settings when they start, so the outputs of a run that
stopped early are guarded too (one that stopped before writing any result
is simply run again). An error stops the run and says how to
resume:
- `run_full_pipeline(S, 'from', 3)` restarts at stage 3;
- `'to', 1` stops after stage 1;
- `'from', 2, 'to', 2` runs only the power spectra (`'1b'` is also
  taken as 2, with a warning).

At the end it prints the time of each stage, the recordings that failed,
and the files to check (step 5).

Some steps print little while they work. The PSD analysis prints a line
as each part of its figures is drawn, and one per map of every source
(`[3/22] vertex_absolute_eloreta_r_<set>_<scale>.png (40 s)`). These 3-D
figures take much longer on a computer without a graphics card
(`rendererinfo` says whether MATLAB draws in software). MATLAB's own
message "IdleTimeout has been reached. Parallel pool ... is shutting
down" only closes workers that were unused for 30 minutes. The run goes
on, and a later step starts the pool again.

Time on 8 workers:
- stage 1: about 10 s per recording and band;
- stage 3, with the default tests: about 36 hours for 136,000 windows
  (some 140 recordings of 300 s in alpha), and minutes for the demo.

Each stage can also be run on its own, so that its outputs can be checked
before the next one: `S = setup_toolboxes(settings_mystudy());` then
`run_all(S)`, `run_psd_analysis(S)`, `compute_modkmeans_states_meta_crit(S)`
and `run_statistics(S)`.

### Step 5: check, then read the results

**Stage 1.** Open `results/Connectivity/stage1_summary.csv`. It has one
row per recording, with:
- the status;
- the seconds, pieces and windows;
- the channels used, missing and flat;
- the noisiest channel's SD ratio (above 10: check the cleaning);
- `data_rank`: the number of independent signals left after cleaning
  and the average reference (each removed ICA component or interpolated
  channel lowers it; the rounding of data saved as 32-bit floats is not
  counted, nor that of files of integers);
- `quantisation_step`: for files of integers (EDF, BDF, BrainVision
  INT_16, or such a file converted to floats without further processing),
  the step of their values in µV (the largest of the channels; the log
  gives the range when they differ); its rounding is a noise in every
  channel, which would otherwise count as signal in a recording cleaned
  and then saved as EDF; each channel's rounding is measured against its
  own step;
- `measures_nan`: measures that could not be computed for that recording;
- `eloreta_iterations`, `eloreta_reldef`: eLORETA's iterations and the
  last relative change of its weights (about 3e-6 after FieldTrip's 21
  iterations on the shipped caps; above 1e-4: not converged, with a
  warning; check the leadfield or `S.eloreta_lambda`).

**Stage 2 (power spectra).** In `results/PSD/<run>/`:
1. `recordings.csv`: every recording should be `ok`, with a specparam fit
   R² above about 0.9 (`fit_r2_low_<level>`: the share of its fits below
   0.9, which are tested all the same unless `S.psd.min_r2` leaves them
   out, `fit_excluded_<level>`); `hf_temporal`, the muscle index (a
   warning when the groups differ in it: beta power and the exponent may
   then be muscle); `used_share`, the share of the
   analysed seconds inside the Welch segments (pieces shorter than
   `S.psd.segment` are not used; a warning below half); `line_hz` and `line_ratio` name a narrow line
   (mains or equipment) in the mean sensor spectrum, flagged from a ratio
   of 2 with a warning (`docs/psd.md`, "Line noise"); `near_fit_start`
   names the bands whose periodic power starts less than 2 Hz above the
   start of the specparam fit, where it depends on that start: repeat a
   periodic result of such a band with a later fit start (a warning,
   `docs/psd.md`, "Reading the measures").
2. `Statistical analysis/summary.csv` and `clusters.csv`.
3. The scalp and cortex maps in `figures/` (and in
   `figures/within_family/`, what is significant within its family only:
   exploratory, see below).
   Absolute regional power and the 1/f offset share one scale only when
   every recording has the same inverse operator (one head, the same
   channels, eLORETA or wMNE): otherwise a warning (`psd:absolute_scale`),
   and relative and periodic power, the exponent and the alpha frequency
   are the measures to read.
4. `region_power_check.csv`: how much of its sources' power each region's
   signal keeps; `region_point_spread.csv`: how much of each region's
   signal comes from its own sources (leakage from the rest of the cortex,
   cancellation inside the region); the maps of every source's power
   (`vertex_*.png`) are descriptive, not tested.

Details: `docs/psd.md`.

**Stage 3.** In `results/Connectivity/BNS analysis/<run>/Results/`, before
reading any state result:
- `k_criteria_*.csv`: the stability of each number of states and the
  one analysed (column `analysed`): the largest as stable as the best;
  when none reaches 0.6 (no stable states), the most stable, with a
  warning; with `S.k_rule = 'null_excess'`, the fewest states more stable
  than every null of the continuum test (columns `continuum_stability`,
  `null_stability_max`, `beats_nulls`), the tolerance rule's when none
  is, with a warning; and other numbers of states that are nearly as
  stable;
- `null_test_*.csv`: do the states fit the windows better than in
  phase-randomised surrogates? The surrogates keep the spectra and remove
  every change over time, including changes of power. So check the
  states' power (`window_measures`) before reading them as coupling, and
  which region signals carry it (`window_measures_by_state_regions.csv`,
  `state_region_power_<tag>.png`; with leakage, not necessarily the
  regions where the activity is: `region_point_spread.csv` of stage 2);
- `continuum_test_*.csv`: are the states clusters, or a partition of a
  continuum? If a continuum (a gain within the nulls), read the
  state-free features first; a gain above the nulls does not rule a
  continuum out (`docs/settings.md`);
- `states_checks_*.csv`: these checks in one row, with two more: whether
  k is the largest of `S.NCs` (a larger k may be as stable), and whether
  the states follow the recordings rather than time (Cramér's V of
  recording × state, and the share of recordings with 90% or more of
  their windows in one state: coverage then measures a static
  difference). Column `failed` names the checks that failed, each with
  a warning. Stage 4 tests the families of the states anyway, and copies
  the verdict into `summary.csv` and `families.csv` (`states_checks`).

**Stage 4.** In `.../<run>/Analysis/Statistical analysis/`:
1. The log lists the recordings in each comparison and correlation set,
   and the covariates used. If the run ended "Done with errors",
   `failures.csv` lists the steps that failed (a family, the NBS, a
   figure; the PSD analysis has its own, in `results/PSD/<run>/`); the
   others ran, and the adjustment over families covers only the families
   that ran. When only figures failed, the run ends "every result
   written, but N figure step(s) failed" instead: no table or test is
   missing. `S.stop_on_error = true` stops at the first failure instead,
   a figure's too. Each run of the statistics (and of the PSD analysis) starts from empty
   output folders, so every table, figure and log there is from that run.
2. `summary.csv`: tests and significant results per family (`status`
   "failed" for a family that failed).
   `families.csv`: the families selected by the adjustment over families,
   with `family_p_mc_low`, `family_p_mc_high`, the 95% interval of each
   `family_p` from the number of permutations (a family whose interval
   holds `S.alpha` × selected / families may be selected or not with
   another seed: more permutations settle it).
3. The tables in `<tag>/`. A family is one feature family and one
   comparison or correlation set. In each table:
   - `p_maxT_family` is the test's family-wise p over its family
     (step-down max-T: the strongest test against the family's largest
     statistic in each permutation, each next one against the largest of
     the tests not stronger than it);
   - `family_p` tests the family as a whole; the families of the run are
     selected on it (Benjamini–Hochberg: `family_selected`);
   - `p_bb` = `p_maxT_family` × families / families selected
     (Benjamini–Bogomolov), and `significant` = 1 when `p_bb` ≤ `S.alpha`;
   - `q_fdr`, the FDR q within the family, describes; it decides nothing.
   The figures in `figures/` are those of the significant tests. With
   `S.figures_within_family` (the default), those of the tests significant
   within their family only (`p_maxT_family` ≤ `S.alpha`, `significant` 0)
   are in `figures/within_family/`, with a `README.txt`: when no family
   has an effect, about `S.alpha` × families reach that by chance, so read
   them as leads, not results.
   Read the effect size `g` and its CI (bias-corrected and accelerated
   bootstrap) with every p, and each group's
   mean and SD (`mean_A`, `sd_A`, `mean_B`, `sd_B`). With covariates,
   `diff` is the adjusted difference and `g` its effect size (over the
   pooled SD of the raw values); `g_unadjusted` is the raw values' g. In
   a paired comparison `N_A` and `N_B` both count its pairs, `g` is g_av
   and the column `d_z` is added (empty for the other comparisons); in a
   group × change comparison the means are those of the changes. A
   correlation is tested with the slope over its HC3 standard error
   (`t_hc3`), more robust than r to a spread that changes with the score,
   and by default a restricted wild bootstrap (`S.correlation_test =
   'wild_bootstrap'`), which stays near `S.alpha` from 20 recordings when
   that spread changes; permutations (`'permutation'`) can then reject too
   often below about 100 recordings (`docs/validation.md`; stage 4 warns
   about extreme scores, `run_statistics:leverage`). With very few
   recordings the wild bootstrap's p values are coarse (2^(n − 1) distinct
   draws; warned, `run_statistics:wild_bootstrap_draws`); `r` is the
   (partial) correlation.
4. `reliability.csv`: features too noisy within a recording to compare
   groups. The static features have `static_reliability.csv` (window
   means: each measure's halves in blocks of at least 3 of its windows);
   a reliability needs both halves in at least half of the recordings,
   and the log names how many have them and why the others do not. The
   halves share no samples but are band-passed together (and, for the
   window mean, share the leakage correction of `aec_orth` and the
   symmetric orthogonalisation, fitted on the whole recording), so the
   reliability is a little inflated, most in the low bands.
5. The connectograms and brain views of the states in `Network
   visualization/` (`BNS_circular_*`, `BNS_brain_*`), and those of the
   NBS components: one colour per network (the shipped Yeo-7 colours;
   other networks' colours kept apart; each region keeps its network's
   colour in every view, also where the edges are coloured by sign); the legend under each gives the
   networks' full names, the edge colours and, under the connectograms,
   the key of the region labels. The states' edges are drawn on one scale
   in every panel of a row (connectograms) or figure (brain views), so a
   state with weaker edges looks weaker. In `BNS_network_blocks_*`, grey
   cells were not tested (a state in fewer than 3 recordings).

## 5. Settings

The main fields are below. All of them, and the reasons behind the
defaults, are in `docs/settings.md`.

| Field | Default | Meaning |
|---|---|---|
| `S.data`, `S.file_pattern`, `S.id_regexp` | `../Datasets`, `*.set` `*.edf` `*.bdf` `*.vhdr`, first token | the recordings, and how the subject ID is read from a file name |
| `S.srate`, `S.resample`, `S.core_start`, `S.core_duration` | any, none, 0, whole | expected rate, resampling, analysed stretch (s) |
| `S.montages`, `S.atlases`, `S.inv` | `ASA_10-05_343`, `Desikan_Killiany_68`, `eloreta` | cap, atlas, inverse method |
| `S.anatomy` | the shipped ICBM152 | another head, or one per subject (`docs/anatomy.md`) |
| `S.bands` | alpha 7–13 Hz | any number of bands; `S.individual_bands = true` anchors their edges on each recording's alpha frequency, with the windows and filter of the band at 10 Hz in every recording (`docs/individual_alpha_frequency.md`) |
| `S.conn`, `S.state_conn` | `plv`, `wpli`, `aec_orth`; `wpli` | the measures, and the one clustered into states (dwPLI: its windows of 60 cycles of the band centre, half overlapping, not smoothed by default, `S.minTime_dwpli`) |
| `S.state_matrix` | `'windows'` | each recording's matrix in a state: the mean of its windows, or `'pooled'`, one estimate over all their samples (phase measures; removes most of the short-window bias from the state matrices and their `Mean*` metrics; needs `S.save_scouts`) |
| `S.dwpli_epoch_cycles`, `S.dwpli_epoch_length` | 6 cycles, none | the epochs (trials) of dwPLI, in cycles of the band centre or in seconds; dwPLI's windows (60 cycles every 30 cycles) hold at least 10 of them (`docs/settings.md`) |
| `S.window_cycles`, `S.window_overlap`; `S.aec_window`, `S.aec_step`; `S.measure_windows` | 6 cycles, 0.5; 6 s, 0.5 s; none | windows of the phase measures (`S.window_length` in s instead; 2 s is the recommended sensitivity analysis) and of AEC; `S.measure_windows`: other windows for one measure, e.g. `struct('wpli', struct('window_length', 2))` (`docs/static_mode.md`) |
| `S.aec_orth_regression` | `'recording'` | the leakage regression of aec_orth's windows: over the recording, or `'window'` (each window's own, as ROInets' orthogonalisation of the window; leaves less leakage in the windows when the seed signal holds noise) |
| `S.NCs`, `S.k_selection`, `S.k_fixed` | 3:7, `'stability'`, none | numbers of states tested, how one is chosen, or a fixed one (named as the rule in the stage-3 log) |
| `S.k_rule` | `'tolerance'` | with the stability rule: the largest k within 0.02 of the most stable, or `'null_excess'`: the fewest states more stable than every null of the continuum test (the tolerance rule's k when none is; run folder `..._k-null_excess_...`; `docs/settings.md`) |
| `S.fit_windows` | `'all'` | the windows the states are fitted on: every window, or `'equal'` (or a number): the same number of each recording, drawn at random (seeded), every recording weighing the same in the maps; all windows labelled with the maps after (`docs/settings.md`) |
| `S.clustering`, `S.clustering_engine` | `'modkmeans'`, `'fast'` | how windows become states: modified k-means (polarity ignored) or `'kmeans_correlation'` (k-means with correlation distance, sign kept, k-means++ starts; stage 3 stops on a window with the same value on every edge); `'fast'` gives the toolboxes' labels from the same starts, `'toolbox'` runs them (`docs/settings.md`) |
| `S.null_test`, `S.continuum_test` | 19 surrogates, 19 nulls | the tests of the states (0 = no test) |
| `S.sequence_features`, `S.sequence_windows`, `S.sequence_surrogates` | on, `'shortest'`, 200 | Markov and information features of each recording's state sequence, raw and smoothed labels, tested as the families `sequence_raw` and `sequence_smoothed`; every recording cut to the shortest one's number of windows; first-order Markov surrogates of each recording for the syntax test, the null G and the bias correction of the entropy, returns and dwell ratio; `NonStationarity` is computed, not tested (`docs/settings.md`) |
| `S.subs_info`, `S.id_column`, `S.group_column`, `S.groups` | `participants.tsv`, `participant_id`, `group`, control/patient | the subject table (`''`: built from the file names) |
| `S.id_fields` | none | columns read from the file names (named tokens of a regular expression), added to the table or making it |
| `S.comparisons`, `S.covariates`, `S.categorical_covariates`, `S.correlations`, `S.covariate_sets` | patient − control, age, none, none, none | comparisons (conditions on the table's columns; `pair_by`: paired, with `change`: group × change, `covariates`: those of a paired comparison), covariates, correlation sets |
| `S.exchangeability_blocks` | none | column of the blocks (site, dataset): permutations within them, a variance group per group × block |
| `S.correlation_type`, `S.correlation_test` | `'pearson'`, `'wild_bootstrap'` | or `'spearman'` (ranks: for skewed scores); or `'permutation'` (exact when feature and score are independent, but above alpha below about 100 recordings when the spread of a feature changes with the score) |
| `S.group_test` | `'permutation'` | or `'sign_flip'`: the null of every group comparison (feature families, PSD clusters, NBS). Permutations are exact when the groups differ only in their mean, skewed or not; sign flips also when a group is more variable, but only for symmetric values |
| `S.statistical_analysis` | `true` | `false`: features only, in the statistics and the PSD analysis. Every family's features are written (`features_<family>.csv`; static ones `features_<matrix>.csv`; PSD `values_*.csv`) with the descriptive outputs, and nothing is tested (no comparison, correlation, NBS or adjustment over families). The subject table still gives the groups; with `S.analysis_name`, next to the main statistics |
| `S.n_perm`, `S.alpha`, `S.seed` | 10000, 0.05, 20261015 | permutations, level, seed of every random step |
| `S.static_measures`, `S.static_matrices`, `S.static_families` | the state measure; `full`; `global` | static connectivity: measures, matrices (`'full'`: each measure over the whole recording; `'window_mean'`: the mean of each measure's windows, also in a static-only run, biased upwards for phase measures and following band power (stage 4 warns once per run); both: `{'full', 'window_mean'}`; `docs/static_mode.md`) and feature families (also `networks`, `regions`, `power`) |
| `S.psd` | on, sensor and source, 8 bands; `S.psd.n_perm` = `S.n_perm`; `region_spectra` `'signal'`; `vertex_maps` true; `min_r2` `[]` (every fit used); `channel_share` 1 | the power spectra (`docs/psd.md`); its statistics have many families and may need more permutations (the log says how many); a region's spectrum from its signal or from the mean of its sources' PSDs; maps of every source's power (descriptive); `min_r2` leaves out the fit measures of poor specparam fits; `channel_share` below 1 (e.g. 0.9) keeps the channels that some recordings lack (NaN there; not in the cluster test) |
| `S.figures`, `S.figures_within_family` | on, on | figures of the significant results (statistics, PSD, states); those significant within their family only (exploratory) in `figures/within_family/`, with a `README.txt`, or (`false`) removed |
| `S.run_name`, `S.analysis_name`, `S.replace_outputs` | none, none, `false` | name of the run folder of stages 3 and 4 and of the PSD folder; a variant of the statistics next to the existing ones (`Analysis_<name>`); outputs made with other settings are kept and the run stops, unless `S.replace_outputs = true` (one `S.results` folder per configuration of stage 1) |
| `S.parallel`, `S.max_workers` | on, 8 | parallel computing (at most the computer's workers) |

## 6. Outputs

Everything is written to `results/`:
- stage 1: `Connectivity/cmats/<recording>/` and `stage1_summary.csv`;
- power spectra: `PSD/<run>/`;
- stage 3: `Connectivity/BNS analysis/<run>/Results/`;
- stage 4: `.../<run>/Analysis/` (`Analysis_<name>/` with
  `S.analysis_name`);
- a static-only run: `Statistics/<run>/`.

With `S.statistical_analysis = false` (features only), stage 4 and the PSD
analysis write the features of every recording without testing them:
`features_<family>.csv` in each family's folder (id, feature, state,
value), `features_<matrix>.csv` for the static features, `values_*.csv`
for the PSD, and `summary.csv` lists the families with status "features
only" (its columns are all text: in MATLAB, read it with
`readtable(file, 'Delimiter', ',')`). For example, to export the features
next to the main statistics:
```matlab
S.statistical_analysis = false;  S.analysis_name = 'features';
run_full_pipeline(S, 'from', 2)
```

Outputs made with other settings are kept: a run that would replace them
stops and names the settings that differ (`S.analysis_name` for a variant
of the statistics, another `S.results` folder for another configuration of
stage 1, or `S.replace_outputs = true`).

`provenance_*.mat` and `logs/` record the settings, toolbox versions and
summaries. Every file is described in `docs/outputs.md`, with
`tools/compare_runs.m`, which tells whether the states of two runs are the
same (any measure, the debiased wPLI too), including two subsets with no recording in common (two datasets or
sites: maps, backfit and coverage, no window-by-window comparison).

## 7. Limits

- **Cleaned data only.** There is no artefact removal: the data are
  average-referenced and flat channels are left out. Stretches removed by
  the cleaning must be marked by boundary events (`S.boundary_events`):
  joins without them are invisible, and the filters and the Hilbert
  transform run across them. Bands above about 30 Hz depend on the
  low-pass filter of the cleaning and on muscle activity, which the
  pipeline does not check.
- **Template head by default.** Everyone gets the ICBM152 head, cortex and
  electrode positions; this is not suitable for children. Individual heads
  from T1 MRIs are possible, with template electrode positions carried to
  each head.
- **Source leakage and data rank.**
  - With about 60 channels, a region's estimate mixes in its neighbours.
    wPLI ignores the zero-lag part, but neighbours of truly coupled regions
    can still show lagged coupling: read network results as "around these
    regions". The same holds for a region's power: stage 2 reports, per
    region, how much of its signal comes from its own sources and whether a
    source at its centre shows most in it (`region_point_spread.csv`,
    `docs/psd.md`); a large folded region active as a whole can almost
    cancel in its own signal. A second inverse (`S.inv`) helps to check a
    regional result.
  - Cleaning lowers the number of independent signals further (each
    removed ICA component or interpolated channel): the regions of a
    recording are mixtures of at most its data rank of signals
    (`data_rank` in `stage1_summary.csv`): with about 60 channels, always
    fewer than 68.
  - The leakage-corrected `aec_symorth` and `plv_symorth` need a data rank
    above the number of regions, and are NaN otherwise. Such recordings
    are left out of that measure's tests and group-matrix figures (the
    sample sizes are in the tables and the figure titles).
- **Filters and windows.** Neighbouring bands share an edge, and their
  filters overlap near it (theta 4–7 Hz and alpha 7–13 Hz both pass
  frequencies near 7 Hz): when one group's alpha is slower, part of it
  falls in theta (individual bands, `S.individual_bands`, follow each
  recording's alpha). With `S.filter_transition = 'window'` the window
  settings also set every band-pass filter, so a run with other windows
  changes the filters of every measure, AEC and dwPLI too. `S.minTime`
  counts windows, so its length in seconds differs between bands and
  measures, and AEC's windows (6 s every 0.5 s in every band) overlap by
  92%: dwell times and switches are not comparable between measures.
  dwPLI's trials are consecutive epochs: with a very sharp spectral peak
  (under about 1 Hz wide) its debiasing leaves a positive bias, which a
  group with sharper peaks would show as coupling (`docs/settings.md`,
  `dwpli_epoch_cycles`). With bands anchored on the IAF the windows are
  those of the band at IAF 10 Hz: theta and alpha keep their width, so
  the window mean's bias does not follow the IAF there, but delta and
  beta1, whose width follows the IAF, keep a bias that does (the
  statistics warn; `docs/individual_alpha_frequency.md`).
- **States are always found.** A number of states is chosen even when
  there are no clusters, so read the stability, surrogate and continuum
  tests first (`states_checks_*.csv`; column `states_checks` of the
  stage 4 tables). Reproducible states, and states above the continuum
  test's nulls, can still be a partition of a continuum. Only
  `S.state_conn` is clustered: the states of another
  measure need their own run of stages 3 and 4. Every window weighs the
  same in the clustering, so a group with more windows per recording
  shapes the maps more and its windows can fit them better (a warning,
  `states:windows_per_group`, when the groups' shares of the windows and
  of the recordings differ by more than 10 points; equal durations,
  `S.core_duration`, avoid it, or `S.fit_windows = 'equal'`: the states
  are then fitted on as many windows of each recording as the shortest
  has, drawn at random, and every window is labelled with them after).
  Coverage sums to 1 over
  the states, so its group effects are not independent across states.
  A state a recording never visits has no duration (NaN): the recording
  is left out of that state's duration tests (`N_A`, `N_B` in each row),
  so when the groups differ in coverage, those tests compare the
  recordings that visit the state. Durations and occurrences count the
  segments that start and end inside a continuous piece, so a recording
  cut into more or shorter pieces (boundaries, removed stretches) has
  shorter durations with the same dynamics: `state_pieces.csv` gives the
  pieces per recording, with a warning when the groups differ.
- **State features from windows keep the window bias.** The states are
  clusters of short windows, so every feature computed from the windows'
  matrices (each recording's mean matrix in a state and its graph metrics,
  the language and network strengths of the states) carries the bias of
  the window mean for phase measures (wPLI, ciPLV, PLV, PLI): positive
  without coupling and following band power (`docs/static_mode.md`, "Which
  matrix for phase measures"). The static analyses avoid it with the
  whole-recording matrices (the default), the state features cannot: a
  group difference in such a feature may be one in band power. Read it
  with the band power of stage 2, given as a covariate if needed, and with
  the whole-recording results. `S.state_matrix = 'pooled'` computes each
  recording's matrix in a state as one estimate over all the samples of
  its windows in that state (as FieldTrip's wPLI over trials), which
  removes most of the bias from the matrices and the `Mean*` graph and
  language metrics; their SDs and CVs remain the windows' spread, and the
  states and their labels are those of the windows. Coverage, duration, occurrence and the
  sequence features count labels rather than matrix values (the labels
  still come from the same windows).
- **State maps are not validated.** The simulations recover which state
  each window is in (84–92% of the windows in the six-recording test, 89%
  in the 16 + 16 study), not what the states look like: the recovered maps
  resembled the planted networks weakly (r 0.08–0.32 per state, against
  −0.21 to 0.03 with the channel labels shuffled; `docs/validation.md`,
  Simulations). Read a state's strongest network (the figures,
  `state_network_contrast`) as a description; its network-label tests
  (random and spin nulls) ask only whether the edges that define the
  state gather in a network.
- **Networks of the regions.** Each DK-68 region takes the Yeo-7
  network holding most of its vertices (`DK68_networks.csv`:
  `rsn_yeo7_fraction`, every network's share in `frac_*`). Ten regions
  hold less than half in theirs (both caudal anterior cingulates 0.44,
  posterior cingulate 0.36 left and 0.32 right, supramarginal left 0.33,
  inferior temporal 0.41 left and 0.498 right, inferior parietal right
  0.43, pars opercularis left 0.47, superior temporal left 0.48), and 6 of
  the 34 left-right pairs fall in different networks (banks of the STS,
  caudal middle frontal, inferior temporal, medial orbitofrontal,
  posterior cingulate, superior temporal). A network result carried by
  these regions says less about that network: check the regions behind
  it.
- **Signed measures.** AEC and dwPLI can be negative. The graph and
  language features of the states use the positive part of each matrix
  (for dwPLI stage 3 saves the language features, but stage 4 neither
  tests nor reports them: their positive part is noise around 0); the static
  families use it for AEC, with a warning when more than 5% of the edges
  are negative in the median recording (`static_analysis:negative_edges`:
  that part grows with the noise of the estimate), but dwPLI's signed
  weights (its strength only: centred on 0 without coupling, its positive
  part is biased upwards by the noise; `docs/static_mode.md`). The laterality
  of a near-empty network swings between −1 and 1. The coefficients of
  variation of the state-free features use the absolute mean, those of
  stage 3 the signed mean (the same for its non-negative measures); those
  of a measure or index centred on 0 (dwPLI's `cv_conn`, the
  laterality's) are not tested.
- **Sequences of overlapping windows.** The windows overlap by half, so a
  state's run of one or two windows is in part the overlap, and the
  memory and dwell times of the raw labels reflect the overlap as well as
  the brain. The smoothed labels have few switches, usually too few for
  the syntax test.
- **Designs.** Two-group contrasts with linear covariates, paired
  comparisons of two recordings per subject, the group × change
  interaction of a 2 × 2 mixed design, and correlations. There are no
  models for more than two groups or two conditions at once (no omnibus
  F: each pair is its own comparison, its covariates estimated from that
  pair), multi-df contrasts, other interactions (group × age), one-sided
  tests, or correlations with a change; a group comparison and a
  correlation assume one recording per participant (the table check warns
  when a subject column shows otherwise).
- **Statistics.**
  - Unequal groups: each statistic is turned into z on its own degrees of
    freedom before counting, so a small group much more variable than the
    other (8 vs 30, 3 × the SD) gives about nominal rates per test (0.041
    at 0.05, 0.007 at 0.01). The family-wise error of a few columns was
    0.07 at 0.05 (10 vs 25), possibly more in larger families when the
    groups' columns also differ in correlation; Freedman–Lane permutations with
    covariates are slightly liberal at strong imbalance (about 0.055 at
    0.05) (`docs/validation.md`, Unequal groups). The NBS is more
    affected: with a group 3 times as variable its family-wise error was
    0.19 at 0.05 (10 vs 30). `S.group_test = 'sign_flip'` (the
    residuals times random signs, PALM's `-ise`) holds these near 0.05
    when the values are symmetric, but rejects too often when they are
    skewed, as connectivity edges are (NBS with equally variable groups
    of 10 and 30: 0.12, permutations 0.045), so permutations stay
    the default (`docs/validation.md`, Sign flips and permutations under
    the null).
  - A family can be selected only when 1/(`S.n_perm` + 1) ≤ `S.alpha` /
    families; the log says how many permutations a run needs. The decision
    inside a family is family-wise: an effect spread thinly over many
    tests, none strong, is better found by the cluster tests (PSD) or by
    fewer, broader features.
  - The adjustment over families (Benjamini–Bogomolov) is guaranteed for
    independent families; the families of a run share recordings and
    measures, so report the number of families F and selected R
    (`families.csv`) with the results.
  - That adjustment covers the families of one call of
    `run_statistics`: a run per state measure is a universe of its own,
    and the static families are tested again in each (with other F and
    R, so other `p_bb`: report those of one run). Band power and the
    spectral profile tested in stage 4 (families `power`, `spectral`)
    are adjusted apart from the PSD analysis, which tests band power
    too: the same question under two adjustments, so name the one
    reported.
  - Exploratory, outside that adjustment: the NBS (`p_both` is corrected
    over the edges of one comparison only: 30 NBS at 0.05 give about 1.5
    false components; `q_run`, Benjamini–Hochberg over the components of
    every NBS of the run, in each `NBS_<matrix>.csv`, also one without
    components, and `NBS/components.csv`; a file with components but no
    `p_both` is left out with a warning) and the network enrichment. The PSD clusters
    are decided like the other tests, in the adjustment over families
    (`cluster_p_bb`); their Benjamini–Hochberg `cluster_q` is descriptive.
  - The permutation p values have a floor of 1/(`S.n_perm` + 1): with
    fewer than about 10 permutations beyond a family's threshold the log
    warns that the decision rests on few permutations (`resolution_note`),
    before the tests (from the families counted then, at most) and at the
    end (the families tested).
  - Recordings left out (a failed recording, no alpha peak with
    `S.iaf.no_peak = 'exclude'`, an aperiodic fit or alpha peak missing in
    the PSD) are counted per group in the log, with a warning when the
    groups lose different shares (Fisher's exact test, p < 0.05): the
    groups then differ in who is analysed. Stage 1's counts are also in
    `stage1_group_counts.csv`, and stage 1's and the PSD's in their
    provenance files. The run goes on: it does not stop when groups lose
    different shares.
  - The global family's Strength, ClustCoeff and CPL can be close to
    copies of each other in dense weighted matrices: the family is then
    nearly one feature.
  - The split-half reliability compares interleaved blocks of one session:
    an upper bound of test-retest reliability.
- **Running.** There is no file locking: two MATLAB sessions must not
  write to the same `S.results` at once (the stage 1 summary, the PSD
  spectra and the stage 3 caches are rewritten). The PSD analysis
  computes its sources from `S`: run it with the settings of stage 1. In
  a run with several inverse methods, one that fails fails the recording
  for all of them.
- **Not for** MEG, intracranial or task data analysed as events.

## 8. Tests and validation

After installing, run the tests from this folder to check your setup
(30–80 minutes; no data of yours needed):

```matlab
results = runtests('tests');  table(results)
```

The tests that read recordings use cleaned copies of eight recordings of
the OpenNeuro example (ds003944) when they are where
`tests/dev_settings.m` expects them (`tests/example_recordings.m`), and
simulated stand-ins with the same names, channels and sampling rate
otherwise: no private data are needed. A test whose reference toolbox
(PALM, PERMUTOOLS, ROInets, ...) is not installed is skipped, not failed;
`docs/validation.md` says where to put them. The leadfield of a new cap
(`test_anatomy`: minutes and about 7 GB of memory) and the check of the
shipped tangential gain (`test_tangential_gain`) are computed only when
the environment variable `OPENMEEG_PYTHON` names a Python with OpenMEEG's
package.

The methods were checked against reference toolboxes (Brainstorm,
FieldTrip, PALM, ROInets, PERMUTOOLS, the Microstate EEGlab toolbox), on
simulations with planted effects and on recordings of the OpenNeuro
example: see `docs/validation.md`. The
simulations behind its tables of the statistics are in `tools/validation/`,
one MATLAB function per table, which reproduces it with the documented
seeds and sizes (`tools/validation/README.md`).

## 9. Reproducibility

- Every random step is seeded (`S.seed`).
- Parallel and serial runs agree up to rounding.
- Each stage saves its settings, toolbox versions and summary.
- Re-running is safe:
  - stage 1 recomputes a recording only when the recording, a stage 1
    setting or the stage 1 code changed;
  - stages 3 and 4 stop if stage 1's outputs were made with other settings
    or code (not one failed family per output: the adjustment over
    families would cover fewer families); a recording whose stage 1
    failed after some bands were saved is left out of every band;
  - the clustering is redone when the windows, the settings or the
    clustering code change;
  - the surrogates of stage 4's `surrogate_variability` are cached per
    recording and computed again only when its stage 1 outputs, the
    measure, the seed, the number of surrogates or their code change;
    each recording's random stream follows from its ID, so adding or
    leaving out recordings does not redraw the others';
  - stage 4 stops when the states were made from other recordings, IDs or
    groups than the current subject table gives (`run_statistics:states_recordings`),
    and the region time series are read only with the stage 1 outputs of
    the same run (`check_scouts`).
- Version 1.4.0 changed two random draws: the continuum test draws its
  sample of windows and each null from substreams of their own, and the
  surrogates of `surrogate_variability` take their substream from the
  recording's name. With the same seed, these two give other values than
  in version 1.3.0.
- Version 1.4.0 changed wMNE with the normal orientation (the default):
  each source's depth weight now comes from its gain in three
  orientations, as in Brainstorm's minimum norm and MNE-Python, not from
  its gain along the normal (`docs/validation.md`), so wMNE's outputs
  differ from version 1.3.0's; eLORETA's and LCMV's do not.
- Version 1.4.0 gives the bias-corrected and accelerated (BCa) bootstrap
  CI of `g` and `g_unadjusted`, not the percentile CI, which covered as
  little as 90% instead of 95% in groups of 10–30 (`docs/validation.md`,
  Effect size with covariates): their CIs differ from version 1.3.0's,
  `g` itself does not.
- Version 1.5.0 gives step-down max-T p values: `p_maxT` and
  `p_maxT_family` (and `p_bb`, which follows from `p_maxT_family`), the PSD
  analysis's included, are equal to or smaller than version 1.4.1's
  single-step ones. `family_p` and the selection of the families are
  unchanged; in a selected family more tests can be significant.
- Version 1.5.0 keeps the recordings in the same order in every test of a
  family. In version 1.4.1 a recording without a value for the family's
  first channel, region or measure (no alpha peak there, for example) came
  last, so the family's other tests drew other permutations: with the same
  seed, the p values and bootstrap CIs of such families (in the PSD
  analysis and the spectral profile) differ from version 1.4.1's within
  Monte Carlo error; `g` does not.
- Version 1.5.2 changes figures, and a few outputs. With
  `S.exchangeability_blocks`, the NBS's `edges_<comparison>_<matrix>.csv`,
  `enrichment_<matrix>.csv` and edge figures give the test's own statistic
  (variances per group and block), not one computed without the blocks;
  without blocks they are unchanged. In a network table, a blank cell and
  "other" in any case are no network in `RSN_profile_<tag>.csv` and
  `state_network_contrast_<tag>.csv` too, as in the figures (before, only
  "Other" was left out). The PSD analysis's figures, the g columns of
  `region_power_check.csv` and the means, g and r of
  `vertex_values_<inverse>.mat` take only the recordings its tests use (a
  group of `S.groups`); they change only when the table holds others.

## More detail

- `docs/settings.md`: every setting, the window length, the filters, the
  individual bands.
- `docs/outputs.md`: every output file; comparing two runs.
- `docs/psd.md`: the power spectra (stage 2).
- `docs/static_mode.md`: the static-only mode.
- `docs/anatomy.md`: another head model.
- `docs/individual_alpha_frequency.md`: the individual alpha frequency and
  anchored bands.
- `docs/toolboxes.md`: toolbox versions and the version check.
- `docs/validation.md`: the tests, the simulations, the validation on real
  data.
- `docs/references.md`: the papers to cite, with their DOIs.

## How to cite

Cite EEGSourceStates as given in `CITATION.cff` (on GitHub: "Cite this
repository"):

> Aubonnet R (2026). *EEGSourceStates: EEG source connectivity and brain network
> states.* Version 1.5.2, MATLAB software.
> <https://github.com/PsyCoNeLab-HUB/EEGSourceStates>

Please also cite:
- the code it was built from: [var-EEG-FC](https://github.com/sahar-allouch/var-EEG-FC)
  (Allouch et al. 2023) for stage 1, and [dynCogPD](https://github.com/judytabbal/dynCogPD)
  (Duprez et al. 2022; [Joan Duprez's fork](https://github.com/jduprez/dynCogPD)) for the
  windows, the states and their features;
- the toolboxes it calls: FieldTrip, Brainstorm, OpenMEEG, the Microstate
  EEGlab toolbox, CVIK, the Brain Connectivity Toolbox, NBS, restingIAF,
  ROInets;
- the methods you report: the inverse solution, the connectivity measure,
  the states, the statistics.

`docs/references.md` gives each of them with its paper and DOI.

## Licence

GPL-3.0-or-later for the project's own files; the files taken from
Brainstorm are GPL-3.0, so the whole is distributed under GPL-3.0. The
full text is in `LICENSE`; `LICENSE.md` adds the notices of the
third-party code and data included here, among them the ICBM152
template's copyright notice and the HCP data use terms of the HCP-MMP1
atlas (stored in the cortex file, not used by default).
