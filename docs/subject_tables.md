# Subject tables: one row per recording or per subject, paired or not

The statistics and the PSD analysis read the subject table (`S.subs_info`: `.csv`, `.tsv` or `.xlsx`) and join it to
each recording by its ID. This page gives complete settings for the usual designs:

| Design | One row per recording | One row per subject | No subject table |
|---|---|---|---|
| One recording per subject, two groups compared | [Example 1](#example-1-one-recording-per-subject-groups-compared) | (the same table) | |
| One group recorded twice (T0 and T1), paired: the change T1 − T0 | [Example 2](#example-2-one-group-recorded-twice-one-row-per-recording-paired) | [Example 3](#example-3-one-group-recorded-twice-one-row-per-subject-paired) | [Example 4](#example-4-one-group-recorded-twice-no-subject-table) |
| Two groups recorded twice, the change compared between them (group × change) | (Example 5's settings without `S.table_id_field` and `S.wide_by`) | [Example 5](#example-5-two-groups-recorded-twice-the-change-compared-between-them) | |

Two recordings of the same subjects are compared as pairs (`pair_by`): a group comparison of the recordings of both
time points would count each subject twice. To compare groups at one time point only, select its recordings with a
condition on the time (the design of Example 1).

Each example is also a settings file in `examples/`, to copy and edit: Example 1 `settings_bids.m` (the same design
on a BIDS dataset), Example 2 `settings_one_row_per_recording_paired.m`, Example 3
`settings_one_row_per_subject_paired.m`, Example 4 `settings_no_subject_table.m`, Example 5
`settings_group_by_change.m`. `examples/settings_openneuro.m` is a whole study (one recording per subject, two
datasets).

Examples 2 to 5 use the same made-up recordings, in `S.data`, every patient recorded before (T0) and after (T1) a
treatment:

```
sub-001_T0_eeg.set   sub-001_T1_eeg.set
sub-002_T0_eeg.set   sub-002_T1_eeg.set
...
```

Example 1 has one file per subject (`sub-001_eeg.set`, ...); in Example 5 each patient had an active or a sham
treatment. The other settings are those of `pipeline_settings.m`.

## How a recording finds its row

- **The recording's ID** is the first token of `S.id_regexp` on its file name (without the extension). With two
  recordings per subject the ID must tell them apart: `'^(sub-\d+_T\d)'` gives `sub-001_T0` and `sub-001_T1`.
- **Columns from the file names**: `S.id_fields`, a regular expression with named tokens, adds one column per token
  (those the table does not have): `'(?<subject>sub-\d+)_(?<time>T\d)'` adds `subject` (`sub-001`) and `time` (`T0`).
  Tokens that are all numbers become numeric columns (`(?<session>\d)` gives 0, 1, ...).
- **One row per recording** (default): the table's ID column (`S.id_column`) holds the recordings' IDs.
- **One row per subject**: `S.table_id_field` names the token of `S.id_fields` that holds the subject, and the
  table's ID column holds the subjects. Each recording takes the row of its subject. The table used is then one row
  per recording, with the column `subject` (as in the file names).
- **Columns per time point** (either kind of table): `S.wide_by` names a token of `S.id_fields`, e.g. `time`. A
  column whose name ends with a space, `_`, `-` or `.` and a value of that token in the file names (`MADRS T0`,
  `MADRS_T1`) gives a column `MADRS` holding each recording's own value: `MADRS T0` for the T0 recordings, `MADRS T1`
  for the T1 recordings. The original columns are kept.
- **Matching**: the table's IDs are matched to the recordings exactly; an ID without an exact match is then matched
  ignoring case, then also leading zeros (`sub-1` for `sub-001`: Excel drops them), then also separators at the end
  (`sub-001_` for `sub-001`). A loose match is made only when it is one to one, and every one is printed. A time
  value in a column name is matched exactly, then ignoring case and leading zeros (`MADRS 1` for the value `01`).
- **The run stops** when: two rows have the same ID; with one row per subject, a subject of the file names matches
  two rows (loosely) or two subjects match one row; the table already has a column `MADRS` next to `MADRS T0` and
  `MADRS T1` (rename one: otherwise `MADRS` would not be each recording's own value); two columns give the same
  value and time (`MADRS T0` and `MADRS_T0`).
- **Missing values**: a recording without a row is left out of the analyses that use the table (listed); a recording
  whose time has no column (`MADRS T2` absent) has `MADRS` missing.
- **The table used**: with `S.table_id_field` or `S.wide_by`, each run of the statistics and of the PSD analysis
  writes the table it actually used (one row per recording) to its own folder, `subject_table_used.csv` (in
  `Statistical analysis/` of the statistics; in `results/PSD/<run>/`), and its fingerprint (a hash of the table and
  of the two settings) to its log and its provenance file (`subject_table_used`). With both options off nothing is
  written: the table is `S.subs_info` itself. `check_subject_table` prints what it matched and which columns it took
  per time point. Check them before reading any result.

## Example 1: one recording per subject, groups compared

`participants.tsv` (tab-separated):

```
participant_id  group    age  MADRS
sub-001         patient  34   28
sub-002         control  29   n/a
```

```matlab
S.data          = '/path/to/recordings';             % sub-001_eeg.set, sub-002_eeg.set, ...
S.file_pattern  = {'*_eeg.set'};
S.id_regexp     = '^(sub-\d+)';                      % recording ID = subject
S.subs_info     = fullfile(S.data, 'participants.tsv');
S.id_column     = 'participant_id';
S.group_column  = 'group';
S.groups        = {'control', 'patient'};            % reference group first
S.comparisons   = struct('name', 'patient - control', ...
    'A', {{'group', '==', 'patient'}}, 'B', {{'group', '==', 'control'}});
S.covariates    = {'age'};
S.correlations  = struct('name', 'Symptoms', 'columns', '^MADRS$', ...
    'subjects', {{'group', '==', 'patient'}}, 'covariates', {{'age'}}, 'zero_as_missing', false);
```

## Example 2: one group recorded twice, one row per recording, paired

The change from T0 to T1 in every patient (sign flips of the differences), and the symptoms at each time point.
`subjects.csv`:

```
ID,subject,time,age,MADRS
sub-001_T0,sub-001,T0,34,28
sub-001_T1,sub-001,T1,34,15
sub-002_T0,sub-002,T0,29,31
sub-002_T1,sub-002,T1,29,22
```

```matlab
S.data          = '/path/to/recordings';             % sub-001_T0_eeg.set, sub-001_T1_eeg.set, ...
S.file_pattern  = {'*_eeg.set'};
S.id_regexp     = '^(sub-\d+_T\d)';                  % recording ID: subject and time
S.subs_info     = fullfile(S.data, 'subjects.csv');
S.id_column     = 'ID';
S.group_column  = 'time';                            % the groups are the two time points
S.groups        = {'T0', 'T1'};                      % reference first
S.comparisons   = struct('name', 'T1 - T0', 'A', {{'time', '==', 'T1'}}, 'B', {{'time', '==', 'T0'}}, ...
    'pair_by', 'subject', 'change', {{}}, 'covariates', {{}});
S.covariates    = {};
S.correlations  = struct('name', {'Symptoms at T0', 'Symptoms at T1'}, 'columns', {'^MADRS$', '^MADRS$'}, ...
    'subjects', {{'time', '==', 'T0'}, {'time', '==', 'T1'}}, 'covariates', {{'age'}, {'age'}}, ...
    'zero_as_missing', {false, false});
```

- `pair_by` names the column of the subject; a subject with a recording on one side only is left out of the pairs
  (named). The effect sizes are `g_av` and `d_z`.
- A paired comparison uses its own `covariates` (none here), not `S.covariates`; a covariate that changes between
  the two recordings enters as its change (e.g. `'covariates', {{'dose'}}`).
- Without `pair_by` the comparison would treat the two recordings of a subject as independent groups, and its
  p-values would not be valid.
- The columns `subject` and `time` may be left out of the table: `S.id_fields = '(?<subject>sub-\d+)_(?<time>T\d)'`
  reads them from the file names.

## Example 3: one group recorded twice, one row per subject, paired

The design of Example 2, from a table with one row per subject and the symptom score per time point.
`subjects.csv`:

```
ID,age,MADRS T0,MADRS T1
sub-001,34,28,15
sub-002,29,31,22
```

```matlab
S.data           = '/path/to/recordings';
S.file_pattern   = {'*_eeg.set'};
S.id_regexp      = '^(sub-\d+_T\d)';                 % recording ID: subject and time
S.id_fields      = '(?<subject>sub-\d+)_(?<time>T\d)';   % columns subject and time from the file names
S.table_id_field = 'subject';                        % the table has one row per subject
S.wide_by        = 'time';                           % "MADRS T0", "MADRS T1" give MADRS
S.subs_info      = fullfile(S.data, 'subjects.csv');
S.id_column      = 'ID';                             % here: the subjects
S.group_column   = 'time';                           % the column made from the file names
S.groups         = {'T0', 'T1'};
S.comparisons    = struct('name', 'T1 - T0', 'A', {{'time', '==', 'T1'}}, 'B', {{'time', '==', 'T0'}}, ...
    'pair_by', 'subject', 'change', {{}}, 'covariates', {{}});
S.covariates     = {};
S.correlations   = struct('name', {'Symptoms at T0', 'Symptoms at T1'}, 'columns', {'^MADRS$', '^MADRS$'}, ...
    'subjects', {{'time', '==', 'T0'}, {'time', '==', 'T1'}}, 'covariates', {{'age'}, {'age'}}, ...
    'zero_as_missing', {false, false});
```

The table used (`subject_table_used.csv` in the folders of the statistics and of the PSD analysis), one row per
recording:

```
ID,subject,age,MADRS T0,MADRS T1,MADRS,time
sub-001_T0,sub-001,34,28,15,28,T0
sub-001_T1,sub-001,34,28,15,15,T1
sub-002_T0,sub-002,29,31,22,31,T0
sub-002_T1,sub-002,29,31,22,22,T1
```

It is the table of Example 2 with two more columns: the comparison and the correlations give the same results.
`pair_by = 'subject'` is the column made from the file names, the same for both recordings of a subject.
`'^MADRS$'` selects the per-recording column only; `'^MADRS'` would also test `MADRS T0` and `MADRS T1` against
every recording's features. A score that changes between the recordings can be a paired covariate through its
per-recording column (`'covariates', {{'MADRS'}}`: it enters as its change, T1 − T0).

## Example 4: one group recorded twice, no subject table

Without a table (`S.subs_info = ''`) the table is built from the file names: one row per recording and the columns
of `S.id_fields`. The groups are the values of the token named as `S.group_column`, here the time. The design of
Example 2 without the scores:

```matlab
S.data          = '/path/to/recordings';             % sub-001_T0_eeg.set, sub-001_T1_eeg.set, ...
S.file_pattern  = {'*_eeg.set'};
S.id_regexp     = '^(sub-\d+_T\d)';
S.subs_info     = '';
S.id_column     = 'ID';
S.id_fields     = '(?<subject>sub-\d+)_(?<time>T\d)';
S.group_column  = 'time';                            % the groups from the token time
S.groups        = {'T0', 'T1'};
S.comparisons   = struct('name', 'T1 - T0', 'A', {{'time', '==', 'T1'}}, 'B', {{'time', '==', 'T0'}}, ...
    'pair_by', 'subject', 'change', {{}}, 'covariates', {{}});
S.covariates    = {};                                % no scores without a table (and no correlations)
```

When `S.group_column` is not a token, the groups come from the start of the IDs, `S.groups` being their prefixes:
recordings named `P01_eeg.set` and `C01_eeg.set` with `S.groups = {'C', 'P'}` are two groups.

## Example 5: two groups recorded twice, the change compared between them

Every patient is recorded at T0 and T1 around an active or a sham treatment (the arm). Each patient's change from T0
to T1 is compared between the arms (group × change: an ANCOVA of the changes, with `S.covariates`). `subjects.csv`,
one row per subject:

```
ID,arm,age,MADRS T0,MADRS T1
sub-001,active,34,28,15
sub-002,sham,29,31,27
```

```matlab
S.data           = '/path/to/recordings';             % sub-001_T0_eeg.set, sub-001_T1_eeg.set, ...
S.file_pattern   = {'*_eeg.set'};
S.id_regexp      = '^(sub-\d+_T\d)';
S.id_fields      = '(?<subject>sub-\d+)_(?<time>T\d)';
S.table_id_field = 'subject';
S.wide_by        = 'time';
S.subs_info      = fullfile(S.data, 'subjects.csv');
S.id_column      = 'ID';
S.group_column   = 'arm';                            % the groups are the arms
S.groups         = {'sham', 'active'};               % reference group first
S.comparisons    = struct('name', 'active - sham (change T1 - T0)', ...
    'A', {{'arm', '==', 'active'}}, 'B', {{'arm', '==', 'sham'}}, ...
    'pair_by', 'subject', 'change', {{{'time', '==', 'T1'}, {'time', '==', 'T0'}}}, 'covariates', {{}});
S.covariates     = {'age'};                          % the group x change comparison
S.correlations   = struct('name', 'Symptoms at T0', 'columns', '^MADRS$', ...
    'subjects', {{'time', '==', 'T0'}}, 'covariates', {{'age'}}, 'zero_as_missing', false);
```

- `change` names the two recordings of each subject, the second condition to the first (T1 − T0); `A` and `B` name
  the groups. A patient with one recording only is left out (named).
- The correlation takes all the patients at T0, before the treatment.
- The change within one arm is a paired comparison with the arm on both sides:
  `A = {'time','==','T1'; 'arm','==','active'}`, `B = {'time','==','T0'; 'arm','==','active'}`, `pair_by = 'subject'`.
- From a table with one row per recording (Example 2's, with a column `arm`): the same settings without
  `S.table_id_field` and `S.wide_by`.
- Comparisons of different kinds in one struct array: give every one the fields `pair_by`, `change` and
  `covariates`.

## Blocks (sites, datasets)

`S.exchangeability_blocks = 'site'` names a column of either table: the recordings are permuted within their site,
each group × site with its own variance. With one row per subject, the site comes from the subject's row, the same
for all of a subject's recordings.
