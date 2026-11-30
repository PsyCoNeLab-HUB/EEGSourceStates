# Subject tables: one row per recording or per subject, paired or not

The statistics and the PSD analysis read the subject table (`S.subs_info`: `.csv`, `.tsv` or `.xlsx`) and join it to
each recording by its ID. This page gives complete settings for the usual designs:

| | One row per recording | One row per subject |
|---|---|---|
| One recording per subject, groups compared | [Example 1](#example-1-one-recording-per-subject-groups-compared) | (the same table) |
| Two recordings per subject (e.g. T0 and T1), not paired | [Example 2](#example-2-two-recordings-per-subject-one-row-per-recording-not-paired) | [Example 4](#example-4-two-recordings-per-subject-one-row-per-subject-not-paired) |
| Two recordings per subject, paired | [Example 3](#example-3-two-recordings-per-subject-one-row-per-recording-paired) | [Example 5](#example-5-two-recordings-per-subject-one-row-per-subject-paired) |
| No subject table | [Example 6](#example-6-no-subject-table) | |

Each example is also a settings file in `examples/`, to copy and edit: Example 1 `settings_bids.m` (the same design
on a BIDS dataset), Example 2 `settings_one_row_per_recording.m`, Example 3 `settings_one_row_per_recording_paired.m`,
Example 4 `settings_one_row_per_subject.m`, Example 5 `settings_one_row_per_subject_paired.m`, Example 6
`settings_no_subject_table.m`. `examples/settings_openneuro.m` is a whole study (one recording per subject, two
datasets).

Every example uses the same made-up recordings, in `S.data`:

```
sub-001_T0_eeg.set   sub-001_T1_eeg.set   (a patient)
sub-002_T0_eeg.set   sub-002_T1_eeg.set   (a control)
...
```

(Example 1: one file per subject, `sub-001_eeg.set`, ...). The other settings are those of `pipeline_settings.m`.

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

## Example 2: two recordings per subject, one row per recording, not paired

Groups compared at T0 only, and the symptoms of the patients at T0. `subjects.csv`:

```
ID,subject,time,group,age,MADRS
sub-001_T0,sub-001,T0,patient,34,28
sub-001_T1,sub-001,T1,patient,34,15
sub-002_T0,sub-002,T0,control,29,
sub-002_T1,sub-002,T1,control,29,
```

```matlab
S.data          = '/path/to/recordings';             % sub-001_T0_eeg.set, sub-001_T1_eeg.set, ...
S.file_pattern  = {'*_eeg.set'};
S.id_regexp     = '^(sub-\d+_T\d)';                  % recording ID: subject and time
S.subs_info     = fullfile(S.data, 'subjects.csv');
S.id_column     = 'ID';
S.group_column  = 'group';
S.groups        = {'control', 'patient'};
S.comparisons   = struct('name', 'patient - control at T0', ...
    'A', {{'group', '==', 'patient'; 'time', '==', 'T0'}}, ...
    'B', {{'group', '==', 'control'; 'time', '==', 'T0'}});
S.covariates    = {'age'};
S.correlations  = struct('name', 'Symptoms at T0', 'columns', '^MADRS$', ...
    'subjects', {{'group', '==', 'patient'; 'time', '==', 'T0'}}, 'covariates', {{'age'}}, 'zero_as_missing', false);
```

The columns `subject` and `time` may be left out of the table: `S.id_fields = '(?<subject>sub-\d+)_(?<time>T\d)'`
reads them from the file names. A group comparison of all the recordings (without the condition on `time`) would
treat the two recordings of a subject as independent: select one time point, as here, or pair them (Example 3).

## Example 3: two recordings per subject, one row per recording, paired

The same table as Example 2. Two paired comparisons: the change from T0 to T1 in every subject (sign flips of the
differences), and the change compared between the groups (group × change):

```matlab
S.data          = '/path/to/recordings';
S.file_pattern  = {'*_eeg.set'};
S.id_regexp     = '^(sub-\d+_T\d)';
S.subs_info     = fullfile(S.data, 'subjects.csv');
S.id_column     = 'ID';
S.group_column  = 'group';
S.groups        = {'control', 'patient'};
S.comparisons   = struct( ...
    'name',       {'T1 - T0', 'patient - control (change T1 - T0)'}, ...
    'A',          {{'time', '==', 'T1'}, {'group', '==', 'patient'}}, ...
    'B',          {{'time', '==', 'T0'}, {'group', '==', 'control'}}, ...
    'pair_by',    {'subject', 'subject'}, ...
    'change',     {{}, {{'time', '==', 'T1'}, {'time', '==', 'T0'}}}, ...
    'covariates', {{}, {}});
S.covariates    = {'age'};                           % the group x change comparison (ANCOVA of the changes)
S.correlations  = struct('name', 'Symptoms at T0', 'columns', '^MADRS$', ...
    'subjects', {{'group', '==', 'patient'; 'time', '==', 'T0'}}, 'covariates', {{'age'}}, 'zero_as_missing', false);
```

- `pair_by` names the column of the subject; a subject with a recording on one side only is left out of the pairs
  (named).
- A paired comparison uses its own `covariates` (none here), not `S.covariates`; a covariate that changes between
  the two recordings enters as its change (e.g. `'covariates', {{'dose'}}`).
- In a paired comparison with a group condition (patients only: `A = {'time','==','T1'; 'group','==','patient'}`),
  both conditions must hold on each side.

## Example 4: two recordings per subject, one row per subject, not paired

The same design as Example 2, from a table with one row per subject and the symptom score per time point.
`subjects.csv`:

```
ID,group,age,MADRS T0,MADRS T1
sub-001,patient,34,28,15
sub-002,control,29,,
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
S.group_column   = 'group';
S.groups         = {'control', 'patient'};
S.comparisons    = struct('name', 'patient - control at T0', ...
    'A', {{'group', '==', 'patient'; 'time', '==', 'T0'}}, ...
    'B', {{'group', '==', 'control'; 'time', '==', 'T0'}});
S.covariates     = {'age'};
S.correlations   = struct('name', 'Symptoms at T0', 'columns', '^MADRS$', ...
    'subjects', {{'group', '==', 'patient'; 'time', '==', 'T0'}}, 'covariates', {{'age'}}, 'zero_as_missing', false);
```

The table used (`subject_table_used.csv` in the folders of the statistics and of the PSD analysis), one row per
recording:

```
ID,subject,group,age,MADRS T0,MADRS T1,MADRS,time
sub-001_T0,sub-001,patient,34,28,15,28,T0
sub-001_T1,sub-001,patient,34,15,15,15,T1
sub-002_T0,sub-002,control,29,,,,T0
sub-002_T1,sub-002,control,29,,,,T1
```

It is the table of Example 2 with two more columns: the comparisons and correlations give the same results.
`'^MADRS$'` selects the per-recording column only; `'^MADRS'` would also test `MADRS T0` and `MADRS T1` against
every recording's features.

## Example 5: two recordings per subject, one row per subject, paired

The table of Example 4 with the comparisons of Example 3:

```matlab
S.data           = '/path/to/recordings';
S.file_pattern   = {'*_eeg.set'};
S.id_regexp      = '^(sub-\d+_T\d)';
S.id_fields      = '(?<subject>sub-\d+)_(?<time>T\d)';
S.table_id_field = 'subject';
S.wide_by        = 'time';
S.subs_info      = fullfile(S.data, 'subjects.csv');
S.id_column      = 'ID';
S.group_column   = 'group';
S.groups         = {'control', 'patient'};
S.comparisons    = struct( ...
    'name',       {'T1 - T0', 'patient - control (change T1 - T0)'}, ...
    'A',          {{'time', '==', 'T1'}, {'group', '==', 'patient'}}, ...
    'B',          {{'time', '==', 'T0'}, {'group', '==', 'control'}}, ...
    'pair_by',    {'subject', 'subject'}, ...
    'change',     {{}, {{'time', '==', 'T1'}, {'time', '==', 'T0'}}}, ...
    'covariates', {{}, {}});
S.covariates     = {'age'};
```

`pair_by = 'subject'` is the column made from the subject's row, the same for both recordings of a subject. A score
that changes between the recordings can be a paired covariate through its per-recording column (`'covariates',
{{'MADRS'}}`: it enters as its change, T1 − T0).

## Example 6: no subject table

Without a table (`S.subs_info = ''`) the table is built from the file names: one row per recording, the columns of
`S.id_fields`, and the group from the start of the IDs (`S.groups` as prefixes) or from a token named as
`S.group_column`:

```matlab
S.data          = '/path/to/recordings';             % P01_T0_eeg.set, C01_T0_eeg.set, ...
S.file_pattern  = {'*_eeg.set'};
S.id_regexp     = '^([PC]\d+_T\d)';
S.subs_info     = '';
S.id_column     = 'ID';
S.id_fields     = '(?<subject>[PC]\d+)_(?<time>T\d)';
S.group_column  = 'group';
S.groups        = {'C', 'P'};                        % from the start of the IDs
S.comparisons   = struct('name', 'T1 - T0', 'A', {{'time', '==', 'T1'}}, 'B', {{'time', '==', 'T0'}}, ...
    'pair_by', 'subject', 'change', {{}}, 'covariates', {{}});
S.covariates    = {};
S.correlations  = S.correlations([]);                % no scores without a table
```

## Blocks (sites, datasets)

`S.exchangeability_blocks = 'site'` names a column of either table: the recordings are permuted within their site,
each group × site with its own variance. With one row per subject, the site comes from the subject's row, the same
for all of a subject's recordings.
