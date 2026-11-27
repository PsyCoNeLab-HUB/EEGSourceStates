# Requirements and toolboxes


## Requirements

- MATLAB with the Signal Processing and the Statistics and Machine
  Learning toolboxes (Parallel Computing optional: recordings and numbers
  of states then run in parallel; results are the same up to
  floating-point rounding). Tested with R2024b and R2026a on macOS
  (Apple silicon), also on a case-sensitive file system as on Linux; the
  suite runs on R2024b and the latest release on Linux, Windows and macOS
  (`.github/workflows/tests.yml`). Releases before R2024b are not tested.
- These toolboxes, in a folder `Toolboxes` next to this one (or anywhere
  on the MATLAB path, or set `S.toolbox_paths.<name>` to the toolbox's
  root folder, e.g. `S.toolbox_paths.brainstorm = '/apps/brainstorm3'`). Versions
  tested in brackets:

| Toolbox | Used for | Where |
|---|---|---|
| FieldTrip (commit 0beabe6, 3 April 2023) | reading EEG files, eLORETA, LCMV | <https://www.fieldtriptoolbox.org> |
| Brainstorm 3 (3.250107, commit 69bbf53) | band-pass filter, scout values (only `toolbox/math` and `toolbox/core` are put on the path); its whole tree only while `tools/make_anatomy.m` makes head folders (other heads, `docs/anatomy.md`), with its SPM12 and CAT12 plugins for T1 MRIs (installed by Brainstorm in `Toolboxes/brainstorm_user`) | <https://neuroimage.usc.edu/brainstorm> |
| modkmeans, calc_fitmeas (Microstate EEGlab toolbox, Poulsen et al. 2018; folder MST1.0, commit a46ddd9) | modified k-means, fit measures | <https://github.com/atpoulsen/Microstate-EEGlab-toolbox> |
| CVIK (José-García & Gómez-Flores 2023; commit 22382ec) | cluster validity indices | <https://github.com/adanjoga/cvik-toolbox> |
| Brain Connectivity Toolbox (2019-03-03) | graph metrics | <https://sites.google.com/site/bctnet/> |
| *Included:* NBS 1.2 (`NBSstats.m`, `get_components.m`, unchanged, in `4- Analysis/fun/NBS`; GPL-3) | network-based statistic | <https://www.nitrc.org/projects/nbs> |
| *With individual bands (`S.individual_bands = true`) or the spectral profile of stage 4 (`S.spectral_profile`, on by default):* restingIAF (Corcoran et al. 2018; GPL-3) | individual alpha frequency | <https://github.com/corcorana/restingIAF> (installed in `Toolboxes/restingIAF`, commit b25db38) |
| *Not needed:* BrainNet Viewer (1.7) | opening the `.node`/`.edge` files written for each state; the pipeline draws its own state figures (BrainNet Viewer 1.7 stops in MATLAB R2026a, in `whitebg`) | <https://www.nitrc.org/projects/bnv> |
| *Optional:* NMF_neurodevelopment (`matlab_functions/signal_entropy.m`, R. Moddemeijer's entropy estimator) | energy and entropy of the state activations, only with `S.energy_entropy = true` (off by default) | not fetched by `tools/fetch_toolboxes.sh`; expected in `Toolboxes/GitHub resources/NMF_neurodevelopment-master/matlab_functions`, or set `S.toolbox_paths.signal_entropy` |

  A static-only run (`S.dynamic = false`) needs only FieldTrip and
  Brainstorm (and restingIAF for individual bands or the spectral
  profile): `bash tools/fetch_toolboxes.sh --static`.
  `setup_toolboxes.m` adds them and stops with the list of what is
  missing. It also compares each toolbox, by the content of the files the
  pipeline uses, with the versions validated with it
  (`toolbox_manifest.m`, `toolbox_reference.json`; for FieldTrip and
  Brainstorm every file of theirs that stage 1 runs, 104 and 5, those
  only dwPLI or the checks of the individual alpha frequency run kept
  apart so that only those outputs depend on them, and, whole with their
  `private` folders, FieldTrip's `fileio`, `inverse` and `forward` and
  Brainstorm's `toolbox/math` and `toolbox/core`, so that a file the tests
  did not run, such as the reader of another format, is checked too) and
  warns, naming the toolbox, when one differs (`S.toolbox_check`: `'warn'`, `'error'` or
  `'off'`, which only silences the check: the fingerprints are computed
  in every case, because they are part of the keys of the cached
  outputs); `S.versions.toolboxes` in every provenance file records the
  result. Outputs of earlier versions, whose keys hold the fingerprints of
  the 104 and 5 files only, are kept (not recomputed) when the folders are
  the validated ones too. The copy the pipeline was validated with differs
  from FieldTrip's commit in one file of these folders,
  `forward/private/solid_angle.m` (the line that compiles its MEX file,
  run only when that file is compiled): `toolbox_reference.json` lists it
  as equivalent. `bash tools/fetch_toolboxes.sh` fetches them (bash, git, curl,
  unzip, patch; on Windows, Git Bash): FieldTrip at commit 0beabe6 (about
  400 MB to download), Brainstorm at
  commit 69bbf53 (with the line its published zip adds to
  `doc/version.txt`, so the copy equals the validated one; and with
  Brainstorm's own fix of 13 October 2026, commit 952475b,
  `tools/brainstorm_base64_952475b.patch`: Brainstorm 3.250107 reads GIfTI
  files, the surfaces CAT12 makes, with a Java class that Java 9 and later
  do not have, so without the fix `tools/make_anatomy.m` cannot import
  CAT12's segmentation; the six files it changes are none of those checked
  below, so the fingerprint is unchanged), restingIAF at
  b25db38, BCT 2019-03-03 (the zip of its website), `modkmeans.m` and
  `calc_fitmeas.m` from folder `MST1.0` of the Microstate EEGlab toolbox at
  commit a46ddd9, and CVIK at commit 22382ec. These published versions
  are the ones the pipeline uses and tests; edited copies of the two are
  not needed. CVIK's index functions are called through
  `3- Dynamic connectivity/fun/cvi_index.m`, which gives a solution with
  an empty cluster (or a single cluster) the worst value, −Inf for the
  indices to maximise and +Inf for those to minimise, where the published
  functions give NaN or an error. `toolbox_reference.json` lists the
  fingerprints of these published versions as equivalent to those of
  edited copies that give the same results: `setup_toolboxes` reports
  either as such, without a warning. Expected layout:
  ```
  <project>/Toolboxes/fieldtrip-toolbox, brainstorm3, modkmeans, BCT/2019_03_03_BCT, restingIAF,
                      GitHub resources/cvik-toolbox-master
  <project>/Datasets/   your recordings and subject table (or anywhere: S.data, S.subs_info)
  <project>/EEGSourceStates/   this folder
  ```
- Only for a cap without a leadfield in `inputs/`: OpenMEEG, either its
  command-line programs (FieldTrip computes the leadfield) or its Python
  package (`pip install openmeeg scipy numpy`; set `S.openmeeg_python`,
  else `python3`, or `python` on Windows, is called).
