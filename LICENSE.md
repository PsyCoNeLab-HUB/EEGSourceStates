# Licence

SPDX-License-Identifier: GPL-3.0-or-later

This pipeline is free software: you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by the Free
Software Foundation, either version 3 of the License, or (at your option)
any later version. It is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General
Public License for more details: <https://www.gnu.org/licenses/gpl-3.0.html>.

The full text of the licence is in `LICENSE`: the GNU General Public
License, version 3, of 29 June 2007, as the Free Software Foundation
published it.

## Third-party code and data included here

| Files | Source | Licence |
|---|---|---|
| `1- EEG source connectivity/+ROInets/` (6 files) | ROInets, OHBA, University of Oxford (G. Colclough; <https://github.com/OHBA-analysis/MEG-ROI-nets>), as copied in var-EEG-FC; `cols.m`, `rows.m` and `scale_cols.m` are its small helpers | GPL-3.0-or-later |
| `1- EEG source connectivity/BS_to_ft_tess.m` | Brainstorm (F. Tadel), `out_fieldtrip_tess.m`, renamed and changed (reads the surface files with `load`) | GPL-3.0 |
| `1- EEG source connectivity/resting_iaf_pieces.m` | adapted from `restingIAF.m` of restingIAF (A. W. Corcoran; <https://github.com/corcorana/restingIAF>): each channel's spectrum is averaged over the continuous pieces | GPL-3.0 |
| `4- Analysis/fun/NBS/NBSstats.m`, `get_components.m` | NBS 1.2, Network-Based Statistic (A. Zalesky; Zalesky et al. 2010; `get_components.m` by J. Goñi), unchanged | GPL-3.0-or-later |
| `4- Analysis/fun/cluster_perm_test.m` | adapted from FieldTrip's `private/clusterstat.m` and `findcluster.m` (commit 0beabe6; <https://github.com/fieldtrip/fieldtrip>) | GPL-3.0-or-later |
| `tools/brainstorm_base64_952475b.patch` | the changes of Brainstorm commit 952475b (<https://github.com/brainstorm-tools/brainstorm3>), applied to Brainstorm 3.250107 by `tools/fetch_toolboxes.sh` | GPL-3.0 (as Brainstorm) |
| `3- Dynamic connectivity/compute_modkmeans_states_meta_crit.m`, `fun/calc_criteria_ignoring_no_members.m`, `fun/Backfitting/do_backfitting.m`, `extract_microstates.m`, `extract_microfeatures.m` | started from the clustering and backfitting of the states of dynCogPD (J. Tabbal, <https://github.com/judytabbal/dynCogPD>; J. Duprez's fork; Duprez et al. 2022), as the earlier version of this pipeline had them, and rewritten | GPL-3.0-or-later for what was written here; dynCogPD states no licence |
| `3- Dynamic connectivity/fun/Backfitting/MicroSmoothConn.m` | adapted from `MicroSmooth.m` of the Microstate EEGlab toolbox (Copyright (C) 2017 A. T. Poulsen) | GPL-2.0-or-later |
| `1- EEG source connectivity/+wmne/ComputeWMNE.m`, `sourceModelAssumption.m` | var-EEG-FC (S. Yassine, A. Mheich; Allouch et al. 2023), after Brainstorm's wMNE, changed (82% and 42% of their code lines as in var-EEG-FC) | as Brainstorm, GPL-3.0; var-EEG-FC states no licence |
| `1- EEG source connectivity/+wmne/TruncateAndRegularizeCovariance.m` | Brainstorm's `truncate_and_regularize_covariance` (`bst_inverse_linear_2018.m`, method `'diag'`), written here with its steps | GPL-3.0 (as Brainstorm) |
| `1- EEG source connectivity/`: `BS_to_ft_channels.m` (19%), `get_ftElec.m` (25%), `get_inverse_solution.m` (22%), `get_all_connectivity_mats.m` (8%), `get_ftHeadmodel_and_ftLeadfield.m` (8%), `get_eeg_montage.m` (5%), `get_scouts_timeseries.m` (3%), `get_subs.m` (2%), `run_pipeline.m` (2%), `run_all.m` (1%); `+connectivity/`: `aec_sliding_window.m` (26%), `aec_sliding_window_corrected.m` (18%), `aec_sliding_window_corrected_pairwise.m` (17%), `pli_sliding_window.m` (19%), `plv_sliding_window_corrected.m` (18%) | started from the files of the same name in var-EEG-FC (<https://github.com/sahar-allouch/var-EEG-FC>; Allouch et al. 2023) and rewritten: in brackets, the share of their code lines that is still as in var-EEG-FC | GPL-3.0-or-later for what was written here; var-EEG-FC states no licence |
| `1- EEG source connectivity/inputs/tess_*.mat`, `scout_Desikan-Killiany_68.mat`, `channel_*_bs.mat` | Brainstorm ICBM152 template anatomy, atlas and caps (MNI ICBM152 2009 non-linear; Desikan et al. 2006) | Brainstorm GPL; ICBM152 template © McConnell Brain Imaging Centre: its notice below |
| the other atlases stored in `inputs/tess_cortex_pial_low.mat` (DKT, Destrieux, Brodmann, Brainnetome, HCP-MMP1, PALS-B12, Schaefer 2018, vcAtlas, OASIS), as Brainstorm distributes the file | their authors; HCP-MMP1 (Glasser et al. 2016) under the HCP data use terms | not used by default (the pipeline reads the surface, the normals and the sphere; the default atlas comes from its scout file). An atlas given by name in `S.atlases` (e.g. `'Destrieux'`, `'Schaefer_100_17net'`) is read from this file, under its authors' terms (HCP-MMP1: the HCP data use terms). Removing them would change the file's fingerprint, hence the key of every stage 1 output |
| `1- EEG source connectivity/inputs/ftLeadfield_*.mat` | computed with OpenMEEG (BSD-like CeCILL-B) on the files above | as above |
| `4- Analysis/DK68_networks.csv` | region centroids from the atlas above; Yeo et al. (2011) networks by overlap with Schaefer et al. (2018) | derived data, cite the papers |

The other toolboxes the pipeline calls (FieldTrip, Brainstorm, the
Microstate EEGlab toolbox, CVIK, BCT, restingIAF; `docs/toolboxes.md`) are
not included; each keeps the licence it is distributed under.

## The combined work

The project's own files are GPL-3.0-or-later. The files taken or adapted
from Brainstorm (above) are GPL-3.0 as Brainstorm states it, without "or
later", so the pipeline as a whole is distributed under GPL-3.0.

## Notice of the ICBM152 template

The template anatomy in `1- EEG source connectivity/inputs/` (above) comes
with this notice, as Brainstorm distributes it with the template
(`defaults/anatomy/ICBM152/license.txt`):

> Copyright (C) 1993–2004 Louis Collins, McConnell Brain Imaging Centre, Montreal Neurological Institute, McGill University. Permission to use, copy, modify, and distribute this software and its documentation for any purpose and without fee is hereby granted, provided that the above copyright notice appear in all copies. The authors and McGill University make no representations about the suitability of this software for any purpose. It is provided “as is” without express or implied warranty. The authors are not responsible for any data loss, equipment damage, property loss, or injury to subjects or patients resulting from the use or misuse of this software package.
