# References

What to cite when you publish results obtained with EEGSourceStates:

1. the pipeline itself (README, "How to cite"; `CITATION.cff`);
2. the code it was built from (below);
3. the toolboxes it calls, and the methods of the parts you used and
   report (an inverse solution, a connectivity measure, the states, the
   statistics).

Every reference below was checked against PubMed, Crossref, DataCite or
arXiv; one conference paper registered in none of them (Arthur &
Vassilvitskii 2007) against the reference list of MATLAB's `kmeans`
documentation.

## The code it was built from

The pipeline was built from two public repositories of the same research
group, then corrected, generalised and extended:

- **var-EEG-FC** (Sahar Allouch; <https://github.com/sahar-allouch/var-EEG-FC>):
  stage 1, i.e. the inverse solutions (eLORETA, LCMV, wMNE: `+wmne`), the
  connectivity measures (`+connectivity`, `+ROInets`), the conversion of
  Brainstorm's files to FieldTrip's (`BS_to_ft_*`) and `run_all`.
  - Allouch S, Kabbara A, Duprez J, Paban V, Khalil M, Modolo J, Hassan M
    (2023). Effect of analytical variability in estimating EEG-based
    functional connectivity. *bioRxiv* 2023.08.17.553675.
    <https://doi.org/10.1101/2023.08.17.553675>
- **dynCogPD** (Judie Tabbal, <https://github.com/judytabbal/dynCogPD>;
  Joan Duprez's fork, <https://github.com/jduprez/dynCogPD>): source
  connectivity in sliding windows (`run_pipeline`), brain network states,
  and the backfitting of the states with their microstate features
  (coverage, occurrence, duration, GEV, transitions).
  - Duprez J, Tabbal J, Hassan M, Modolo J, Kabbara A, Mheich A, et al.
    (2022). Spatio-temporal dynamics of large-scale electrophysiological
    networks during cognitive action control in healthy controls and
    Parkinson's disease patients. *NeuroImage* 258:119331.
    <https://doi.org/10.1016/j.neuroimage.2022.119331>

## Toolboxes

Called by the pipeline (versions in `docs/toolboxes.md`):

| Toolbox | Used for | Cite |
|---|---|---|
| FieldTrip | reading the files, eLORETA, LCMV, the debiased wPLI (`ft_connectivity_wpli`), IRASA (`ft_freqanalysis`); its copy of Brainstorm's specparam | Oostenveld et al. 2011 |
| Brainstorm | band-pass filters, region values (scouts), the ICBM152 head, atlas and caps | Tadel et al. 2011 |
| OpenMEEG | the leadfields shipped in `inputs/`, and that of a new cap | Gramfort et al. 2010; Kybic et al. 2005 |
| Microstate EEGlab toolbox (modkmeans, calc_fitmeas; `MicroSmoothConn` adapted from MicroSmooth) | modified k-means, fit measures, smoothing of the labels | Poulsen et al. 2018 |
| CVIK | cluster validity indices | José-García & Gómez-Flores 2023 |
| Brain Connectivity Toolbox | graph metrics | Rubinov & Sporns 2010 |
| NBS 1.2 (included, `4- Analysis/fun/NBS`) | network-based statistic | Zalesky et al. 2010 |
| restingIAF | individual alpha frequency | Corcoran et al. 2018 |
| ROInets (included, `+ROInets`) | symmetric orthogonalisation (leakage correction) | Colclough et al. 2015 |
| *Optional:* NMF_neurodevelopment (`signal_entropy`, only with `S.energy_entropy`) | energy and entropy of the state activations | Khambhati et al. 2018; Moddemeijer 1989 |
| *Optional, other head models only* (`tools/make_anatomy.m`): SPM12 (<https://www.fil.ion.ucl.ac.uk/spm/>), CAT12, FreeSurfer | an individual or another template head | Gaser et al. 2024; Fischl 2012 |

Adapted, or used as references in the tests (`tests/test_reference_*.m`):

| Code | What | Cite |
|---|---|---|
| PALM | permutation tests of the general linear model, the z of the Welch t | Winkler et al. 2014 |
| PERMUTOOLS | the max-statistic correction, Hedges' g | Crosse et al. 2024 |
| statsmodels | the HC3 standard error of a regression coefficient (`OLS(...).fit(cov_type='HC3')`) | Seabold & Perktold 2010 |
| wildboottest (0.3.2, github.com/s3alfisc/wildboottest; Python port of fwildclusterboot and boottest) | the restricted wild bootstrap of a regression coefficient | Roodman et al. 2019 |
| BrainSpace; rotate_parcellation (github.com/frantisekvasa/rotate_parcellation) | spin permutations of the regions | Vos de Wael et al. 2020; Váša et al. 2018 |
| FieldTrip `clusterstat`, `findcluster` (adapted in `cluster_perm_test.m`) | the cluster-based permutation test of the PSD analysis | Maris & Oostenveld 2007 |
| restingIAF `restingIAF.m` (adapted in `resting_iaf_pieces.m`) | the IAF of recordings cut into pieces | Corcoran et al. 2018 |
| MNE-Python (`mne/rank.py`, `estimate_rank`) | the rank rule of `connectivity.signal_rank` | Gramfort et al. 2013 |
| rand_index (C. McComb; github.com/cmccomb/rand_index, BSD-3-Clause) | the adjusted Rand index of `k_stability` (`tests/test_reference_statistics.m`) | Hubert & Arabie 1985 |
| eeg_microstates (commit 0cca43f) and mstsa (commit 4b45c7a), F. von Wegner (github.com/Frederic-vW) | the first-order Markov, symmetry and conditional homogeneity tests of the sequence features (`tests/test_sequence_features.m`) | von Wegner et al. 2017; von Wegner & Laufs 2018; von Wegner 2026 |

## Head model and atlas

- **ICBM152 2009 template** (the shipped head): Fonov et al. 2011.
- **Desikan–Killiany atlas** (68 regions): Desikan et al. 2006.
- **Networks of the regions** (`4- Analysis/DK68_networks.csv`): Yeo et
  al. 2011, by overlap with Schaefer et al. 2018.

## Methods

**Stage 1, sources and connectivity**
- eLORETA: Pascual-Marqui 2007; Pascual-Marqui et al. 2011.
- LCMV beamformer: Van Veen et al. 1997.
- Weighted minimum norm (wMNE): Hämäläinen & Ilmoniemi 1994.
- PLV: Lachaux et al. 1999.
- PLI: Stam et al. 2007.
- wPLI and debiased wPLI: Vinck et al. 2011.
- ciPLV: Bruña et al. 2018.
- AEC: Brookes et al. 2011. Orthogonalised AEC (`aec_orth`): the pairwise
  regression of Brookes et al. 2012, in the time domain (Hipp et al. 2012
  orthogonalise the analytic signals instead, a related correction);
  symmetric orthogonalisation, Colclough et al. 2015.
- AEC windows of 6 s every 0.5 s: O'Neill et al. 2017.
- Individual alpha frequency: Corcoran et al. 2018; IRASA, Wen & Liu
  2016; specparam, Donoghue et al. 2020.
- Data rank (`connectivity.signal_rank`, `connectivity.channel_rank`): the rule of MNE-Python,
  Gramfort et al. 2013 (channels of different steps: whitened by the
  rounding noise's covariance, as MNE-Python's `compute_whitener`); the
  rounding of files of integers, a uniform noise of variance q²/12
  (Widrow & Kollár 2008).
- Discontinuous EDF+ and BDF+ files (EDF+D, BDF+D: stage 1 stops on
  them): the header field of Kemp & Olivan 2003.

**Stage 2, power spectra**
- Aperiodic and periodic components (specparam): Donoghue et al. 2020.
- Muscle index (`hf_temporal`, as the spectral profile's): scalp EMG
  above about 20 Hz, largest at the temporal channels, Goncharova et al.
  2003; Whitham et al. 2007.
- Power of each source from the channels' cross-spectra (the source maps):
  Frei et al. 2001.
- Leakage of the region signals (`region_point_spread.csv`): the
  resolution matrix and cross-talk functions of a linear inverse, Liu et
  al. 2002; Hauk et al. 2011, 2022; for the regions of an atlas,
  Farahibozorg et al. 2018.
- Cluster-based permutation test: Maris & Oostenveld 2007.

**Stage 3, brain network states**
- Modified k-means: Pascual-Marqui et al. 1995; Poulsen et al. 2018.
- k-means with correlation distance (`S.clustering = 'kmeans_correlation'`):
  Lloyd's iterations, Lloyd 1982, with the correlation distance: each
  window to the centroid it correlates with most, each centroid the mean
  of its centred, unit-norm windows, centred and normalised again
  (MATLAB's `kmeans` with `'Distance', 'correlation'`); k-means++ starts, Arthur &
  Vassilvitskii 2007. Unlike the modified k-means, the states are centred
  and keep their sign. k-means on windowed connectivity: Allen et al.
  2014; Damaraju et al. 2014 (fMRI); Allen et al. 2018; Williams et al.
  2018 (EEG).
- Criteria for the number of states: Murray et al. 2008; Custo et al.
  2017; Bréchet et al. 2019; split-half stability by the adjusted Rand
  index, Hubert & Arabie 1985; stability against nulls without clusters
  (`S.k_rule = 'null_excess'`), as stability shows that a clustering has
  one best solution, not that the data have clusters: Ben-David et al.
  2006.
- Clusters or a continuum (`continuum_test`): the logic of SigClust, Liu
  et al. 2008; the covariance of its null, Huang et al. 2015.
- Phase-randomised surrogates: Prichard & Theiler 1994 (implementation of
  ROInets, Colclough et al. 2015).
- Sequence features of the states (`sequence_measures.m`): the
  information-theoretic and Markov analyses of microstate sequences, von
  Wegner et al. 2017; von Wegner & Laufs 2018; the syntax test against
  Markov surrogates, von Wegner et al. 2025; G tests, Kullback et al.
  1962; the degrees of freedom of the test of reversibility, Billingsley
  1961; the bias correction of the entropy, returns and dwell ratio by the
  parametric bootstrap, Efron & Tibshirani 1994.

**Stage 4, statistics**
- Permutation tests, z of the Welch t: Winkler et al. 2014; with
  covariates, Freedman & Lane 1983; sign flips (`S.group_test =
  'sign_flip'`, independent and symmetric errors): Winkler et al. 2014;
  the max-statistic over a family:
  Westfall & Young 1993; its step-down form (`p_maxT`, `p_maxT_family`):
  Westfall & Young 1993, Ge et al. 2003, the closed testing it equals:
  Marcus et al. 1976; maxima over tests of different degrees of
  freedom: Alberton et al. 2020; exchangeability blocks and variance
  groups (`S.exchangeability_blocks`): Winkler et al. 2014, 2015.
- Paired (within-subject) comparisons: sign flips of the differences,
  Winkler et al. 2014 (PALM's one-sample test, `-ise`), Winkler et al.
  2015; their effect size g_av, Lakens 2013 (as PERMUTOOLS'
  `booteffectsize`, Crosse et al. 2024), and d_z.
- Network-based statistic: Zalesky et al. 2010 (paired: its `GLM.exchange`).
- False discovery rate: Benjamini & Hochberg 1995; over families of
  tests: Benjamini & Bogomolov 2014.
- Hedges' g: Hedges 1981; its bias-corrected and accelerated (BCa)
  bootstrap interval: Efron 1987; DiCiccio & Efron 1996 (the formulas of
  MATLAB's `bootci`), the acceleration over groups resampled separately,
  Davison & Hinkley 1997.
- Correlations, a studentised permutation test: DiCiccio & Romano 2017;
  the HC3 standard error: MacKinnon & White 1985; Long & Ervin 2000; the
  wild bootstrap: Davidson & Flachaire 2008; MacKinnon 2013; Roodman et
  al. 2019.
- Effect size of an adjusted group difference: What Works Clearinghouse
  2022.
- Spin permutations: Alexander-Bloch et al. 2018; Váša et al. 2018; Vos
  de Wael et al. 2020.
- Graph metrics: Rubinov & Sporns 2010.
- Reliability within recordings: split halves with the Spearman–Brown
  correction, Spearman 1910; Brown 1910; identification of recordings,
  Finn et al. 2015.
- Window measures: the instantaneous frequency, Cohen 2014.
- Duration checks: Hodges–Lehmann shift, Hodges & Lehmann 1963; Cliff's
  delta, Cliff 1993; stratified rank test, van Elteren 1960.

## Example data

`examples/settings_openneuro.m` is set up for two public datasets (CC0):

- Salisbury D, Seebold D, Coffman B (2021). EEG: First Episode Psychosis
  vs. Control Resting Task 1. *OpenNeuro* ds003944, version 1.0.0.
  <https://doi.org/10.18112/openneuro.ds003944.v1.0.0>
- Salisbury D, Seebold D, Coffman B (2021). EEG: First Episode Psychosis
  vs. Control Resting Task 2. *OpenNeuro* ds003947, version 1.0.0.
  <https://doi.org/10.18112/openneuro.ds003947.v1.0.0>

## Full references

- Alberton BAV, Nichols TE, Gamba HR, Winkler AM (2020). Multiple testing correction over contrasts for brain imaging. *NeuroImage* 216:116760. <https://doi.org/10.1016/j.neuroimage.2020.116760>
- Alexander-Bloch AF, Shou H, Liu S, Satterthwaite TD, Glahn DC, Shinohara RT, et al. (2018). On testing for spatial correspondence between maps of human brain structure and function. *NeuroImage* 178:540–551. <https://doi.org/10.1016/j.neuroimage.2018.05.070>
- Allen EA, Damaraju E, Eichele T, Wu L, Calhoun VD (2018). EEG signatures of dynamic functional network connectivity states. *Brain Topogr* 31:101–116. <https://doi.org/10.1007/s10548-017-0546-2>
- Allen EA, Damaraju E, Plis SM, Erhardt EB, Eichele T, Calhoun VD (2014). Tracking whole-brain connectivity dynamics in the resting state. *Cereb Cortex* 24:663–676. <https://doi.org/10.1093/cercor/bhs352>
- Allouch S, Kabbara A, Duprez J, Paban V, Khalil M, Modolo J, Hassan M (2023). Effect of analytical variability in estimating EEG-based functional connectivity. *bioRxiv* 2023.08.17.553675. <https://doi.org/10.1101/2023.08.17.553675>
- Arthur D, Vassilvitskii S (2007). k-means++: the advantages of careful seeding. In: *Proceedings of the Eighteenth Annual ACM-SIAM Symposium on Discrete Algorithms (SODA '07)*. Philadelphia: Society for Industrial and Applied Mathematics, pp. 1027–1035.
- Ben-David S, von Luxburg U, Pál D (2006). A sober look at clustering stability. In: *Learning Theory*, Lecture Notes in Computer Science, Springer, 5–19. <https://doi.org/10.1007/11776420_4>
- Benjamini Y, Bogomolov M (2014). Selective inference on multiple families of hypotheses. *J R Stat Soc Series B Stat Methodol* 76:297–318. <https://doi.org/10.1111/rssb.12028>
- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc Series B Stat Methodol* 57:289–300. <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>
- Billingsley P (1961). Statistical methods in Markov chains. *Ann Math Stat* 32:12–40. <https://doi.org/10.1214/aoms/1177705136>
- Bréchet L, Brunet D, Birot G, Gruetter R, Michel CM, Jorge J (2019). Capturing the spatiotemporal dynamics of self-generated, task-initiated thoughts with EEG and fMRI. *NeuroImage* 194:82–92. <https://doi.org/10.1016/j.neuroimage.2019.03.029>
- Brookes MJ, Hale JR, Zumer JM, Stevenson CM, Francis ST, Barnes GR, et al. (2011). Measuring functional connectivity using MEG: methodology and comparison with fcMRI. *NeuroImage* 56:1082–1104. <https://doi.org/10.1016/j.neuroimage.2011.02.054>
- Brookes MJ, Woolrich MW, Barnes GR (2012). Measuring functional connectivity in MEG: a multivariate approach insensitive to linear source leakage. *NeuroImage* 63:910–920. <https://doi.org/10.1016/j.neuroimage.2012.03.048>
- Brown W (1910). Some experimental results in the correlation of mental abilities. *Br J Psychol* 3:296–322. <https://doi.org/10.1111/j.2044-8295.1910.tb00207.x>
- Bruña R, Maestú F, Pereda E (2018). Phase locking value revisited: teaching new tricks to an old dog. *J Neural Eng* 15:056011. <https://doi.org/10.1088/1741-2552/aacfe4>
- Cliff N (1993). Dominance statistics: ordinal analyses to answer ordinal questions. *Psychol Bull* 114:494–509. <https://doi.org/10.1037/0033-2909.114.3.494>
- Cohen MX (2014). Fluctuations in oscillation frequency control spike timing and coordinate neural networks. *J Neurosci* 34:8988–8998. <https://doi.org/10.1523/JNEUROSCI.0261-14.2014>
- Colclough GL, Brookes MJ, Smith SM, Woolrich MW (2015). A symmetric multivariate leakage correction for MEG connectomes. *NeuroImage* 117:439–448. <https://doi.org/10.1016/j.neuroimage.2015.03.071>
- Corcoran AW, Alday PM, Schlesewsky M, Bornkessel-Schlesewsky I (2018). Toward a reliable, automated method of individual alpha frequency (IAF) quantification. *Psychophysiology* 55:e13064. <https://doi.org/10.1111/psyp.13064>
- Crosse MJ, Foxe JJ, Molholm S (2024). PERMUTOOLS: a MATLAB package for multivariate permutation testing. *arXiv* 2401.09401. <https://doi.org/10.48550/arXiv.2401.09401>
- Custo A, Van De Ville D, Wells WM, Tomescu MI, Brunet D, Michel CM (2017). Electroencephalographic resting-state networks: source localization of microstates. *Brain Connect* 7:671–682. <https://doi.org/10.1089/brain.2016.0476>
- Damaraju E, Allen EA, Belger A, Ford JM, McEwen S, Mathalon DH, et al. (2014). Dynamic functional connectivity analysis reveals transient states of dysconnectivity in schizophrenia. *NeuroImage Clin* 5:298–308. <https://doi.org/10.1016/j.nicl.2014.07.003>
- Davidson R, Flachaire E (2008). The wild bootstrap, tamed at last. *J Econom* 146:162–169. <https://doi.org/10.1016/j.jeconom.2008.08.003>
- Davison AC, Hinkley DV (1997). *Bootstrap Methods and their Application*. Cambridge University Press, Cambridge. <https://doi.org/10.1017/CBO9780511802843>
- Desikan RS, Ségonne F, Fischl B, Quinn BT, Dickerson BC, Blacker D, et al. (2006). An automated labeling system for subdividing the human cerebral cortex on MRI scans into gyral based regions of interest. *NeuroImage* 31:968–980. <https://doi.org/10.1016/j.neuroimage.2006.01.021>
- DiCiccio TJ, Efron B (1996). Bootstrap confidence intervals. *Stat Sci* 11:189–228. <https://doi.org/10.1214/ss/1032280214>
- DiCiccio CJ, Romano JP (2017). Robust permutation tests for correlation and regression coefficients. *J Am Stat Assoc* 112:1211–1220. <https://doi.org/10.1080/01621459.2016.1202117>
- Donoghue T, Haller M, Peterson EJ, Varma P, Sebastian P, Gao R, et al. (2020). Parameterizing neural power spectra into periodic and aperiodic components. *Nat Neurosci* 23:1655–1665. <https://doi.org/10.1038/s41593-020-00744-x>
- Duprez J, Tabbal J, Hassan M, Modolo J, Kabbara A, Mheich A, et al. (2022). Spatio-temporal dynamics of large-scale electrophysiological networks during cognitive action control in healthy controls and Parkinson's disease patients. *NeuroImage* 258:119331. <https://doi.org/10.1016/j.neuroimage.2022.119331>
- Efron B (1987). Better bootstrap confidence intervals. *J Am Stat Assoc* 82:171–185. <https://doi.org/10.1080/01621459.1987.10478410>
- Efron B, Tibshirani RJ (1994). *An Introduction to the Bootstrap*. Chapman and Hall/CRC. <https://doi.org/10.1201/9780429246593>
- Farahibozorg SR, Henson RN, Hauk O (2018). Adaptive cortical parcellations for source reconstructed EEG/MEG connectomes. *NeuroImage* 169:23–45. <https://doi.org/10.1016/j.neuroimage.2017.09.009>
- Finn ES, Shen X, Scheinost D, Rosenberg MD, Huang J, Chun MM, et al. (2015). Functional connectome fingerprinting: identifying individuals using patterns of brain connectivity. *Nat Neurosci* 18:1664–1671. <https://doi.org/10.1038/nn.4135>
- Fischl B (2012). FreeSurfer. *NeuroImage* 62:774–781. <https://doi.org/10.1016/j.neuroimage.2012.01.021>
- Fonov V, Evans AC, Botteron K, Almli CR, McKinstry RC, Collins DL, et al. (2011). Unbiased average age-appropriate atlases for pediatric studies. *NeuroImage* 54:313–327. <https://doi.org/10.1016/j.neuroimage.2010.07.033>
- Freedman D, Lane D (1983). A nonstochastic interpretation of reported significance levels. *J Bus Econ Stat* 1:292–298. <https://doi.org/10.1080/07350015.1983.10509354>
- Frei E, Gamma A, Pascual-Marqui R, Lehmann D, Hell D, Vollenweider FX (2001). Localization of MDMA-induced brain activity in healthy volunteers using low resolution brain electromagnetic tomography (LORETA). *Hum Brain Mapp* 14:152–165. <https://doi.org/10.1002/hbm.1049>
- Gaser C, Dahnke R, Thompson PM, Kurth F, Luders E, the Alzheimer's Disease Neuroimaging Initiative (2024). CAT: a computational anatomy toolbox for the analysis of structural MRI data. *GigaScience* 13:giae049. <https://doi.org/10.1093/gigascience/giae049>
- Ge Y, Dudoit S, Speed TP (2003). Resampling-based multiple testing for microarray data analysis. *Test* 12:1–77. <https://doi.org/10.1007/BF02595811>
- Goncharova II, McFarland DJ, Vaughan TM, Wolpaw JR (2003). EMG contamination of EEG: spectral and topographical characteristics. *Clin Neurophysiol* 114:1580–1593. <https://doi.org/10.1016/S1388-2457(03)00093-2>
- Gramfort A, Luessi M, Larson E, Engemann DA, Strohmeier D, Brodbeck C, et al. (2013). MEG and EEG data analysis with MNE-Python. *Front Neurosci* 7:267. <https://doi.org/10.3389/fnins.2013.00267>
- Gramfort A, Papadopoulo T, Olivi E, Clerc M (2010). OpenMEEG: opensource software for quasistatic bioelectromagnetics. *Biomed Eng Online* 9:45. <https://doi.org/10.1186/1475-925X-9-45>
- Hämäläinen MS, Ilmoniemi RJ (1994). Interpreting magnetic fields of the brain: minimum norm estimates. *Med Biol Eng Comput* 32:35–42. <https://doi.org/10.1007/BF02512476>
- Hauk O, Stenroos M, Treder MS (2022). Towards an objective evaluation of EEG/MEG source estimation methods – the linear approach. *NeuroImage* 255:119177. <https://doi.org/10.1016/j.neuroimage.2022.119177>
- Hauk O, Wakeman DG, Henson R (2011). Comparison of noise-normalized minimum norm estimates for MEG analysis using multiple resolution metrics. *NeuroImage* 54:1966–1974. <https://doi.org/10.1016/j.neuroimage.2010.09.053>
- Hedges LV (1981). Distribution theory for Glass's estimator of effect size and related estimators. *J Educ Stat* 6:107–128. <https://doi.org/10.3102/10769986006002107>
- Hipp JF, Hawellek DJ, Corbetta M, Siegel M, Engel AK (2012). Large-scale cortical correlation structure of spontaneous oscillatory activity. *Nat Neurosci* 15:884–890. <https://doi.org/10.1038/nn.3101>
- Hodges JL, Lehmann EL (1963). Estimates of location based on rank tests. *Ann Math Stat* 34:598–611. <https://doi.org/10.1214/aoms/1177704172>
- Huang H, Liu Y, Yuan M, Marron JS (2015). Statistical significance of clustering using soft thresholding. *J Comput Graph Stat* 24:975–993. <https://doi.org/10.1080/10618600.2014.948179>
- Hubert L, Arabie P (1985). Comparing partitions. *J Classif* 2:193–218. <https://doi.org/10.1007/BF01908075>
- José-García A, Gómez-Flores W (2023). CVIK: a Matlab-based cluster validity index toolbox for automatic data clustering. *SoftwareX* 22:101359. <https://doi.org/10.1016/j.softx.2023.101359>
- Kemp B, Olivan J (2003). European data format 'plus' (EDF+), an EDF alike standard format for the exchange of physiological data. *Clin Neurophysiol* 114:1755–1761. <https://doi.org/10.1016/S1388-2457(03)00123-8>
- Khambhati AN, Mattar MG, Wymbs NF, Grafton ST, Bassett DS (2018). Beyond modularity: fine-scale mechanisms and rules for brain network reconfiguration. *NeuroImage* 166:385–399. <https://doi.org/10.1016/j.neuroimage.2017.11.015>
- Kullback S, Kupperman M, Ku HH (1962). Tests for contingency tables and Markov chains. *Technometrics* 4:573–608. <https://doi.org/10.1080/00401706.1962.10490041>
- Kybic J, Clerc M, Abboud T, Faugeras O, Keriven R, Papadopoulo T (2005). A common formalism for the integral formulations of the forward EEG problem. *IEEE Trans Med Imaging* 24:12–28. <https://doi.org/10.1109/TMI.2004.837363>
- Lachaux JP, Rodriguez E, Martinerie J, Varela FJ (1999). Measuring phase synchrony in brain signals. *Hum Brain Mapp* 8:194–208. <https://doi.org/10.1002/(SICI)1097-0193(1999)8:4%3C194::AID-HBM4%3E3.0.CO;2-C>
- Lakens D (2013). Calculating and reporting effect sizes to facilitate cumulative science: a practical primer for t-tests and ANOVAs. *Front Psychol* 4:863. <https://doi.org/10.3389/fpsyg.2013.00863>
- Liu AK, Dale AM, Belliveau JW (2002). Monte Carlo simulation studies of EEG and MEG localization accuracy. *Hum Brain Mapp* 16:47–62. <https://doi.org/10.1002/hbm.10024>
- Liu Y, Hayes DN, Nobel A, Marron JS (2008). Statistical significance of clustering for high-dimension, low-sample size data. *J Am Stat Assoc* 103:1281–1293. <https://doi.org/10.1198/016214508000000454>
- Lloyd SP (1982). Least squares quantization in PCM. *IEEE Trans Inf Theory* 28:129–137. <https://doi.org/10.1109/TIT.1982.1056489>
- Long JS, Ervin LH (2000). Using heteroscedasticity consistent standard errors in the linear regression model. *Am Stat* 54:217–224. <https://doi.org/10.1080/00031305.2000.10474549>
- MacKinnon JG (2013). Thirty years of heteroskedasticity-robust inference. In: *Recent Advances and Future Directions in Causality, Prediction, and Specification Analysis*, Springer, 437–461. <https://doi.org/10.1007/978-1-4614-1653-1_17>
- MacKinnon JG, White H (1985). Some heteroskedasticity-consistent covariance matrix estimators with improved finite sample properties. *J Econom* 29:305–325. <https://doi.org/10.1016/0304-4076(85)90158-7>
- Marcus R, Peritz E, Gabriel KR (1976). On closed testing procedures with special reference to ordered analysis of variance. *Biometrika* 63:655–660. <https://doi.org/10.1093/biomet/63.3.655>
- Maris E, Oostenveld R (2007). Nonparametric statistical testing of EEG- and MEG-data. *J Neurosci Methods* 164:177–190. <https://doi.org/10.1016/j.jneumeth.2007.03.024>
- Moddemeijer R (1989). On estimation of entropy and mutual information of continuous distributions. *Signal Processing* 16:233–248. <https://doi.org/10.1016/0165-1684(89)90132-1>
- Murray MM, Brunet D, Michel CM (2008). Topographic ERP analyses: a step-by-step tutorial review. *Brain Topogr* 20:249–264. <https://doi.org/10.1007/s10548-008-0054-5>
- O'Neill GC, Tewarie PK, Colclough GL, Gascoyne LE, Hunt BAE, Morris PG, Woolrich MW, Brookes MJ (2017). Measurement of dynamic task related functional networks using MEG. *NeuroImage* 146:667–678. <https://doi.org/10.1016/j.neuroimage.2016.08.061>
- Oostenveld R, Fries P, Maris E, Schoffelen JM (2011). FieldTrip: open source software for advanced analysis of MEG, EEG, and invasive electrophysiological data. *Comput Intell Neurosci* 2011:156869. <https://doi.org/10.1155/2011/156869>
- Pascual-Marqui RD (2007). Discrete, 3D distributed, linear imaging methods of electric neuronal activity. Part 1: exact, zero error localization. *arXiv* 0710.3341. <https://doi.org/10.48550/arXiv.0710.3341>
- Pascual-Marqui RD, Lehmann D, Koukkou M, Kochi K, Anderer P, Saletu B, et al. (2011). Assessing interactions in the brain with exact low-resolution electromagnetic tomography. *Philos Trans A Math Phys Eng Sci* 369:3768–3784. <https://doi.org/10.1098/rsta.2011.0081>
- Pascual-Marqui RD, Michel CM, Lehmann D (1995). Segmentation of brain electrical activity into microstates: model estimation and validation. *IEEE Trans Biomed Eng* 42:658–665. <https://doi.org/10.1109/10.391164>
- Poulsen AT, Pedroni A, Langer N, Hansen LK (2018). Microstate EEGlab toolbox: an introductory guide. *bioRxiv* 289850. <https://doi.org/10.1101/289850>
- Prichard D, Theiler J (1994). Generating surrogate data for time series with several simultaneously measured variables. *Phys Rev Lett* 73:951–954. <https://doi.org/10.1103/PhysRevLett.73.951>
- Roodman D, Nielsen MØ, MacKinnon JG, Webb MD (2019). Fast and wild: bootstrap inference in Stata using boottest. *Stata J* 19:4–60. <https://doi.org/10.1177/1536867X19830877>
- Rubinov M, Sporns O (2010). Complex network measures of brain connectivity: uses and interpretations. *NeuroImage* 52:1059–1069. <https://doi.org/10.1016/j.neuroimage.2009.10.003>
- Salisbury D, Seebold D, Coffman B (2021). EEG: First Episode Psychosis vs. Control Resting Task 1. *OpenNeuro* ds003944, version 1.0.0. <https://doi.org/10.18112/openneuro.ds003944.v1.0.0>
- Salisbury D, Seebold D, Coffman B (2021). EEG: First Episode Psychosis vs. Control Resting Task 2. *OpenNeuro* ds003947, version 1.0.0. <https://doi.org/10.18112/openneuro.ds003947.v1.0.0>
- Schaefer A, Kong R, Gordon EM, Laumann TO, Zuo XN, Holmes AJ, et al. (2018). Local-global parcellation of the human cerebral cortex from intrinsic functional connectivity MRI. *Cereb Cortex* 28:3095–3114. <https://doi.org/10.1093/cercor/bhx179>
- Seabold S, Perktold J (2010). Statsmodels: econometric and statistical modeling with Python. *Proc 9th Python in Science Conference*, 92–96. <https://doi.org/10.25080/Majora-92bf1922-011>
- Spearman C (1910). Correlation calculated from faulty data. *Br J Psychol* 3:271–295. <https://doi.org/10.1111/j.2044-8295.1910.tb00206.x>
- Stam CJ, Nolte G, Daffertshofer A (2007). Phase lag index: assessment of functional connectivity from multi channel EEG and MEG with diminished bias from common sources. *Hum Brain Mapp* 28:1178–1193. <https://doi.org/10.1002/hbm.20346>
- Tadel F, Baillet S, Mosher JC, Pantazis D, Leahy RM (2011). Brainstorm: a user-friendly application for MEG/EEG analysis. *Comput Intell Neurosci* 2011:879716. <https://doi.org/10.1155/2011/879716>
- van Elteren PH (1960). On the combination of independent two-sample tests of Wilcoxon. *Bull Int Stat Inst* 37:351–361.
- Van Veen BD, van Drongelen W, Yuchtman M, Suzuki A (1997). Localization of brain electrical activity via linearly constrained minimum variance spatial filtering. *IEEE Trans Biomed Eng* 44:867–880. <https://doi.org/10.1109/10.623056>
- Váša F, Seidlitz J, Romero-Garcia R, Whitaker KJ, Rosenthal G, Vértes PE, et al. (2018). Adolescent tuning of association cortex in human structural brain networks. *Cereb Cortex* 28:281–294. <https://doi.org/10.1093/cercor/bhx249>
- Vinck M, Oostenveld R, van Wingerden M, Battaglia F, Pennartz CMA (2011). An improved index of phase-synchronization for electrophysiological data in the presence of volume-conduction, noise and sample-size bias. *NeuroImage* 55:1548–1565. <https://doi.org/10.1016/j.neuroimage.2011.01.055>
- von Wegner F (2026). mstsa: a Python library for information-theoretic and statistical analysis of EEG microstate sequences. *PsyArXiv* preprint. <https://doi.org/10.31234/osf.io/cwgnj_v1>
- von Wegner F, Hermann G, Tödt I, Todtenhaupt IK, Laufs H (2025). Higher-order EEG microstate syntax and surrogate testing. *Comput Biol Med* 193:110367. <https://doi.org/10.1016/j.compbiomed.2025.110367>
- von Wegner F, Laufs H (2018). Information-theoretical analysis of EEG microstate sequences in Python. *Front Neuroinform* 12:30. <https://doi.org/10.3389/fninf.2018.00030>
- von Wegner F, Tagliazucchi E, Laufs H (2017). Information-theoretical analysis of resting state EEG microstate sequences – non-Markovianity, non-stationarity and periodicities. *NeuroImage* 158:99–111. <https://doi.org/10.1016/j.neuroimage.2017.06.062>
- Vos de Wael R, Benkarim O, Paquola C, Lariviere S, Royer J, Tavakol S, et al. (2020). BrainSpace: a toolbox for the analysis of macroscale gradients in neuroimaging and connectomics datasets. *Commun Biol* 3:103. <https://doi.org/10.1038/s42003-020-0794-7>
- Wen H, Liu Z (2016). Separating fractal and oscillatory components in the power spectrum of neurophysiological signal. *Brain Topogr* 29:13–26. <https://doi.org/10.1007/s10548-015-0448-0>
- Westfall PH, Young SS (1993). *Resampling-Based Multiple Testing: Examples and Methods for p-Value Adjustment*. Wiley, New York.
- What Works Clearinghouse (2022). *What Works Clearinghouse Procedures and Standards Handbook, Version 5.0*, appendix E. U.S. Department of Education, Institute of Education Sciences, National Center for Education Evaluation and Regional Assistance. <https://ies.ed.gov/ncee/wwc/Handbooks>
- Whitham EM, Pope KJ, Fitzgibbon SP, Lewis T, Clark CR, Loveless S, et al. (2007). Scalp electrical recording during paralysis: quantitative evidence that EEG frequencies above 20 Hz are contaminated by EMG. *Clin Neurophysiol* 118:1877–1888. <https://doi.org/10.1016/j.clinph.2007.04.027>
- Widrow B, Kollár I (2008). *Quantization Noise: Roundoff Error in Digital Computation, Signal Processing, Control, and Communications*. Cambridge University Press, Cambridge. <https://doi.org/10.1017/CBO9780511754661>
- Williams NJ, Daly I, Nasuto SJ (2018). Markov model-based method to analyse time-varying networks in EEG task-related data. *Front Comput Neurosci* 12:76. <https://doi.org/10.3389/fncom.2018.00076>
- Winkler AM, Ridgway GR, Webster MA, Smith SM, Nichols TE (2014). Permutation inference for the general linear model. *NeuroImage* 92:381–397. <https://doi.org/10.1016/j.neuroimage.2014.01.060>
- Winkler AM, Webster MA, Vidaurre D, Nichols TE, Smith SM (2015). Multi-level block permutation. *NeuroImage* 123:253–268. <https://doi.org/10.1016/j.neuroimage.2015.05.092>
- Yeo BT, Krienen FM, Sepulcre J, Sabuncu MR, Lashkari D, Hollinshead M, et al. (2011). The organization of the human cerebral cortex estimated by intrinsic functional connectivity. *J Neurophysiol* 106:1125–1165. <https://doi.org/10.1152/jn.00338.2011>
- Zalesky A, Fornito A, Bullmore ET (2010). Network-based statistic: identifying differences in brain networks. *NeuroImage* 53:1197–1207. <https://doi.org/10.1016/j.neuroimage.2010.06.041>
