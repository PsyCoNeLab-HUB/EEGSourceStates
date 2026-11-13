function p = default_params(S)
%DEFAULT_PARAMS Settings of a simulated dataset (see sim.simulate_dataset).
%   p = sim.default_params(S), S from pipeline_settings (the forward model
%   is the one of stage 1: S.montages{1}, S.atlases{1}). The model, per
%   recording:
%   - every region carries an independent beta oscillation (band p.band)
%     and 1/f background activity, on a 1-cm cortical patch around its seed;
%   - K states, each a network of regions (p.state_networks: Yeo-7 networks
%     of 4- Analysis/DK68_networks.csv, column rsn_yeo7); while state k is
%     active, its regions share a common beta driver with fixed,
%     region-specific phase lags (non-zero lag, so wPLI can see it), with
%     weight p.coupling, and their beta amplitude is multiplied by
%     p.state_gain;
%   - states follow each other in segments of random length (exponential,
%     mean p.mean_segment_s, at least p.min_segment_s); each segment's state
%     is drawn from the subject's occupancy, itself drawn around the group's
%     occupancy (p.occupancy, Dirichlet with concentration
%     p.occupancy_concentration);
%   - diffuse background from p.brain_noise_sources random cortical
%     vertices, then white sensor noise.
%   Defaults are a positive control (states separable after source
%   reconstruction); p.state_gain = 1 (coupling without an amplitude
%   change) is the hard case. The subject table plants a correlation
%   p.table.planted_r between PSYRATS_AudHall_Scale and the true occupancy
%   of state 2 in the second group.
p.name = 'sim_states';
p.out_dir = fullfile(S.root, 'simulated', p.name);
p.groups = {'control', 'patient'};
p.n_per_group = [16, 16];
p.srate = 512;
p.channels = {};                   % labels of S.montages{1} to simulate ({} = every channel of the cap)
p.duration_s = 182;
p.format = 'set';                  % 'set', 'edf', 'bdf' or 'vhdr', or a cell (one per subject, cycled)
p.band = [13, 20];
p.state_networks = {'DMN', 'VIS', 'SAL'};      % Yeo-7 networks: 20, 12, 10 DK regions
p.coupling = 0.95;
p.state_gain = 3;                  % beta amplitude of a network while its state is on (1 = no change)
p.lag_jitter_rad = 0.2;            % subject-to-subject variation of the regions' phase lags
p.mean_segment_s = 1.0;
p.min_segment_s = 0.2;
p.crossfade_s = 0.05;
p.occupancy = [1/3, 1/3, 1/3; 0.25, 0.45, 0.30];   % rows = groups
p.occupancy_concentration = 30;
p.patch_radius_m = 0.01;
p.osc_rms = 1;
p.pink_rms = 1;
p.brain_noise_sources = 300;
p.brain_noise_rms = 1;
p.sensor_noise = 0.05;             % fraction of the sensor signal RMS
p.scale_uv = 10;                   % sensor RMS in microvolts
p.alpha_rms = 0;                   % optional alpha rhythm (0 = none): its amplitude on the regions of
p.alpha_network = 'VIS';           %   this Yeo-7 network, noise with a spectral peak at each subject's
p.alpha_iaf = [10.4, 9.7];         %   individual alpha frequency (IAF), drawn around its group's mean
p.alpha_iaf_sd = 0.5;              %   (one per group; Murphy & Ongur 2019: 10.40 vs 9.72 Hz) with this SD
p.alpha_sd_hz = 0.7;               %   width of the peak (Gaussian SD of the amplitude spectrum, Hz)
p.leadfield_file = '';             % '' = the forward model of stage 1; a file (G_normal, labels) = another one
p.seed = 1;
p.table.planted_r = 0.6;
p.table.missing_mccb = 2;          % patients without MCCB scores
end
