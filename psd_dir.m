function d = psd_dir(S)
%PSD_DIR Folder of the outputs of the PSD analysis.
%   d = psd_dir(S): results/PSD/<S.run_name>, 'main' when S.run_name is
%   empty; with S.analysis_name (a variant of the statistics on the same
%   spectra), results/PSD/<S.run_name or main>_<S.analysis_name>. The
%   spectra themselves are kept in results/PSD/spectra (psd_spectra).
name = 'main';
if isfield(S, 'run_name') && ~isempty(S.run_name), name = char(S.run_name); end
if isfield(S, 'analysis_name') && ~isempty(S.analysis_name), name = [name '_' char(S.analysis_name)]; end
d = fullfile(S.results, 'PSD', name);
end
