function kind = edf_discontinuous(file)
%EDF_DISCONTINUOUS 'EDF+D' or 'BDF+D' for a discontinuous EDF+ or BDF+ file, '' otherwise.
%   kind = edf_discontinuous(file): EDF+D and BDF+D files hold data records
%   with gaps between them (their onsets in the annotations), which
%   FieldTrip reads as one continuous signal. The 'reserved' field of the
%   header (bytes 193-236) says EDF+C/BDF+C (continuous) or EDF+D/BDF+D
%   (Kemp and Olivan 2003). '' for another format, a continuous file, or a
%   file that cannot be read (the reader then says why).
%   get_eeg_data stops on such a file; settings_key marks its input key, so
%   that outputs made from it by an earlier version are not up to date.
kind = '';
[~, ~, ext] = fileparts(file);
if ~any(strcmpi(ext, {'.edf', '.bdf'})), return; end
fid = fopen(file, 'r');
if fid < 0, return; end
c = onCleanup(@() fclose(fid));
h = fread(fid, 236, '*uint8')';
if numel(h) < 236, return; end
reserved = strtrim(char(h(193:236)));
if any(startsWith(reserved, {'EDF+D', 'BDF+D'}, 'IgnoreCase', true))
    kind = upper(reserved(1:5));
end
end
