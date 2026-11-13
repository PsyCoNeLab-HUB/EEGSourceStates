function bytes = available_memory()
%AVAILABLE_MEMORY Memory available now, in bytes (NaN if unknown).
%   Free plus reclaimable memory (macOS: vm_stat free, inactive, speculative
%   and purgeable pages; Linux: MemAvailable; Windows: memory()), not the
%   installed memory: other programs and MATLAB sessions are taken into
%   account. Used to choose how many parallel workers a step can run
%   without swapping.
bytes = NaN;
try
    if ismac
        [st, out] = system('vm_stat');
        if st == 0
            page = str2double(regexp(out, 'page size of (\d+) bytes', 'tokens', 'once'));
            n = 0;
            for f = {'free', 'inactive', 'speculative', 'purgeable'}      % reclaimable pages
                tok = regexp(out, ['Pages ' f{1} ':\s+(\d+)'], 'tokens', 'once');
                if ~isempty(tok), n = n + str2double(tok{1}); end
            end
            bytes = n * page;
        end
    elseif isunix
        txt = fileread('/proc/meminfo');
        tok = regexp(txt, 'MemAvailable:\s+(\d+)\s+kB', 'tokens', 'once');
        if isempty(tok), tok = regexp(txt, 'MemFree:\s+(\d+)\s+kB', 'tokens', 'once'); end
        if ~isempty(tok), bytes = 1024 * str2double(tok{1}); end
    elseif ispc
        user = memory();
        bytes = user.MemAvailableAllArrays;
    end
catch
end
if ~(bytes > 0), bytes = NaN; end
end
