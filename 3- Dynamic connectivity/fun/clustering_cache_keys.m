function [keys, code] = clustering_cache_keys(S, K)
%CLUSTERING_CACHE_KEYS Keys under which a cached clustering is up to date.
%   keys = clustering_cache_keys(S, K): K holds what the clustering depends
%   on besides its code (stage 3: the recordings' IDs, their numbers of
%   windows, their stage 1 keys, the clustering settings, the seed and the
%   method). keys{1} is the key of a clustering made now: K with the
%   fingerprint of the clustering code (code_fingerprint 'clustering': the
%   files of fun/Clustering, with the modkmeans version). The other keys
%   are the ones K had with earlier clustering code that
%   "3- Dynamic connectivity/fun/Clustering/equivalent_code.txt" lists as
%   clustering the same as the current code (a change of comments only, for
%   instance; a row can be limited to some methods, K.method): a clustering
%   cached under any of these keys is up to date, as stage 1 outputs are
%   with settings_key.
%   [keys, code] = clustering_cache_keys(S, K) also gives the current code
%   (the second output of code_fingerprint), the first column of
%   equivalent_code.txt.
[K.code, code, toolboxes] = code_fingerprint(S, 'clustering');
keys = {hash_text(jsonencode(K))};
for earlier = equivalent_code(S, code, K.method)
    K.code = hash_text([earlier{1} toolboxes]);
    keys{end + 1} = hash_text(jsonencode(K)); %#ok<AGROW>
end
end

function earlier = equivalent_code(S, code, method)
% the earlier clustering codes that equivalent_code.txt lists for the
% current one: rows '<current> <earlier> <note>', lines starting with % are
% comments (the format of stage 1's list, read by settings_key); a note
% that starts with methods and a colon ('modkmeans: ...', or several
% joined by commas) limits the row to clusterings of those methods
earlier = {};
f = fullfile(stage_folder(S.root, 'Dynamic connectivity'), 'fun', 'Clustering', 'equivalent_code.txt');
if ~isfile(f), return; end
rows = strtrim(splitlines(fileread(f)));
rows = rows(~startsWith(rows, '%') & strlength(rows) > 0);
for i = 1:numel(rows)
    w = split(rows{i});
    if numel(w) < 2 || ~strcmp(w{1}, code), continue; end
    if numel(w) >= 3 && endsWith(w{3}, ':') && ~ismember(method, split(extractBefore(w{3}, strlength(w{3})), ','))
        continue                                    % a row for other methods
    end
    earlier{end + 1} = w{2}; %#ok<AGROW>
end
end
