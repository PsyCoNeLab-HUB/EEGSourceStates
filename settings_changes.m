function d = settings_changes(A, B, prefix)
%SETTINGS_CHANGES The settings that differ between two runs.
%   d = settings_changes(A, B): names of the fields whose values differ
%   (cell of char; fields of nested structs as 'psd.n_perm'), for two
%   structs of settings (settings_snapshot, states_settings, or the
%   settings part of a stage 1 key), A the earlier run's. Some settings are
%   left out of these structs when they have their default value (the
%   scout function 'mean', an empty S.k_fixed, ...: omitted_defaults
%   below): when only one of the two has such a field, it is compared with
%   that default (fields of nested structs too: 'psd.min_r2'). Any other
%   field that only one of the two has is not
%   counted: a setting added by a later version takes its default, which
%   is what the earlier version did. S.measure_windows is compared as a
%   whole (its fields are measures). Empty values ([], '', {}) are equal.
%   Caps and atlases (montages, atlases) are compared by file name: the
%   settings of stage 1 keep a cap or atlas given as a file by its name
%   (and its content, montages_files) since 1.4.0, by its path before.
if nargin < 3, prefix = ''; end
d = cell(1, 0);
[omitted, nested] = omitted_defaults();
f = union(fieldnames(A), fieldnames(B), 'stable');
for i = 1:numel(f)
    name = [prefix f{i}];
    inA = isfield(A, f{i});
    inB = isfield(B, f{i});
    if inA && inB
        a = A.(f{i});
        b = B.(f{i});
    elseif isempty(prefix) && isfield(omitted, f{i})   % left out with its default value
        if inA, a = A.(f{i}); b = omitted.(f{i}); else, a = omitted.(f{i}); b = B.(f{i}); end
    elseif ~isempty(prefix) && any(strcmp(nested(:, 1), name))   % a nested one
        v = nested{strcmp(nested(:, 1), name), 2};
        if inA, a = A.(f{i}); b = v; else, a = v; b = B.(f{i}); end
    else
        continue                                    % a setting of another version
    end
    if ismember(name, {'montages', 'atlases'})
        a = file_names(a);  b = file_names(b);
    end
    if isstruct(a) && isstruct(b) && isscalar(a) && isscalar(b) && ~strcmp(name, 'measure_windows')
        d = [d, settings_changes(a, b, [name '.'])]; %#ok<AGROW>
    elseif ~same_value(a, b)
        d{end + 1} = name; %#ok<AGROW>
    end
end
end

function [o, nested] = omitted_defaults()
% the settings that settings_key, states_settings and settings_snapshot
% leave out when they have this value, and those that earlier versions did
% not have, with the value that does what they did (S.group_test and
% S.statistical_analysis, 1.4.0; S.id_fields, S.exchangeability_blocks,
% the paired fields of S.comparisons, S.fit_windows, S.k_rule and
% S.psd.channel_share, S.table_id_field and S.wide_by, 1.5.0);
% nested: the same for fields of nested structs, by their full name
nested = {'psd.min_r2', []; 'psd.channel_share', 1; 'comparisons.pair_by', ''; 'comparisons.covariates', {}; 'comparisons.change', {}};
o = struct('scout_function', 'mean', 'bad_events', {{'bad*'}}, 'lcmv_kappa', [], ...
    'measure_windows', struct(), 'k_fixed', [], 'sequence_features', true, ...
    'sequence_windows', 'shortest', 'sequence_surrogates', 200, 'individual_bands', false, ...
    'group_test', 'permutation', 'aec_orth_regression', 'recording', 'state_matrix', 'windows', ...
    'statistical_analysis', true, 'id_fields', '', 'exchangeability_blocks', '', 'fit_windows', 'all', 'k_rule', 'tolerance', ...
    'table_id_field', '', 'wide_by', '');
end

function c = file_names(c)
% the name (with extension) of each entry given with a folder
if ~(ischar(c) || isstring(c) || iscellstr(c)), return; end
c = cellstr(c);
for i = 1:numel(c)
    if any(c{i} == '/' | c{i} == '\')
        [~, name, ext] = fileparts(c{i});
        c{i} = [name ext];
    end
end
end

function tf = same_value(a, b)
tf = isequaln(a, b) || (isempty(a) && isempty(b));
if ~tf && (ischar(a) || isstring(a) || iscellstr(a)) && (ischar(b) || isstring(b) || iscellstr(b))
    tf = isequal(string(a), string(b));      % 'x', "x" and {'x'}: one setting
end
end
