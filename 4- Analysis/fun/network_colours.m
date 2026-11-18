function [rgb, full] = network_colours(names)
%NETWORK_COLOURS Colour and full name of each network: one colour per network.
%   [rgb, full] = network_colours(names): one row (0-1) and one full name per
%   name. Give the networks of one column of the network table (with
%   repeats, in any order): the same name always gets the same colour, and
%   two different networks never share one.
%   - The Yeo-7 names take the colours of Yeo et al. (2011): VIS, SMN, DAN,
%     SAL, LIM (darkened from Yeo's pale green so that it shows on white),
%     FPN, DMN; AUD teal; "Other" grey.
%   - The aliases of rsn_lab take the colour of their Yeo-7 network (SAN =
%     SAL, MOT = SMN, VAN = SAL, CON = FPN), unless that network is among
%     the names too.
%   - Every other name (and such an alias) takes the next colour of a fixed
%     palette that no network of the names already has, in alphabetical
%     order of the names, then evenly spaced hues.
%   full: the network's name written out ('DMN' -> 'Default mode'); other
%   names as given.
names = string(names(:));
key = upper(strtrim(names));
tab = {                                               % canonical names first: they keep their colour
    'VIS',   [120 18 134],  'Visual'
    'SMN',   [70 130 180],  'Somatomotor'
    'DAN',   [0 118 14],    'Dorsal attention'
    'SAL',   [196 58 250],  'Salience / ventral attention'
    'LIM',   [150 175 80],  'Limbic'
    'FPN',   [230 148 34],  'Frontoparietal'
    'DMN',   [205 62 78],   'Default mode'
    'AUD',   [0 160 160],   'Auditory'
    'OTHER', [150 150 150], 'Other (no network)'
    'MOT',   [70 130 180],  'Somatomotor'
    'SAN',   [196 58 250],  'Salience'
    'VAN',   [196 58 250],  'Ventral attention'
    'CON',   [230 148 34],  'Frontoparietal control'
    };
palette = [140 86 75; 31 60 130; 227 119 194; 128 0 0; 188 189 34; 23 190 207; 0 114 178; 213 94 0
           204 121 167; 86 180 233; 0 158 115; 240 200 40];
[u, first] = unique(key);                             % alphabetical
col = nan(numel(u), 3);
nm = names(first);
used = zeros(0, 3);
for t = 1:size(tab, 1)
    i = find(u == tab{t, 1});
    if isempty(i), continue; end
    nm(i) = tab{t, 3};
    if ~any(all(used == tab{t, 2}, 2))
        col(i, :) = tab{t, 2};
        used = [used; tab{t, 2}]; %#ok<AGROW>
    end
end
p = 1;  h = 0;
for i = find(isnan(col(:, 1)))'
    while p <= size(palette, 1) && ~isempty(used) && min(vecnorm(used - palette(p, :), 2, 2)) < 50
        p = p + 1;                                    % too close to a colour already taken
    end
    if p <= size(palette, 1)
        c = palette(p, :);  p = p + 1;
    else                                              % more networks than the palette: golden-ratio hues
        h = h + 1;
        c = 255 * hsv2rgb([mod(0.07 + 0.618 * h, 1), 0.75, 0.70]);
    end
    col(i, :) = c;
    used = [used; c]; %#ok<AGROW>
end
[~, loc] = ismember(key, u);
rgb = col(loc, :) / 255;
full = nm(loc);
end
