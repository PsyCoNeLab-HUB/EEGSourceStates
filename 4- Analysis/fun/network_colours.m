function [rgb, full] = network_colours(names)
%NETWORK_COLOURS Colour and full name of each network: one colour per network.
%   [rgb, full] = network_colours(names): one row (0-1) and one full name per
%   name. Give the networks of one column of the network table (with
%   repeats, in any order): the same name always gets the same colour, and
%   two different networks get colours that are told apart: at least 25
%   CIELAB units (CIE76) from every colour already taken and from white,
%   as far as that many networks allow (Yeo's colours as they are).
%   - The Yeo-7 names take the colours of Yeo et al. (2011): VIS, SMN, DAN,
%     SAL, LIM (darkened from Yeo's pale green so that it shows on white),
%     FPN, DMN; AUD teal; "Other" grey (also a blank name, and "other" in
%     any case: network_labels).
%   - The aliases of rsn_lab take the colour of their Yeo-7 network (SAN =
%     SAL, MOT = SMN, VAN = SAL, CON = FPN), unless that network is among
%     the names too.
%   - Every other name (and such an alias), in alphabetical order of the
%     names, takes the next colour of a fixed palette that is that far from
%     the colours taken; after the palette, the next golden-ratio step of
%     hue (at three levels of saturation and brightness) that is, or the
%     farthest of the next 120 when none is.
%   full: the network's name written out ('DMN' -> 'Default mode'); other
%   names as given.
names = network_labels(names);
key = upper(names);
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
dmin = 25;                                            % CIELAB units (CIE76)
ref = lab_of([used; 255 255 255]);                    % the colours taken, and white
sv = [0.75 0.70; 0.55 0.92; 0.90 0.45];               % saturation, brightness of the hues
p = 1;  h = 0;
for i = find(isnan(col(:, 1)))'
    while p <= size(palette, 1) && min(vecnorm(ref - lab_of(palette(p, :)), 2, 2)) < dmin
        p = p + 1;                                    % too close to a colour already taken
    end
    if p <= size(palette, 1)
        c = palette(p, :);  p = p + 1;
    else                                              % more networks than the palette: golden-ratio hues
        best = -1;
        for t = 1:120
            h = h + 1;
            ct = 255 * hsv2rgb([mod(0.07 + 0.618 * h, 1), sv(mod(h, 3) + 1, :)]);
            d = min(vecnorm(ref - lab_of(ct), 2, 2));
            if d > best, c = ct;  best = d; end
            if d >= dmin, break; end
        end
    end
    col(i, :) = c;
    ref = [ref; lab_of(c)]; %#ok<AGROW>
end
[~, loc] = ismember(key, u);
rgb = col(loc, :) / 255;
full = nm(loc);
end

function L = lab_of(rgb)
% CIELAB (D65) of sRGB rows 0-255
c = rgb / 255;
lin = c <= 0.04045;
c(lin) = c(lin) / 12.92;
c(~lin) = ((c(~lin) + 0.055) / 1.055) .^ 2.4;
xyz = c * [0.4124 0.2126 0.0193; 0.3576 0.7152 0.1192; 0.1805 0.0722 0.9505] ./ [0.95047 1 1.08883];
f = xyz .^ (1 / 3);
small = xyz <= (6 / 29) ^ 3;
f(small) = xyz(small) / (3 * (6 / 29) ^ 2) + 4 / 29;
L = [116 * f(:, 2) - 16, 500 * (f(:, 1) - f(:, 2)), 200 * (f(:, 2) - f(:, 3))];
end
