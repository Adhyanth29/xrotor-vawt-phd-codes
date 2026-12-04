% hex2rgb.m - convert hexadecimal colour string(s) to MATLAB RGB triplets.
% rgb = hex2rgb(hex)
%   hex : char array '#RRGGBB' or 'RRGGBB' (leading '#' optional). Several colours may be concatenated
%         without separators, e.g. 'FF000000FF00', giving one row per colour.
%   rgb : [n x 3] double, values in [0, 1].
% Used by plot_ALM_windfarm_rotor_performance.m (JRSE 2026 Fig. 9 bar colours: orange/black/cyan for
% pitch -10/0/+10 deg).
%% Helper function (put at end of your file or in its own .m file)
function rgb = hex2rgb(hex)
    if hex(1) == '#'
        hex = hex(2:end);
    end
    % sscanf '%2x' reads two hex digits at a time -> column of 0..255 values; reshape to 3 x n, transpose
    % to n x 3 and scale by 1/255.
    rgb = reshape(sscanf(hex, '%2x'), 3, []).' / 255;
end