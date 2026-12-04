% coolwarm.m - build a diverging (blue-white-red) colormap whose white point sits at a chosen data value.
% cmap = coolwarm(rgb_data, n, white_val, clim)
% Returns cmap [~n x 3] RGB in [0,1]. The lower (cool) half of rgb_data is resampled to n_lower colours
% and the upper (warm) half to n_upper colours so that white falls at white_val within clim.
% Used by plot_ALM_windfarm_ABL.m with rgb_data = COLORMAP_HOT_COLD (from COLORMAP_HOT_COLD.mat),
% n = 35, white_val = 1, clim = [0.3 1.2] for u/U_ref contours (white = freestream velocity).
% Publication link: only through its caller plot_ALM_windfarm_ABL.m, which writes the JRSE 2026 figures to figures_farm/ (see that header).
function cmap = coolwarm(rgb_data, n, white_val, clim)
    % Inputs:
    % rgb_data  - [Nx3] RGB values from your file
    % white_val - Scalar value where white should be placed
    % clim      - [min, max] data limits
    % n         - Total number of colours in final colormap

    % Ensure it's [0-1] scale
    if max(rgb_data(:)) > 1
        rgb_data = rgb_data / 255;
    end

    % Locate white index (approx at middle)
    white_idx = find(all(abs(rgb_data - 1) < 1e-6, 2));  % row index/indices of pure white [1 1 1] in the input map
    if isempty(white_idx)
        error('No pure white found in RGB data.');
    end

    % Split into below and above white
    lower = rgb_data(1:white_idx(1), :);
    upper = rgb_data(white_idx(end):end, :);

    % Compute number of entries below and above white_val
    % Fraction of the colour range lying below the white value: (white_val - cmin)/(cmax - cmin).
    white_frac = (white_val - clim(1)) / (clim(2) - clim(1));
    n_lower = max(round(white_frac * n), 1);
    n_upper = max(n - n_lower, 1);

    % Interpolate both halves
    cmap_lower = interp1(linspace(0, 1, size(lower, 1)), lower, linspace(0, 1, n_lower), 'linear');
    cmap_upper = interp1(linspace(0, 1, size(upper, 1)), upper, linspace(0, 1, n_upper), 'linear');

    % Merge halves, avoiding double white
    if isequal(cmap_lower(end,:), cmap_upper(1,:))
        cmap = [cmap_lower; cmap_upper(2:end,:)];
    else
        cmap = [cmap_lower; cmap_upper];
    end
end
