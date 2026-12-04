% self_colormap_load.m - load the hot-cold colormap and rescale it to a symmetric range.
% COLORMAP_p = self_colormap_load()
%   COLORMAP_p : [N x 3] RGB colormap with white at 0, red up to +1, blue down to -1, 10 levels
% Requires COLORMAP_HOT_COLD.mat (variable COLORMAP_HOT_COLD) on the MATLAB path and the function
% definenewcolormaprange(map, n_levels, red_max, white, blue_min), which is NOT in this folder
% (external colormap utility). Commented blocks are alternative ranges for u, v, w and p fields.
% NOTE: no caller was found in this folder.
% Not linked to a publication (exploratory plotting helper).
function[COLORMAP_p]=self_colormap_load()


load('COLORMAP_HOT_COLD.mat')  % provides COLORMAP_HOT_COLD [n x 3]
% RED_MAX=1.5;
% WHITE=1;
% BLUE_MIN=-0.7;
% NUMBER_LEVELS=12;
% COLORMAP_u =definenewcolormaprange(COLORMAP_HOT_COLD,NUMBER_LEVELS,RED_MAX,WHITE,BLUE_MIN);
% 
% 
% RED_MAX=0.5;
% WHITE=0;
% BLUE_MIN=-0.5;
% NUMBER_LEVELS=15;
% COLORMAP_v =definenewcolormaprange(COLORMAP_HOT_COLD,NUMBER_LEVELS,RED_MAX,WHITE,BLUE_MIN);
% 
% 
% RED_MAX=0.2;
% WHITE=0;
% BLUE_MIN=-0.2;
% NUMBER_LEVELS=15;
% COLORMAP_w =definenewcolormaprange(COLORMAP_HOT_COLD,NUMBER_LEVELS,RED_MAX,WHITE,BLUE_MIN);

% Range for a normalised/standardised quantity in [-1, 1] with white at zero.
%std
RED_MAX=1;
WHITE=0;
BLUE_MIN=-1;
NUMBER_LEVELS=10;
COLORMAP_p =definenewcolormaprange(COLORMAP_HOT_COLD,NUMBER_LEVELS,RED_MAX,WHITE,BLUE_MIN);

% RED_MAX=1;
% WHITE=0.5;
% BLUE_MIN=0;
% NUMBER_LEVELS=10;
% COLORMAP_p =definenewcolormaprange(COLORMAP_HOT_COLD,NUMBER_LEVELS,RED_MAX,WHITE,BLUE_MIN);