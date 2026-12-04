% MatLabSettings.m - settings script (not a function) for the third-party vortex-identification helpers
% IDvortexLoc.m / IDvortexSize.m (Graftieaux et al. Gamma1/Gamma2 criteria, code by S. (Univ. Arizona), v1.3 2015).
% Both helpers call this script by name, so the struct SETTINGS is created in their workspace.
% In this repository it is only used indirectly by plotting_ALM_full_lower_pitched.m (vortex-centre tracking
% on ALM wake planes). Not part of any paper equation; edit the flags below to change the helper behaviour.
% Not linked to a publication (settings script of third-party vortex-identification helpers).
% Settings
%   Adjust settings in here
%   They will be loaded in subfunctions as well

% ...

% IDvortex
SETTINGS.IDvortex.TroubleShooting=false;  % true: plot the Gamma1 field and candidate locations for debugging (also forces mute=false)
% SETTINGS.IDvortex.xlim=[-16 80];
% SETTINGS.IDvortex.ylim=[-16 50];
SETTINGS.IDvortex.mute=false;  % true: suppress console messages of the IDvortex helpers
SETTINGS.IDvortex.quick=true; % quick mode: don't try other AA sizes
SETTINGS.IDvortex.LocThreshold = 0.95; % should be 0.95 according to Grafiteaux