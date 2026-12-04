% MatLabSettings.m - settings script (not a function) for the third-party vortex-identification helpers
% IDvortexLoc.m / IDvortexSize.m (Graftieaux et al. Gamma1/Gamma2 criteria). Those helpers call this script by
% name, so the struct SETTINGS is created in their workspace.
% NOTE: copy of ALM-OpenFOAM/Adhyanth_cases/MatLabSettings.m. No file in this (1.5 m X-Rotor validation)
% folder calls it and the IDvortex helpers are not in this folder; it is kept only for completeness.
% Not part of any paper equation.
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