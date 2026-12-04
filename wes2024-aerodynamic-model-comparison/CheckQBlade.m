% CheckQBlade.m - consistency check of the QBlade post-processing (script, no function).
% Reads one QBlade lifting-line free-vortex-wake export through ReadQBladeFileAverage.m, projects the blade
% normal/tangential forces into the rotor frame, integrates them over the blade and compares the resulting
% rotor thrust and power with the rotor-averaged values QBlade reports (DT, DP = percentage differences).
% Supporting check for the QBlade post-processing in the WES 2024 model comparison (A. Giri Ajay et al.,
% Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024). No figure; inspect DT and DP in the workspace.
% NOTE: like CheckCACTUS.m this treats a straight-bladed rotor (constant radius 75 m, no coning projection,
% reference area 300*150 m^2) - not the X-Rotor geometry (A = 12 870 m^2).
% NOTE: the call below requests 15 outputs (last one TMom), whereas ReadQBladeFileAverage.m in this folder
% returns 14; the script was presumably written for a reader version that also returned a moment output.
% Input: QBlade/tsr_<tsr>_pitch_<pitch>.txt (QBlade time-series export).
rho = 1.225;  % air density [kg/m^3]
N = 1;  % number of final revolutions averaged by ReadQBladeFileAverage
A = 300*150;  % reference area [m^2] used for this check (300*150); the X-Rotor value is 12 870 m^2
tsr = 5;  % tip-speed ratio lambda [-]
pitch = -20;  % blade pitch offset beta [deg] as written in the file name
filenameQBlade = sprintf('QBlade/tsr_%g_pitch_%i.txt',tsr,pitch);

% Outputs: azimuth of the last revolution [deg], rotor power P [W] and thrust T [N] (revolution means),
% C_P, C_T, then [element x azimuth] arrays of C_L, C_D, AoA [deg], element heights Z [m],
% normal and tangential force per unit span [N/m], relative velocity [m/s]; U0QB = QBlade inflow [m/s].
[AzimuthBase,P,T,CP,CT,CL,CD,AoA,Z,Normal,Tangential,VRel,U0QB,a,TMom] = ReadQBladeFileAverage(filenameQBlade,rho,A,N);


% Streamwise force per unit span of blade 1 [N/m]: T = F_n sin(theta) + F_t cos(theta), theta = azimuth.
Thrust = Normal .* sind(AzimuthBase.') + Tangential .* cosd(AzimuthBase.');

% Azimuth of the second blade, which is 180 deg out of phase with blade 1, and the index order that sorts it.
Azimuth2 = mod(AzimuthBase + 180,360);
[~,I] = sort(Azimuth2);

% Element height [m] = 2 x height of the first element centre (uniform elements starting at Z = 0 assumed).
Elh = Z(1)*2;
% Blade-integrated thrust of blade 1 vs time [N]; ThrustRot adds blade 2 (blade 1 re-ordered by the
% 180-deg-shifted azimuth) to give the instantaneous rotor thrust.
ThrustB = sum(Thrust * Elh);
ThrustRot = ThrustB + ThrustB(I);

% Mean rotor thrust from the projection (2 blades) and its % difference from QBlade's rotor thrust T.
ThrustM =  2*mean(ThrustB);
DT = 100*(ThrustM-T)/T;
% Torque per unit span [N m/m] using the constant radius 75 m; Torque2 = blade-integrated torque [N m].
Torque = Tangential * 75;
Torque2 = sum(Tangential * 75 * Elh);
% Rotor power [W] = 2 blades * mean torque * omega, omega = lambda*U/R; DP = % difference from QBlade's P.
Power = 2 * mean(Torque2) * tsr * U0QB/75;
DP = 100*(Power - P)/P;

