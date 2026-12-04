% ReadCACTUSFile.m - reader for CACTUS (free-vortex-wake lifting-line code) element output, ALM-folder copy.
% Same reader as in Publications/Journals/Comparison of aerodynamic models (WES 2024); here it is used by
% plot_ALM_CACTUS_rotor_performance.m to load the CACTUS H-Rotor benchmark (D = 122.55 m, files named chord_4.6; the ALM scripts use c_H = 4.61 m; 72 azimuths) for the eps/Delta_grid tuning of PoF 2024 Appendix A (Figs. 13-14).
% Extracts the last revolution of blade 1 for every blade element, converts the non-dimensional CACTUS
% loads to dimensional normal/tangential forces per unit span and returns them on a 0-360 deg azimuth grid.
%
% Signature:
%   [Azimuth,AoA,Z,Normal,Tangential,Ur,SpanCoord,RadL,ElementSpan,IndU,IndV,IndW,CP,CT,Span_coord] =
%       ReadCACTUSFile(filename,Geofilename,Powerfilename,rho,Nel,R,U0,pitch,azimuth_fixed_cactus)
% Inputs:
%   filename      CACTUS '<case>_ElementData' csv (one row per time step, blade and element). Columns used
%                 (CACTUS ElementData order): 2 = theta [rad] (cumulative), 3 = blade, 4 = element,
%                 6/7/8 = element x/R, y/R, z/R (CACTUS y is the rotation axis), 9 = AoA at 1/4 chord [deg],
%                 15 = Ur = relative velocity / U_inf, 16/17/18 = induced velocities IndU/IndV/IndW / U_inf,
%                 24 = CN, 25 = CT (sectional normal/tangential force coefficients).
%   Geofilename   CACTUS geometry file (e.g. 'CACTUS_results/XRot.geom'); lines 30-31 hold the element
%                 chord/R (ECtoR) and element area/R^2 (EAreaR) of a blade (first column is the label).
%   Powerfilename CACTUS '<case>_RevData' csv; last row = last revolution, col 2 = C_P, col 5 = C_T
%                 (streamwise force coefficient).
%   rho           air density [kg/m^3]
%   Nel           number of blade elements per blade (36 in the WES 2024 runs and in the H-Rotor benchmark)
%   R             reference radius used by CACTUS for normalisation [m] (75 m X-Rotor tip radius; D/2 for the H-Rotor)
%   U0            freestream velocity [m/s]
%   pitch         upper-blade fixed pitch offset beta [deg] (positive = leading edge towards the axis)
%   azimuth_fixed_cactus  number of azimuth positions per revolution requested in CACTUS (72 = 5 deg)
% Outputs (Nel x Naz arrays unless stated; after the closing step Naz = azimuth_fixed_cactus + 1, first and
% last column describe the same azimuth):
%   Azimuth      azimuth theta of blade 1 [deg], 0-360 (CACTUS theta, mod 360)
%   AoA          angle of attack [deg]
%   Z            element height above the blade root / cross-beam [m] (Z>0 upper blade, Z<0 lower blade)
%   Normal       normal force per unit span [N/m], rotated to the zero-pitch blade frame for the upper blade
%   Tangential   tangential force per unit span [N/m] (sign of CACTUS CT reversed), same rotation
%   Ur           relative velocity normalised by U_inf [-]
%   SpanCoord    distance of each element from the blade root (r = 25 m, z = 0) [m], Nel x 1
%   RadL         local radius sqrt(x^2 + y^2) in the horizontal plane [m]
%   ElementSpan  element span length along the blade [m], Nel x 1
%   IndU, IndV, IndW  induced velocities / U_inf [-]: IndU streamwise (CACTUS IndU), IndV lateral (= -CACTUS IndW),
%                IndW vertical (= CACTUS IndV, the rotation-axis direction); as used by the WES 2024 comparison scripts
%   CP, CT       rotor power and thrust coefficients of the last revolution [-]
%   Span_coord   signed span coordinate [m], Nel x 1: negative for lower-blade elements, positive for upper
%                (NOTE: built from UpperMask/SpanCoord as lower elements then upper elements, i.e. it implies the
%                element order lower tip -> root -> upper tip; the author recalls the CACTUS order as top to bottom
%                (upper blade first) - check XRot.geom)
% NOTE: the root radius 25 m in SpanCoord and the Z>0 'upper blade' pitch rotation are X-Rotor specific; for an
% H-Rotor with pitch ~= 0 only the elements above mid-height would be rotated (the caller uses pitch = 0).
function [Azimuth,AoA,Z,Normal,Tangential,Ur,SpanCoord,RadL,ElementSpan, IndU, IndV, IndW, CP, CT, Span_coord] = ReadCACTUSFile(filename,Geofilename,Powerfilename,rho,Nel,R,U0,pitch, azimuth_fixed_cactus)
% --- Blade geometry from the CACTUS .geom file: chord and element span (dimensional) ---
opts = delimitedTextImportOptions;
opts.Delimiter = '  ';
%line 30 of geometry file is chord to radius ratio
opts.DataLines = [30,31];
opts.VariableTypes = {'double'} ;
DataFloat = readmatrix(Geofilename,opts);
DataFloat = DataFloat(:,1:end);
% Element chord [m] = (c/R) * R, Nel x 1
Chord = DataFloat(1,2:end).' * R;
% Element span [m] = R * (EAreaR / ECtoR), i.e. element area divided by chord, Nel x 1
ElementSpan = R * (DataFloat(2,2:end)./DataFloat(1,2:end)).';
clear opts DataFloat;

% --- Element data (all blades, all time steps) ---
RawData = readmatrix(filename);
BladeNumber = RawData(:,3);  % blade index (1..number of blades)
ElementNumber = RawData(:,4);  % element index along the blade (1..Nel)
AoARaw = RawData(:,9);  % angle of attack at the quarter chord [deg]
CnRaw = RawData(:,24);  % sectional normal force coefficient CN [-]
CtRaw = RawData(:,25);  % sectional tangential force coefficient CT [-]
UrRaw = RawData(:,15);  % relative velocity / U_inf [-]
IndURaw = RawData(:,16);  % streamwise induced velocity / U_inf [-]
IndVRaw = -RawData(:,18);
IndWRaw = RawData(:,17);
% Convert CACTUS axes (y = rotation axis) to the paper's axes: X = CACTUS x, Y = CACTUS z (horizontal),
% Z = CACTUS y (vertical); coordinates made dimensional with R [m]
XRaw = RawData(:,6)*R;
YRaw = RawData(:,8)*R;
RadLRaw = (XRaw.^2 + YRaw.^2).^(0.5);  % local radius in the horizontal plane [m]
ZRaw = RawData(:,7) * R;
AzimuthRaw = RawData(:,2)*180/pi;  % cumulative azimuth of the element [deg]
% Only blade 1 is extracted; all blades are identical apart from the azimuth phase
BladeToCheck = 1;
ElementToCheck = 1:Nel;

% Rotor-averaged coefficients of the final revolution from the RevData file
PowerData = readmatrix(Powerfilename);
CP = PowerData(end,2);  % rotor power coefficient of the last revolution [-]
CT = PowerData(end,5);  % rotor thrust (streamwise force) coefficient of the last revolution [-]

% Number of time samples = number of rows for blade 1, element 1
mask = ElementNumber == 1 & BladeNumber == 1; 
Azimuth = zeros(length(ElementToCheck),sum(mask));
AoA = zeros(length(ElementToCheck),sum(mask));
Z = zeros(length(ElementToCheck),sum(mask));
Cn = zeros(length(ElementToCheck),sum(mask));
Ct = zeros(length(ElementToCheck),sum(mask));
Ur = zeros(length(ElementToCheck),sum(mask)); 
RadL = zeros(length(ElementToCheck),sum(mask));
IndU = zeros(length(ElementToCheck),sum(mask));
IndV = zeros(length(ElementToCheck),sum(mask));
IndW = zeros(length(ElementToCheck),sum(mask));

% Re-arrange the long-format data into Nel x Ntime arrays (row = element, column = time step)
for i = 1:length(ElementToCheck)
    Ind = ElementToCheck(i);
    mask = ElementNumber == ElementToCheck(i) & BladeNumber == BladeToCheck; 
    Azimuth(Ind,:) = AzimuthRaw(mask);
    AoA(Ind,:) = AoARaw(mask);
    Z(Ind,:) = ZRaw(mask);
    Cn(Ind,:) = CnRaw(mask);
    Ct(Ind,:) = CtRaw(mask);
    Ur(Ind,:) = UrRaw(mask);
    RadL(Ind,:) = RadLRaw(mask);
    IndU(Ind,:) = IndURaw(mask);
    IndV(Ind,:) = IndVRaw(mask);
    IndW(Ind,:) = IndWRaw(mask);
end

% Dimensional sectional forces per unit span [N/m]: F = 0.5 rho U0^2 c Ur^2 C (Ur = Vrel/U_inf).
% The tangential force takes -CT so that it follows the sign convention used for the other models.
Normal = 0.5 * rho * U0^2 *  Chord .* Ur.^2 .* Cn;
Tangential = 0.5 * rho * U0^2 *  Chord .* Ur.^2 .* -Ct;
UpperMask = Z(:,1)>0;  % true for upper-blade elements (above the root / cross-beam)
% Upper-blade loads are given in the pitched chord frame; rotate them by the pitch angle beta back to
% the zero-pitch blade frame so all models/pitch cases are compared in the same normal/tangential directions
%Shift upper blades to 0 pitch reference fram
NormalU= Normal(UpperMask,:).*cosd(pitch) + Tangential(UpperMask,:).*sind(pitch);
TangentialU = Tangential(UpperMask,:).*cosd(pitch) - Normal(UpperMask,:).*sind(pitch);
Normal(UpperMask,:) = NormalU;
Tangential(UpperMask,:) = TangentialU;
%Define spanwise coordinate
% Distance from the blade root (r = 25 m root radius, z = 0) along the straight coned blade [m]
SpanCoordGrid = ((RadL-25).^2 + Z .^2).^0.5;
SpanCoord = SpanCoordGrid(:,1);  % span coordinate per element [m] (taken from the first time sample)

% Keep only the last revolution (azimuth within 360 deg of the final sample), then wrap to [0, 360)
FinalMask = Azimuth(1,:) > Azimuth(1,end)-360;
%[~,FinalMask,~] = unique(round(mod(Azimuth(1,FinalMask),360),2));
Azimuth = mod(Azimuth(:,FinalMask),360);
Normal = Normal(:,FinalMask);
Tangential = Tangential(:,FinalMask);
AoA = AoA(:,FinalMask);
Z = Z(:,FinalMask);
RadL = RadL(:,FinalMask);
Ur = Ur(:,FinalMask);
IndU = IndU(:,FinalMask);
IndV = IndV(:,FinalMask);
IndW = IndW(:,FinalMask);

% Sort the last revolution by azimuth. NOTE: IndU, IndV and IndW are not re-ordered with I here, unlike
% the force arrays; they keep the time order of the last revolution (identical only if no wrap occurs inside
% the kept window).
[~,I] = sort(Azimuth(1,:));
Azimuth = Azimuth(:,I);
Normal = Normal(:,I);
Tangential = Tangential(:,I);
AoA = AoA(:,I);
Z = Z(:,I);
RadL = RadL(:,I);
Ur = Ur(:,I);

Span_coord = [-SpanCoord(~UpperMask); SpanCoord(UpperMask)];  % signed span coordinate [m]: lower blade negative, upper blade positive

%Condition to remove the second last column in few cases -> CACTUS
%sometimes outputs additional columns than requested in simulations. E.g,
%for 72 azimuths, it sometimes outputs 73, where the 72nd column is
%essentially the same as the 71st column.

if length(Azimuth(1,:)) > azimuth_fixed_cactus
    Azimuth(:, azimuth_fixed_cactus) = [];
    AoA(:, azimuth_fixed_cactus) = [];
    Z(:, azimuth_fixed_cactus) = [];
    Normal(:, azimuth_fixed_cactus) = [];
    Tangential(:, azimuth_fixed_cactus) = [];
    Ur(:, azimuth_fixed_cactus) = [];
    RadL(:, azimuth_fixed_cactus) = [];
    IndU(:, azimuth_fixed_cactus) = [];
    IndV(:, azimuth_fixed_cactus) = [];
    IndW(:, azimuth_fixed_cactus) = [];
end

% This is mainly for post processing, as a few CACTUS resutls starts from 5
% degrees and the others start from 0, but end at 355. So this just makes
% one more column with 0 azimuth = 360 azimuth

% Close the azimuth cycle so that interpolation/plots cover 0-360 deg. The 1e-6 offsets keep the duplicated
% column numerically distinct from the original (presumably to avoid duplicate grid points in interpolation).
if Azimuth(1,1) < 1
    % Case 1: data start at ~0 deg -> append a closing column that repeats the first column, with azimuth = first azimuth + 359.99 + 1e-6 deg (i.e. ~359.99 deg, not exactly 360 deg)
    Azimuth(:,end+1) = Azimuth(:, 1) + 359.99 + 10^-6;
    AoA(:,end+1) = AoA(:, 1) + 10^-6;
    Z(:,end+1) = Z(:, 1) + 10^-6;
    Normal(:,end+1) = Normal(:, 1) + 10^-6;
    Tangential(:,end+1) = Tangential(:, 1) + 10^-6;
    Ur(:,end+1) = Ur(:, 1) + 10^-6;
    RadL(:,end+1) = RadL(:, 1) + 10^-6;
    IndU(:,end+1) = IndU(:, 1) + 10^-6;
    IndV(:,end+1) = IndV(:, 1) + 10^-6;
    IndW(:,end+1) = IndW(:, 1) + 10^-6;
else
    % Case 2: data do not start at ~0 deg (e.g. first sample at 5 deg) -> prepend a ~0 deg column (1e-6 deg)
    % that copies the values of the last column as the periodic continuation
    Azimuth = [Azimuth(:, end) - Azimuth(:, end) + 10^-6, Azimuth];
    AoA = [AoA(:, end) + 10^-6, AoA];
    Z = [Z(:, end) + 10^-6, Z];
    Normal = [Normal(:, end) + 10^-6, Normal];
    Tangential = [Tangential(:, end) + 10^-6, Tangential];
    Ur = [Ur(:, end) + 10^-6, Ur];
    RadL = [RadL(:, end) + 10^-6, RadL];
    IndU = [IndU(:, end) + 10^-6, IndU];
    IndV = [IndV(:, end) + 10^-6, IndV];
    IndW = [IndW(:, end) + 10^-6, IndW];
    
    %Now the values should have 73 azimuthal positions, where the last and
    %the first are the same.
end




