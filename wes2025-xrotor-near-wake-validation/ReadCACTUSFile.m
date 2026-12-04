% ReadCACTUSFile.m - reads CACTUS blade-element output of one X-Rotor simulation and returns the spanwise and
% azimuthal distribution of angle of attack, normal/tangential force per unit span and induced velocities of
% blade 1 over the last simulated revolution, plus the rotor C_P and C_T.
% Used in WES 2025 (Giri Ajay, Bensason, De Tavernier, 2025) for Fig. 12 (spanwise normal force and angle of
% attack vs. azimuth) and Appendix A Figs. A2-A3 (sensitivity to vortex core size / dynamic stall), via
% plot_validation_paper_contours.m and test_bound_trailing_vort_dynamic_stall.m. A related version is in
% 'Comparison of aerodynamic models' (WES 2024).
% [Azimuth, AoA, Z, Normal, Tangential, Ur, SpanCoord, RadL, ElementSpan, IndU, IndV, IndW, CP, CT, Span_coord] = ...
%     ReadCACTUSFile(filename, Geofilename, Powerfilename, rho, Nel, R, U0, pitch, azimuth_fixed_cactus, cross_beam_length)
% Inputs:
%   filename             : CACTUS element-data CSV (*_ElementData.csv), one row per blade element and time step
%   Geofilename          : CACTUS geometry file (*.geom); lines 30-31 hold element chord/R and element area/R^2
%   Powerfilename        : CACTUS per-revolution file (*_RevData.csv)
%   rho                  : air density [kg/m^3] (1.207 in WES 2025 Table 1)
%   Nel                  : number of elements along blade 1 (upper + lower elements together) [-]
%   R                    : tip radius D/2 [m]
%   U0                   : freestream velocity U_inf [m/s]
%   pitch                : upper-blade pitch offset beta [deg], used to rotate the upper-blade forces back to the
%                          0-pitch (radial/tangential) reference frame
%   azimuth_fixed_cactus : number of azimuthal steps per revolution requested in CACTUS (e.g. 72) [-]
%   cross_beam_length    : length of the cross-beam (0.5 m), i.e. blade roots at radius cross_beam_length/2 [m]
% Outputs (matrices are Nel x Naz, rows = elements of blade 1, columns = azimuth positions of the last revolution,
% with one extra column so that 0 and 360 deg are both present):
%   Azimuth      : azimuth theta of blade 1 [deg], 0..360
%   AoA          : angle of attack at the quarter chord [deg]
%   Z            : element height, paper frame (Z = 0 at the cross-beam, up positive) [m]
%   Normal       : normal force per unit span F_n = 0.5*rho*U0^2*c*Ur^2*C_N [N/m] (CACTUS default sign convention for the element output, author-confirmed; WES 2025
%                  Fig. 12 states positive = away from the rotation axis)
%   Tangential   : tangential force per unit span F_t = -0.5*rho*U0^2*c*Ur^2*C_T,element [N/m] (CACTUS sign flipped)
%   Ur           : relative velocity magnitude normalised by U_inf [-]
%   SpanCoord    : spanwise distance of each element from its blade root (always positive) [m], Nel x 1
%   RadL         : local radius sqrt(x^2+y^2) of each element [m]
%   ElementSpan  : spanwise length of each element [m], Nel x 1 (element area / chord)
%   IndU, IndV, IndW : induced velocity at the element, normalised by U_inf, paper frame (x, y lateral, z vertical) [-]
%   CP, CT       : power coefficient and streamwise force (thrust) coefficient of the last revolution [-]
%   Span_coord   : signed spanwise coordinate, lower-blade elements negative, upper positive [m]
% NOTE: IndU/IndV/IndW are not re-ordered with the azimuth sort ('[~,I] = sort(Azimuth(1,:))' and the re-indexing after it; all other fields are), so they
% may be circularly shifted relative to Azimuth whenever the sort changes the column order (e.g. 360 -> 0 deg moved to the front).
function [Azimuth,AoA,Z,Normal,Tangential,Ur,SpanCoord,RadL,ElementSpan, IndU, IndV, IndW, CP, CT, Span_coord] = ReadCACTUSFile(filename,Geofilename,Powerfilename,rho,Nel,R,U0,pitch, azimuth_fixed_cactus, cross_beam_length)
% Read the element chord/R (line 30) and element area/R^2 (line 31) of blade 1 from the geometry file.
% Column 1 is the text label, hence 2:end.
opts = delimitedTextImportOptions;
opts.Delimiter = '  ';
%line 30 of geometry file is chord to radius ratio
opts.DataLines = [30,31];
opts.VariableTypes = {'double'} ;
DataFloat = readmatrix(Geofilename,opts);
DataFloat = DataFloat(:,1:end);
% Chord: element chord c [m] (Nel x 1). ElementSpan: (A/R^2)/(c/R)*R = A/c = element span [m].
Chord = DataFloat(1,2:end).' * R;
ElementSpan = R * (DataFloat(2,2:end)./DataFloat(1,2:end)).';
clear opts DataFloat;

% CACTUS ElementData columns used: 2 theta [rad], 3 blade, 4 element, 6/7/8 x/R, y/R (vertical), z/R (lateral),
% 9 AOA25 [deg], 15 Ur = W/U_inf, 16/17/18 induced IndU, IndV (vertical), IndW (lateral), 24 C_N, 25 C_T.
% Vertical/lateral are swapped to the paper frame (z vertical) and the lateral induced velocity is sign-flipped
% (IndV = -IndW_cactus). The lateral position YRaw is NOT sign-flipped; it is only used for the radius.
RawData = readmatrix(filename);
BladeNumber = RawData(:,3);
ElementNumber = RawData(:,4);
AoARaw = RawData(:,9);
CnRaw = RawData(:,24);
CtRaw = RawData(:,25);
UrRaw = RawData(:,15);
IndURaw = RawData(:,16);
IndVRaw = -RawData(:,18);
IndWRaw = RawData(:,17);
XRaw = RawData(:,6)*R;
YRaw = RawData(:,8)*R;
RadLRaw = (XRaw.^2 + YRaw.^2).^(0.5);  % local radius of the element [m]
ZRaw = RawData(:,7) * R;
AzimuthRaw = RawData(:,2)*180/pi;  % azimuth theta [deg] (CACTUS outputs radians)
% Only blade 1 is extracted, all its elements.
BladeToCheck = 1;
ElementToCheck = 1:Nel;

% Rotor coefficients from the last row (last revolution) of RevData: column 2 C_P, column 5 x-force (thrust) coefficient.
PowerData = readmatrix(Powerfilename);
CP = PowerData(end,2);
CT = PowerData(end,5);

% Pre-allocate Nel x Nt arrays, Nt = number of time steps written for element 1 of blade 1.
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

% Fill row 'element' with the time history of that element.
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

% Dimensional sectional forces: F = 0.5*rho*(Ur*U0)^2*c*C [N/m].
Normal = 0.5 * rho * U0^2 *  Chord .* Ur.^2 .* Cn;
Tangential = 0.5 * rho * U0^2 *  Chord .* Ur.^2 .* -Ct;
% Upper-blade elements (Z > 0). CACTUS forces are in the pitched blade frame; rotate by the pitch angle
% to express them in the 0-pitch normal/tangential directions:
% F_n0 = F_n*cos(beta) + F_t*sin(beta),  F_t0 = F_t*cos(beta) - F_n*sin(beta).
UpperMask = Z(:,1)>0;
%Shift upper blades to 0 pitch reference fram
NormalU= Normal(UpperMask,:).*cosd(pitch) + Tangential(UpperMask,:).*sind(pitch);
TangentialU = Tangential(UpperMask,:).*cosd(pitch) - Normal(UpperMask,:).*sind(pitch);
Normal(UpperMask,:) = NormalU;
Tangential(UpperMask,:) = TangentialU;
% Spanwise coordinate along the coned blade from the root (radius cross_beam_length/2, Z = 0):
% s = sqrt((r - r_root)^2 + Z^2) [m].
%Define spanwise coordinate
SpanCoordGrid = ((RadL-cross_beam_length/2).^2 + Z .^2).^0.5;
SpanCoord = SpanCoordGrid(:,1);

% Keep only the last revolution (azimuth within 360 deg of the final time step) and wrap azimuth to [0, 360).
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

% Sort columns by azimuth.
[~,I] = sort(Azimuth(1,:));
Azimuth = Azimuth(:,I);
Normal = Normal(:,I);
Tangential = Tangential(:,I);
AoA = AoA(:,I);
Z = Z(:,I);
RadL = RadL(:,I);
Ur = Ur(:,I);

% Signed spanwise coordinate: lower blade (Z < 0) negative, upper blade positive; lower elements listed first (i.e. it implies
% the order lower tip -> root -> upper tip; the author recalls the CACTUS order as top to bottom - check the .geom file).
Span_coord = [-SpanCoord(~UpperMask); SpanCoord(UpperMask)];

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

if Azimuth(1,1) < 1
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




