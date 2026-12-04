% ReadDMSFile.m - reader for the double-multiple streamtube (DMS) model output of the full-scale X-Rotor
% (DMS code of L. Morgan, University of Strathclyde), for the WES 2024 model comparison (A. Giri Ajay et al.,
% Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024). Called by benchmark_data_storage.m ('dms').
%
% Signature:
%   [CT,CP,U0,AoA,NormalForce,TangentialForce,VRel,ZCoord,Span,Radius,VA,Azimuth,Chord,UpperMask,ElementLength]
%       = ReadDMSFile(filename)
% Input:
%   filename  Excel workbook per case, e.g. 'DMS/<pitch>/TSR<tsr>.xlsx'. Sheets used: 'Simulation_properties'
%             (col 2: row 6 = U0, row 8 = CP, row 9 = CT, row 10 = power, as returned by readmatrix),
%             'BladeElementDescription' (one row per element: chord, radius, VA, element length),
%             and per-element x azimuth sheets 'Azimuth(rad)', 'AoA(rad)', 'n(N m^-1)', 't(N m^-1)', 'VRel(ms^-1)'
%             (data from (2,2) onwards). DMS azimuths are NOT uniform (set by the streamtube discretisation),
%             so every element row has its own azimuth vector.
% Outputs (Nel x Naz unless stated):
%   CT, CP          rotor thrust and power coefficients [-]
%   U0              freestream velocity [m/s]
%   AoA             angle of attack [deg]
%   NormalForce     normal force per unit span [N/m]
%   TangentialForce tangential force per unit span [N/m]
%   VRel            relative velocity [m/s]
%   ZCoord          element height relative to the blade root (hub, z = 0) [m], broadcast to Nel x Naz
%   Span            distance of element centre from the root along the blade [m], Nel x 1 (lower, then upper)
%   Radius          element radius [m], Nel x 1
%   VA              blade cone angle from the vertical [rad], Nel x 1 (used as cot(VA) for the height)
%   Azimuth         DMS azimuth [deg] in the DMS reference (benchmark_data_storage.m shifts it by -90 deg
%                   onto the AC reference)
%   Chord           element chord [m], Nel x 1
%   UpperMask       logical, true for upper-blade elements, Nel x 1
%   ElementLength   element length along the blade [m], Nel x 1
% NOTE: U0ref = U0, so all the (U0ref/U0) re-scaling factors below are equal to 1; they are placeholders for
% re-scaling the DMS results to a different reference inflow speed.
function [CT,CP,U0,AoA,NormalForce,TangentialForce,VRel,ZCoord,Span,Radius,VA,Azimuth,Chord,UpperMask,ElementLength] = ReadDMSFile(filename)
% Read  data
% Rotor-integrated quantities
DataFloat = readmatrix(filename,'Sheet','Simulation_properties');
CT = DataFloat(9,2);
CP = DataFloat(8,2);
U0 = DataFloat(6,2);
U0ref = U0;  % reference inflow speed for re-scaling (here equal to U0)
Power = DataFloat(10,2) * U0ref^3/U0^3;  % rotor power [W, as written by the DMS code]; scaling factor = 1 here
clear DataFloat
DataFloat = readmatrix(filename,'Sheet','Azimuth(rad)');
%Convert Azimuth to degrees
Azimuth = DataFloat(2:end,2:end)*180/pi;

clear DataFloat
clear ZCoord

DataFloat = readmatrix(filename,'Sheet','BladeElementDescription');
% Element description: col 2 = chord [m], col 3 = radius [m], col 4 = VA [rad], col 5 = element length [m]
Chord =  DataFloat(1:end,2);
Radius = DataFloat(1:end,3);
VA = DataFloat(1:end,4);
ElementLength = DataFloat(1:end,5);
% Lower-blade elements share the VA of the first row (50 deg cone), upper-blade elements the VA of the
% last row (30 deg cone); the elements are therefore assumed ordered lower blade first, upper blade last
%Mask upper and lower blades
LowerMask = round(VA,5) == round(VA(1),5);
UpperMask = round(VA,5) == round(VA(end),5);
ElementLengthU = ElementLength(UpperMask);
%
Span = [flip(cumsum(flip(ElementLength(LowerMask))))- ElementLength(1)/2;cumsum(ElementLength(UpperMask)) - ElementLengthU(1)/2];  % lower blade: cumulative length from the root (flip-cumsum-flip); upper: from the root; minus half element
%Calculate Zcoordinate (origin at hub)
ZCoord(LowerMask) = -(Radius(LowerMask)-25).*cot(VA(LowerMask));  % z = -(r - r_root) cot(cone) for the lower blade, r_root = 25 m [m]
ZCoord(UpperMask) =  (Radius(UpperMask)-25).*cot(VA(UpperMask));  % z = +(r - r_root) cot(cone) for the upper blade [m]
%Move Zcoord to a grid
ZCoord = 0*Azimuth + ZCoord.';

clear DataFloat
DataFloat = readmatrix(filename,'Sheet','AoA(rad)');
%Convert Angle of attack to degrees
AoA = DataFloat(2:end,2:end)*180/pi;
clear DataFloat
DataFloat = readmatrix(filename,'Sheet','n(N m^-1)');
%Scale Normal force vs inflow speed for comparrison
NormalForce = DataFloat(2:end,2:end) * (U0ref/U0)^2;
clear DataFloat
DataFloat = readmatrix(filename,'Sheet','t(N m^-1)');
%Scale Tangential force vs inflow speed for comparrison
TangentialForce = DataFloat(2:end,2:end) * (U0ref/U0)^2;
clear DataFloat
DataFloat = readmatrix(filename,'Sheet','VRel(ms^-1)');
%Scale Relative velocity vs inflow speed for comparrison
VRel = DataFloat(2:end,2:end)*(U0ref/U0);
clear DataFloat
end