% ReadQBladeFile.m - reader for a QBlade (CE v2.0.3) lifting-line free-vortex-wake time-series export of the
% full-scale X-Rotor; returns the LAST full revolution (no averaging). Superseded in benchmark_data_storage.m by
% ReadQBladeFileAverage.m (and ReadQBladeFileAverage_new.m for QBlade CE v2.0.6). WES 2024 model comparison
% (A. Giri Ajay et al., Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024).
%
% Signature:
%   [Azimuth,P,T,CP,CT,CL,CD,AoA,Z,Normal,Tangential,VRel,U0QB] = ReadQBladeFile(filename,rho,A)
% Inputs:
%   filename  QBlade simulation export (text, one row per time step), e.g. 'QBlade_Results/XRotor_U12_tsr4_pitch0.txt'.
%             Column map (QBlade CE v2.0.3 export): 1 = time [s], 2 = azimuth [deg], 4 = rotor speed [rpm],
%             6 = inflow speed [m/s], 21 = rotor thrust (see existing comment), 28 = power [kW];
%             per-station blocks of 40 columns (first 40 columns of each 80-column block; presumably blade 1
%             with 20 lower + 20 upper stations, cf. WES 2024 Sect. 2.1.4): CL 50:89, CD 130:169, AoA 450:489,
%             station height z 610:649 (row 1), normal force 930:969, tangential force 1010:1049, Vrel 1170:1209.
%   rho       air density [kg/m^3];  A  rotor frontal area [m^2] (12 870 m^2)
% Outputs (per-station arrays are 40 x Ns, Ns = samples in the last revolution):
%   Azimuth [deg] (Ns x 1), P mean power [W], T mean thrust, CP = P/(0.5 rho A U0^3), CT = T/(0.5 rho A U0^2),
%   CL, CD [-], AoA [deg], Z station heights [m] (1 x 40, z > 0 upper blade), Normal, Tangential forces per unit
%   span [N/m], VRel [m/s], U0QB inflow speed used in QBlade [m/s].
% NOTE: U0 = U0QB, so the (U0/U0QB) re-scaling factors equal 1.
function [Azimuth,P,T,CP,CT,CL,CD,AoA,Z,Normal,Tangential,VRel,U0QB] = ReadQBladeFile(filename,rho,A)

Datafloat = readmatrix(filename);
TimeRaw = Datafloat(:,1);  % simulation time [s]
AzimuthRaw = Datafloat(:,2);  % rotor azimuth [deg]
PRaw = Datafloat(:,28);   %Raw data in kW
TRaw = Datafloat(:,21);        %Have to take momentary thrust is hub Z Direction (maybe axis labelled wrong in QBlade?) 
CLRaw = Datafloat(:,50:89);
CDRaw = Datafloat(:,130:169);
AoARaw = Datafloat(:,450:489);
ZRaw = Datafloat(1,610:649);
NormalRaw = Datafloat(:,930:969);
TangentialRaw = Datafloat(:,1010:1049);
VRelRaw = Datafloat(:,1170:1209);
rpm = Datafloat(1,4);  % rotor speed [rpm]
U0QB = Datafloat(1,6);  % QBlade inflow speed [m/s]
U0 = U0QB;



% Rotation period [s] and number of complete revolutions in the file; keep samples of the last one
Period = 60/rpm;
NumRevs = floor(max(TimeRaw)/Period);

Mask = TimeRaw > (NumRevs-1) * Period & TimeRaw < NumRevs*Period;

P = mean(PRaw(Mask)) *10^3;  % mean power over the last revolution [W] (kW -> W)
CP = P / (0.5*rho*A * U0^3);
T = mean(TRaw(Mask));
CT = T/(0.5*rho*A * U0^2);

Z = ZRaw;
Azimuth = AzimuthRaw(Mask);

CL = CLRaw(Mask,:).';
CD = CDRaw(Mask,:).';
AoA = AoARaw(Mask,:).';
Normal = NormalRaw(Mask,:).' * (U0/U0QB)^2;
Tangential = TangentialRaw(Mask,:).' * (U0/U0QB)^2;
VRel = VRelRaw(Mask,:).' * (U0/U0QB);

end