% ReadQBladeFileAverage_new.m - reader for a QBlade CE v2.0.6 lifting-line free-vortex-wake time-series export of the full-scale
% X-Rotor that returns quantities ensemble-averaged over the last N revolutions, each revolution interpolated
% onto the azimuth samples of the final revolution. WES 2024 model comparison (A. Giri Ajay et al., Wind Energ.
% Sci. 9, 453-470, doi:10.5194/wes-9-453-2024).
% Called by StoreQBladeValues.m (N = 1) for the QBlade CE v2.0.6 sensitivity runs ('qblade_ntv', 'qblade_2pe').
%
% Signature:
%   [AzimuthBase,P,T,CP,CT,CL,CD,AoA,Z,Normal,Tangential,VRel,U0QB,a] = ReadQBladeFileAverage_new(filename,rho,A,N)
% Inputs:
%   filename  QBlade simulation export (text, one row per time step). Column map used here:
%             1 = time [s], 2 = time step [s] (new in v2.0.6), 3 = azimuth [deg], 5 = rotor speed [rpm],
%             7 = inflow speed [m/s], 21 = rotor thrust, 28 = power [kW]; station blocks: CL 48:87, CD 128:167,
%             AoA 448:487, z 608:647 (row 1), element length 688:727 (row 1, unused), normal force 1008:1047,
%             tangential force 1088:1127, Vrel 1248:1287, 'a' 1728:1767.
%             NOTE: thrust (21) and power (28) columns are the same as in v2.0.3 although other columns moved;
%             check them against the v2.0.6 export header.
%             Station blocks hold 40 columns = the first 40 columns of each 80-column block; presumably
%             blade 1 with 20 lower + 20 upper stations (WES 2024 Sect. 2.1.4).
%   rho       air density [kg/m^3];  A  rotor frontal area [m^2] (12 870 m^2);  N  number of final revolutions
%             to average (>= 1)
% Outputs (per-station arrays 40 x Ns, Ns = samples of the final revolution):
%   AzimuthBase azimuth samples of the final revolution [deg] (first sample shifted by -360 deg so the vector
%               is monotonic, i.e. it starts slightly below 0)
%   P, T      mean power [W] and thrust over the last N periods;  CP = P/(0.5 rho A U0^3), CT = T/(0.5 rho A U0^2)
%   CL, CD [-], AoA [deg], Z station heights [m] (1 x 40, z > 0 upper blade), Normal, Tangential forces per unit
%   span [N/m] (multiplied by element length when integrated in benchmark_data_storage.m), VRel [m/s],
%   U0QB QBlade inflow speed [m/s], a = the station quantity in the column block listed above (returned as 'a';
%   presumably the induction factor - confirm against the QBlade export header).
% NOTE: U0 = U0QB, so the (U0/U0QB) factors equal 1 (Normal/Tangential/VRel are 'scaled' twice, harmlessly).
function [AzimuthBase,P,T,CP,CT,CL,CD,AoA,Z,Normal,Tangential,VRel,U0QB,a] = ReadQBladeFileAverage_new(filename,rho,A,N)

%Note - this is only if you are using QBladeCEv2.0.6. The previous results
%used QBladeCEv2.0.3. The write parameter order has changed with version of
%QBlade. This new file reads the same parameters in the correct order for
%QBladeCEv2.0.6 (or possibly newer versions).

Datafloat = readmatrix(filename);
TimeRaw = Datafloat(:,1);  % simulation time [s]
AzimuthRaw = Datafloat(:,3);  % rotor azimuth [deg] (column 3 in v2.0.6)
PRaw = Datafloat(:,28);   %Raw data in kW
TRaw = Datafloat(:,21);        %Have to take momentary thrust is hub Z Direction (maybe axis labelled wrong in QBlade?) 
CLRaw = Datafloat(:,48:87);
CDRaw = Datafloat(:,128:167);
AoARaw = Datafloat(:,448:487);
ZRaw = Datafloat(1,608:647);
ELRaw = Datafloat(1,688:727);
NormalRaw = Datafloat(:,1008:1047);
TangentialRaw = Datafloat(:,1088:1127);
VRelRaw = Datafloat(:,1248:1287);
rpm = Datafloat(1,5);  % rotor speed [rpm]
U0QB = Datafloat(1,7);  % QBlade inflow speed [m/s]
aRaw = Datafloat(:,1728:1767);
U0 = U0QB;



Z = ZRaw;  % station heights [m] (row 1), z > 0 = upper blade

% Rotation period [s] and number of complete revolutions; Mask selects the last N periods in time
Period = 60/rpm;
NumRevs = floor(max(TimeRaw)/Period);

Mask = TimeRaw > (NumRevs-N) * Period & TimeRaw < NumRevs*Period;

%Find mean rotor averaged variables
% Rotor-averaged power [W] (kW -> W) and thrust over the last N periods
P = mean(PRaw(Mask)) *10^3;
CP = P / (0.5*rho*A * U0^3);
T = mean(TRaw(Mask));
CT = T/(0.5*rho*A * U0^2);



% Extract Data From last N revolutions
%initialise cells (can be different length)
% Revolution bookkeeping from the azimuth signal: diff < 0 marks a 360 -> 0 wrap; cumsum(...).*mask labels
% each wrap sample with its running wrap count k (0 elsewhere). Revolution i (i = 1 = final) spans from wrap
% NumRevs-i to wrap NumRevs+1-i (assumes the wrap count matches NumRevs).
MaskInd = diff(AzimuthRaw) < 0;
MaskInd = cumsum(MaskInd).*MaskInd;  % wrap index labelled with its revolution count k
AzimuthN = cell(1,N);
CLN = cell(1,N);
CDN = cell(1,N);
AoAN = cell(1,N);
NormalN = cell(1,N);
TangentialN = cell(1,N);
VRelN = cell(1,N);
aN = cell(1,N);


for i = 1:N
    UpperBound = find(MaskInd==NumRevs+1-i);
    LowerBound = find(MaskInd==NumRevs-i);
    Mask = LowerBound:UpperBound;
    AzimuthN{i} = AzimuthRaw(Mask);
    % First sample is the last point before the wrap (~360 deg): shift it to ~0- so the azimuth is monotonic
    AzimuthN{i}(1) = AzimuthN{i}(1)-360;
    CLN{i} = CLRaw(Mask,:).';
    CDN{i} = CDRaw(Mask,:).';
    AoAN{i} = AoARaw(Mask,:).';
    NormalN{i} = NormalRaw(Mask,:).' * (U0/U0QB)^2;
    TangentialN{i} = TangentialRaw(Mask,:).' * (U0/U0QB)^2;
    VRelN{i} = VRelRaw(Mask,:).' * (U0/U0QB);
    aN{i} = aRaw(Mask,:).';
end
% Set Azimuth Base to Final revolution Azimuth
AzimuthBase = AzimuthN{1};
% Initialise arrays
% 3-D arrays (station x azimuth x revolution); sizes taken from the last cell filled in the loop above
CLNi = zeros(length(CLN{i}(:,1)),length(CLN{i}(1,:)),N);
CDNi = zeros(length(CLN{i}(:,1)),length(CDN{i}(1,:)),N);
AoANi = zeros(length(AoAN{i}(:,1)),length(AoAN{i}(1,:)),N);
NormalNi = zeros(length(NormalN{i}(:,1)),length(NormalN{i}(1,:)),N);
TangentialNi = zeros(length(TangentialN{i}(:,1)),length(TangentialN{i}(1,:)),N);
VRelNi = zeros(length(VRelN{i}(:,1)),length(VRelN{i}(1,:)),N);
aNi = zeros(length(aN{i}(:,1)),length(aN{i}(1,:)),N);
% Fill first entry with final revolution data
CLNi (:,:,1) = CLN{1};
CDNi (:,:,1) = CDN{1};
AoANi (:,:,1) = AoAN{1};
NormalNi (:,:,1) = NormalN{1};
TangentialNi (:,:,1) = TangentialN{1};
VRelNi (:,:,1) = VRelN{1};
aNi (:,:,1) = aN{1};
% Interpolate previous N Revolutions to final revolution azimuth basis
% Interpolate revolutions 2..N onto the (azimuth, z) grid of the final revolution: interp2(X = azimuth,
% Y = station height z, V = 40 x Ns data)
for i = 2:N
    CLNi(:,:,i) = interp2(AzimuthN{i},Z,CLN{i},AzimuthBase,Z);
    CDNi(:,:,i) = interp2(AzimuthN{i},Z,CDN{i},AzimuthBase,Z);
    AoANi(:,:,i) = interp2(AzimuthN{i},Z,AoAN{i},AzimuthBase,Z);
    NormalNi(:,:,i) = interp2(AzimuthN{i},Z,NormalN{i},AzimuthBase,Z);
    TangentialNi(:,:,i) = interp2(AzimuthN{i},Z,TangentialN{i},AzimuthBase,Z);
    VRelNi(:,:,i) = interp2(AzimuthN{i},Z,VRelN{i},AzimuthBase,Z);
    aNi(:,:,i) = interp2(AzimuthN{i},Z,aN{i},AzimuthBase,Z);

end
% Ensemble average over the N revolutions
%Take Average
CL = mean(CLNi,3);
CD = mean(CDNi,3);
AoA = mean(AoANi,3);
Normal = mean(NormalNi,3)* (U0/U0QB)^2;
Tangential = mean(TangentialNi,3)* (U0/U0QB)^2;
VRel = mean(VRelNi,3)* (U0/U0QB);
a = mean(aNi,3);
end
