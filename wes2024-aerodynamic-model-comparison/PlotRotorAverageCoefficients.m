% PlotRotorAverageCoefficients.m - early overview plot of rotor-averaged C_P and C_T for the X-Rotor (script).
% Reads the rotor coefficients directly from the raw outputs of DMS, 2DAC, CACTUS and QBlade (no struct
% database) and plots C_P and C_T vs tip-speed ratio at beta = 0, and vs pitch offset at lambda = 3, 4, 5.
% Preliminary version of WES 2024 Figs. 6-7 (A. Giri Ajay et al., Wind Energ. Sci. 9, 453-470,
% doi:10.5194/wes-9-453-2024); the published versions come from plots_for_final_publication_production.m.
% Expected folder layout (relative to the working folder; older names than in benchmark_data_storage.m):
%   DMS/<pitch>/TSR<tsr>.xlsx, 2D_AC/*.xls, CACTUS/xrotor_U12_TSR<10*tsr>_pitch_<pitch>_RevData,
%   QBlade/XRotor_U12_tsr<tsr>_pitch<-pitch>.txt.
% Coefficients: C_P = P/(0.5 rho A U^3), C_T = T/(0.5 rho A U^2) (WES 2024 Eqs. 1-2). Only the QBlade values are
% computed here (A = 12 870 m^2, QBlade inflow speed); DMS, 2DAC and CACTUS coefficients are read as written by each code.
% Result matrices are indexed (TSR, pitch): CP_<model>(i,j) with i -> tsr_<model>(i), j -> pitch_<model>(j).
% No files are saved.
%% Plot Rotor Averaged Coeficients

%% Reads in DMS files assuming that all pitch offsets are ran for the same number of tip speed ratios (as generated normally by the DMS code)
%Name of directory including DMS results
% Pitch offsets are taken from the sub-folder names of DMS/ (one folder per pitch [deg]);
% non-numeric entries such as '.' and '..' are skipped.
dir_name = 'DMS';
files = dir(dir_name);
% Get a logical vector that tells which is a directory.
%Get weird empty directory names so have to do this loop to sort it out
dirFlags = [files.isdir];
numdir = sum(dirFlags);
j = 1;
for i = 1:numdir
    pitchfloat = str2num(files(i).name);
    if isempty(pitchfloat)
        continue
    else
        pitch(j) = pitchfloat;
    end
    j = j+1;
end


% pitch_DMS: sorted pitch offsets [deg]; the TSR list is read from the file names in the first pitch folder.
pitch_DMS = sort(pitch);

%Find results files in directory
files = dir(sprintf('%s/%g/TSR*',dir_name,pitch(1)));
tsr = zeros(1,numel(files));
for i = 1:numel(files)
    %HardCode that files are named 'TSR[number].xslx'
    tsr(i) = str2num(files(i).name(4:end-5));
end

%put tsr in accending order
tsr_DMS = sort(tsr);
%initialise power and thrust coefficient matrix
CP_DMS = zeros(length(tsr),length(pitch));
CT_DMS = CP_DMS;
%Read values from results sheets
for i = 1:length(pitch_DMS)
    for j = 1:length(tsr_DMS)
        filename = sprintf('DMS/%g/TSR%g.xlsx',pitch_DMS(i),tsr_DMS(j));
        % DMS 'Simulation_properties' sheet: row 8, col 2 = C_P; row 9, col 2 = C_T (same cells as ReadDMSFile.m).
        DataFloat = readmatrix(filename,'Sheet','Simulation_properties');
        CT_DMS(j,i) = DataFloat(9,2);
        CP_DMS(j,i) = DataFloat(8,2);
    end
end
clear i j DataFloat dirFlags numdir pitchfloat files dir_name filename

% 2DAC: every .xls in 2D_AC/ is one (lambda, beta) case; TSR and pitch are read from inside the file and
% the scattered cases are then arranged on a (TSR x pitch) grid.
%% Reads in 2DAC data
% name of Directory containing results
dir_name = '2D_AC';
% search for results files
files = dir([dir_name,'/*.xls']);
FileNames = cell(numel(files),1);
Data = cell(numel(files),1);
%Generate file names to read
for i = 1:numel(files)
    FileNames{i} = ['2D_AC/',files(i).name];
end
% read data and assign it
for i = 1:numel(FileNames)
    DataFloat1 = readmatrix(FileNames{i},'Sheet','Simulation_properties');
    DataFloat2 = readmatrix(FileNames{i},'Sheet','Section_pitch_degrees');
    Data{i} = DataFloat1(:,2);
    % Simulation_properties: row 4 = lambda, row 8 = C_P, row 9 = C_T (column 2).
    tsr(i) = DataFloat1(4,2);
    CT_float(i) = DataFloat1(9,2);
    CP_float(i) = DataFloat1(8,2);
    %This is assuming a certain blade disretisation (change if required)
    % Pitch of the case from the 'Section_pitch_degrees' sheet: row 1 holds the azimuths, so row 69, column 2
    % is element 68 at the first azimuth; this assumes element 68 is a pitched (upper-blade) element for the
    % 2DAC discretisation used (see the original comment).
    pitch(i) = DataFloat2(69,2) ;
    
end
%generate unique tip speed ratios
tsr_2DAC = unique(tsr);
%generate unique pitch angles
pitch_2DAC = unique(pitch);
%initialise CP and CT grids
CP_2DAC = zeros(length(tsr_2DAC),length(pitch_2DAC));
CT_2DAC = CP_2DAC;
%assign CP and CT data in gridded form
for i = 1:length(tsr_2DAC)
    mask1 = tsr == tsr_2DAC(i);
    for j = 1:length(pitch_2DAC)
        mask2 = pitch == pitch_2DAC(j);
        mask3 = mask1 & mask2;
        CP_2DAC(i,j) = CP_float(mask3);
        CT_2DAC(i,j) = CT_float(mask3);
    end
end
%clean up workspace
clear mask1 mask2 mask3 CP CT tsr pitch i j CP_float CT_float DataFloat1 DataFloat2 FileNames Data files

% CACTUS: rotor-averaged C_P and C_T from the last row of each RevData file (columns 2 and 5).
%% Read CACTUS data
dir_name = 'CACTUS';
%with the CACTUS files the pitch angle cannot be searched for in the
%results (as it defined in the geometry file in terms of the normal
%/tangential vectors for the aerofoil section. 
%It seems like more faf getting it from the file names as they
%are not standard length(they depend on the number of SF in TSR). For this
%reason the pitch and tsr lists will just be a user input for now. 

pitch_CAC = -20:5:20;  % pitch offsets of the CACTUS runs [deg] (user-specified, see comment above)
tsr_CAC = 2.5:0.5:5;  % tip-speed ratios of the CACTUS runs [-]
CP_CAC = zeros(length(tsr_CAC),length(pitch_CAC));
CT_CAC = CP_CAC;
for i = 1:length(tsr_CAC)
    for j = 1:length(pitch_CAC)
        filename = sprintf('%s/xrotor_U12_TSR%g_pitch_%g_RevData',dir_name,tsr_CAC(i)*10,pitch_CAC(j));
        data = readmatrix(filename);
        CP_CAC(i,j) = data(end,2);
        CT_CAC(i,j) = data(end,5);
    end
end

clear dir_name data filename i j

% QBlade: C_P and C_T from the time series, averaged over the final complete revolution
% (same procedure as ReadQBladeFile.m). QBlade file names use the opposite pitch sign (-pitch).
%% Read QBlade data
dir_name = 'QBlade';
%Similar to CACTUS data reading 
pitch_QB = -20:5:20;  % pitch offsets of the QBlade runs [deg]
tsr_QB = 3:5;  % tip-speed ratios of the QBlade runs [-]
%Density and turbine area need to be provided for non-dimensionalising
rho = 1.225;  % air density [kg/m^3]
A = 12870;  % X-Rotor frontal area A_R [m^2]
for i = 1:length(tsr_QB)
    for j = 1:length(pitch_QB)
        %generate file name [QBLADE FILES WERE NAMED WITH PITCH IN THE
        %OPPOSITE SENSE
        filename = sprintf('%s/XRotor_U12_tsr%g_pitch%i.txt',dir_name,tsr_QB(i),-pitch_QB(j));
        %read file
        Datafloat = readmatrix(filename);
        %Extract time, power, thrust, U0 (for non-dimensionalising). 
        TimeRaw = Datafloat(:,1);
        PRaw = Datafloat(:,28);   %Raw data in kW
        % Column 21 is used as rotor thrust [N] (see the original comment on the QBlade axis label).
        TRaw = Datafloat(:,21);        %Have to take momentary thrust is hub Z Direction (maybe axis labelled wrong in QBlade?) 
        % QBlade inflow velocity [m/s] from column 6 of the first row.
        U0 = Datafloat(1,6);


        % Rotor speed [rpm]; one revolution lasts 60/rpm seconds.
        rpm = Datafloat(1,4);
        Period = 60/rpm;
        NumRevs = floor(max(TimeRaw)/Period);

        Mask = TimeRaw > (NumRevs-1) * Period & TimeRaw < NumRevs*Period;
        % take mean of power and thrust over final revolution
        P = mean(PRaw(Mask)) *10^3; %Convert to W from kW 
        T = mean(TRaw(Mask));
        % non dimensionalise results
        CP_QB(i,j) = P / (0.5*rho*A * U0^3);
        CT_QB(i,j) = T/(0.5*rho*A * U0^2);
        %Similarly as the CACTUS case, the files are not stored in a super
        %accessible way so lets just let the user give the tsr/pitch range for now

    end
end
clear rho A TimeRaw PRaw TRaw U0 rpm Period NumRevs Mask P T filename dir_name i j Datafloat

% C_P and C_T vs tip-speed ratio at zero pitch offset (beta = 0).
%% Make plots 

figure()
hold on
plot(tsr_2DAC,CP_2DAC(:,pitch_2DAC==0),'color','r','displayname','2DAC','linewidth',1)
plot(tsr_DMS,CP_DMS(:,pitch_DMS==0),'color','b','displayname','DMS','linewidth',1)
plot(tsr_QB,CP_QB(:,pitch_QB==0),'x','linewidth',1,'color','k','displayname','QBlade','linewidth',1)
plot(tsr_CAC,CP_CAC(:,pitch_CAC==0),'+','linewidth',1,'color','m','displayname','CACTUS')

legend('location','northwest')
xlabel('tip speed ratio')
ylabel('power coefficient')
xlim([2.5,5])
box on 
grid on 



figure()
hold on
plot(tsr_2DAC,CT_2DAC(:,pitch_2DAC==0),'color','r','displayname','2DAC','linewidth',1)
plot(tsr_DMS,CT_DMS(:,pitch_DMS==0),'color','b','displayname','DMS','linewidth',1)
plot(tsr_QB,CT_QB(:,pitch_QB==0),'x','linewidth',1,'color','k','displayname','QBlade','linewidth',1)
plot(tsr_CAC,CT_CAC(:,pitch_CAC==0),'+','linewidth',1,'color','m','displayname','CACTUS')

legend('location','northwest')
xlabel('tip speed ratio')
ylabel('thrust coefficient')
xlim([2.5,5])
box on 
grid on 

% C_P and C_T vs pitch offset at lambda = 3, 4, 5 (one figure each).
%%
for tsr = 3:5
    figure()
    hold on
    plot(pitch_2DAC,CP_2DAC(tsr_2DAC==tsr,:),'color','r','displayname','2DAC','linewidth',1)
    plot(pitch_DMS,CP_DMS(tsr_DMS==tsr,:),'color','b','displayname','DMS','linewidth',1)
    plot(pitch_QB,CP_QB(tsr_QB==tsr,:),'x','linewidth',1,'color','k','displayname','QBlade','linewidth',1)
    plot(pitch_CAC,CP_CAC(tsr_CAC==tsr,:),'+','linewidth',1,'color','m','displayname','CACTUS')

    legend('location','northwest')
    xlabel('pitch angle [deg]')
    ylabel('power coefficient')
    xlim([-20,20])
    box on 
    grid on 



    figure()
    hold on
    plot(pitch_2DAC,CT_2DAC(tsr_2DAC==tsr,:),'color','r','displayname','2DAC','linewidth',1)
    plot(pitch_DMS,CT_DMS(tsr_DMS==tsr,:),'color','b','displayname','DMS','linewidth',1)
    plot(pitch_QB,CT_QB(tsr_QB==tsr,:),'x','linewidth',1,'color','k','displayname','QBlade','linewidth',1)
    plot(pitch_CAC,CT_CAC(tsr_CAC==tsr,:),'+','linewidth',1,'color','m','displayname','CACTUS')

    legend('location','northwest')
    xlabel('pitch angle [deg]')
    ylabel('thrust coefficient')
    xlim([-20,20])
    box on 
    grid on 

end