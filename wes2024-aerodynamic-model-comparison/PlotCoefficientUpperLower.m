% PlotCoefficientUpperLower.m - split of the X-Rotor rotor thrust coefficient into upper- and lower-blade
% contributions for DMS, 2DAC, QBlade and CACTUS (script, exploratory; not a published figure).
% Reads the raw outputs of each model for lambda = 3, 4, 5 and beta = -15..15 deg, projects the element
% normal/tangential forces onto the streamwise direction, integrates them along the upper and lower blades
% and plots C_T (total, upper, lower) vs pitch. Also stores blade-wise mean power (PowerUpper*/PowerLower*).
% Context: WES 2024 Sect. 3.1.2 (thrust) and 3.3 (vertical induction): A. Giri Ajay et al., Wind Energ. Sci.
% 9, 453-470, doi:10.5194/wes-9-453-2024.
% Inputs (relative paths, older folder names): 2D_AC/*.xls, DMS/<pitch>/TSR<tsr>.xlsx, QBlade/*.txt and
% QBlade/XRotorDefinition.bld, CACTUS/*_ElementData and CACTUS/XRot_Pitch15.geom, AerofoilData/QBladePolars/.
% Readers: ReadACFile.m, ReadDMSFile.m, ReadQBladeFileAverage.m, ReadCACTUSFile.m (same folder).
% NOTE: ReadCACTUSFile is called with 7 inputs / 9 outputs (old signature). The version in this folder takes
% 9 inputs (filename, geometry file, RevData file, rho, Nel, R, U0, pitch, azimuth count), so this call
% must be adapted to run with the current reader.
% NOTE: 'load rbcmap' expects rbcmap.mat (a colormap file, not in this folder); it is not used below.
% Index convention: i = TSR index (tsrlist = 3:5), j = pitch index (pitchlist = -15:5:15).
radius = 75;  % rotor (blade-tip) radius R [m]
Area = 12870;  % X-Rotor frontal area A_R [m^2]
U0 = 12;  % freestream velocity U_inf [m/s]
rho = 1.225;  % air density [kg/m^3]
SaveFigures = 0;  % flag, not used in this script
load rbcmap
tsrlist = 3:5;  % tip-speed ratios lambda [-] (index i)
pitchlist = -15:5:15;  % upper-blade pitch offsets beta [deg] (index j)
% Loop over all (lambda, beta) cases; results stored at (i, j).
for i = 1:length(tsrlist)
    tsr = tsrlist(i);
    for j = 1:length(pitchlist)    
        pitch = pitchlist(j);
        % Raw-output file names per model. QBlade files were named with the opposite pitch sign (-pitch);
        % 2DAC and CACTUS file names use 10*lambda.
        % Generate file addresses to read
        filenameAC = sprintf('2D_AC/case_XRotor_Uinf_12_tsr_%g._pitch_%g.xls',tsr*10,pitch);
        filenameDMS = sprintf('DMS/%g/TSR%g.xlsx',pitch,tsr);
        filenameQBlade = sprintf('QBlade/XRotor_U12_tsr%g_pitch%i.txt',tsr,-pitch);
        filenameCACTUS = sprintf('CACTUS/xrotor_U12_TSR%g_pitch_%g_ElementData',tsr*10,pitch);
        
        filenameTurbDefQB = 'QBlade/XRotorDefinition.bld';
        filenameTurbDefCACTUS = 'CACTUS/XRot_Pitch15.geom';
        AerofoilDataFileLocation = 'AerofoilData/QBladePolars/';  %Aerofoil Data folder Location
        
        % CACTUS: [element x azimuth] arrays of blade 1 (forces per unit span [N/m], already rotated to the
        % zero-pitch blade frame inside ReadCACTUSFile). Blade cone angle from the vertical: 30 deg upper, 50 deg lower.
        % Read CACTUS Data and make moments
        [AzimuthCAC,AoACAC,ZCoordCAC,NormalForceCAC,TangentialForceCAC,UrCAC,SpanCAC,RadiusCAC,ElSpanCAC] = ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,rho,36,radius,U0,pitch);
        UpperMaskCAC = ZCoordCAC(:,1) > 0;
        VACAC = ZCoordCAC(:,1) * 0 + deg2rad(30);
        VACAC(~UpperMaskCAC) = deg2rad(50);
        % Torque per unit span [N m/m] = F_t * local radius r.
        TorqueCAC = (TangentialForceCAC).*RadiusCAC;
        % Streamwise (thrust) force per unit span [N/m]: T = F_n cos(gamma) sin(theta) - F_t cos(theta), where
        % gamma = cone angle from the vertical (F_n cos(gamma) = component of the blade-normal force in the
        % horizontal plane) and theta = azimuth [deg]. Same projection for all models below.
        ThrustCAC = NormalForceCAC .* cos(VACAC) .* sind(AzimuthCAC) -TangentialForceCAC .* cosd(AzimuthCAC);
        % Normal force times span distance from the root: contribution to the flapwise root bending moment [N m/m].
        NormalMomCAC = NormalForceCAC .* SpanCAC;
        
        
        % 2DAC: element arrays on a regular (element x azimuth) grid; ElSpanAC = element length along the blade [m].
        % Read AC Data and make moments
        
        [CTAC,CPAC,U0AC,AoAAC,NormalForceAC,TangentialForceAC,VRelAC,ZCoordAC,SpanAC,RadiusAC,VAAC,AzimuthAC,ChordAC,UpperMaskAC,ElSpanAC] = ReadACFile(filenameAC,AerofoilDataFileLocation);
        
        TorqueAC = (TangentialForceAC).*RadiusAC;
        ThrustAC = -TangentialForceAC .* cosd(AzimuthAC) + NormalForceAC .* cos(VAAC) .* sind(AzimuthAC);
        NormalMomAC = NormalForceAC .* SpanAC;
        % 2DAC (azimuth, Z) grid; DMS data are interpolated onto it below.
        [AzimuthGridAC,ZGridAC] = meshgrid(AzimuthAC,ZCoordAC);
        [~,SpanGridAC] = meshgrid(AzimuthAC,SpanAC);
        
        % DMS: azimuth origin shifted by -90 deg to the 2DAC/vortex-model convention, columns re-sorted by azimuth,
        % and forces rescaled from the DMS inflow to the 2DAC inflow speed (forces ~ U^2, velocities ~ U).
        %Read DMS data
        
        [CTDMS,CPDMS,U0DMS,AoADMSRaw,NormalForceDMSRaw,TangentialForceDMSRaw,VRelDMSRaw,ZCoordDMS,SpanDMS,RadiusDMS,VADMS,AzimuthDMSRaw,ChordDMS,UpperMaskDMS,ElSpanDMS] = ReadDMSFile(filenameDMS);
        % Change DMS Azimuth Basis to AC Azimuth Basis and refer to AC
        % velocity
        AzimuthDMS = mod(AzimuthDMSRaw - 90,360);
        [AzimuthDMS,Ind] = sort(AzimuthDMS,2);
        for k = 1:length(AoADMSRaw(:,1))
            AoADMS(k,:) = AoADMSRaw(k,Ind(k,:));
            TangentialForceDMS(k,:) = TangentialForceDMSRaw(k,Ind(k,:)) * (U0AC/U0DMS)^2;
            NormalForceDMS(k,:) = NormalForceDMSRaw(k,Ind(k,:)) * (U0AC/U0DMS)^2;
            VRelDMS(k,:) = VRelDMSRaw(k,Ind(k,:)) * U0AC/U0DMS;
        end
        %Calculate Torque
        TorqueDMS = TangentialForceDMS.*RadiusDMS;
        ThrustDMS = -TangentialForceDMS .* cosd(AzimuthDMS) + NormalForceDMS .* cos(VADMS) .* sind(AzimuthDMS);
        NormalMomDMS = SpanDMS .* NormalForceDMS;
        % Scattered interpolants of the DMS fields in (azimuth, Z): the DMS azimuth discretisation is not
        % uniform (streamtube based), so its data are evaluated on the 2DAC grid for integration.
        %Generate interpolation function for torque
        FTorqueDMS = scatteredInterpolant(AzimuthDMS(:),ZCoordDMS(:),TorqueDMS(:));
        FThrustDMS = scatteredInterpolant(AzimuthDMS(:),ZCoordDMS(:),ThrustDMS(:));
        FNormalMomDMS = scatteredInterpolant(AzimuthDMS(:),ZCoordDMS(:),NormalMomDMS(:));
        
        
        % QBlade: forces averaged over the last revolution; geometry (Z, chord, radius) from the .bld file.
        [AzimuthQB,PQB,TQB,CPQB,CTQB,CLQB,CDQB,AoAQB,ZCoordQB,NormalForceQB,TangentialForceQB,VRelQB,U0QB,a] = ReadQBladeFileAverage(filenameQBlade,rho,Area,1);
        
        TurbDataQB = readmatrix(filenameTurbDefQB,'FileType','text');
        ZRawQB = TurbDataQB(:,1);
        ChordRawQB = TurbDataQB(:,2);
        RadiusRawQB = TurbDataQB(:,3);
        ChordQB = interp1(ZRawQB,ChordRawQB,ZCoordQB).';
        RadiusQB = interp1(ZRawQB,RadiusRawQB,ZCoordQB).';
        % Upper/lower blade masks (Z > 0 = upper) and cone angle gamma per element [rad]: 30 deg upper, 50 deg lower.
        UpperMaskQB = ZCoordQB > 0;
        VAQB = (50/180 * pi) * (~UpperMaskQB) + (30/180 * pi) * (UpperMaskQB);
        % QBlade's normal force is divided by cos(gamma) to obtain the force normal to the coned blade
        % (QBlade output presumably being its component in the horizontal plane; same as benchmark_data_storage.m).
        NormalForceQB = NormalForceQB./cos(VAQB.');
        
        % QBlade element lengths along the blade [m] from mid-point differences of (r, Z); the end points are the
        % lower-blade tip (r = 75 m, Z = -42.1 m) and the upper-blade tip (r = 75 m, Z = 86.6 m), WES 2024 Table A1-A2.
        RadDifQB = (diff([75;RadiusQB]) + diff([RadiusQB;75])) /2;
        ZDifQB = (diff([-42.1,ZCoordQB]) + diff([ZCoordQB,86.6])).' /2;
        ElSpanQB = sqrt(RadDifQB.^2 + ZDifQB.^2);
        LowerElSpan = ElSpanQB(~UpperMaskQB);
        UpperElSpan = ElSpanQB(UpperMaskQB);
        % Span coordinate [m] = distance from the root to the element centre along each blade (positive on both blades).
        SpanQB = ZCoordQB*0;
        SpanQB(~UpperMaskQB) = flip(cumsum(flip(LowerElSpan)))- LowerElSpan(end)/2;        
        SpanQB(UpperMaskQB) = cumsum(UpperElSpan)- UpperElSpan(end)/2;
        
        %clean things up
        clear RadiusRAWQB ChordRAWQB ZRawQB TurbDataQB LowerElSpan UpperElSpan
        
        TorqueQB = RadiusQB .* TangentialForceQB;
        ThrustQB = -TangentialForceQB .* cosd(AzimuthQB.') + NormalForceQB.* sind(AzimuthQB.').* cos(VAQB.');
        
        % Calculate Torque
        
        % Rotor angular speed omega = lambda*U_inf/R [rad/s].
        Omega = tsr * U0 / radius;
        
        % DMS torque and thrust per unit span evaluated on the 2DAC (azimuth, Z) grid.
        TorqueDMSBaseAC = FTorqueDMS(AzimuthGridAC,ZGridAC);
        ThrustDMSBaseAC = FThrustDMS(AzimuthGridAC,ZGridAC);
        
%         TorqueUpperDMS = trapz(SpanAC(UpperMaskAC),TorqueDMSBaseAC(UpperMaskAC,:));
%         TorqueUpperAC = trapz(SpanAC(UpperMaskAC),TorqueAC(UpperMaskAC,:));
%         TorqueUpperQB = trapz(SpanQB(UpperMaskQB),TorqueQB(UpperMaskQB,:));
%         TorqueUpperCAC = trapz(SpanCAC(UpperMaskCAC),TorqueCAC(UpperMaskCAC,:));
        % Blade-integrated torque of one upper blade vs azimuth [N m]: sum over elements of (torque per span x element
        % length). DMS uses the 2DAC element lengths because it was interpolated onto the 2DAC grid.
        TorqueUpperAC =  sum(ElSpanAC(UpperMaskAC) .* TorqueAC(UpperMaskAC,:));
        TorqueUpperDMS =  sum(ElSpanAC(UpperMaskAC) .* TorqueDMSBaseAC(UpperMaskAC,:));
        TorqueUpperQB =  sum(ElSpanQB(UpperMaskQB) .* TorqueQB(UpperMaskQB,:));
        TorqueUpperCAC =  sum(ElSpanCAC(UpperMaskCAC) .* TorqueCAC(UpperMaskCAC,:));
         
        
        
        
        % Mean aerodynamic power of one upper blade [W] = mean torque x omega.
        PowerUpperDMS(i,j) = mean(TorqueUpperDMS) * Omega;
        PowerUpperAC(i,j) = mean(TorqueUpperAC) * Omega;
        PowerUpperQB(i,j) = mean(TorqueUpperQB) * Omega;
        PowerUpperCAC(i,j) = mean(TorqueUpperCAC) * Omega;
        
%         TorqueLowerDMS = -trapz(SpanAC(~UpperMaskAC),TorqueDMSBaseAC(~UpperMaskAC,:));
%         TorqueLowerAC = -trapz(SpanAC(~UpperMaskAC),TorqueAC(~UpperMaskAC,:));
%         TorqueLowerQB = -trapz(SpanQB(~UpperMaskQB),TorqueQB(~UpperMaskQB,:));
%         TorqueLowerCAC = trapz(-SpanCAC(~UpperMaskCAC),TorqueCAC(~UpperMaskCAC,:));
        % Same for one lower blade.
        TorqueLowerAC =  sum(ElSpanAC(~UpperMaskAC) .* TorqueAC(~UpperMaskAC,:));
        TorqueLowerDMS =  sum(ElSpanAC(~UpperMaskAC) .* TorqueDMSBaseAC(~UpperMaskAC,:));
        TorqueLowerQB =  sum(ElSpanQB(~UpperMaskQB) .* TorqueQB(~UpperMaskQB,:));
        TorqueLowerCAC =  sum(ElSpanCAC(~UpperMaskCAC) .* TorqueCAC(~UpperMaskCAC,:));

        
        
        PowerLowerDMS(i,j) = mean(TorqueLowerDMS) * Omega;
        PowerLowerAC(i,j) = mean(TorqueLowerAC) * Omega;
        PowerLowerQB(i,j) = mean(TorqueLowerQB) * Omega;
        PowerLowerCAC(i,j) = mean(TorqueLowerCAC) * Omega;
        
        
%         ThrustUpperAC = trapz(SpanAC(UpperMaskAC),ThrustAC(UpperMaskAC,:));
%         ThrustUpperDMS = trapz(SpanAC(UpperMaskAC),ThrustDMSBaseAC(UpperMaskAC,:));
%         ThrustUpperQB =  trapz(SpanQB(UpperMaskQB),ThrustQB(UpperMaskQB,:));
%         ThrustUpperCAC =  trapz(SpanCAC(UpperMaskCAC),ThrustCAC(UpperMaskCAC,:));
        % Blade-integrated streamwise thrust of one upper / lower blade vs azimuth [N]; then its revolution mean.
        ThrustUpperAC =  sum(ElSpanAC(UpperMaskAC) .* ThrustAC(UpperMaskAC,:));
        ThrustUpperDMS =  sum(ElSpanAC(UpperMaskAC) .* ThrustDMSBaseAC(UpperMaskAC,:));
        ThrustUpperQB =  sum(ElSpanQB(UpperMaskQB) .* ThrustQB(UpperMaskQB,:));
        ThrustUpperCAC =  sum(ElSpanCAC(UpperMaskCAC) .* ThrustCAC(UpperMaskCAC,:));

        ThrustAveUpperDMS(i,j) = mean(ThrustUpperDMS);
        ThrustAveUpperAC(i,j) = mean(ThrustUpperAC);
        ThrustAveUpperQB(i,j) = mean(ThrustUpperQB);
        ThrustAveUpperCAC(i,j) = mean(ThrustUpperCAC);

        
        
%         ThrustLowerAC = trapz(-SpanAC(~UpperMaskAC),ThrustAC(~UpperMaskAC,:));
%         ThrustLowerDMS = trapz(-SpanAC(~UpperMaskAC),ThrustDMSBaseAC(~UpperMaskAC,:));
%         ThrustLowerQB =  trapz(-SpanQB(~UpperMaskQB),ThrustQB(~UpperMaskQB,:));
%         ThrustLowerCAC =  trapz(-SpanCAC(~UpperMaskCAC),ThrustCAC(~UpperMaskCAC,:));

        ThrustLowerAC =  sum(ElSpanAC(~UpperMaskAC) .* ThrustAC(~UpperMaskAC,:));
        ThrustLowerDMS =  sum(ElSpanAC(~UpperMaskAC) .* ThrustDMSBaseAC(~UpperMaskAC,:));
        ThrustLowerQB =  sum(ElSpanQB(~UpperMaskQB) .* ThrustQB(~UpperMaskQB,:));
        ThrustLowerCAC =  sum(ElSpanCAC(~UpperMaskCAC) .* ThrustCAC(~UpperMaskCAC,:));


        ThrustAveLowerDMS(i,j) = mean(ThrustLowerDMS);
        ThrustAveLowerAC(i,j) = mean(ThrustLowerAC);
        ThrustAveLowerQB(i,j) = mean(ThrustLowerQB);
        ThrustAveLowerCAC(i,j) = mean(ThrustLowerCAC);
        
        
        
        
    end
end

%%
% Thrust coefficients C_T = 2*T_blade/(0.5 rho A U^2): factor 2 because the X-Rotor modelled here is the two-bladed
% configuration (two upper and two lower blades; chords 10->5 m and 14->7 m as in XROTOR D2.4 Table 5) and only one
% blade of each set is extracted. Total, lower-only and upper-only contributions.
CTCAC = (ThrustAveUpperCAC + ThrustAveLowerCAC)* 2 /(0.5*rho*Area*U0^2);
CTQB = (ThrustAveUpperQB + ThrustAveLowerQB)* 2 /(0.5*rho*Area*U0^2);
CTDMS = (ThrustAveUpperDMS + ThrustAveLowerDMS)* 2 /(0.5*rho*Area*U0^2);
CTAC = (ThrustAveUpperAC + ThrustAveLowerAC)* 2 /(0.5*rho*Area*U0^2);

CTCACLower = ThrustAveLowerCAC * 2 / (0.5*rho*Area*U0^2);
CTQBLower = ThrustAveLowerQB * 2 / (0.5*rho*Area*U0^2);
CTDMSLower = ThrustAveLowerDMS * 2 / (0.5*rho*Area*U0^2);
CTACLower = ThrustAveLowerAC * 2 / (0.5*rho*Area*U0^2);

CTCACUpper = ThrustAveUpperCAC * 2 / (0.5*rho*Area*U0^2);
CTQBUpper = ThrustAveUpperQB * 2 / (0.5*rho*Area*U0^2);
CTDMSUpper = ThrustAveUpperDMS * 2 / (0.5*rho*Area*U0^2);
CTACUpper = ThrustAveUpperAC * 2 / (0.5*rho*Area*U0^2);

%%

% Figures: lower-blade contribution vs pitch, upper-blade contribution vs pitch, and all three together
% (solid = total, dashed = upper, dotted = lower), one figure per lambda.
for i = 1:length(tsrlist)
    TitleText = sprintf('\\lambda = %g',tsrlist(i));
    figure()
    hold on 
    title(TitleText)
    plot(pitchlist,CTCACLower(i,:),'displayname','CACTUS','color','m')
    plot(pitchlist,CTQBLower(i,:),'displayname','QBlade','color','k')
    plot(pitchlist,CTACLower(i,:),'displayname','AC','color','r')    
    plot(pitchlist,CTDMSLower(i,:),'displayname','DMS','color','b')    
    legend()
    xlabel('pitch angle [deg]')
    ylabel('thrust coefficient (lower contribution)')
end
%%
for i = 1:length(tsrlist)
    TitleText = sprintf('\\lambda = %g',tsrlist(i));
    figure()
    hold on 
    title(TitleText)
    plot(pitchlist,CTCACUpper(i,:),'displayname','CACTUS','color','m')
    plot(pitchlist,CTQBUpper(i,:),'displayname','QBlade','color','k')
    plot(pitchlist,CTACUpper(i,:),'displayname','AC','color','r')    
    plot(pitchlist,CTDMSUpper(i,:),'displayname','DMS','color','b')    
    legend()
    xlabel('pitch angle [deg]')
    ylabel('thrust coefficient (upper contribution)')
end

%%
for i = 1:length(tsrlist)
    TitleText = sprintf('\\lambda = %g',tsrlist(i));
    figure()
    hold on 
    title(TitleText)

    plot(pitchlist,CTCAC(i,:),'displayname','CACTUS','color','m','linewidth',1)
    plot(pitchlist,CTQB(i,:),'displayname','QBlade','color','k','linewidth',1)
    plot(pitchlist,CTAC(i,:),'displayname','AC','color','r','linewidth',1)    
    plot(pitchlist,CTDMS(i,:),'displayname','DMS','color','b','linewidth',1)
    
    
    
    plot(pitchlist,CTCACUpper(i,:),'displayname','CACTUS','color','m','linestyle','--','linewidth',1)
    plot(pitchlist,CTQBUpper(i,:),'displayname','QBlade','color','k','linestyle','--','linewidth',1)
    plot(pitchlist,CTACUpper(i,:),'displayname','AC','color','r','linestyle','--','linewidth',1)    
    plot(pitchlist,CTDMSUpper(i,:),'displayname','DMS','color','b','linestyle','--','linewidth',1)    
    
    plot(pitchlist,CTCACLower(i,:),'displayname','CACTUS','color','m','linewidth',1,'linestyle',':')
    plot(pitchlist,CTQBLower(i,:),'displayname','QBlade','color','k','linewidth',1,'linestyle',':')
    plot(pitchlist,CTACLower(i,:),'displayname','AC','color','r','linewidth',1,'linestyle',':')    
    plot(pitchlist,CTDMSLower(i,:),'displayname','DMS','color','b','linewidth',1,'linestyle',':') 
    legend('location','northoutside','numcolumns',3)
    xlabel('pitch angle [deg]')
    ylabel('thrust coefficient (upper/lower contribution)')
end