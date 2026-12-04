% PlotForcesAndMoments.m - early per-case comparison of blade loads of the X-Rotor between DMS, 2DAC,
% QBlade and CACTUS at lambda = 5, beta = 0 (script; precursor of WES 2024 Figs. 8-11:
% A. Giri Ajay et al., Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024). Not a published figure.
% Version that integrates along the span with trapz and normalises the force maps by 0.5*rho*U^2*A
% (see PlotForcesAndMoments_Update.m for the element-length-sum variant with dimensional maps).
% Inputs (relative paths): 2D_AC_qblade_polars/*.xls, DMS/<pitch>/TSR<tsr>.xlsx,
% QBlade_Results/XRotor_U12_tsr<tsr>_pitch<pitch>.txt and XRotorDefinition.bld,
% CACTUS_good_results/*_ElementData and XRot.geom, AerofoilData/.
% Readers: ReadCACTUSFile.m, ReadACFile.m, ReadDMSFile.m, ReadQBladeFileAverage.m (same folder).
% NOTE: ReadCACTUSFile is called with 7 inputs (old signature); the version in this folder takes 9 inputs
% (filename, geometry file, RevData file, rho, Nel, R, U0, pitch, azimuth count), so the call must be adapted
% to run with the current reader.
% Figures (saved as PNG in the working folder only if SaveFigures = 1): blade-integrated torque, thrust and
% normal root-bending moment per blade vs azimuth (upper / lower), and azimuth x height maps of the
% tangential force, normal force and angle of attack for each model.
close all
clear all
radius = 75;  % rotor (blade-tip) radius R [m]
Area = 12870;  % X-Rotor frontal area A_R [m^2]
U0 = 12;  % freestream velocity U_inf [m/s]
rho = 1.225;  % air density [kg/m^3]
SaveFigures = 0;  % 1 = save the figures as PNG (names built below)
% 11-colour diverging colormap (red-white-blue, ColorBrewer RdBu) for the force/AoA maps.
c = [103 0 31
    178 24 43
    214 96 77
    244 165 130
    253 219 199
    247 247 247
    209 229 240
    146 197 222
    67 147 195
    33 102 172
    5 48 97]/256;
for tsr = 5
    for pitch = 0
        %Initialise figure names to saze
        CompFigureName = sprintf('CompPlot_tsr%g_pitch%g.png',tsr,pitch);
        TorqueFigureName = sprintf('TorquePlot_tsr%g_pitch%g.png',tsr,pitch);
        ThrustFigureName = sprintf('ThrustPlot_tsr%g_pitch%g.png',tsr,pitch);
        NormalMomFigureName = sprintf('NormalMomPlot_tsr%g_pitch%g.png',tsr,pitch);
        TangentialFigureName = sprintf('TangentialPlot_tsr%g_pitch%g.png',tsr,pitch);
        NormalFigureName = sprintf('NormalPlot_tsr%g_pitch%g.png',tsr,pitch);
        AoAFigureName = sprintf('AoAPlot_tsr%g_pitch%g.png',tsr,pitch);
        
        % Generate file addresses to read
        filenameAC = sprintf('2D_AC_qblade_polars/case_XRotor_Uinf_12_tsr_%g._pitch_%g.xls',tsr*10,pitch);
        filenameDMS = sprintf('DMS/%g/TSR%g.xlsx',pitch,tsr);
        filenameQBlade = sprintf('QBlade_Results/XRotor_U12_tsr%g_pitch%g.txt',tsr,pitch);
        filenameCACTUS = sprintf('CACTUS_good_results/xrotor_U12_TSR%g_pitch_%g_ElementData',tsr*10,pitch);
        
        filenameTurbDefQB = 'QBlade_Results/XRotorDefinition.bld';
        filenameTurbDefCACTUS = 'CACTUS_good_results/XRot.geom';
        AerofoilDataFileLocation = 'AerofoilData/';  %Aerofoil Data folder Location
        
        
        % Read CACTUS Data and make moments
        % CACTUS: [element x azimuth] arrays of blade 1, forces per unit span [N/m] rotated to the zero-pitch frame.
        % Cone angle gamma from the vertical: 30 deg upper blade (Z > 0), 50 deg lower blade.
        % Torque per span = F_t*r; streamwise force per span T = F_n cos(gamma) sin(theta) - F_t cos(theta)
        % (F_n cos(gamma) = horizontal component of the blade-normal force); NormalMom = F_n x span distance from root.
        [AzimuthCAC,AoACAC,ZCoordCAC,NormalForceCAC,TangentialForceCAC,UrCAC,SpanCAC,RadiusCAC] = ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,rho,36,radius,U0,pitch);
        UpperMaskCAC = ZCoordCAC(:,1) > 0;
        VACAC = ZCoordCAC(:,1) * 0 + deg2rad(30);
        VACAC(~UpperMaskCAC) = deg2rad(50);
        TorqueCAC = (TangentialForceCAC).*RadiusCAC;
        ThrustCAC = -TangentialForceCAC .* cosd(AzimuthCAC) + NormalForceCAC .* cos(VACAC) .* sind(AzimuthCAC);
        NormalMomCAC = NormalForceCAC .* SpanCAC;
        
        
        % Read AC Data and make moments
        
        % 2DAC: regular (element x azimuth) arrays; same torque / thrust / moment definitions as above.
        [CTAC,CPAC,U0AC,AoAAC,NormalForceAC,TangentialForceAC,VRelAC,ZCoordAC,SpanAC,RadiusAC,VAAC,AzimuthAC,ChordAC,UpperMaskAC] = ReadACFile(filenameAC,AerofoilDataFileLocation);
        
        TorqueAC = (TangentialForceAC).*RadiusAC;
        ThrustAC = -TangentialForceAC .* cosd(AzimuthAC) + NormalForceAC .* cos(VAAC) .* sind(AzimuthAC);
        NormalMomAC = NormalForceAC .* SpanAC;
        [AzimuthGridAC,ZGridAC] = meshgrid(AzimuthAC,ZCoordAC);
        [~,SpanGridAC] = meshgrid(AzimuthAC,SpanAC);
        
        
        %Read DMS data
        % DMS: shift azimuth origin by -90 deg to the 2DAC/vortex-model convention, re-sort by azimuth and rescale
        % forces (~U^2) and velocities (~U) from the DMS inflow to the 2DAC inflow speed.
        [CTDMS,CPDMS,U0DMS,AoADMSRaw,NormalForceDMSRaw,TangentialForceDMSRaw,VRelDMSRaw,ZCoordDMS,SpanDMS,RadiusDMS,VADMS,AzimuthDMSRaw,ChordDMS,UpperMaskDMS] = ReadDMSFile(filenameDMS);
        % Change DMS Azimuth Basis to AC Azimuth Basis and refer to AC
        % velocity
        AzimuthDMS = mod(AzimuthDMSRaw - 90,360);
        [AzimuthDMS,Ind] = sort(AzimuthDMS,2);
        for i = 1:length(AoADMSRaw(:,1))
            AoADMS(i,:) = AoADMSRaw(i,Ind(i,:));
            TangentialForceDMS(i,:) = TangentialForceDMSRaw(i,Ind(i,:)) * (U0AC/U0DMS)^2;
            NormalForceDMS(i,:) = NormalForceDMSRaw(i,Ind(i,:)) * (U0AC/U0DMS)^2;
            VRelDMS(i,:) = VRelDMSRaw(i,Ind(i,:)) * U0AC/U0DMS;
        end
        %Calculate Torque
        TorqueDMS = TangentialForceDMS.*RadiusDMS;
        ThrustDMS = -TangentialForceDMS .* cosd(AzimuthDMS) + NormalForceDMS .* cos(VADMS) .* sind(AzimuthDMS);
        NormalMomDMS = SpanDMS .* NormalForceDMS;
        %Generate interpolation function for torque
        % Scattered interpolants in (azimuth, Z): DMS azimuths are non-uniform (streamtube based), so DMS fields
        % are evaluated on the 2DAC grid before integrating along the blade.
        FTorqueDMS = scatteredInterpolant(AzimuthDMS(:),ZCoordDMS(:),TorqueDMS(:));
        FThrustDMS = scatteredInterpolant(AzimuthDMS(:),ZCoordDMS(:),ThrustDMS(:));
        FNormalMomDMS = scatteredInterpolant(AzimuthDMS(:),ZCoordDMS(:),NormalMomDMS(:));
        
        % Reads QBlade data
        % QBlade: last-revolution averages; chord and radius interpolated from the .bld geometry at the element heights.
        [AzimuthQB,PQB,TQB,CPQB,CTQB,CLQB,CDQB,AoAQB,ZCoordQB,NormalForceQB,TangentialForceQB,VRelQB,U0QB,a] = ReadQBladeFileAverage(filenameQBlade,rho,Area,1);
        
        TurbDataQB = readmatrix(filenameTurbDefQB,'FileType','text');
        ZRawQB = TurbDataQB(:,1);
        ChordRawQB = TurbDataQB(:,2);
        RadiusRawQB = TurbDataQB(:,3);
        ChordQB = interp1(ZRawQB,ChordRawQB,ZCoordQB).';
        RadiusQB = interp1(ZRawQB,RadiusRawQB,ZCoordQB).';
        UpperMaskQB = ZCoordQB > 0;
        VAQB = (50/180 * pi) * (~UpperMaskQB) + (30/180 * pi) * (UpperMaskQB);
        % Divide QBlade's normal force by cos(gamma) to obtain the force normal to the coned blade (as in
        % benchmark_data_storage.m; QBlade exports the horizontal component - author-confirmed).
        NormalForceQB = NormalForceQB./cos(VAQB.');
        % Span coordinate [m] = Z/cos(gamma): distance from the root along the coned blade (Z measured from the
        % root at Z = 0), made positive on the lower blade.
        SpanQB = ZCoordQB./cos(VAQB);
        SpanQB(ZCoordQB<0) = -SpanQB(ZCoordQB<0);
        
        %clean things up
        clear RadiusRAWQB ChordRAWQB ZRawQB TurbDataQB
        
        TorqueQB = RadiusQB .* TangentialForceQB;
        ThrustQB = -TangentialForceQB .* cosd(AzimuthQB.') + NormalForceQB.* sind(AzimuthQB.').* cos(VAQB.');
        NormalMomQB= NormalForceQB .* SpanQB.';
        
        % Calculate Torque
        
        
        % DMS torque / thrust / moment per unit span evaluated on the 2DAC (azimuth, Z) grid.
        TorqueDMSBaseAC = FTorqueDMS(AzimuthGridAC,ZGridAC);
        ThrustDMSBaseAC = FThrustDMS(AzimuthGridAC,ZGridAC);
        NormalMomDMSBaseAC = FNormalMomDMS(AzimuthGridAC,ZGridAC);
        
        % Blade-integrated quantities per blade vs azimuth via trapz along the span coordinate:
        % torque [N m], streamwise thrust [N], normal root-bending moment [N m]. Lower-blade integrals use the
        % negated span / sign so that the result has the same sign convention as the upper blade.
        TorqueUpperDMS = trapz(SpanAC(UpperMaskAC),TorqueDMSBaseAC(UpperMaskAC,:));
        TorqueUpperAC = trapz(SpanAC(UpperMaskAC),TorqueAC(UpperMaskAC,:));
        TorqueUpperQB = trapz(SpanQB(UpperMaskQB),TorqueQB(UpperMaskQB,:));
        TorqueUpperCAC = trapz(SpanCAC(UpperMaskCAC),TorqueCAC(UpperMaskCAC,:));
        
        TorqueLowerDMS = -trapz(SpanAC(~UpperMaskAC),TorqueDMSBaseAC(~UpperMaskAC,:));
        TorqueLowerAC = -trapz(SpanAC(~UpperMaskAC),TorqueAC(~UpperMaskAC,:));
        TorqueLowerQB = -trapz(SpanQB(~UpperMaskQB),TorqueQB(~UpperMaskQB,:));
        TorqueLowerCAC = trapz(-SpanCAC(~UpperMaskCAC),TorqueCAC(~UpperMaskCAC,:));
        
        ThrustUpperAC = trapz(SpanAC(UpperMaskAC),ThrustAC(UpperMaskAC,:));
        ThrustUpperDMS = trapz(SpanAC(UpperMaskAC),ThrustDMSBaseAC(UpperMaskAC,:));
        ThrustUpperQB =  trapz(SpanQB(UpperMaskQB),ThrustQB(UpperMaskQB,:));
        ThrustUpperCAC =  trapz(SpanCAC(UpperMaskCAC),ThrustCAC(UpperMaskCAC,:));
        
        ThrustLowerAC = trapz(-SpanAC(~UpperMaskAC),ThrustAC(~UpperMaskAC,:));
        ThrustLowerDMS = trapz(-SpanAC(~UpperMaskAC),ThrustDMSBaseAC(~UpperMaskAC,:));
        ThrustLowerQB =  trapz(-SpanQB(~UpperMaskQB),ThrustQB(~UpperMaskQB,:));
        ThrustLowerCAC =  trapz(-SpanCAC(~UpperMaskCAC),ThrustCAC(~UpperMaskCAC,:));
        
        NormalMomUpperAC = trapz(SpanAC(UpperMaskAC),NormalMomAC(UpperMaskAC,:));
        NormalMomUpperDMS = trapz(SpanAC(UpperMaskAC),NormalMomDMSBaseAC(UpperMaskAC,:));
        NormalMomUpperQB =  trapz(SpanQB(UpperMaskQB),NormalMomQB(UpperMaskQB,:));
        NormalMomUpperCAC =  trapz(SpanCAC(UpperMaskCAC),NormalMomCAC(UpperMaskCAC,:));
        
        NormalMomLowerAC = trapz(-SpanAC(~UpperMaskAC),NormalMomAC(~UpperMaskAC,:));
        NormalMomLowerDMS = trapz(-SpanAC(~UpperMaskAC),NormalMomDMSBaseAC(~UpperMaskAC,:));
        NormalMomLowerQB =  trapz(-SpanQB(~UpperMaskQB),NormalMomQB(~UpperMaskQB,:));
        NormalMomLowerCAC =  trapz(-SpanCAC(~UpperMaskCAC),NormalMomCAC(~UpperMaskCAC,:));
        
        
        % Plots the blade integrated torque at upper and lower blade
        TorqueFig = figure('position',[200,200,900,300],'renderer','OpenGL');
        
        subplot(1,2,1)
        plot(AzimuthAC,TorqueUpperDMS,'linewidth',1,'displayname','DMS','color','b')
        title('Upper Blade Torque')
        hold on
        plot(AzimuthAC,TorqueUpperAC,'linewidth',1,'displayname','2DAC','color','r')
        plot(AzimuthQB,TorqueUpperQB,'linewidth',1,'displayname','QBlade','color','k')
        plot(AzimuthCAC(1,:),TorqueUpperCAC,'linewidth',1,'displayname','CACTUS','color','m')
        
        %       yline(mean(TorqueUpperDMS),'--b','displayname','mean DMS');
        %       yline(mean(TorqueUpperAC),'--r','displayname','mean AC');
        %       yline(mean(TorqueUpperQB),'--k','displayname','mean QBlade');
        %       yline(mean(TorqueUpperCAC),'--k','displayname','mean QBlade');
        
        xlabel('Angle of azimuth [deg]')
        ylabel('Momentary torque [Nm]')
        xlim([0,360])
        xticks([0:90:360])
        grid on
        
        subplot(1,2,2)
        
        plot(AzimuthAC,TorqueLowerDMS,'linewidth',1,'displayname','DMS','color','b')
        title('Lower Blade Torque')
        hold on
        plot(AzimuthAC,TorqueLowerAC,'linewidth',1,'displayname','2DAC','color','r')
        plot(AzimuthQB,TorqueLowerQB,'linewidth',1,'displayname','QBlade','color','k')
        plot(AzimuthCAC(1,:),TorqueLowerCAC,'linewidth',1,'displayname','CACTUS','color','m')
        
        %       yline(mean(TorqueLowerDMS,'omitnan'),'--b','displayname','mean DMS');
        %       yline(mean(TorqueLowerAC,'omitnan'),'--r','displayname','mean AC');
        %       yline(mean(TorqueLowerQB,'omitnan'),'--k','displayname','mean QBlade');
        %       yline(mean(TorqueLowerCAC),'--k','displayname','mean QBlade');
        legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)
        
        xlabel('Angle of azimuth [deg]')
        ylabel('Momentary torque [Nm]')
        %legend('location','best')
        xlim([0,360])
        xticks([0:90:360])
        grid on
        
        % Plots the blade integrated thrust at upper and lower blade
        ThrustFig = figure('position',[200,200,900,300],'renderer','OpenGL');
        
        subplot(1,2,1)
        plot(AzimuthAC,ThrustUpperDMS,'linewidth',1,'displayname','DMS','color','b')
        title('Upper Blade Thrust')
        hold on
        plot(AzimuthAC,ThrustUpperAC,'linewidth',1,'displayname','2DAC','color','r')
        plot(AzimuthQB,ThrustUpperQB,'linewidth',1,'displayname','QBlade','color','k')
        plot(AzimuthCAC(1,:),ThrustUpperCAC,'linewidth',1,'displayname','CACTUS','color','m')
        
        %       yline(mean(ThrustUpperDMS),'--b','displayname','mean DMS');
        %       yline(mean(ThrustUpperAC),'--r','displayname','mean AC');
        %       yline(mean(ThrustUpperQB),'--k','displayname','mean QBlade');
        
        xlabel('Angle of azimuth [deg]')
        ylabel('Momentary Thrust [N]')
        xlim([0,360])
        xticks([0:90:360])
        grid on
        
        subplot(1,2,2)
        
        plot(AzimuthAC,ThrustLowerDMS,'linewidth',1,'displayname','DMS','color','b')
        title('Lower Blade Thrust')
        hold on
        plot(AzimuthAC,ThrustLowerAC,'linewidth',1,'displayname','2DAC','color','r')
        plot(AzimuthQB,ThrustLowerQB,'linewidth',1,'displayname','QBlade','color','k')
        plot(AzimuthCAC(1,:),ThrustLowerCAC,'linewidth',1,'displayname','CACTUS','color','m')
        
        
        %       yline(mean(ThrustLowerDMS,'omitnan'),'--b','displayname','mean DMS');
        %       yline(mean(ThrustLowerAC,'omitnan'),'--r','displayname','mean AC');
        %       yline(mean(ThrustLowerQB,'omitnan'),'--k','displayname','mean QBlade');
        legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)
        
        xlabel('Angle of azimuth [deg]')
        ylabel('Momentary Thrust [N]')
        %legend('location','best')
        xlim([0,360])
        xticks([0:90:360])
        grid on
        
        % Plots the blade integrated normal moment at upper and lower blade
        NormalMomFig = figure('position',[200,200,900,300],'renderer','OpenGL');
        
        subplot(1,2,1)
        plot(AzimuthAC,NormalMomUpperDMS,'linewidth',1,'displayname','DMS','color','b')
        title('Upper Blade moment')
        hold on
        plot(AzimuthAC,NormalMomUpperAC,'linewidth',1,'displayname','2DAC','color','r')
        plot(AzimuthQB,NormalMomUpperQB,'linewidth',1,'displayname','QBlade','color','k')
        plot(AzimuthCAC(1,:),NormalMomUpperCAC,'linewidth',1,'displayname','CACTUS','color','m')
        
        %       yline(mean(NormalMomUpperDMS),'--b','displayname','mean DMS');
        %       yline(mean(NormalMomUpperAC),'--r','displayname','mean AC');
        %       yline(mean(NormalMomUpperQB),'--k','displayname','mean QBlade');
        
        xlabel('Angle of azimuth [deg]')
        ylabel('Normal Bending Moment [Nm]')
        xlim([0,360])
        xticks([0:90:360])
        grid on
        
        subplot(1,2,2)
        
        plot(AzimuthAC,NormalMomLowerDMS,'linewidth',1,'displayname','DMS','color','b')
        title('Lower Blade Moment [Nm]')
        hold on
        plot(AzimuthAC,NormalMomLowerAC,'linewidth',1,'displayname','2DAC','color','r')
        plot(AzimuthQB,NormalMomLowerQB,'linewidth',1,'displayname','QBlade','color','k')
        plot(AzimuthCAC(1,:),NormalMomLowerCAC,'linewidth',1,'displayname','CACTUS','color','m')
        
        %       yline(mean(NormalMomLowerDMS,'omitnan'),'--b','displayname','mean DMS');
        %       yline(mean(NormalMomLowerAC,'omitnan'),'--r','displayname','mean AC');
        %       yline(mean(NormalMomLowerQB,'omitnan'),'--k','displayname','mean QBlade');
        legend('location',[0.855,0.7,0.1,0.1],'numcolumns',1)
        
        xlabel('Angle of azimuth [deg]')
        ylabel('Momentary torque [Nm]')
        %legend('location','best')
        xlim([0,360])
        xticks([0:90:360])
        grid on
        
        
        %
        % Azimuth x height maps of the tangential force per unit span normalised by 0.5*rho*U^2*A_R (units 1/m).
        % NOTE: the y-data passed to surf are the dimensional heights ZCoord [m], whereas ylim is set to the tip heights
        % (lower tip -50/tan(50) m, upper tip 100*cos(30) m) divided by 75 and the label reads H/R - so as written the
        % axes show only about -0.56..1.15 m around the root unless Z is normalised too (the AoA maps below use
        % dimensional limits). Colour limits from DMS and 2DAC only. NOTE: the colourbar label still says [N/m] and
        % the QBlade panel divides the limits by 74 instead of 75.
        cmin = min([TangentialForceDMS(:)./(0.5*1.225*U0^2*Area);TangentialForceAC(:)./(0.5*1.225*U0^2*Area)]);%;TangentialForceQB(:);TangentialForceCAC(:)]);
        cmax = max([TangentialForceDMS(:)./(0.5*1.225*U0^2*Area);TangentialForceAC(:)./(0.5*1.225*U0^2*Area)]);%;TangentialForceQB(:);TangentialForceCAC(:)]);
        TangentialFig = figure('position',[200,200,1200,300],'renderer','OpenGL');
        colormap(c)
        subplot(1,4,1)
        surf(AzimuthDMS,ZCoordDMS,TangentialForceDMS./(0.5*1.225*U0^2*Area),'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)]/75)
        xlabel('Azimuth [deg]')
        ylabel('H/R [-]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('DMS')
        view(2)
        
        subplot(1,4,2)
        surf(AzimuthAC,ZCoordAC,TangentialForceAC./(0.5*1.225*U0^2*Area),'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)]/75)
        xlabel('azimuth [deg]')
        ylabel('H/R [-]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('2DAC')
        view(2)
        subplot(1,4,3)
        surf(AzimuthQB,ZCoordQB,TangentialForceQB./(0.5*1.225*U0^2*Area),'edgealpha',0.1)
        xlim([0,360])
        xticks([0:90:360])
        ylim([-50/tand(50),100*cosd(30)]/74)
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('QBlade')
        view(2)
        
        subplot(1,4,4)
        surf(AzimuthCAC,ZCoordCAC,TangentialForceCAC./(0.5*1.225*U0^2*Area),'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)]/75)
        xlabel('azimuth [deg]')
        ylabel('H/R [-]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('CACTUS')
        view(2)
        cbar = colorbar('eastoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        %colorbarpos(3)=colorbarpos(3)*3.75;
        colorbarpos(1) = 0.93;
        %colorbarpos(4)=colorbarpos(4)*0.3;
        ylabel(cbar,'tangential force [N/m]')
        set(cbar,'Position',colorbarpos);
        
        
        
        % Plots the normal and tangential forces for the blades
        % Same maps for the normal force per unit span (normalised as above).
        cmin = min([NormalForceDMS(:)./(0.5*1.225*(U0^2)*Area);NormalForceAC(:)./(0.5*1.225*(U0^2)*Area)]);%;NormalForceQB(:);NormalForceCAC(:)]);
        cmax = max([NormalForceDMS(:)./(0.5*1.225*(U0^2)*Area);NormalForceAC(:)./(0.5*1.225*(U0^2)*Area)]);%;NormalForceQB(:);NormalForceCAC(:)]);
        NormalFig = figure('position',[200,200,1200,300],'renderer','OpenGL');
        colormap(c)
        subplot(1,4,1)
        surf(AzimuthDMS,ZCoordDMS,NormalForceDMS./(0.5*1.225*(U0^2)*Area),'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)]/75)
        xlabel('azimuth [deg]')
        ylabel('H/R [-]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('DMS')
        view(2)
        
        subplot(1,4,2)
        surf(AzimuthAC,ZCoordAC,NormalForceAC./(0.5*1.225*(U0^2)*Area),'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)]/75)
        xlabel('azimuth [deg]')
        ylabel('H/R [-]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('2DAC')
        view(2)
        subplot(1,4,3)
        surf(AzimuthQB,ZCoordQB,NormalForceQB./(0.5*1.225*(U0^2)*Area),'edgealpha',0.1)
        xlim([0,360])
        xticks([0:90:360])
        ylim([-50/tand(50),100*cosd(30)]/75)
        xlabel('azimuth [deg]')
        ylabel('H/R [-]')
        caxis([cmin,cmax])
        title('QBlade')
        view(2)
        
        subplot(1,4,4)
        surf(AzimuthCAC,ZCoordCAC,NormalForceCAC./(0.5*1.225*(U0^2)*Area),'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)]/75)
        xlabel('azimuth [deg]')
        ylabel('H/R [-]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('CACTUS')
        view(2)
        cbar = colorbar('eastoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        %colorbarpos(3)=colorbarpos(3)*3.75;
        colorbarpos(1) = 0.93;
        %colorbarpos(4)=colorbarpos(4)*0.3;
        ylabel(cbar,'normal force [N/m]')
        set(cbar,'Position',colorbarpos);
        
        
        % Plots the angle of attack
        % Azimuth x height maps of the angle of attack [deg], symmetric colour limits from DMS and 2DAC.
        cmin = min([AoADMS(:);AoAAC(:)]);%;AoAQB(:);AoACAC(:)]);
        cmax = max([AoADMS(:);AoAAC(:)]);%;AoAQB(:);AoACAC(:)]);
        cmin = -max([cmax,abs(cmin)]);
        cmax = max([cmax,abs(cmin)]);
        AoAFig = figure('position',[200,200,1200,300],'renderer','OpenGL');
        colormap(c)
        subplot(1,4,1)
        surf(AzimuthDMS,ZCoordDMS,AoADMS,'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)])
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('DMS')
        view(2)
        
        subplot(1,4,2)
        surf(AzimuthAC,ZCoordAC,AoAAC,'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)])
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('2DAC')
        view(2)
        subplot(1,4,3)
        surf(AzimuthQB,ZCoordQB,AoAQB,'edgealpha',0.1)
        xlim([0,360])
        xticks([0:90:360])
        ylim([-50/tand(50),100*cosd(30)])
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('QBlade')
        view(2)
        
        subplot(1,4,4)
        surf(AzimuthCAC,ZCoordCAC,AoACAC,'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)])
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('CACTUS')
        view(2)
        cbar = colorbar('eastoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        %colorbarpos(3)=colorbarpos(3)*3.75;
        colorbarpos(1) = 0.93;
        %colorbarpos(4)=colorbarpos(4)*0.3;
        ylabel(cbar,'angle of attack [deg]')
        set(cbar,'Position',colorbarpos);
        
        % Optional export of all figures as PNG into the working folder.
        if SaveFigures
            saveas(TorqueFig,TorqueFigureName);
            saveas(ThrustFig,ThrustFigureName);
            saveas(NormalMomFig,NormalMomFigureName);
            saveas(TangentialFig,TangentialFigureName);
            saveas(NormalFig,NormalFigureName);
            saveas(AoAFig,AoAFigureName);
        end
        
        
    end
end
