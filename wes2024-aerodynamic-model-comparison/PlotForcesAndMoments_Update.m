% PlotForcesAndMoments_Update.m - updated per-case comparison of blade loads of the X-Rotor between DMS,
% 2DAC, QBlade and CACTUS at lambda = 5, beta = 0 (script; precursor of WES 2024 Figs. 8-11:
% A. Giri Ajay et al., Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024). Not a published figure.
% Differences to PlotForcesAndMoments.m: blade integrals are sums of (per-span value x element length),
% QBlade span/element lengths are built from the blade geometry, QBlade files use -pitch in the name,
% and the force maps are dimensional [N/m] with symmetric colour limits.
% Inputs (relative paths): 2D_AC/*.xls, DMS/<pitch>/TSR<tsr>.xlsx, QBlade/XRotor_U12_tsr<tsr>_pitch<-pitch>.txt
% and QBlade/XRotorDefinition.bld, CACTUS/*_ElementData and CACTUS/XRot_Pitch15.geom, AerofoilData/QBladePolars/.
% NOTE: 'load rbcmap' must provide the colormap variable c used by colormap(c) below (rbcmap.mat is
% not in this folder).
% Readers: ReadCACTUSFile.m, ReadACFile.m, ReadDMSFile.m, ReadQBladeFileAverage.m (same folder).
% NOTE: ReadCACTUSFile is called with 7 inputs (old signature); the version in this folder takes 9 inputs
% (filename, geometry file, RevData file, rho, Nel, R, U0, pitch, azimuth count), so the call must be adapted
% to run with the current reader.
% Figures (saved as PNG in the working folder only if SaveFigures = 1): blade-integrated torque, thrust and
% normal root-bending moment per blade vs azimuth (upper / lower), and azimuth x height maps of the
% tangential force, normal force and angle of attack for each model.
radius = 75;  % rotor (blade-tip) radius R [m]
Area = 12870;  % X-Rotor frontal area A_R [m^2]
U0 = 12;  % freestream velocity U_inf [m/s]
rho = 1.225;  % air density [kg/m^3]
SaveFigures = 0;  % 1 = save the figures as PNG (names built below)
% Loads the colormap variable c (presumably the same red-white-blue map defined inline in PlotForcesAndMoments.m).
load rbcmap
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
        filenameAC = sprintf('2D_AC/case_XRotor_Uinf_12_tsr_%g._pitch_%g.xls',tsr*10,pitch);
        filenameDMS = sprintf('DMS/%g/TSR%g.xlsx',pitch,tsr);
        filenameQBlade = sprintf('QBlade/XRotor_U12_tsr%g_pitch%i.txt',tsr,-pitch);
        filenameCACTUS = sprintf('CACTUS/xrotor_U12_TSR%g_pitch_%g_ElementData',tsr*10,pitch);
        
        filenameTurbDefQB = 'QBlade/XRotorDefinition.bld';
        filenameTurbDefCACTUS = 'CACTUS/XRot_Pitch15.geom';
        AerofoilDataFileLocation = 'AerofoilData/QBladePolars/';  %Aerofoil Data folder Location
        
        % Read CACTUS Data and make moments
        % CACTUS: [element x azimuth] arrays of blade 1, forces per unit span [N/m] rotated to the zero-pitch frame.
        % Cone angle gamma from the vertical: 30 deg upper blade (Z > 0), 50 deg lower blade.
        % Torque per span = F_t*r; streamwise force per span T = F_n cos(gamma) sin(theta) - F_t cos(theta)
        % (F_n cos(gamma) = horizontal component of the blade-normal force); NormalMom = F_n x span distance from root.
        [AzimuthCAC,AoACAC,ZCoordCAC,NormalForceCAC,TangentialForceCAC,UrCAC,SpanCAC,RadiusCAC,ElSpanCAC] = ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,rho,36,radius,U0,pitch);
        UpperMaskCAC = ZCoordCAC(:,1) > 0;
        VACAC = ZCoordCAC(:,1) * 0 + deg2rad(30);
        VACAC(~UpperMaskCAC) = deg2rad(50);
        TorqueCAC = (TangentialForceCAC).*RadiusCAC;
        ThrustCAC = -TangentialForceCAC .* cosd(AzimuthCAC) + NormalForceCAC .* cos(VACAC) .* sind(AzimuthCAC);
        NormalMomCAC = NormalForceCAC .* SpanCAC;
        
        
        % Read AC Data and make moments
        
        % 2DAC: regular (element x azimuth) arrays; same torque / thrust / moment definitions as above.
        [CTAC,CPAC,U0AC,AoAAC,NormalForceAC,TangentialForceAC,VRelAC,ZCoordAC,SpanAC,RadiusAC,VAAC,AzimuthAC,ChordAC,UpperMaskAC,ElSpanAC] = ReadACFile(filenameAC,AerofoilDataFileLocation);
        
        TorqueAC = (TangentialForceAC).*RadiusAC;
        ThrustAC = -TangentialForceAC .* cosd(AzimuthAC) + NormalForceAC .* cos(VAAC) .* sind(AzimuthAC);
        NormalMomAC = NormalForceAC .* SpanAC;
        [AzimuthGridAC,ZGridAC] = meshgrid(AzimuthAC,ZCoordAC);
        [~,SpanGridAC] = meshgrid(AzimuthAC,SpanAC);
        
        %Read DMS data
        
        % DMS: shift azimuth origin by -90 deg to the 2DAC/vortex-model convention, re-sort by azimuth and rescale
        % forces (~U^2) and velocities (~U) from the DMS inflow to the 2DAC inflow speed.
        [CTDMS,CPDMS,U0DMS,AoADMSRaw,NormalForceDMSRaw,TangentialForceDMSRaw,VRelDMSRaw,ZCoordDMS,SpanDMS,RadiusDMS,VADMS,AzimuthDMSRaw,ChordDMS,UpperMaskDMS,ElSpanDMS] = ReadDMSFile(filenameDMS);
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
        
        % QBlade element lengths along the blade [m] from mid-point differences of (r, Z), closed by the lower
        % tip (75 m, -42.1 m) and upper tip (75 m, 86.6 m); span = root-to-element-centre distance [m].
        RadDifQB = (diff([75;RadiusQB]) + diff([RadiusQB;75])) /2;
        ZDifQB = (diff([-42.1,ZCoordQB]) + diff([ZCoordQB,86.6])).' /2;
        ElSpanQB = sqrt(RadDifQB.^2 + ZDifQB.^2);
        LowerElSpan = ElSpanQB(~UpperMaskQB);
        UpperElSpan = ElSpanQB(UpperMaskQB);
        SpanQB = ZCoordQB*0;
        SpanQB(~UpperMaskQB) = flip(cumsum(flip(LowerElSpan)))- LowerElSpan(end)/2;        
        SpanQB(UpperMaskQB) = cumsum(UpperElSpan)- UpperElSpan(end)/2;
        
        %clean things up
        clear RadiusRAWQB ChordRAWQB ZRawQB TurbDataQB LowerElSpan UpperElSpan
        
        TorqueQB = RadiusQB .* TangentialForceQB;
        ThrustQB = -TangentialForceQB .* cosd(AzimuthQB.') + NormalForceQB.* sind(AzimuthQB.').* cos(VAQB.');
        NormalMomQB= NormalForceQB .* SpanQB.';
        
        % Calculate Torque
        
        
        % DMS torque / thrust / moment per unit span evaluated on the 2DAC (azimuth, Z) grid.
        TorqueDMSBaseAC = FTorqueDMS(AzimuthGridAC,ZGridAC);
        ThrustDMSBaseAC = FThrustDMS(AzimuthGridAC,ZGridAC);
        NormalMomDMSBaseAC = FNormalMomDMS(AzimuthGridAC,ZGridAC);
        
        % Blade-integrated quantities per blade vs azimuth: sum over elements of (per-span value x element
        % length) -> torque [N m], streamwise thrust [N], normal root-bending moment [N m]. DMS uses the 2DAC
        % element lengths because it was interpolated onto the 2DAC grid.
        TorqueUpperAC =  sum(ElSpanAC(UpperMaskAC) .* TorqueAC(UpperMaskAC,:));
        TorqueUpperDMS =  sum(ElSpanAC(UpperMaskAC) .* TorqueDMSBaseAC(UpperMaskAC,:));
        TorqueUpperQB =  sum(ElSpanQB(UpperMaskQB) .* TorqueQB(UpperMaskQB,:));
        TorqueUpperCAC =  sum(ElSpanCAC(UpperMaskCAC) .* TorqueCAC(UpperMaskCAC,:));

        
        
        TorqueLowerAC =  sum(ElSpanAC(~UpperMaskAC) .* TorqueAC(~UpperMaskAC,:));
        TorqueLowerDMS =  sum(ElSpanAC(~UpperMaskAC) .* TorqueDMSBaseAC(~UpperMaskAC,:));
        TorqueLowerQB =  sum(ElSpanQB(~UpperMaskQB) .* TorqueQB(~UpperMaskQB,:));
        TorqueLowerCAC =  sum(ElSpanCAC(~UpperMaskCAC) .* TorqueCAC(~UpperMaskCAC,:));
        
        ThrustUpperAC =  sum(ElSpanAC(UpperMaskAC) .* ThrustAC(UpperMaskAC,:));
        ThrustUpperDMS =  sum(ElSpanAC(UpperMaskAC) .* ThrustDMSBaseAC(UpperMaskAC,:));
        ThrustUpperQB =  sum(ElSpanQB(UpperMaskQB) .* ThrustQB(UpperMaskQB,:));
        ThrustUpperCAC =  sum(ElSpanCAC(UpperMaskCAC) .* ThrustCAC(UpperMaskCAC,:));
        
        ThrustLowerAC =  sum(ElSpanAC(~UpperMaskAC) .* ThrustAC(~UpperMaskAC,:));
        ThrustLowerDMS =  sum(ElSpanAC(~UpperMaskAC) .* ThrustDMSBaseAC(~UpperMaskAC,:));
        ThrustLowerQB =  sum(ElSpanQB(~UpperMaskQB) .* ThrustQB(~UpperMaskQB,:));
        ThrustLowerCAC =  sum(ElSpanCAC(~UpperMaskCAC) .* ThrustCAC(~UpperMaskCAC,:));
        
        NormalMomUpperAC = sum(ElSpanAC(UpperMaskAC) .* NormalMomAC(UpperMaskAC,:));
        NormalMomUpperDMS = sum(ElSpanAC(UpperMaskAC) .* NormalMomDMSBaseAC(UpperMaskAC,:));
        NormalMomUpperQB =  sum(ElSpanQB(UpperMaskQB) .* NormalMomQB(UpperMaskQB,:));
        NormalMomUpperCAC =  sum(ElSpanCAC(UpperMaskCAC) .* NormalMomCAC(UpperMaskCAC,:));
        
        NormalMomLowerAC = sum(ElSpanAC(~UpperMaskAC) .* NormalMomAC(~UpperMaskAC,:));
        NormalMomLowerDMS = sum(ElSpanAC(~UpperMaskAC) .* NormalMomDMSBaseAC(~UpperMaskAC,:));
        NormalMomLowerQB =  sum(ElSpanQB(~UpperMaskQB) .* NormalMomQB(~UpperMaskQB,:));
        NormalMomLowerCAC =  sum(ElSpanCAC(~UpperMaskCAC) .* NormalMomCAC(~UpperMaskCAC,:));
        
        
        % Plots the blade-integrated torque at upper and lower blade (DMS b, 2DAC r, QBlade k, CACTUS m).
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
        
        
        % Plots the blade-integrated streamwise thrust at upper and lower blade [N].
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
        
        % Plots the blade-integrated normal (flapwise) root bending moment at upper and lower blade [N m].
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
        % Azimuth x height maps of the tangential force per unit span [N/m]; symmetric colour limits from DMS
        % and 2DAC. Height axis from the lower tip (-50/tan(50) m) to the upper tip (100*cos(30) m).
        cmin = min([TangentialForceDMS(:);TangentialForceAC(:)]);%;TangentialForceQB(:);TangentialForceCAC(:)]);
        cmax = max([TangentialForceDMS(:);TangentialForceAC(:)]);%;TangentialForceQB(:);TangentialForceCAC(:)]);
        cmin = -max([cmax,abs(cmin)]);
        cmax = max([cmax,abs(cmin)]);
        TangentialFig = figure('position',[200,200,1200,300],'renderer','OpenGL');
        colormap(c)
        subplot(1,4,1)
        surf(AzimuthDMS,ZCoordDMS,TangentialForceDMS,'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)])
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('DMS')
        view(2)
        
        subplot(1,4,2)
        surf(AzimuthAC,ZCoordAC,TangentialForceAC,'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)])
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('2DAC')
        view(2)
        subplot(1,4,3)
        surf(AzimuthQB,ZCoordQB,TangentialForceQB,'edgealpha',0.1)
        xlim([0,360])
        xticks([0:90:360])
        ylim([-50/tand(50),100*cosd(30)])
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('QBlade')
        view(2)
        
        subplot(1,4,4)
        surf(AzimuthCAC,ZCoordCAC,TangentialForceCAC,'edgealpha',0.1)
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
        ylabel(cbar,'tangential force [N/m]')
        set(cbar,'Position',colorbarpos);
        
        
        
        
        % Same maps for the normal force per unit span [N/m].
        cmin = min([NormalForceDMS(:);NormalForceAC(:)]);%;NormalForceQB(:);NormalForceCAC(:)]);
        cmax = max([NormalForceDMS(:);NormalForceAC(:)]);%;NormalForceQB(:);NormalForceCAC(:)]);
        cmin = -max([cmax,abs(cmin)]);
        cmax = max([cmax,abs(cmin)]);

        
        NormalFig = figure('position',[200,200,1200,300],'renderer','OpenGL');
        colormap(c)
        subplot(1,4,1)
        surf(AzimuthDMS,ZCoordDMS,NormalForceDMS,'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)])
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('DMS')
        view(2)
        
        subplot(1,4,2)
        surf(AzimuthAC,ZCoordAC,NormalForceAC,'edgealpha',0.1)
        xlim([0,360])
        ylim([-50/tand(50),100*cosd(30)])
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('2DAC')
        view(2)
        subplot(1,4,3)
        surf(AzimuthQB,ZCoordQB,NormalForceQB,'edgealpha',0.1)
        xlim([0,360])
        xticks([0:90:360])
        ylim([-50/tand(50),100*cosd(30)])
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('QBlade')
        view(2)
        
        subplot(1,4,4)
        surf(AzimuthCAC,ZCoordCAC,NormalForceCAC,'edgealpha',0.1)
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
        ylabel(cbar,'normal force [N/m]')
        set(cbar,'Position',colorbarpos);
        
        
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
