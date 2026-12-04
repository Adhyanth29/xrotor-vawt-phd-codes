% PlotForceDistribution.m - earliest per-case comparison of X-Rotor load distributions between DMS, 2DAC,
% QBlade and CACTUS at lambda = 5, beta = 0 (script; exploratory precursor of the WES 2024 load comparison:
% A. Giri Ajay et al., Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024). Not a published figure.
% Plots the rotor torque vs azimuth (integrated over height) and azimuth x height maps of torque, streamwise
% thrust, tangential force, normal force, angle of attack and relative velocity per unit span for each model.
% Inputs (relative paths): 2D_AC_qblade_polars/*.xls, DMS/<pitch>/TSR<tsr>.xlsx,
% QBlade_Results/XRotor_U12_tsr<tsr>_pitch<pitch>.txt, CACTUS_good_results/*_ElementData, AerofoilData/.
% Readers: ReadACFile.m, ReadDMSFile.m, ReadQBladeFileAverage.m, ReadCACTUSFile.m.
% NOTE: this is an older stage of the post-processing and several conventions differ from
% benchmark_data_storage.m (kept as is):
%  - Area = 300*150 m^2 instead of the X-Rotor frontal area 12 870 m^2 (affects CPAC2 and QBlade C_P/C_T only);
%  - ReadCACTUSFile is called with 6 inputs (no geometry/RevData file); the current reader takes 9 inputs;
%  - thrust projections use +F_t cos(theta) and, for QBlade/CACTUS, no cone-angle factor; QBlade uses a
%    constant radius of 75 m and Z as span coordinate;
%  - the SaveFigures block refers to figure handles / names (TorqueFig, TorqueDistFig, ...) that are not
%    defined in this script, so it only works with SaveFigures = 0.
%Rotor Radius
radius = 75;  % rotor (blade-tip) radius R [m]
%Rotor Area
Area = 300*150;  % reference area [m^2] used in this older script; the X-Rotor frontal area is 12 870 m^2
%Air density
rho = 1.225;  % air density [kg/m^3]
SaveFigures = 0;  % 1 = save figures (see NOTE in the header)
%color map for plotting
% c = [239 138 98
%     247 247 247
%     103 169 207]/256;

% 11-colour diverging colormap (red-white-blue, ColorBrewer RdBu) for the maps below.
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

% Single case lambda = 5, beta = 0.
for tsr = 5
    for pitch = 0
        %Initialise figure names to saze
        TangentialFigureName = sprintf('TangentialPlot_tsr%g_pitch%g.png',tsr,pitch);
        NormalFigureName = sprintf('NormalPlot_tsr%g_pitch%g.png',tsr,pitch);
        AoAFigureName = sprintf('AoAPlot_tsr%g_pitch%g.png',tsr,pitch);
        
        % Generate file addresses to read
        filenameAC = sprintf('2D_AC_qblade_polars/case_XRotor_Uinf_12_tsr_%g._pitch_%g.xls',tsr*10,pitch);
        filenameDMS = sprintf('DMS/%g/TSR%g.xlsx',pitch,tsr);
        filenameQBlade = sprintf('QBlade_Results/XRotor_U12_tsr%g_pitch%g.txt',tsr,pitch);
        filenameCACTUS = sprintf('CACTUS_good_results/xrotor_U12_TSR%g_pitch_%g_ElementData',tsr*10,pitch);
        
        AerofoilDataFileLocation = 'AerofoilData/';  %Aerofoil Data folder Location
        
        
        
        % Read AC Data and make moments
        
        % 2DAC: [element x azimuth] arrays (forces per unit span [N/m], Z [m], cone angle VAAC [rad]).
        [CTAC,CPAC,U0AC,AoAAC,NormalForceAC,TangentialForceAC,VRelAC,ZCoordAC,SpanAC,RadiusAC,VAAC,AzimuthAC,ChordAC,UpperMaskAC] = ReadACFile(filenameAC, AerofoilDataFileLocation);
        
        % Torque per span = F_t*r [N m/m]; streamwise force per span with the blade-normal force projected to the
        % horizontal plane by cos(cone angle); root-bending contribution = F_n x span.
        TorqueAC = (TangentialForceAC).*RadiusAC;
        ThrustAC = TangentialForceAC .* cosd(AzimuthAC) + NormalForceAC .* cos(VAAC) .* sind(AzimuthAC);
        NormalMomAC = NormalForceAC .* SpanAC;
        [AzimuthGridAC,ZGridAC] = meshgrid(AzimuthAC,ZCoordAC);
        [~,SpanGridAC] = meshgrid(AzimuthAC,SpanAC);
        % 2DAC power coefficient check: C_P = lambda * Q / (0.5 rho U^2 A R) with Q = 2 x mean torque of one upper+lower
        % blade pair (two pairs). NOTE: torque per unit span is integrated over the height Z (dZ = ds*cos(cone)),
        % not along the blade span, and A = 300*150 m^2 here.
        CPAC2 = tsr * mean(trapz(ZCoordAC,TorqueAC)) * 2 / (0.5*rho*U0AC^2*Area*radius);
        %Read DMS data
        
        % DMS: shift azimuth origin by -90 deg to the 2DAC convention, re-sort, and rescale forces (~U^2) and
        % velocities (~U) to the 2DAC inflow speed.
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
        ThrustDMS = TangentialForceDMS .* cosd(AzimuthDMS) + NormalForceDMS .* cos(VADMS) .* sind(AzimuthDMS);
        NormalMomDMS = SpanDMS .* NormalForceDMS;
        %Generate interpolation function for torque
        % Scattered interpolants in (azimuth, Z) to evaluate the non-uniformly discretised DMS data on the 2DAC grid.
        FTorqueDMS = scatteredInterpolant(AzimuthDMS(:),ZCoordDMS(:),TorqueDMS(:));
        FThrustDMS = scatteredInterpolant(AzimuthDMS(:),ZCoordDMS(:),ThrustDMS(:));
        FNormalMomDMS = scatteredInterpolant(AzimuthDMS(:),ZCoordDMS(:),NormalMomDMS(:));
        
        
        %Read QBlade data
        % QBlade: last-revolution averages, then rescaled to the 2DAC inflow speed (P ~ U^3, T and forces ~ U^2).
        [AzimuthQB,PQB,TQB,CPQB,CTQB,CLQB,CDQB,AoAQB,ZCoordQB,NormalForceQB,TangentialForceQB,VRelQB,U0QB,a] = ReadQBladeFileAverage(filenameQBlade,rho,Area,1);
        TQB = TQB * (U0AC/U0QB)^2;
        PQB = PQB * (U0AC/U0QB)^3;
        VRelQB = VRelQB * (U0AC/U0QB);
        NormalForceQB = NormalForceQB * (U0AC/U0QB)^2;
        TangentialForceQB = TangentialForceQB * (U0AC/U0QB)^2;
        % Simplified QBlade geometry: constant torque arm R = 75 m and span coordinate = Z (no geometry file used).
        RadiusQB = 75;
        SpanQB = ZCoordQB;
        
        %clean things up
        clear RadiusRAWQB ChordRAWQB ZRawQB TurbDataQB
        
        TorqueQB = RadiusQB .* TangentialForceQB;
        ThrustQB = TangentialForceQB .* cosd(AzimuthQB.') + NormalForceQB.* sind(AzimuthQB.');
        NormalMomQB= NormalForceQB .* SpanQB.';
        
        % DMS torque per span on the 2DAC (azimuth, Z) grid.
        [AzimuthMeshAC,ZMeshAC] = meshgrid(AzimuthAC,ZCoordAC);
        TorqueDMS_ACBase = FTorqueDMS(AzimuthMeshAC,ZMeshAC);
        
        % Read CACTUS Data and make moments
        % CACTUS (old 6-input reader call), U0AC used as reference speed.
        [AzimuthCAC,AoACAC,ZCoordCAC,NormalForceCAC,TangentialForceCAC,VRelCAC,SpanCAC,RadiusCAC] = ReadCACTUSFile(filenameCACTUS,rho,36,radius,U0AC,pitch);
        TorqueCAC = (TangentialForceCAC).*RadiusCAC;
        ThrustCAC = TangentialForceCAC .* cosd(AzimuthCAC) + NormalForceCAC .* sind(AzimuthCAC);
        NormalMomCAC = NormalForceCAC .* SpanCAC;
        
        
        % Torque of one upper+lower blade pair vs azimuth [N m] (trapz over the height Z) for each model, with the
        % revolution means as dashed lines.
        figure()
        hold on
        plot(AzimuthAC,trapz(ZCoordAC,TorqueDMS_ACBase),'displayname','DMS','color','b')
        plot(AzimuthAC,trapz(ZCoordAC,TorqueAC),'displayname','2DAC','color','r')
        plot(AzimuthQB,trapz(ZCoordQB,TorqueQB),'displayname','QBlade','color','k')
        plot(AzimuthCAC,trapz(ZCoordCAC(:,1),TorqueCAC),'displayname','CACTUS','color','m')
        
        
        yline(mean(trapz(ZCoordAC,TorqueDMS_ACBase)),'--b');
        yline(mean(trapz(ZCoordAC,TorqueAC)),'--r');
        yline(mean(trapz(ZCoordQB,TorqueQB)),'--k');
        yline(mean(trapz(ZCoordCAC(:,1),TorqueCAC)),'--m');
        xlabel('azimuth [deg]')
        ylabel('torque [Nm]')
        xlim([0,360])
        xticks([0:90:360])
        grid on
        
        
        
        % Azimuth x height maps of torque per unit span [N m/m]; colour limits from 2DAC.
        % NOTE: the handle TangentialFig is reused here and overwritten by the tangential-force figure further down.
        cmin = min([TorqueAC(:)]);%;TangentialForceQB(:);TangentialForceCAC(:)]);
        cmax = max([TorqueAC(:)]);%;TangentialForceQB(:);TangentialForceCAC(:)]);
        TangentialFig = figure('position',[200,200,1200,300],'renderer','OpenGL');
        colormap(c)
        subplot(1,4,1)
        surf(AzimuthDMS,ZCoordDMS,TorqueDMS,'edgealpha',0.1)
        xlim([0,360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('DMS')
        view(2)
        
        subplot(1,4,2)
        surf(AzimuthAC,ZCoordAC,TorqueAC,'edgealpha',0.1)
        xlim([0,360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('2DAC')
        view(2)
        subplot(1,4,3)
        surf(AzimuthQB,ZCoordQB,TorqueQB,'edgealpha',0.1)
        xlim([0,360])
        xticks([0:90:360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('QBlade')
        view(2)
        
        subplot(1,4,4)
        surf(AzimuthCAC,ZCoordCAC,TorqueCAC,'edgealpha',0.1)
        xlim([0,360])
        xticks([0:90:360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('CACTUS')
        view(2)
        
        cbar = colorbar('eastoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        %colorbarpos(3)=colorbarpos(3)*3.75;
        colorbarpos(1) = 0.93;
        %colorbarpos(4)=colorbarpos(4)*0.3;
        ylabel(cbar,'torque [Nm/m]')
        set(cbar,'Position',colorbarpos);
        
        
        
        %%%%%%%%%%%%%%%%%%%
        % Azimuth x height maps of the streamwise (thrust) force per unit span [N/m]; colour limits from 2DAC.
        cmin = min([ThrustAC(:)]);%;TangentialForceQB(:);TangentialForceCAC(:)]);
        cmax = max([ThrustAC(:)]);%;TangentialForceQB(:);TangentialForceCAC(:)]);
        ThrustDistFig = figure('position',[200,200,1200,300],'renderer','OpenGL');
        colormap(c)
        subplot(1,4,1)
        surf(AzimuthDMS,ZCoordDMS,ThrustDMS,'edgealpha',0.1)
        xlim([0,360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('DMS')
        view(2)
        
        subplot(1,4,2)
        surf(AzimuthAC,ZCoordAC,ThrustAC,'edgealpha',0.1)
        xlim([0,360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('2DAC')
        view(2)
        subplot(1,4,3)
        surf(AzimuthQB,ZCoordQB,ThrustQB,'edgealpha',0.1)
        xlim([0,360])
        xticks([0:90:360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('QBlade')
        view(2)
        cbar = colorbar('eastoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        %colorbarpos(3)=colorbarpos(3)*3.75;
        colorbarpos(1) = 0.93;
        %colorbarpos(4)=colorbarpos(4)*0.3;
        ylabel(cbar,'Thrust [N/m]')
        set(cbar,'Position',colorbarpos);
        
        subplot(1,4,4)
        surf(AzimuthCAC,ZCoordCAC,ThrustCAC,'edgealpha',0.1)
        xlim([0,360])
        xticks([0:90:360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('CACTUS')
        view(2)
        
        %%%%%%%%%%%%%%%%%
        
        
        
        % Azimuth x height maps of the tangential force per unit span [N/m].
        cmin = min([TangentialForceAC(:)]);%;TangentialForceQB(:);TangentialForceCAC(:)]);
        cmax = max([TangentialForceAC(:)]);%;TangentialForceQB(:);TangentialForceCAC(:)]);
        TangentialFig = figure('position',[200,200,1200,300],'renderer','OpenGL');
        colormap(c)
        subplot(1,4,1)
        surf(AzimuthDMS,ZCoordDMS,TangentialForceDMS,'edgealpha',0.1)
        xlim([0,360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('DMS')
        view(2)
        
        subplot(1,4,2)
        surf(AzimuthAC,ZCoordAC,TangentialForceAC,'edgealpha',0.1)
        xlim([0,360])
        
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
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('QBlade')
        view(2)
        cbar = colorbar('eastoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        colorbarpos(1) = 0.93;
        ylabel(cbar,'tangential force [N/m]')
        set(cbar,'Position',colorbarpos);
        
        
        subplot(1,4,4)
        surf(AzimuthCAC,ZCoordCAC,TangentialForceCAC,'edgealpha',0.1)
        xlim([0,360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('CACTUS')
        view(2)
        
        
        
        
        % Azimuth x height maps of the normal force per unit span [N/m].
        cmin = min([NormalForceAC(:)]);%;NormalForceQB(:);NormalForceCAC(:)]);
        cmax = max([NormalForceAC(:)]);%;NormalForceQB(:);NormalForceCAC(:)]);
        NormalFig = figure('position',[200,200,1200,300],'renderer','OpenGL');
        colormap(c)
        subplot(1,4,1)
        surf(AzimuthDMS,ZCoordDMS,NormalForceDMS,'edgealpha',0.1)
        xlim([0,360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('DMS')
        view(2)
        
        subplot(1,4,2)
        surf(AzimuthAC,ZCoordAC,NormalForceAC,'edgealpha',0.1)
        xlim([0,360])
        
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
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('QBlade')
        view(2)
        cbar = colorbar('eastoutside');
        cbar.AxisLocation = 'out';
        colorbarpos=cbar.Position;
        %colorbarpos(3)=colorbarpos(3)*3.75;
        colorbarpos(1) = 0.93;
        %colorbarpos(4)=colorbarpos(4)*0.3;
        ylabel(cbar,'normal force [N/m]')
        set(cbar,'Position',colorbarpos);
        subplot(1,4,4)
        surf(AzimuthCAC,ZCoordCAC,NormalForceCAC,'edgealpha',0.1)
        xlim([0,360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('CACTUS')
        view(2)
        
        
        
        
        
        
        
        % Azimuth x height maps of the angle of attack [deg], symmetric colour limits from 2DAC.
        cmin = min([AoAAC(:)]);%;AoAQB(:);AoACAC(:)]);
        cmax = max([AoAAC(:)]);%;AoAQB(:);AoACAC(:)]);
        cmin = -max([cmax,abs(cmin)]);
        cmax = max([cmax,abs(cmin)]);
        
        
        
        AoAFig = figure('position',[200,200,1200,300],'renderer','OpenGL');
        colormap(c)
        
        
        subplot(1,4,1)
        surf(AzimuthDMS,ZCoordDMS,AoADMS,'edgealpha',0.1)
        xlim([0,360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('DMS')
        view(2)
        
        subplot(1,4,2)
        surf(AzimuthAC,ZCoordAC,AoAAC,'edgealpha',0.1)
        xlim([0,360])
        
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
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('QBlade')
        view(2)
        
        subplot(1,4,4)
        surf(AzimuthCAC,ZCoordCAC,AoACAC,'edgealpha',0.1)
        xlim([0,360])
        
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
        
        % Azimuth x height maps of the relative velocity at the blade element [m/s].
        VRelFig = figure('position',[200,200,1200,300],'renderer','OpenGL');
        
        cmin = min([VRelAC(:)]);%;AoAQB(:);AoACAC(:)]);
        cmax = max([VRelAC(:)]);%;AoAQB(:);AoACAC(:)]);
        colormap(c)
        
        
        subplot(1,4,1)
        surf(AzimuthDMS,ZCoordDMS,VRelDMS,'edgealpha',0.1)
        xlim([0,360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('DMS')
        view(2)
        
        subplot(1,4,2)
        surf(AzimuthAC,ZCoordAC,VRelAC,'edgealpha',0.1)
        xlim([0,360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        xticks([0:90:360])
        caxis([cmin,cmax])
        title('2DAC')
        view(2)
        subplot(1,4,3)
        surf(AzimuthQB,ZCoordQB,VRelQB,'edgealpha',0.1)
        xlim([0,360])
        xticks([0:90:360])
        
        xlabel('azimuth [deg]')
        ylabel('z [m]')
        caxis([cmin,cmax])
        title('QBlade')
        view(2)
        
        subplot(1,4,4)
        surf(AzimuthCAC,ZCoordCAC,VRelCAC,'edgealpha',0.1)
        xlim([0,360])
        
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
        ylabel(cbar,'relative velocity [m/s]')
        set(cbar,'Position',colorbarpos);
        
        
        % Optional export (see NOTE in the header: several handles/names used here are undefined).
        if SaveFigures
            saveas(TorqueFig,TorqueFigureName);
            saveas(TorqueDistFig,TorqueDistFigureName);
            saveas(ThrustDistFig,ThrustDistFigureName);
            saveas(NormalMomFig,NormalMomFigureName);
            saveas(TangentialFig,TangentialFigureName);
            saveas(NormalFig,NormalFigureName);
            saveas(AoAFig,AoAFigureName);
            saveas(VRelFig,VRelFigureName);
            
        end
        
        
        
    end
end
