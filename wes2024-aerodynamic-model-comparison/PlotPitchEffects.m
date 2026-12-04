% PlotPitchEffects.m - effect of the upper-blade pitch offset on the (unpitched) LOWER-blade loads of the
% X-Rotor, from the vortex models CACTUS and QBlade at lambda = 5 (script, exploratory; not a published figure).
% Computes blade-integrated torque, thrust and normal (root-bending) moment per blade for beta = -20..20 deg and
% plots the lower-blade torque for beta = -15, 0, +15 deg and its difference from beta = 0. Precursor of the
% lower-blade comparison in WES 2024 Fig. 12 (Sect. 3.2.2; see also Sect. 3.3, vertical induction): A. Giri Ajay et al., Wind
% Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024.
% Inputs (relative paths, older folder names): QBlade/XRotor_U12_tsr<tsr>_pitch<-pitch>.txt,
% QBlade/XRotorDefinition.bld, CACTUS/xrotor_U12_TSR<10*tsr>_pitch_<pitch>_ElementData, CACTUS/XRot_Pitch15.geom.
% NOTE: ReadCACTUSFile is called with 7 inputs (old signature); the version in this folder takes 9 inputs,
% so the call must be adapted to run with the current reader. No files are saved.
% Results are stored in cell arrays indexed by the pitch index i (pitchlist(i)); i = 2 -> -15 deg, 5 -> 0 deg,
% 8 -> +15 deg.
radius = 75;  % rotor (blade-tip) radius R [m]
Area = 12870;  % X-Rotor frontal area A_R [m^2]
U0 = 12;  % freestream velocity U_inf [m/s]
rho = 1.225;  % air density [kg/m^3]
SaveFigures = 0;  % flag, not used in this script
pitchlist = [-20:5:20];  % upper-blade pitch offsets beta [deg]

%%
% Single tip-speed ratio lambda = 5; loop over pitch index i.
for tsr = 5
    for i = 1:length(pitchlist)
        pitch = pitchlist(i);
        %Initialise figure names to saze
        % Figure names (not used: nothing is saved in this script).
        CompFigureName = sprintf('CompPlot_tsr%g_pitch%g.png',tsr,pitch);
        TorqueFigureName = sprintf('TorquePlot_tsr%g_pitch%g.png',tsr,pitch);
        ThrustFigureName = sprintf('ThrustPlot_tsr%g_pitch%g.png',tsr,pitch);
        NormalMomFigureName = sprintf('NormalMomPlot_tsr%g_pitch%g.png',tsr,pitch);
        
        % Generate file addresses to read
%         filenameAC = sprintf('2D_AC/case_XRotor_Uinf_12_tsr_%g._pitch_%g.xls',tsr*10,pitch);
%         filenameDMS = sprintf('DMS/%g/TSR%g.xlsx',pitch,tsr);
        filenameQBlade = sprintf('QBlade/XRotor_U12_tsr%g_pitch%i.txt',tsr,-pitch);
        filenameCACTUS = sprintf('CACTUS/xrotor_U12_TSR%g_pitch_%g_ElementData',tsr*10,pitch);
        
        filenameTurbDefQB = 'QBlade/XRotorDefinition.bld';
        filenameTurbDefCACTUS = 'CACTUS/XRot_Pitch15.geom';
        AerofoilDataFileLocation = 'AerofoilData/QBladePolars/';  %Aerofoil Data folder Location
        
%        Read CACTUS Data and make moments
        % CACTUS element arrays of blade 1 [element x azimuth]; forces per unit span [N/m] in the zero-pitch blade frame.
        % Cone angle gamma from the vertical: 30 deg (upper, Z > 0) and 50 deg (lower).
        [AzimuthCAC{i},AoACAC,ZCoordCAC,NormalForceCAC,TangentialForceCAC,UrCAC,SpanCAC,RadiusCAC,ElSpanCAC] = ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,rho,36,radius,U0,pitch);
        UpperMaskCAC = ZCoordCAC(:,1) > 0;
        VACAC = ZCoordCAC(:,1) * 0 + deg2rad(30);
        VACAC(~UpperMaskCAC) = deg2rad(50);
        % Torque per span = F_t*r; streamwise force per span T = F_n cos(gamma) sin(theta) - F_t cos(theta);
        % normal force x span distance from root = flapwise root-bending-moment contribution.
        TorqueCAC = (TangentialForceCAC).*RadiusCAC;
        ThrustCAC = -TangentialForceCAC .* cosd(AzimuthCAC{i}) + NormalForceCAC .* cos(VACAC) .* sind(AzimuthCAC{i});
        NormalMomCAC = NormalForceCAC .* SpanCAC;
        
        
        
        % QBlade: last-revolution averages; geometry interpolated from the .bld file.
        [AzimuthQB{i},PQB,TQB,CPQB,CTQB,CLQB,CDQB,AoAQB,ZCoordQB,NormalForceQB,TangentialForceQB,VRelQB,U0QB,a] = ReadQBladeFileAverage(filenameQBlade,rho,Area,1);
        
        TurbDataQB = readmatrix(filenameTurbDefQB,'FileType','text');
        ZRawQB = TurbDataQB(:,1);
        ChordRawQB = TurbDataQB(:,2);
        RadiusRawQB = TurbDataQB(:,3);
        ChordQB = interp1(ZRawQB,ChordRawQB,ZCoordQB).';
        RadiusQB = interp1(ZRawQB,RadiusRawQB,ZCoordQB).';
        UpperMaskQB = ZCoordQB > 0;
        VAQB = (50/180 * pi) * (~UpperMaskQB) + (30/180 * pi) * (UpperMaskQB);
        % QBlade's normal force is divided by cos(gamma), as in benchmark_data_storage.m, to obtain the force normal to
        % the coned blade (this presumes that the QBlade output is the horizontal component of the normal force).
        NormalForceQB = NormalForceQB./cos(VAQB.');
        
        % Element lengths along the blade [m] from mid-point differences of (r, Z), closed by the lower tip
        % (75 m, -42.1 m) and upper tip (75 m, 86.6 m); span = root-to-element-centre distance [m].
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
        ThrustQB = -TangentialForceQB .* cosd(AzimuthQB{i}.') + NormalForceQB.* sind(AzimuthQB{i}.').* cos(VAQB.');
        NormalMomQB= NormalForceQB .* SpanQB.';
        
        % Blade-integrated quantities of one upper / lower blade vs azimuth: sum over elements of
        % (per-span quantity x element length) -> torque [N m], thrust [N], root bending moment [N m].
        TorqueUpperQB{i} =  sum(ElSpanQB(UpperMaskQB) .* TorqueQB(UpperMaskQB,:));
        TorqueUpperCAC{i} =  sum(ElSpanCAC(UpperMaskCAC) .* TorqueCAC(UpperMaskCAC,:));
        
        TorqueLowerQB{i} =  sum(ElSpanQB(~UpperMaskQB) .* TorqueQB(~UpperMaskQB,:));
        TorqueLowerCAC{i} =  sum(ElSpanCAC(~UpperMaskCAC) .* TorqueCAC(~UpperMaskCAC,:));

        
        
        ThrustUpperQB{i} =  sum(ElSpanQB(UpperMaskQB) .* ThrustQB(UpperMaskQB,:));
        ThrustUpperCAC{i} =  sum(ElSpanCAC(UpperMaskCAC) .* ThrustCAC(UpperMaskCAC,:));
        
        ThrustLowerQB{i} =  sum(ElSpanQB(~UpperMaskQB) .* ThrustQB(~UpperMaskQB,:));
        ThrustLowerCAC{i} =  sum(ElSpanCAC(~UpperMaskCAC) .* ThrustCAC(~UpperMaskCAC,:));
        
        NormalMomUpperQB{i} =  sum(ElSpanQB(UpperMaskQB) .* NormalMomQB(UpperMaskQB,:));
        NormalMomUpperCAC{i} =  sum(ElSpanCAC(UpperMaskCAC) .* NormalMomCAC(UpperMaskCAC,:));
        
        NormalMomLowerQB{i} =  sum(ElSpanQB(~UpperMaskQB) .* NormalMomQB(~UpperMaskQB,:));
        NormalMomLowerCAC{i} =  sum(ElSpanCAC(~UpperMaskCAC) .* NormalMomCAC(~UpperMaskCAC,:));
        
    end
end

%%
% Lower-blade torque vs azimuth for beta = 0, -15, +15 deg: CACTUS (left) and QBlade (right).
figure('position',[200,200,900,300],'renderer','OpenGL');
subplot(1,2,1)
title('lower blade (CACTUS)')
hold on 

plot(AzimuthCAC{5}(1,:),TorqueLowerCAC{5},'color',[0.6 0.6 0.6],'linewidth',1,'displayname',sprintf('pitch = %g',pitchlist(5)))
plot(AzimuthCAC{2}(1,:),TorqueLowerCAC{2},'color',[1 0 1],'linewidth',1,'linestyle','--','displayname',sprintf('pitch = %g',pitchlist(2)))
plot(AzimuthCAC{8}(1,:),TorqueLowerCAC{8},'color',[1 0 1],'linewidth',1,'linestyle','-.','displayname',sprintf('pitch = %g',pitchlist(8)))

xlim([0,360])
xticks([0:60:360])
grid on 
box on 
xlabel('azimuth [deg]')
ylabel('torque [Nm]')
legend('location','northeast')
subplot(1,2,2)
title('lower blade (QBlade)')
hold on 

plot(AzimuthQB{5}(:,1),TorqueLowerQB{5},'color',[0.6 0.6 0.6],'linewidth',1,'displayname',sprintf('pitch = %g',pitchlist(5)))
plot(AzimuthQB{2}(:,1),TorqueLowerQB{2},'color',[0 0 0],'linewidth',1,'linestyle','--','displayname',sprintf('pitch = %g',pitchlist(2)))
plot(AzimuthQB{8}(:,1),TorqueLowerQB{8},'color',[0 0 0],'linewidth',1,'linestyle','-.','displayname',sprintf('pitch = %g',pitchlist(8)))

xlim([0,360])
xticks([0:60:360])
grid on 
box on 
xlabel('azimuth [deg]')
ylabel('torque [Nm]')
legend('location','northeast')

%%

% QBlade lower-blade torque difference relative to beta = 0 [N m] (the first curve is identically zero).
figure()
hold on 
plot(AzimuthQB{5}(:,1),(TorqueLowerQB{5}-TorqueLowerQB{5})/mean(TorqueLowerQB{5}),'color',[0.6 0.6 0.6],'linewidth',1,'displayname',sprintf('pitch = %g',pitchlist(5)))
plot(AzimuthQB{2}(:,1),(TorqueLowerQB{2}-TorqueLowerQB{5}),'color',[0 0 0],'linewidth',1,'linestyle','--','displayname',sprintf('pitch = %g',pitchlist(2)))
plot(AzimuthQB{8}(:,1),(TorqueLowerQB{8}-TorqueLowerQB{5}),'color',[0 0 0],'linewidth',1,'linestyle','-.','displayname',sprintf('pitch = %g',pitchlist(8)))

xlim([0,360])
xticks([0:60:360])
grid on 
box on 
xlabel('azimuth [deg]')
ylabel('torque [Nm]')
legend('location','northeast')

%%

% CACTUS (top) and QBlade (bottom) lower-blade torque for the three pitch cases.
figure()
subplot(2,1,1)
hold on 
plot(AzimuthCAC{5}(1,:),TorqueLowerCAC{5},'color',[0.6 0.6 0.6],'linewidth',1,'displayname',sprintf('pitch = %g',pitchlist(5)))
plot(AzimuthCAC{2}(1,:),TorqueLowerCAC{2},'color','b','linewidth',1,'linestyle','--','displayname',sprintf('pitch = %g',pitchlist(2)))
plot(AzimuthCAC{8}(1,:),TorqueLowerCAC{8},'color','b','linewidth',1,'linestyle','-.','displayname',sprintf('pitch = %g',pitchlist(8)))

ylabel('torque [Nm]')
legend('location','northeast')
subplot(2,1,2)
hold on 
plot(AzimuthQB{5}(:,1),TorqueLowerQB{5},'color',[0.6 0.6 0.6],'linewidth',1,'displayname',sprintf('pitch = %g',pitchlist(5)))
plot(AzimuthQB{2}(:,1),TorqueLowerQB{2},'color','r','linewidth',1,'linestyle','--','displayname',sprintf('pitch = %g',pitchlist(2)))
plot(AzimuthQB{8}(:,1),TorqueLowerQB{8},'color','r','linewidth',1,'linestyle','-.','displayname',sprintf('pitch = %g',pitchlist(8)))

xlim([0,360])
xticks([0:60:360])
xlabel('azimuth [deg]')
grid on 
box on 

%%
% Lower-blade torque change relative to beta = 0 [N m]: CACTUS (blue) and QBlade (red).
figure()
hold on
plot(AzimuthCAC{5}(1,:),TorqueLowerCAC{5}-TorqueLowerCAC{5},'color',[0.6 0.6 0.6],'linewidth',1,'displayname',sprintf('pitch = %g',pitchlist(5)))
plot(AzimuthCAC{2}(1,:),TorqueLowerCAC{2}-TorqueLowerCAC{5},'color','b','linewidth',1,'linestyle','--','displayname',sprintf('pitch = %g',pitchlist(2)))
plot(AzimuthCAC{8}(1,:),TorqueLowerCAC{8}-TorqueLowerCAC{5},'color','b','linewidth',1,'linestyle',':','displayname',sprintf('pitch = %g',pitchlist(8)))

plot(AzimuthQB{5}(:,1),TorqueLowerQB{5}-TorqueLowerQB{5},'color',[0.6 0.6 0.6],'linewidth',1,'displayname',sprintf('pitch = %g',pitchlist(5)))
plot(AzimuthQB{2}(:,1),TorqueLowerQB{2}-TorqueLowerQB{5},'color','r','linewidth',1,'linestyle','--','displayname',sprintf('pitch = %g',pitchlist(2)))
plot(AzimuthQB{8}(:,1),TorqueLowerQB{8}-TorqueLowerQB{5},'color','r','linewidth',1,'linestyle',':','displayname',sprintf('pitch = %g',pitchlist(8)))
xlim([0,360])
xticks([0:60:360])
xlabel('azimuth [deg]')
grid on 
box on 