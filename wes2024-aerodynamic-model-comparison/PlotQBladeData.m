% PlotQBladeData.m - QBlade sensitivity check at lambda = 4, beta = -10 deg (script, no function).
% Compares the blade-integrated normal and tangential forces of the upper and lower X-Rotor blades over
% azimuth from: the standard QBlade run (with turbulent vortex viscosity), a QBlade run without turbulent
% vortex viscosity (qblade_ntv), a QBlade run labelled 'second order wake' in StoreQBladeValues.m (qblade_2pe),
% and CACTUS. Relates to the discussion of QBlade's turbulence vortex viscosity and the force spikes in
% Sect. 3.2.2 of WES 2024 (A. Giri Ajay et al., Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024);
% it is not one of the numbered figures of the published paper.
% Requires in the workspace (does not load anything itself): qblade, cactus, the colour variables and
% F_non_dim from plotting_benchmark.m (first two sections), and qblade_ntv / qblade_2pe from
% StoreQBladeValues.m (or data_structures/qblade_ntv.mat, qblade_2pe.mat).
% Normalisation: blade-integrated force [N] / F_non_dim, F_non_dim = 0.5*rho*U_inf^2*A_R with
% U_inf = 12 m/s and A_R = 12 870 m^2 (frontal area of the primary rotor).
% Output: figures/Norm_force_CENER.eps (normal-force figure only; NOTE: the file name is reused from the
% CENER comparison plot in plotting_benchmark.m and would overwrite it). The tangential figure is not saved.
%% Comparing QBlade results with and without turbulence viscosity

% Index into the qblade/cactus struct arrays built by benchmark_data_storage.m:
% i = TSR index (tsr = 3:5, so i = 2 -> lambda = 4), j = pitch index (pitch = -20:5:20, so j = 3 -> beta = -10 deg).
% qblade_ntv(1,1) and qblade_2pe(1,1) are the matching lambda = 4, beta = -10 deg cases.
i = 2;
j = 3;
% Normal blade forces
% Plots the blade integrated normal force at upper and lower blade
NormCENERFig = figure('position',[200,200,900,300],'renderer','Painters');
subplot(1,2,1)
% NormalForceUpper/Lower = blade-integrated normal force of one upper/lower blade vs azimuth [N]
% (sum over elements of F_n per unit span times element length).
plot(qblade(i,j).Azimuth,qblade(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
title('Upper Blade')
hold on
plot(qblade_ntv(1,1).Azimuth,qblade_ntv(1,1).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade_NTV','color', red)
plot(qblade_2pe(1,1).Azimuth,qblade_2pe(1,1).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade_2nd','color', grey)
plot(cactus(i,j).Azimuth(1,:),cactus(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)
%       yline(mean(TorqueUpperDMS),'--b','displayname','mean DMS');
%       yline(mean(TorqueUpperAC),'--r','displayname','mean AC');
%       yline(mean(TorqueUpperQB),'--k','displayname','mean QBlade');
%       yline(mean(TorqueUpperCAC),'--k','displayname','mean QBlade');

legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)

xlabel('Angle of azimuth [deg]')
ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 16)
xlim([0,360])
% ylim([-0.5, 1])
xticks([0:90:360])
grid on

subplot(1,2,2)
plot(qblade(i,j).Azimuth,qblade(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
title('Lower Blade')
hold on

plot(qblade_ntv(1,1).Azimuth,qblade_ntv(1,1).NormalForceLower/F_non_dim,'linewidth',1,'displayname','QBlade_NTV','color',red)
plot(qblade_2pe(1,1).Azimuth,qblade_2pe(1,1).NormalForceLower/F_non_dim,'linewidth',1,'displayname','QBlade_2nd','color', grey)
plot(cactus(i,j).Azimuth(1,:),cactus(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)

%       yline(mean(TorqueUpperDMS),'--b','displayname','mean DMS');
%       yline(mean(TorqueUpperAC),'--r','displayname','mean AC');
%       yline(mean(TorqueUpperQB),'--k','displayname','mean QBlade');
%       yline(mean(TorqueUpperCAC),'--k','displayname','mean QBlade');

legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)

xlabel('Angle of azimuth [deg]')
ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 16)
xlim([0,360])
% ylim([-0.5, 1])
xticks([0:90:360])
grid on

saveas(NormCENERFig, sprintf('figures/Norm_force_CENER.eps'),'epsc');

% Tangential blade forces
% Plots the blade integrated tangential force at upper and lower blade
% Same comparison for the blade-integrated tangential force (positive in the direction of rotation).
TanCENERFig = figure('position',[200,200,900,300],'renderer','Painters');
subplot(1,2,1)
plot(qblade(i,j).Azimuth,qblade(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
title('Upper Blade')
hold on
plot(qblade_ntv(1,1).Azimuth,qblade_ntv(1,1).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade_NTV','color', red)
plot(qblade_2pe(1,1).Azimuth,qblade_2pe(1,1).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade_2nd','color', grey)
plot(cactus(i,j).Azimuth(1,:),cactus(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)



%       yline(mean(TorqueUpperDMS),'--b','displayname','mean DMS');
%       yline(mean(TorqueUpperAC),'--r','displayname','mean AC');
%       yline(mean(TorqueUpperQB),'--k','displayname','mean QBlade');
%       yline(mean(TorqueUpperCAC),'--k','displayname','mean QBlade');

legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)

xlabel('Angle of azimuth [deg]')
ylabel('$\frac{F_T}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 16)
xlim([0,360])
% ylim([-0.05, 0.15])
xticks([0:90:360])
grid on

subplot(1,2,2)
plot(qblade(i,j).Azimuth,qblade(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
title('Lower Blade')
hold on
plot(qblade_ntv(1,1).Azimuth,qblade_ntv(1,1).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','QBlade_NTV','color', red)
plot(qblade_2pe(1,1).Azimuth,qblade_2pe(1,1).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','QBlade_2nd','color', grey)
plot(cactus(i,j).Azimuth(1,:),cactus(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)

%       yline(mean(TorqueUpperDMS),'--b','displayname','mean DMS');
%       yline(mean(TorqueUpperAC),'--r','displayname','mean AC');
%       yline(mean(TorqueUpperQB),'--k','displayname','mean QBlade');
%       yline(mean(TorqueUpperCAC),'--k','displayname','mean QBlade');

legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)

xlabel('Angle of azimuth [deg]')
ylabel('$\frac{F_T}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 16)
xlim([0,360])
% ylim([-0.05, 0.15])
xticks([0:90:360])
grid on
