% plots_for_final_publication_production.m - produces the published figures of WES 2024:
% A. Giri Ajay et al., 'Aerodynamic model comparison for an X-shaped vertical-axis wind turbine',
% Wind Energ. Sci. 9, 453-470 (2024), doi:10.5194/wes-9-453-2024.
% Figure map (output file in figures_publication/ -> paper figure):
%   CP_Plot_TSR.eps -> Fig. 6 (C_P vs pitch at lambda = 3, 4, 5)
%   CT_Plot_TSR.eps -> Fig. 7 (C_T vs pitch at lambda = 3, 4, 5)
%   Norm_force_CENER.eps / Tan_force_CENER.eps -> Figs. 8 / 9 (normal / tangential force, lambda = 5, beta = 0, all models)
%   Norm_Plot_TSR4.eps / Tang_Plot_TSR4.eps -> Figs. 10 / 11 (normal / tangential force, lambda = 4, beta = -10/0/+10)
%   Normal_Pitch_Diff_LB_TSR4.eps -> Fig. 12 (lower-blade normal-force change with upper-blade pitch)
%   Vertical_induction_TSR4.eps -> Fig. 13 (CACTUS U_z/U_inf at mid-span)
%   Vertical_Ind_Contour_TSR4.png -> Fig. 14 (CACTUS U_z/U_inf over azimuth and span). The published Fig. 14 is the
%   version in the final publication/production folder (author-confirmed). NOTE: this file is written twice with the
%   same name: first by the subplot layout, then by the tiled layout in the last section, which overwrites it - so the
%   tiled layout is the version left on disk when the whole script is run.
% This script does NOT load or define anything: run the first two sections of plotting_benchmark.m first
% (constants, colours, F_non_dim, F_non_dim_CENER, pitch, tsr and the loaded structs ac, dms, qblade, cactus,
% cener_snappy, pflow). Requires brewermap.m (MATLAB File Exchange) and an existing figures_publication/ folder.
% Normalisation of blade forces: blade-integrated force of one blade [N] / (0.5*rho*U_inf^2*A_R),
% U_inf = 12 m/s (12.5 m/s for URANS/PowerFLOW), A_R = 12 870 m^2 (WES 2024 Eqs. 1-2 use the same A_R).
%% Plots - rotor performance coefficients - new plots for final publication production
% i = 1:3 -- refers to TSR 3:1:5
% j = 1:9 -- refers to Pitch -20:5:20
% i, j are overwritten by the loops below; values here only document the default case (lambda = 4, beta = 0).
i = 2;
j = 5;
% WES 2024 Fig. 6: rotor power coefficient C_P = P/(0.5 rho A_R U^3) vs pitch, one tile per lambda.
CP = figure('position',[200,100,1400,400],'renderer','Painters');
tcl = tiledlayout(1,3,'TileSpacing', 'compact');

for i = 1:3
nexttile(tcl);
    for j = 1:9
        % Gather the 9 pitch cases (j = 1..9 -> beta = -20..20 deg) of each model at TSR index i.
        dms_CP(j) = dms(i,j).CP;
        ac_CP(j) = ac(i,j).CP;
        cactus_CP(j) = cactus(i,j).CP;
        qblade_CP(j) = qblade(i,j).CP;

    end
    plot(pitch,dms_CP,'-o','linewidth',1,'displayname','DMS','color',orange,'linestyle','--')  % dashed orange = DMS (momentum model)
    hold on
    plot(pitch,ac_CP,'-s','linewidth',1.5,'displayname','2DAC','color',orange)  % solid orange = 2DAC (momentum model)
    plot(pitch,qblade_CP,'-diamond','linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')  % dashed blue = QBlade (vortex model)
    plot(pitch,cactus_CP,'-x','linewidth',1.5,'displayname','CACTUS','color',pastel_blue)  % solid blue = CACTUS (vortex model)
    if i == 1
        ylabel('$C_P$ [-]', 'FontSize', 14, 'interpreter', 'latex')
    else
        yticklabels([]);
    end

    % Blade-resolved CFD exist only for lambda = 5, beta = 0 (tile i = 3): URANS (CENER, snappyHexMesh mesh) C_P is the
    % mean of the C_P time series delivered by CENER (cp.dat, normalisation as provided); PowerFLOW C_P is computed in
    % ReadPFLOWFile.m from the blade moments with U_inf = 12.5 m/s and A_R = 12 870 m^2 (NOTE: as stored it lacks the factor Omega, see there).
    if i == 3
        plot(0, mean(cener_snappy.cp.data(:,2)),'v','linewidth',1,'displayname','URANS','color','k');
        plot(0, pflow.cp,'^','linewidth',1,'displayname','PFLOW','color','k');
        legend('position',[0.73,0.225,0.1,0.25],'numcolumns',1, 'FontSize',13)
    end
    %     legend('location',[0.875,0.75,0.1,0.1],'numcolumns',1)
    xlabel('Pitch $\beta$ [deg]', 'FontSize', 14, 'interpreter', 'latex')
    %     ylabel('Power Coefficient C_p [-]')
    %     sat = sprintf('Tip-speed ratio \\lambda = %g',tsr(i));
    title(sprintf('\\lambda = %g',tsr(i)),'FontSize', 14)  
    %legend('location','best')
    yticks([-0.3:0.1:0.6]);
    xlim([-20,20])
    xticks([-20:5:20]);
    ylim([-0.3,0.6]);
    grid on
end
saveas(CP, 'figures_publication/CP_Plot_TSR.eps', 'epsc');


% WES 2024 Fig. 7: rotor thrust coefficient C_T = T/(0.5 rho A_R U^2) vs pitch, one tile per lambda.
CT = figure('position',[200,100,1400,400],'renderer','Painters');
tcl = tiledlayout(1,3,'TileSpacing', 'compact');
for i = 1:3
    nexttile(tcl);
    for j = 1:9
            dms_CT(j) = dms(i,j).CT;
            ac_CT(j) = ac(i,j).CT;
            cactus_CT(j) = cactus(i,j).CT;
            qblade_CT(j) = qblade(i,j).CT;
    end
    plot(pitch,dms_CT,'-o','linewidth',1,'displayname','DMS','color',orange,'linestyle','--')
    hold on
    plot(pitch,ac_CT,'-s','linewidth',1.5,'displayname','2DAC','color',orange)
    plot(pitch,qblade_CT,'-diamond','linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
    plot(pitch,cactus_CT,'-x','linewidth',1.5,'displayname','CACTUS','color',pastel_blue)
    if i == 1
        ylabel('$C_T$ [-]', 'FontSize', 14, 'interpreter', 'latex')
    else
        yticklabels([]);
    end

    if i == 3
        plot(0, cener_snappy.ct,'v','linewidth',1,'displayname','URANS','color','k');
        plot(0, pflow.ct,'^','linewidth',1,'displayname','PFLOW','color','k');
        legend('position',[0.73,0.225,0.1,0.25],'numcolumns',1, 'FontSize',13)
    end
    %     legend('location',[0.875,0.75,0.1,0.1],'numcolumns',1)
    xlabel('Pitch $\beta$ [deg]', 'FontSize', 14, 'interpreter', 'latex')
    %     ylabel('Thrust Coefficient C_T [-]')
    %     sat = sprintf('Tip-speed ratio \\lambda = %g',tsr(i));
    title(sprintf('\\lambda = %g',tsr(i)),'FontSize', 14)    
    %legend('location','best')
    yticks([0.3:0.1:0.9]);
    xlim([-20,20])
    xticks([-20:5:20])
    ylim([0.3,0.9]);
    grid on
end
saveas(CT, 'figures_publication/CT_Plot_TSR.eps', 'epsc');

%% Tangential forces comparison - final plots for publication


% Plots the blade integrated forces at upper and lower blade
% Fixed lambda = 4 (i = 2); the loops below run over j = 3, 5, 7 -> beta = -10, 0, +10 deg.
% Layout 2x3: top row = upper blades, bottom row = lower blades, columns = pitch offsets.
i = 2; 
j = 5;
%ymax = max(abs(dms(i,j).TangentialForceUpper(:)/F_non_dim), abs(ac(i,j).TangentialForceUpper(:)/F_non_dim), abs(qblade(i,j).TangentialForceUpper(:)/F_non_dim), abs(cactus(i,j).TangentialForceUpper(:)/F_non_dim));
% WES 2024 Fig. 11: blade-integrated tangential force F_T of one blade vs azimuth theta, normalised by
% 0.5*rho*U_inf^2*A_R. F_T > 0 drives the rotor. DMS values were interpolated onto the 2DAC (azimuth, Z)
% grid in benchmark_data_storage.m and are therefore plotted against ac(i,j).Azimuth.
TangCompFig = figure('position',[200,200,1200,600],'renderer','Painters');
tcl = tiledlayout(2,3,'TileSpacing', 'tight');
for j = 3:2:7 %The second set is to only compare pitch +-10 cases with 0 pitch
    nexttile(tcl);
    % Upper blade plots
    
    plot(ac(i,j).Azimuth,dms(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
    if j == 3
        title('$\beta = -10^\circ$', 'interpreter','latex', 'fontsize', 12);
    elseif j==5
        title('$\beta = 0^\circ$', 'interpreter','latex', 'fontsize', 12);
    elseif j == 7
        title('$\beta = 10^\circ$', 'interpreter','latex', 'fontsize', 12);
    end
    hold on
    plot(ac(i,j).Azimuth,ac(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
    plot(qblade(i,j).Azimuth,qblade(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
    plot(cactus(i,j).Azimuth(1,:),cactus(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)

    if j == 3
        ylabel('Upper blades', 'interpreter', 'latex', 'fontsize', 12)
    else
        yticklabels([]);
    end
    %xlabel('Azimuth \theta [deg]')
    xlim([0,360])
    xticks([0:90:360])
    ylim([-0.05,0.2]);
    yticks([-0.05:0.05:0.2]);
    xticklabels([]);
    grid on
end

for j = 3:2:7 %The second set is to only compare pitch +-10 cases with 0 pitch
    nexttile(tcl);
    % Lower blade plots
    plot(ac(i,j).Azimuth,dms(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
%     title(sprintf('Lower Blade'));
    hold on
    plot(ac(i,j).Azimuth,ac(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
    plot(qblade(i,j).Azimuth,qblade(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
    plot(cactus(i,j).Azimuth(1,:),cactus(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)

    if j == 3
        ylabel('Lower blades', 'interpreter', 'latex', 'fontsize', 12)

    else
        yticklabels([]);
    end       

    if j == 7
        legend('location','northeast','numcolumns',1)
    end


    xlabel(tcl, 'Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')

    %legend('location','best')
    xlim([0,360])
    xticks([0:90:360])
    ylim([-0.05,0.2]);
    yticks([-0.05:0.05:0.2]);
    grid on
    ylabel(tcl, '$\frac{F_T}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'FontSize', 18, 'interpreter', 'latex');
end

saveas(TangCompFig, 'figures_publication/Tang_Plot_TSR4.eps', 'epsc');
%% Normal forces comparison - final plots for publication
% WES 2024 Fig. 10: blade-integrated normal force F_N of one blade vs azimuth, same layout and normalisation
% as Fig. 11. F_N is the force normal to the (coned) blade, i.e. NOT yet projected onto the horizontal plane with cos(cone angle).
NormCompFig = figure('position',[200,200,1200,600],'renderer','Painters');
tcl = tiledlayout(2,3,'TileSpacing', 'tight');
for j = 3:2:7 %The second set is to only compare pitch +-10 cases with 0 pitch
    nexttile(tcl);
    % Upper blade plots
    
    plot(ac(i,j).Azimuth,dms(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
    if j == 3
        title('$\beta = -10^\circ$', 'interpreter','latex', 'fontsize', 12);
    elseif j==5
        title('$\beta = 0^\circ$', 'interpreter','latex', 'fontsize', 12);
    elseif j == 7
        title('$\beta = 10^\circ$', 'interpreter','latex', 'fontsize', 12);
    end
    hold on
    plot(ac(i,j).Azimuth,ac(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
    plot(qblade(i,j).Azimuth,qblade(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
    plot(cactus(i,j).Azimuth(1,:),cactus(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)

    if j == 3
        ylabel('Upper blades', 'interpreter', 'latex', 'fontsize', 12)
    else
        yticklabels([]);
    end
    %xlabel('Azimuth \theta [deg]')
    xlim([0,360])
    xticks([0:90:360])
    ylim([-1.5,1.5]);
    yticks([-1.5:0.5:1.5]);
    xticklabels([]);
    grid on
end

for j = 3:2:7 %The second set is to only compare pitch +-10 cases with 0 pitch
    nexttile(tcl);
    % Lower blade plots
    plot(ac(i,j).Azimuth,dms(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
%     title(sprintf('Lower Blade'));
    hold on
    plot(ac(i,j).Azimuth,ac(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
    plot(qblade(i,j).Azimuth,qblade(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
    plot(cactus(i,j).Azimuth(1,:),cactus(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)

    if j == 3
        ylabel('Lower blades', 'interpreter', 'latex', 'fontsize', 12)

    else
        yticklabels([]);
    end       

    if j == 7
        legend('location','northeast','numcolumns',1)
    end


    xlabel(tcl, 'Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
    %legend('location','best')
    xlim([0,360])
    xticks([0:90:360])
    ylim([-1.5,1.5]);
    yticks([-1.5:0.5:1.5]);
    grid on
    ylabel(tcl, '$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'FontSize', 18, 'interpreter', 'latex');
end

saveas(NormCompFig, 'figures_publication/Norm_Plot_TSR4.eps', 'epsc');

%% Comparison with CENER and PFlow - final plots for production

% WES 2024 Figs. 8 and 9: lambda = 5, beta = 0 (i = 3, j = 5), all six models. URANS (cener_snappy) and
% PowerFLOW forces are normalised with F_non_dim_CENER = 0.5*rho*12.5^2*A_R because those runs used
% U_inf = 12.5 m/s; the other models use U_inf = 12 m/s. PowerFLOW includes tower and secondary rotors.
i = 3;
j = 5;
% Normal blade forces
% Plots the blade integrated normal force at upper and lower blade
NormCENERFig = figure('position',[200,200,900,300],'renderer','Painters');
subplot(1,2,1)
plot(ac(i,j).Azimuth,dms(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
title('Upper Blade')
hold on
plot(ac(i,j).Azimuth,ac(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
plot(qblade(i,j).Azimuth,qblade(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
plot(cactus(i,j).Azimuth(1,:),cactus(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)
% plot(cener_ansys.Azimuth(1,:), cener_ansys.NormalForceUpper/F_non_dim_CENER,'linewidth',1,'displayname','CENER_Ansys','color',red)
plot(cener_snappy.Azimuth(1,:), cener_snappy.NormalForceUpper/F_non_dim_CENER,'linewidth',1,'displayname','URANS','color', grey, 'linestyle', '--')
plot(pflow.Azimuth, pflow.Fn_upper/F_non_dim_CENER,'linewidth',1,'displayname','PFLOW','color',grey)

%       yline(mean(TorqueUpperDMS),'--b','displayname','mean DMS');
%       yline(mean(TorqueUpperAC),'--r','displayname','mean AC');
%       yline(mean(TorqueUpperQB),'--k','displayname','mean QBlade');
%       yline(mean(TorqueUpperCAC),'--k','displayname','mean QBlade');

legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)

xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 16)
xlim([0,360])
ylim([-0.5, 1])
xticks([0:90:360])
yticks([-0.5:0.5:1]);
grid on

subplot(1,2,2)
plot(ac(i,j).Azimuth,dms(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
title('Lower Blade')
hold on
plot(ac(i,j).Azimuth,ac(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
plot(qblade(i,j).Azimuth,qblade(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
plot(cactus(i,j).Azimuth(1,:),cactus(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)
% plot(cener_ansys.Azimuth(1,:), cener_ansys.NormalForceUpper/F_non_dim_CENER,'linewidth',1,'displayname','CENER_Ansys','color',red)
plot(cener_snappy.Azimuth(1,:), cener_snappy.NormalForceLower/F_non_dim_CENER,'linewidth',1,'displayname','URANS','color',grey, 'linestyle', '--')
plot(pflow.Azimuth, pflow.Fn_lower/F_non_dim_CENER,'linewidth',1,'displayname','PFLOW','color',grey)


%       yline(mean(TorqueUpperDMS),'--b','displayname','mean DMS');
%       yline(mean(TorqueUpperAC),'--r','displayname','mean AC');
%       yline(mean(TorqueUpperQB),'--k','displayname','mean QBlade');
%       yline(mean(TorqueUpperCAC),'--k','displayname','mean QBlade');

legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)

xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
% ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 16)
yticklabels([])
xlim([0,360])
ylim([-0.5, 1])
xticks([0:90:360])
yticks([-0.5:0.5:1]);
grid on

saveas(NormCENERFig, sprintf('figures_publication/Norm_force_CENER.eps'),'epsc');

% Tangential blade forces
% Plots the blade integrated tangential force at upper and lower blade
% WES 2024 Fig. 9: tangential forces, same cases and normalisation as Fig. 8 above.
TanCENERFig = figure('position',[200,200,900,300],'renderer','Painters');
subplot(1,2,1)
plot(ac(i,j).Azimuth,dms(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
title('Upper Blade')
hold on
plot(ac(i,j).Azimuth,ac(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
plot(qblade(i,j).Azimuth,qblade(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
plot(cactus(i,j).Azimuth(1,:),cactus(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)
% plot(cener_ansys.Azimuth(1,:), cener_ansys.TangentialForceUpper/F_non_dim_CENER,'linewidth',1,'displayname','CENER_Ansys','color',red)
plot(cener_snappy.Azimuth(1,:), cener_snappy.TangentialForceUpper/F_non_dim_CENER,'linewidth',1,'displayname','URANS','color',grey, 'linestyle', '--')
plot(pflow.Azimuth, pflow.Ft_upper/F_non_dim_CENER,'linewidth',1,'displayname','PFLOW','color',grey)

%       yline(mean(TorqueUpperDMS),'--b','displayname','mean DMS');
%       yline(mean(TorqueUpperAC),'--r','displayname','mean AC');
%       yline(mean(TorqueUpperQB),'--k','displayname','mean QBlade');
%       yline(mean(TorqueUpperCAC),'--k','displayname','mean QBlade');

legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)

xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
ylabel('$\frac{F_T}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 16)
xlim([0,360])
ylim([-0.05, 0.20])
yticks([-0.05:0.05:0.20]);
xticks([0:90:360])
grid on

subplot(1,2,2)
plot(ac(i,j).Azimuth,dms(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
title('Lower Blade')
hold on
plot(ac(i,j).Azimuth,ac(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
plot(qblade(i,j).Azimuth,qblade(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
plot(cactus(i,j).Azimuth(1,:),cactus(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)
% plot(cener_ansys.Azimuth(1,:), cener_ansys.TangentialForceLower/F_non_dim_CENER,'linewidth',1,'displayname','CENER_Ansys','color',red)
plot(cener_snappy.Azimuth(1,:), cener_snappy.TangentialForceLower/F_non_dim_CENER,'linewidth',1,'displayname','URANS','color',grey, 'linestyle', '--')
plot(pflow.Azimuth, pflow.Ft_lower/F_non_dim_CENER,'linewidth',1,'displayname','PFLOW','color',grey)

%       yline(mean(TorqueUpperDMS),'--b','displayname','mean DMS');
%       yline(mean(TorqueUpperAC),'--r','displayname','mean AC');
%       yline(mean(TorqueUpperQB),'--k','displayname','mean QBlade');
%       yline(mean(TorqueUpperCAC),'--k','displayname','mean QBlade');

legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)

xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
% ylabel('$\frac{F_T}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 16)
yticklabels([])
xlim([0,360])
ylim([-0.05, 0.20])
yticks([-0.05:0.05:0.20]);
xticks([0:90:360])
grid on

saveas(TanCENERFig, sprintf('figures_publication/Tan_force_CENER.eps'),'epsc');
%% %Plot to show the difference of Normal Forces in lower blades - final plot for production
% WES 2024 Fig. 12, lambda = 4 (i = 2): change of the lower-blade normal force caused by pitching the upper
% blades, 100*(F_N,beta - F_N,0)/(0.5 rho U_inf^2 A_R) [%], for beta = -10 deg (j = 3) and +10 deg (j = 7)
% relative to beta = 0 (j = 5). The percentage is thus of the reference force 0.5 rho U_inf^2 A_R (difference of the
% non-dimensional forces), not of F_N,0 itself. Only the vortex models are shown: the 2D momentum models give
% identical lower-blade forces for all upper-blade pitch offsets.
i = 2;
NormDiffFig = figure('position',[200,200,900,300],'renderer','Painters');
plot(qblade(i,3).Azimuth,(qblade(i,3).NormalForceLower - qblade(i,5).NormalForceLower)*100/F_non_dim,'linewidth',1,'displayname','QBlade \beta = -10','color',pastel_light_blue, 'linestyle', '--')
title('Lower Blade')
hold on
plot(cactus(i,3).Azimuth(1,:),(cactus(i,3).NormalForceLower - cactus(i,5).NormalForceLower)*100/F_non_dim,'linewidth',1,'displayname','CACTUS \beta = -10','color',pastel_light_blue)
plot(qblade(i,7).Azimuth,(qblade(i,7).NormalForceLower - qblade(i,5).NormalForceLower)*100/F_non_dim,'linewidth',1,'displayname','QBlade \beta = 10','color',pastel_dark_blue, 'linestyle', '--')
plot(cactus(i,7).Azimuth(1,:),(cactus(i,7).NormalForceLower - cactus(i,5).NormalForceLower)*100/F_non_dim,'linewidth',1,'displayname','CACTUS \beta = 10','color',pastel_dark_blue)

xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
ylabel('$\frac{F_{pitch} - F_{0}}{\frac{1}{2}\rho U_{\infty}^{2}A_R}$ [\%]', 'interpreter', 'latex', 'fontsize', 18)
legend('location',[0.47,0.8,0.1,0.1],'numcolumns', 2, 'fontsize', 10)
xlim([0,360])
xticks([0:90:360])
ylim([-10, 10])
grid on

saveas(NormDiffFig, sprintf('figures_publication/Normal_Pitch_Diff_LB_TSR%g.eps',tsr(i)), 'epsc');

%% Vertical induction - integrated - final plots for publication
% WES 2024 Fig. 13: CACTUS vertical induced velocity U_z/U_inf (Induction_W, normalised by U_inf in CACTUS)
% vs azimuth at the mid-span element of the upper blade (row 27) and lower blade (row 9), lambda = 4,
% beta = -10/0/+10 deg. Row order implied by ReadCACTUSFile.m: lower tip (1) -> root (18), root (19) -> upper tip (36);
% the author recalls the CACTUS order as top to bottom (upper blade first) - check XRot.geom.
i = 2;
% for i=1:3
    %Plot to show the vertical induction vs azimuth
    VerticalInductFig = figure('position',[200,200,900,300],'renderer','Painters');
    subplot(1,2,1)
    plot(cactus(i,5).Azimuth(1,:),cactus(i,5).Induction_W(27,:),'linewidth',1,'displayname','CACTUS \beta = 0','color',pastel_blue)
    title('Upper blade at mid-span')
    hold on
    plot(cactus(i,3).Azimuth(1,:),cactus(i,3).Induction_W(27,:),'linewidth',1,'displayname','CACTUS \beta = -10','color',pastel_light_blue)
    plot(cactus(i,7).Azimuth(1,:),cactus(i,7).Induction_W(27,:),'linewidth',1,'displayname','CACTUS \beta = 10','color',pastel_dark_blue)

    %       yline(mean(TorqueUpperDMS),'--b','displayname','mean DMS');
    %       yline(mean(TorqueUpperAC),'--r','displayname','mean AC');
    %       yline(mean(TorqueUpperQB),'--k','displayname','mean QBlade');
    %       yline(mean(TorqueUpperCAC),'--k','displayname','mean QBlade');

    xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
    ylabel('$$\frac{U_{z}}{U_{\infty}}$$ [-]', 'interpreter', 'latex', 'FontSize', 14)
    xlim([0,360])
    yticks([-0.15:0.05:0.15])
    xticks([0:90:360])
    ylim([-0.15,0.15])
    grid on


    subplot(1,2,2)
    plot(cactus(i,3).Azimuth(1,:),cactus(i,3).Induction_W(9,:),'linewidth',1,'displayname','CACTUS \beta = -10','color',pastel_light_blue)
    title('Lower blade at mid-span')
    hold on
    plot(cactus(i,5).Azimuth(1,:),cactus(i,5).Induction_W(9,:),'linewidth',1,'displayname','CACTUS \beta = 0','color',pastel_blue)
    plot(cactus(i,7).Azimuth(1,:),cactus(i,7).Induction_W(9,:),'linewidth',1,'displayname','CACTUS \beta = 10','color',pastel_dark_blue)


    %       yline(mean(TorqueLowerDMS,'omitnan'),'--b','displayname','mean DMS');
    %       yline(mean(TorqueLowerAC,'omitnan'),'--r','displayname','mean AC');
    %       yline(mean(TorqueLowerQB,'omitnan'),'--k','displayname','mean QBlade');
    %       yline(mean(TorqueLowerCAC),'--k','displayname','mean QBlade');
    legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)

    xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
%     ylabel('Vertical induction $$\frac{U_{z}}{U_{\infty}}$$ [-]', 'interpreter', 'latex')
    %legend('location','best')
    yticks([-0.15:0.05:0.15])
    yticklabels([])
    xlim([0,360])
    xticks([0:90:360])
    ylim([-0.15,0.15])
    grid on

    saveas(VerticalInductFig, sprintf('figures_publication/Vertical_induction_TSR%g.eps',tsr(i)), 'epsc');
    
%% Contour plots of vertical induction - final plots for publication

% WES 2024 Fig. 14: CACTUS U_z/U_inf as a function of azimuth (x) and normalised blade span (y) for
% beta = -10, 0, +10 deg at lambda = 4. Span coordinate = distance of the element centre from the blade root along the
% blade (Span_coordinate from ReadCACTUSFile.m, negative on the lower blade) divided by its maximum, i.e. the
% outermost upper-blade element (~ upper-blade length): ~1 = upper-blade tip, 0 = root, about -0.65 = lower-blade tip.
i = 2;

% improve resolution
% Fine interpolation grid: 0.1 deg in azimuth, 0.01 in normalised span (from the lower tip to 1).
azimuth = min(cactus(i,3).Azimuth(1,:)):0.1:360;
span = min(cactus(i,3).Span_coordinate)/max(cactus(i,3).Span_coordinate):0.01:1;

[azimuth_fine, span_fine] = meshgrid(azimuth, span);

% Symmetric colour limits +-max|U_z/U_inf| over the three cases; caxis below uses half of this range.
cmin = min([cactus(i,3).Induction_W(:);cactus(i,5).Induction_W(:);cactus(i,7).Induction_W(:);]);
cmax = max([cactus(i,3).Induction_W(:);cactus(i,5).Induction_W(:);cactus(i,7).Induction_W(:);]);
cmin = -max([cmax,abs(cmin)]);
cmax = max([cmax,abs(cmin)]);
InflowAngleContour = figure('position',[200,200,1400,450],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))


% Original CACTUS grid (blade 1 azimuth x normalised span), meshgridded for interp2.
azimuth = cactus(i,3).Azimuth(1,:);
span = cactus(i,3).Span_coordinate/max(cactus(i,3).Span_coordinate);

[azimuth, span] = meshgrid(azimuth,span);

% zero_line is not used below; the upper/lower-blade divider is drawn with line() at span = 0.
zero_line = zeros(length(azimuth(:,1)));

subplot(1,3,1)

% Interpolate U_z/U_inf of the beta = -10 deg case onto the fine grid (variable names 'inflow' /
% 'inflow_angle' are historical - they hold U_z/U_inf, not an angle).
inflow = cactus(i,3).Induction_W;%-cactus(i,5).Induction_W;
inflow_angle = interp2(azimuth, span, inflow, azimuth_fine, span_fine);

h = surf(azimuth_fine, span_fine, inflow_angle, 'edgealpha', 0);
xlim([0,360])
ylim([min(span(:,1)),1])
hold on
% Height (z value) at which the divider line and labels are drawn so they sit on top of the surface in view(2).
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 11, 'interpreter', 'latex')
xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
ylabel('Blade Span [-]', 'FontSize', 13, 'interpreter', 'latex')
xticks([0:90:360])
yticks([-0.6:0.2:1])
caxis([cmin,cmax]/2)
title('$\beta =  -10^\circ$',  'interpreter', 'latex', 'fontsize', 14)
view(2)

subplot(1,3,2)
inflow = cactus(i,5).Induction_W;%-cactus(i,5).Induction_W;
inflow_angle = interp2(azimuth, span, inflow, azimuth_fine, span_fine);

surf(azimuth_fine, span_fine, inflow_angle, 'edgealpha', 0)
xlim([0,360])
ylim([min(span(:,1)),1])
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 11, 'interpreter', 'latex')
xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
% ylabel('Blade Span [-]')
xticks([0:90:360])
yticks([-0.6:0.2:1])
yticklabels([])
caxis([cmin,cmax]/2)
title('$\beta =  0^\circ$',  'interpreter', 'latex', 'fontsize', 14)
view(2)

subplot(1,3,3)
inflow = cactus(i,7).Induction_W;%-cactus(i,5).Induction_W;
inflow_angle = interp2(azimuth, span, inflow, azimuth_fine, span_fine);

surf(azimuth_fine, span_fine, inflow_angle, 'edgealpha', 0)
xlim([0,360])
ylim([min(span(:,1)),1])
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 11, 'interpreter', 'latex')
xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
% ylabel('Blade Span [-]')
xticks([0:90:360])
yticks([-0.6:0.2:1])
yticklabels([])
caxis([cmin,cmax]/2)
title('$\beta =  10^\circ$',  'interpreter', 'latex', 'fontsize', 14)
view(2)
cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
% colorbarpos is also reused by the second layout at the end of this file.
colorbarpos=cbar.Position;
%colorbarpos(3)=colorbarpos(3)*3.75;
colorbarpos(1) = 0.92;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'$${U_{z}}/{U_{\infty}}$$ [-]', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
% saveas(InflowAngleContour, sprintf('figures_publication/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');

% Saved with exportgraphics as figures_publication/Vertical_Ind_Contour_TSR4.png (raster, OpenGL renderer).
exportgraphics(InflowAngleContour, sprintf('figures_publication/Vertical_Ind_Contour_TSR%g.png',tsr(i)));


% Alternative tiled layout of WES 2024 Fig. 14 (shared axis labels, colourbar in the east tile).
% NOTE: the exportgraphics call at the end of this section writes to the SAME file name as the previous section
% (figures_publication/Vertical_Ind_Contour_TSR4.png) and therefore overwrites the subplot version.
% NOTE: set(cbar,'Position',colorbarpos) near the end uses colorbarpos from the previous section, so that
% section must have been run first.
%% %% Contour plots of vertical induction - final plots for publication

i = 2;

% improve resolution
azimuth = min(cactus(i,3).Azimuth(1,:)):0.1:360;
span = min(cactus(i,3).Span_coordinate)/max(cactus(i,3).Span_coordinate):0.01:1;

[azimuth_fine, span_fine] = meshgrid(azimuth, span);

cmin = min([cactus(i,3).Induction_W(:);cactus(i,5).Induction_W(:);cactus(i,7).Induction_W(:);]);
cmax = max([cactus(i,3).Induction_W(:);cactus(i,5).Induction_W(:);cactus(i,7).Induction_W(:);]);
cmin = -max([cmax,abs(cmin)]);
cmax = max([cmax,abs(cmin)]);
InflowAngleContour = figure('position',[200,200,1400,450],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))


azimuth = cactus(i,3).Azimuth(1,:);
span = cactus(i,3).Span_coordinate/max(cactus(i,3).Span_coordinate);

[azimuth, span] = meshgrid(azimuth,span);

zero_line = zeros(length(azimuth(:,1)));

tcl = tiledlayout(1, 3, "TileSpacing","tight", "Padding","none");

nexttile(tcl)
inflow = cactus(i,3).Induction_W;%-cactus(i,5).Induction_W;
inflow_angle = interp2(azimuth, span, inflow, azimuth_fine, span_fine);

h = surf(azimuth_fine, span_fine, inflow_angle, 'edgealpha', 0);
xlim([0,360])
ylim([min(span(:,1)),1])
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 14, 'interpreter', 'latex')
% xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')

xticks([0:90:360])
yticks([-0.6:0.2:1])
caxis([cmin,cmax]/2)
title('$\beta =  -10^\circ$',  'interpreter', 'latex', 'fontsize', 16)
view(2)

nexttile(tcl)
inflow = cactus(i,5).Induction_W;%-cactus(i,5).Induction_W;
inflow_angle = interp2(azimuth, span, inflow, azimuth_fine, span_fine);

surf(azimuth_fine, span_fine, inflow_angle, 'edgealpha', 0)
xlim([0,360])
ylim([min(span(:,1)),1])
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 14, 'interpreter', 'latex')
% xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
% ylabel('Blade Span [-]')
xticks([0:90:360])
yticks([-0.6:0.2:1])
yticklabels([])
caxis([cmin,cmax]/2)
title('$\beta =  0^\circ$',  'interpreter', 'latex', 'fontsize', 16)
view(2)

nexttile(tcl)
inflow = cactus(i,7).Induction_W;%-cactus(i,5).Induction_W;
inflow_angle = interp2(azimuth, span, inflow, azimuth_fine, span_fine);

surf(azimuth_fine, span_fine, inflow_angle, 'edgealpha', 0)
xlim([0,360])
ylim([min(span(:,1)),1])
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 14, 'interpreter', 'latex')
% xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
% ylabel('Blade Span [-]')
xticks([0:90:360])
yticks([-0.6:0.2:1])
yticklabels([])
caxis([cmin,cmax]/2)
title('$\beta =  10^\circ$',  'interpreter', 'latex', 'fontsize', 16)
view(2)

cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
% colorbarpos=cbar.Position;
cbar.Layout.Tile = 'east';
ylabel(cbar,'${U_{z}}\, /\, {U_{\infty}}\,$ [-]', 'interpreter', 'latex', 'FontSize', 19)
set(cbar,'Position',colorbarpos);

xlabel(tcl, 'Azimuth $\theta$ [deg]', 'FontSize', 18, 'interpreter', 'latex')
ylabel(tcl, 'Blade Span [-]', 'FontSize', 18, 'interpreter', 'latex')
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 13)

exportgraphics(InflowAngleContour, sprintf('figures_publication/Vertical_Ind_Contour_TSR%g.png',tsr(i)));