% plotting_benchmark.m - working plotting script of the X-Rotor aerodynamic model comparison (script).
% Paper: A. Giri Ajay et al., 'Aerodynamic model comparison for an X-shaped vertical-axis wind turbine',
% Wind Energ. Sci. 9, 453-470 (2024), doi:10.5194/wes-9-453-2024 (WES 2024).
% Loads the per-model struct arrays written by benchmark_data_storage.m (DMS, 2DAC, QBlade, CACTUS, and the
% single-case URANS (CENER, OpenFOAM) and PowerFLOW results) and draws draft versions of the paper figures:
% rotor C_P / C_T vs pitch (Figs. 6-7), blade-integrated normal / tangential forces vs azimuth per pitch
% (Figs. 10-11, here one figure per pitch), lower-blade normal-force change with pitch (Fig. 12), CACTUS
% vertical induction at mid-span (Fig. 13) and over span x azimuth (Fig. 14), comparison with URANS and
% PowerFLOW at lambda = 5, beta = 0 (Figs. 8-9), plus non-published diagnostics (inflow angle, lateral
% induction, torque and thrust per blade). The final, published layouts are produced by
% plots_for_final_publication_production.m, which REUSES the workspace created here (run sections 1-2 first).
% Inputs: data_structures/{ac,dms,qblade,cactus,cener_ansys,cener_snappy,pflow}.mat.
% NOTE: benchmark_data_storage.m saves the CENER structs to data_structures_new/, while they are loaded
% from data_structures/ here - copy them or adjust the path.
% Dependencies: brewermap.m (ColorBrewer colormaps, MATLAB File Exchange, S. Cobeldick) for the contours.
% Outputs: .eps/.png files in figures/ (folder must exist).
% Struct-array index convention used throughout: model(i,j) with i = TSR index (tsr = 3:5 -> i = 1,2,3)
% and j = pitch index (pitch = -20:5:20 deg -> j = 1..9; j = 3 -> -10 deg, j = 5 -> 0 deg, j = 7 -> +10 deg).
% Normalisation of blade forces: blade-integrated force [N] / (0.5*rho*U_inf^2*A_R), A_R = 12 870 m^2.
% Script to plot the files after storing them as database values
clear all
%% Section defined initial variables
radius = 75;  % rotor (blade-tip) radius R [m]
Area = 12870;  % frontal area A_R of the X-Rotor primary rotor [m^2] (WES 2024 Eq. 1)
U0 = 12;  % freestream velocity U_inf of the momentum and vortex models [m/s]
rho = 1.225;  % air density [kg/m^3]
SaveFigures = 0;  % flag, not used in this script
pitch = -20:5:20;  % pitch offsets beta of the upper blades [deg] (column index j of the struct arrays)
tsr = 3:5;  % tip-speed ratios lambda at the blade tip [-] (row index i of the struct arrays)

F_non_dim = (0.5*1.225*U0^2*Area);  % force normalisation 0.5*rho*U_inf^2*A_R [N] for DMS/2DAC/QBlade/CACTUS
F_non_dim_CENER = (0.5*1.225*12.5^2*Area);  % same for the URANS/PowerFLOW runs, which used U_inf = 12.5 m/s [N]
% Normalised side-view outline of the X-Rotor (x = r/D, y = z/D, D = 150 m): root at r = 25 m (1/6 of D),
% upper blades 100 m long coned 30 deg from vertical, lower blades 65.3 m (0.65/1.5 of D) coned 50 deg.
% Not used further in this script (kept for schematic plots).
xrotor = [-1/6, 0; -0.5, 1/1.5*cos(deg2rad(30)); 0.5, 1/1.5*cos(deg2rad(30)); 1/6, 0; 0.5, -0.65/1.5*cos(deg2rad(50)); -0.5, -0.65/1.5*cos(deg2rad(50)); -1/6, 0];
x = xrotor(:, 1);
y = xrotor(:, 2);

%% Loading the data structures and storing colourmap
load data_structures/ac  % 2DAC (2D actuator cylinder) results, struct array ac(i,j)
load data_structures/dms  % double-multiple streamtube results dms(i,j)
load data_structures/qblade  % QBlade lifting-line free vortex wake results qblade(i,j)
load data_structures/cactus  % CACTUS lifting-line free vortex wake results cactus(i,j)
load data_structures/cener_ansys  % CENER URANS, mesh variant 'ansys' (single case lambda = 5, beta = 0)
load data_structures/cener_snappy  % CENER URANS, mesh variant 'snappy' (snappyHexMesh) - the one shown in the paper
load data_structures/pflow  % PowerFLOW lattice-Boltzmann results (Y. Wu), single case lambda = 5, beta = 0


% Colour definitions (hex strings / RGB). Orange = momentum models (DMS, 2DAC), blue shades = vortex models
% (QBlade, CACTUS), grey/black = CFD (URANS, PowerFLOW), as in Table 1 of WES 2024.
cyan = '#00A6D6';
dark_blue = '#0066a2';
light_blue = '#82d7c6';
green = '#00a390';
light_green = '#99d28c';
red = '#c3312f';
% orange = '#fc8d62';
orange = '#fd8d3c';
light_orange = '#fdd0a2';
yellow = '#f1be3e';
sea_blue = '#f2fbff';
tiffany_blue = '#00ADBE';
sapphire = '#0F6988';
cetacean = '#031944';
pastel_green = '#33a02c';
%pastel_blue = '#1f78b4';
pastel_blue = '#2171b5';
%pastel_light_blue = '#a6cee3';
pastel_light_blue = '#9ecae1';
pastel_light_green = '#b2df8a';
%pastel_dark_blue = '#084594';
pastel_dark_blue = '#08306b';
purple = '#8da0cb';
grey = [0.35, 0.35, 0.35];

% Draft of WES 2024 Figs. 6 and 7: one C_P and one C_T figure per tip-speed ratio (not saved; the
% published 1x3 tiled versions are made in plots_for_final_publication_production.m).
% Rotor coefficients C_P = P/(0.5 rho A U^3), C_T = T/(0.5 rho A U^2) as returned by each model's reader.
%% Plots - rotor performance coefficients
% i = 1:3 -- refers to TSR 3:1:5
% j = 1:9 -- refers to Pitch -20:5:20
i = 2;
j = 5;
for i = 1:3
    CP = figure('renderer','Painters');
    % Collect the rotor-averaged coefficients of every model over the 9 pitch offsets at TSR index i.
    for j = 1:9
        dms_CP(j) = dms(i,j).CP;
        ac_CP(j) = ac(i,j).CP;
        cactus_CP(j) = cactus(i,j).CP;
        qblade_CP(j) = qblade(i,j).CP;

        dms_CT(j) = dms(i,j).CT;
        ac_CT(j) = ac(i,j).CT;
        cactus_CT(j) = cactus(i,j).CT;
        qblade_CT(j) = qblade(i,j).CT;
    end
    plot(pitch,dms_CP,'-o','linewidth',1,'displayname','DMS','color',orange,'linestyle','--')
    hold on
    plot(pitch,ac_CP,'-s','linewidth',1.5,'displayname','2DAC','color',orange)
    plot(pitch,qblade_CP,'-diamond','linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
    plot(pitch,cactus_CP,'-x','linewidth',1.5,'displayname','CACTUS','color',pastel_blue)
    if i == 1
        ylabel('Power Coefficient C_p [-]', 'FontSize', 14)
    else
        yticklabels([]);
    end
    
    % URANS (CENER, snappyHexMesh mesh) and PowerFLOW exist only for lambda = 5, beta = 0 (i = 3). These runs used
    % U_inf = 12.5 m/s: pflow.cp/ct and cener_snappy.ct are computed with 12.5 m/s in their readers; cener_snappy.cp is
    % the C_P time series delivered by CENER (cp.dat, normalisation as provided) - column 2 is averaged here.
    if i == 3
        plot(0, mean(cener_snappy.cp.data(:,2)),'v','linewidth',1,'displayname','URANS','color','k');
        plot(0, pflow.cp,'^','linewidth',1,'displayname','PFLOW','color','k');
        legend('location',[0.45,0.2,0.13,0.15],'numcolumns',1, 'FontSize',12)
    end
%     legend('location',[0.875,0.75,0.1,0.1],'numcolumns',1)
    xlabel('Pitch \beta [deg]', 'FontSize', 14)
%     ylabel('Power Coefficient C_p [-]')
%     sat = sprintf('Tip-speed ratio \\lambda = %g',tsr(i));
%     title(sat)  
    %legend('location','best')
    yticks([-0.3:0.1:0.6]);
    xlim([-20,20])
    xticks([-20:5:20]);
    ylim([-0.3,0.6]);
    grid on
    % saveas(CP, sprintf('figures/CP_Plot_TSR%g.eps',tsr(i)), 'epsc');
    
    
    CT = figure('renderer', 'Painters');
    plot(pitch,dms_CT,'-o','linewidth',1,'displayname','DMS','color',orange,'linestyle','--')
    hold on
    plot(pitch,ac_CT,'-s','linewidth',1.5,'displayname','2DAC','color',orange)
    plot(pitch,qblade_CT,'-diamond','linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
    plot(pitch,cactus_CT,'-x','linewidth',1.5,'displayname','CACTUS','color',pastel_blue)
    if i == 1
        ylabel('Thrust Coefficient C_T [-]', 'FontSize', 14)
    else
        yticklabels([]);
    end
    
    if i == 3
        plot(0, cener_snappy.ct,'v','linewidth',1,'displayname','URANS','color','k');
        plot(0, pflow.ct,'^','linewidth',1,'displayname','PFLOW','color','k');
        legend('location',[0.45,0.2,0.13,0.15],'numcolumns',1, 'FontSize',12)
    end
%     legend('location',[0.875,0.75,0.1,0.1],'numcolumns',1)
    xlabel('Pitch \beta [deg]', 'FontSize', 14)
%     ylabel('Thrust Coefficient C_T [-]')
%     sat = sprintf('Tip-speed ratio \\lambda = %g',tsr(i));
%     title(sat)  
    %legend('location','best')
    yticks([0.3:0.1:0.9]);
    xlim([-20,20])
    xticks([-20:5:20])
    ylim([0.3,0.9]);
    grid on
    % saveas(CT, sprintf('figures/CT_Plot_TSR%g.eps',tsr(i)),'epsc');
end


% Draft of WES 2024 Figs. 10 and 11 at lambda = 4 (i = 2): one figure per pitch offset beta = -10, 0, +10 deg
% (j = 3, 5, 7), each with upper (top) and lower (bottom) blade. DMS forces were interpolated onto the 2DAC
% (azimuth, Z) grid in benchmark_data_storage.m, hence they are plotted against ac(i,j).Azimuth.
%% Plots - comparison of code - blade forces


% Plots the blade integrated forces at upper and lower blade
i = 2; 
j = 5;
%ymax = max(abs(dms(i,j).TangentialForceUpper(:)/F_non_dim), abs(ac(i,j).TangentialForceUpper(:)/F_non_dim), abs(qblade(i,j).TangentialForceUpper(:)/F_non_dim), abs(cactus(i,j).TangentialForceUpper(:)/F_non_dim));

% for i = 1:3
    for j = 3:2:7 %The second set is to only compare pitch +-10 cases with 0 pitch
        
        % Tangential blade forces
        TangCompFig = figure('position',[200,200,500,900],'renderer','Painters');
        subplot(2,1,1)
        plot(ac(i,j).Azimuth,dms(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
        title(sprintf('Upper Blade'));
        hold on
        plot(ac(i,j).Azimuth,ac(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
        plot(qblade(i,j).Azimuth,qblade(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
        plot(cactus(i,j).Azimuth(1,:),cactus(i,j).TangentialForceUpper/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)

        if j == 3
            ylabel('$\frac{F_T}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 18)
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

        subplot(2,1,2)

        plot(ac(i,j).Azimuth,dms(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
        title(sprintf('Lower Blade'));
        hold on
        plot(ac(i,j).Azimuth,ac(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
        plot(qblade(i,j).Azimuth,qblade(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
        plot(cactus(i,j).Azimuth(1,:),cactus(i,j).TangentialForceLower/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)

        if j == 3
            ylabel('$\frac{F_T}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 18)
            
        else
            yticklabels([]);
        end       
        
        if j == 7
            legend('location','northeast','numcolumns',1)
        end
        

        xlabel('Azimuth \theta [deg]', 'FontSize', 14)
        
        %legend('location','best')
        xlim([0,360])
        xticks([0:90:360])
        ylim([-0.05,0.2]);
        yticks([-0.05:0.05:0.2]);
        grid on



        % Normal blade forces
        % Plots the blade integrated normal force at upper and lower blade
        NormCompFig = figure('position',[200,200,500,900],'renderer','Painters');

        subplot(2,1,1)
        plot(ac(i,j).Azimuth,dms(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
        title(sprintf('Upper Blade'));
        hold on
        plot(ac(i,j).Azimuth,ac(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
        plot(qblade(i,j).Azimuth,qblade(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
        plot(cactus(i,j).Azimuth(1,:),cactus(i,j).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)
        if j == 3
            ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 18)
        else
            yticklabels([]);
        end


%         xlabel('Azimuth \theta [deg]')
%         ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 14)
        xlim([0,360])
        xticks([0:90:360])
        ylim([-1.5,1.5]);
        yticks([-1.5:0.5:1.5]);
        xticklabels([]);
        grid on

        subplot(2,1,2)

        plot(ac(i,j).Azimuth,dms(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
        title(sprintf('Lower Blade'));
        hold on
        plot(ac(i,j).Azimuth,ac(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
        plot(qblade(i,j).Azimuth,qblade(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','QBlade','color',pastel_blue, 'linestyle', '--')
        plot(cactus(i,j).Azimuth(1,:),cactus(i,j).NormalForceLower/F_non_dim,'linewidth',1,'displayname','CACTUS','color',pastel_blue)

        if j == 3
            ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 18)
        else
            yticklabels([]);
        end
        
        if j == 7
            legend('location','northeast','numcolumns',1)
        end
        

        xlabel('Azimuth \theta [deg]', 'FontSize', 14)
%         ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 14)

        %legend('location','best')
        xlim([0,360])
        xticks([0:90:360])
        ylim([-1.5,1.5]);
        yticks([-1.5:0.5:1.5]);
        grid on
        
        % Saved as figures/Tang_Plot_TSR<lambda>_pitch<beta>.eps and figures/Norm_Plot_TSR<lambda>_pitch<beta>.eps.
        saveas(TangCompFig, sprintf('figures/Tang_Plot_TSR%g_pitch%g.eps',tsr(i),pitch(j)), 'epsc');
        saveas(NormCompFig, sprintf('figures/Norm_Plot_TSR%g_pitch%g.eps',tsr(i), pitch(j)), 'epsc');
    end
% end

% Normal force vs azimuth for beta = -10/0/+10 deg at lambda = 4 (vortex models; momentum models at beta = 0
% only), then the lower-blade normal-force change due to upper-blade pitch (draft of WES 2024 Fig. 12).
%% Plots - comparison of pitch - blade forces

% Plot comparison of Normal forces at different pitches
i = 2;

% for i=1:3
    % Normal blade forces
    % Plots the blade integrated torque at upper and lower blade
    NormPitchFig = figure('position',[200,200,900,300],'renderer','Painters');

    subplot(1,2,1)
    plot(ac(i,5).Azimuth,dms(i,5).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
    title('Upper Blade')
    hold on
    plot(ac(i,5).Azimuth,ac(i,5).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','2DAC','color',orange)
    plot(qblade(i,3).Azimuth,qblade(i,3).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade \beta = -10','color',pastel_light_blue, 'linestyle', '--')
    plot(cactus(i,3).Azimuth(1,:),cactus(i,3).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','CACTUS \beta = -10','color',pastel_light_blue)
    plot(qblade(i,5).Azimuth,qblade(i,5).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade \beta = 0','color',pastel_blue, 'linestyle', '--')
    plot(cactus(i,5).Azimuth(1,:),cactus(i,5).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','CACTUS \beta = 0','color',pastel_blue)
    plot(qblade(i,7).Azimuth,qblade(i,7).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','QBlade \beta = 10','color',pastel_dark_blue, 'linestyle', '--')
    plot(cactus(i,7).Azimuth(1,:),cactus(i,7).NormalForceUpper/F_non_dim,'linewidth',1,'displayname','CACTUS \beta = 10','color',pastel_dark_blue)

    xlabel('Azimuth \theta [deg]')
    ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 14)
    xlim([0,360])
    xticks([0:90:360])
    ylim([-1.5, 1.5])
    grid on

    subplot(1,2,2)

    plot(ac(i,5).Azimuth,dms(i,5).NormalForceLower/F_non_dim,'linewidth',1.5,'displayname','DMS \beta = 0','color',orange, 'linestyle', '--')
    title('Lower Blade')
    hold on
    plot(ac(i,5).Azimuth,ac(i,5).NormalForceLower/F_non_dim,'linewidth',1,'displayname','2DAC \beta = 0','color',orange)
    plot(qblade(i,3).Azimuth,qblade(i,3).NormalForceLower/F_non_dim,'linewidth',1,'displayname','QBlade \beta = -10','color',pastel_light_blue, 'linestyle', '--')
    plot(cactus(i,3).Azimuth(1,:),cactus(i,3).NormalForceLower/F_non_dim,'linewidth',1,'displayname','CACTUS \beta = -10','color',pastel_light_blue)
    plot(qblade(i,5).Azimuth,qblade(i,5).NormalForceLower/F_non_dim,'linewidth',1,'displayname','QBlade \beta = 0','color',pastel_blue, 'linestyle', '--')
    plot(cactus(i,5).Azimuth(1,:),cactus(i,5).NormalForceLower/F_non_dim,'linewidth',1,'displayname','CACTUS \beta = 0','color',pastel_blue)
    plot(qblade(i,7).Azimuth,qblade(i,7).NormalForceLower/F_non_dim,'linewidth',1,'displayname','QBlade \beta = 10','color',pastel_dark_blue, 'linestyle', '--')
    plot(cactus(i,7).Azimuth(1,:),cactus(i,7).NormalForceLower/F_non_dim,'linewidth',1,'displayname','CACTUS \beta = 10','color',pastel_dark_blue)

    legend('location',[0.80,0.775,0.1,0.1],'numcolumns',2, 'fontsize', 7)

    xlabel('Azimuth \theta [deg]')
    ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 14)
    %legend('location','best')
    xlim([0,360])
    xticks([0:90:360])
    ylim([-0.6, 0.6])
    yticks([-0.6:0.2:0.6])
    grid on

    saveas(NormPitchFig, sprintf('figures/Norm_Pitch_Comparison_TSR%g.eps',tsr(i)), 'epsc');

    %Plot to show the difference of Normal Forces in lower blades
    % Lower-blade normal force with pitch minus that at beta = 0, normalised by 0.5*rho*U^2*A_R and
    % expressed in percent: 100*(F_N,beta - F_N,0)/(0.5 rho U^2 A_R), i.e. percent of the reference force, not of
    % F_N,0 itself. Momentum models are omitted because they predict identical lower-blade forces for all
    % upper-blade pitch offsets (2D models).
    NormDiffFig = figure('position',[200,200,900,300],'renderer','Painters');
    plot(qblade(i,3).Azimuth,(qblade(i,3).NormalForceLower - qblade(i,5).NormalForceLower)*100/F_non_dim,'linewidth',1,'displayname','QBlade \beta = -10','color',pastel_light_blue, 'linestyle', '--')
    title('Lower Blade')
    hold on
    plot(cactus(i,3).Azimuth(1,:),(cactus(i,3).NormalForceLower - cactus(i,5).NormalForceLower)*100/F_non_dim,'linewidth',1,'displayname','CACTUS \beta = -10','color',pastel_light_blue)
    plot(qblade(i,7).Azimuth,(qblade(i,7).NormalForceLower - qblade(i,5).NormalForceLower)*100/F_non_dim,'linewidth',1,'displayname','QBlade \beta = 10','color',pastel_dark_blue, 'linestyle', '--')
    plot(cactus(i,7).Azimuth(1,:),(cactus(i,7).NormalForceLower - cactus(i,5).NormalForceLower)*100/F_non_dim,'linewidth',1,'displayname','CACTUS \beta = 10','color',pastel_dark_blue)

    xlabel('Azimuth \theta [deg]')
    ylabel('$\frac{F_{pitch} - F_{0}}{\frac{1}{2}\rho U_{\infty}^{2}A_R}$ [\%]', 'interpreter', 'latex', 'fontsize', 18)
    legend('location',[0.47,0.8,0.1,0.1],'numcolumns', 2, 'fontsize', 10)
    xlim([0,360])
    xticks([0:90:360])
    ylim([-10, 10])
    grid on
    
    saveas(NormDiffFig, sprintf('figures/Normal_Pitch_Diff_LB_TSR%g.eps',tsr(i)), 'epsc');
% end

% Draft of WES 2024 Fig. 13: CACTUS vertical induced velocity U_z/U_inf (Induction_W, already
% normalised by U_inf in CACTUS) at the mid-span element of the upper and lower blade, lambda = 4.
% Row index = CACTUS element of blade 1. For the span grid used with interp2 below to be monotonic, rows
% run from the lower-blade tip (1) to the root (18) and from the root (19) to the upper-blade tip (36); rows 9 and 27
% are therefore taken as the lower and upper mid-span elements.
% CACTUS element order: the author recalls top to bottom (upper blade first); the Span_coord construction in
% ReadCACTUSFile.m ([-SpanCoord(~UpperMask); SpanCoord(UpperMask)], lower elements listed first) implies lower tip -> root
% -> upper tip; check XRot.geom.
%% Vertical induction - integrated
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

    xlabel('Azimuth \theta [deg]', 'FontSize', 14)
    ylabel('Vertical induction $$\frac{U_{z}}{U_{\infty}}$$ [-]', 'interpreter', 'latex', 'FontSize', 14)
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

    xlabel('Azimuth \theta [deg]', 'FontSize', 14)
%     ylabel('Vertical induction $$\frac{U_{z}}{U_{\infty}}$$ [-]', 'interpreter', 'latex')
    %legend('location','best')
    yticks([-0.15:0.05:0.15])
    yticklabels([])
    xlim([0,360])
    xticks([0:90:360])
    ylim([-0.15,0.15])
    grid on

    saveas(VerticalInductFig, sprintf('figures/Vertical_induction_TSR%g.eps',tsr(i)), 'epsc');

    % Diagnostic (not saved, not in the paper): angle of attack minus pitch, i.e. inflow angle phi [deg]
    % for the upper blade, and angle of attack for the (unpitched) lower blade.
    % NOTE: the upper-blade curves use element 36 (the upper-blade tip if the order of the note above holds), not 27 as in the
    % induction plot above, although the title says 'mid-span' - check which element was intended.
    %To show how much the inflow angle changes with vertical induction
    %Plot to show the vertical induction vs azimuth
    InflowInductFig = figure('position',[200,200,900,300],'renderer','Painters');
    subplot(1,2,1)
    plot(cactus(i,5).Azimuth(1,:),cactus(i,5).AoA(36,:)-pitch(5),'linewidth',1,'displayname','CACTUS \beta = 0','color',pastel_blue)  % upper blade: AoA - beta = inflow angle [deg] (element 36, see NOTE above)
    title('Upper blades at mid-span')
    hold on
    plot(cactus(i,3).Azimuth(1,:),cactus(i,3).AoA(36,:)-pitch(3),'linewidth',1,'displayname','CACTUS \beta = -10','color',pastel_light_blue)
    plot(cactus(i,7).Azimuth(1,:),cactus(i,7).AoA(36,:)-pitch(7),'linewidth',1,'displayname','CACTUS \beta = 10','color',pastel_dark_blue)

    %       yline(mean(TorqueUpperDMS),'--b','displayname','mean DMS');
    %       yline(mean(TorqueUpperAC),'--r','displayname','mean AC');
    %       yline(mean(TorqueUpperQB),'--k','displayname','mean QBlade');
    %       yline(mean(TorqueUpperCAC),'--k','displayname','mean QBlade');

    xlabel('Azimuth \theta [deg]')
    ylabel('Inflow angle \phi [deg]')
    xlim([0,360])
    xticks([0:90:360])
    ylim([-20,20])
    grid on


    subplot(1,2,2)
    plot(cactus(i,3).Azimuth(1,:),cactus(i,3).AoA(9,:),'linewidth',1,'displayname','CACTUS \beta = -10^\circ','color',pastel_light_blue)  % lower blades are not pitched, so AoA is plotted directly
    title('Lower blades at mid-span')
    hold on
    plot(cactus(i,5).Azimuth(1,:),cactus(i,5).AoA(9,:),'linewidth',1,'displayname','CACTUS \beta = 0','color',pastel_blue)
    plot(cactus(i,7).Azimuth(1,:),cactus(i,7).AoA(9,:),'linewidth',1,'displayname','CACTUS \beta = 10','color',pastel_dark_blue)

    legend('location',[0.855,0.75,0.1,0.1],'numcolumns',1)

    xlabel('Azimuth \theta [deg]')
    ylabel('Inflow angle \phi [deg]')
    %legend('location','best')
    xlim([0,360])
    xticks([0:90:360])
    ylim([-20,20])
    grid on
    
    %saveas(InflowInductFig, sprintf('figures/Inflow_angle_TSR%g.eps',tsr(i)), 'epsc');
% end

% Draft of WES 2024 Fig. 14: CACTUS U_z/U_inf over azimuth (x) and normalised blade span (y) for
% beta = -10, 0, +10 deg at lambda = 4. Span coordinate: distance of the element centre from the root along the
% blade divided by its maximum (outermost upper-blade element, ~ upper-blade length); negative values = lower
% blade (tip at about -0.65).
%% Contour plots of vertical induction

i = 2;

% improve resolution
% Fine (0.1 deg x 0.01 span) grid onto which the CACTUS element data are interpolated for smooth contours.
azimuth = min(cactus(i,3).Azimuth(1,:)):0.1:360;
span = min(cactus(i,3).Span_coordinate)/max(cactus(i,3).Span_coordinate):0.01:1;

[azimuth_fine, span_fine] = meshgrid(azimuth, span);

% Symmetric colour limits +-max|U_z/U_inf| over the three pitch cases (later halved in caxis).
cmin = min([cactus(i,3).Induction_W(:);cactus(i,5).Induction_W(:);cactus(i,7).Induction_W(:);]);
cmax = max([cactus(i,3).Induction_W(:);cactus(i,5).Induction_W(:);cactus(i,7).Induction_W(:);]);
cmin = -max([cmax,abs(cmin)]);
cmax = max([cmax,abs(cmin)]);
InflowAngleContour = figure('position',[200,200,1400,400],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))


% Original CACTUS grid: azimuth of blade 1 vs normalised span coordinate.
azimuth = cactus(i,3).Azimuth(1,:);
span = cactus(i,3).Span_coordinate/max(cactus(i,3).Span_coordinate);

[azimuth, span] = meshgrid(azimuth,span);

% zero_line is not used below (the upper/lower divider is drawn with line() at span = 0).
zero_line = zeros(length(azimuth(:,1)));

subplot(1,3,1)

inflow = cactus(i,3).Induction_W;%-cactus(i,5).Induction_W;
inflow_angle = interp2(azimuth, span, inflow, azimuth_fine, span_fine);

h = surf(azimuth_fine, span_fine, inflow_angle, 'edgealpha', 0);
xlim([0,360])
ylim([min(span(:,1)),1])
hold on
z_max = max(max(get(h,'ZData')));
line(1:360, zeros(1,360), z_max*ones(1,360),'color','k','LineStyle','--')
txt = {'Upper blades','      ','Lower blades'};
text(135, 0, z_max, txt, 'FontSize', 11)
xlabel('Azimuth \theta [deg]', 'FontSize', 14)
ylabel('Blade Span [-]', 'FontSize', 14)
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
text(135, 0, z_max, txt, 'FontSize', 11)
xlabel('Azimuth \theta [deg]', 'FontSize', 14)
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
text(135, 0, z_max, txt, 'FontSize', 11)
xlabel('Azimuth \theta [deg]', 'FontSize', 14)
% ylabel('Blade Span [-]')
xticks([0:90:360])
yticks([-0.6:0.2:1])
yticklabels([])
caxis([cmin,cmax]/2)
title('$\beta =  10^\circ$',  'interpreter', 'latex', 'fontsize', 14)
view(2)
cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
%colorbarpos(3)=colorbarpos(3)*3.75;
colorbarpos(1) = 0.93;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'Vertical induction [-]', 'interpreter', 'latex', 'FontSize', 16)
set(cbar,'Position',colorbarpos);
saveas(InflowAngleContour, sprintf('figures/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');


% Diagnostic (not saved, not in the paper): lateral induced velocity (Induction_V, normalised by U_inf;
% sign flipped in ReadCACTUSFile.m) over azimuth and span for beta = -10, 0, +10 deg.
% NOTE: the colour limits use the beta = -15 and +15 deg cases (j = 2, 8) while j = 3, 5, 7 are plotted.
%% Contour plots of lateral induction

i = 2;

% improve resolution
azimuth = min(cactus(i,3).Azimuth(1,:)):0.1:360;
span = min(cactus(i,3).Span_coordinate)/max(cactus(i,3).Span_coordinate):0.01:1;

[azimuth_fine, span_fine] = meshgrid(azimuth, span);

cmin = min([cactus(i,2).Induction_V(:);cactus(i,5).Induction_V(:);cactus(i,8).Induction_V(:);]);
cmax = max([cactus(i,2).Induction_V(:);cactus(i,5).Induction_V(:);cactus(i,8).Induction_V(:);]);
cmin = -max([cmax,abs(cmin)]);
cmax = max([cmax,abs(cmin)]);
LateralInductionContour = figure('position',[200,200,1200,400],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))


azimuth = cactus(i,3).Azimuth(1,:);
span = cactus(i,3).Span_coordinate/max(cactus(i,3).Span_coordinate);


[azimuth, span] = meshgrid(azimuth,span);



subplot(1,3,1)

induction = cactus(i,3).Induction_V;%-cactus(i,5).Induction_W;
Induction_diff = interp2(azimuth, span, induction, azimuth_fine, span_fine);

surf(azimuth_fine, span_fine, Induction_diff, 'edgealpha', 0)
xlim([0,360])
ylim([min(span(:,1)),1])
xlabel('Azimuth \theta [deg]')
ylabel('Blade Span [-]')
xticks([0:90:360])
caxis([cmin,cmax]/2)
title('Pitch -10')
view(2)

subplot(1,3,2)
induction = cactus(i,5).Induction_V;%-cactus(i,5).Induction_W;
Induction_diff = interp2(azimuth, span, induction, azimuth_fine, span_fine);

surf(azimuth_fine, span_fine, Induction_diff, 'edgealpha', 0)
xlim([0,360])
ylim([min(span(:,1)),1])
xlabel('Azimuth \theta [deg]')
ylabel('Blade Span [-]')
xticks([0:90:360])
caxis([cmin,cmax]/2)
title('Pitch 0')
view(2)

subplot(1,3,3)
induction = cactus(i,7).Induction_V;%-cactus(i,5).Induction_W;
Induction_diff = interp2(azimuth, span, induction, azimuth_fine, span_fine);

surf(azimuth_fine, span_fine, Induction_diff, 'edgealpha', 0)
xlim([0,360])
ylim([min(span(:,1)),1])
xlabel('Azimuth \theta [deg]')
ylabel('Blade Span [-]')
xticks([0:90:360])
caxis([cmin,cmax]/2)
title('Pitch 10')
view(2)
cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
%colorbarpos(3)=colorbarpos(3)*3.75;
colorbarpos(1) = 0.92;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'Lateral induction [-]', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
%saveas(VerticalInductionContour, sprintf('figures/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');


% NOTE: despite the section title, this block repeats the lateral-induction contour above unchanged
% (no inflow-angle data are plotted).
%% Contour plots of inflow angle

i = 2;

% improve resolution
azimuth = min(cactus(i,3).Azimuth(1,:)):0.1:360;
span = min(cactus(i,3).Span_coordinate)/max(cactus(i,3).Span_coordinate):0.01:1;

[azimuth_fine, span_fine] = meshgrid(azimuth, span);

cmin = min([cactus(i,2).Induction_V(:);cactus(i,5).Induction_V(:);cactus(i,8).Induction_V(:);]);
cmax = max([cactus(i,2).Induction_V(:);cactus(i,5).Induction_V(:);cactus(i,8).Induction_V(:);]);
cmin = -max([cmax,abs(cmin)]);
cmax = max([cmax,abs(cmin)]);
LateralInductionContour = figure('position',[200,200,1200,400],'renderer','OpenGL');
colormap(brewermap(25,'-RdBu'))


azimuth = cactus(i,3).Azimuth(1,:);
span = cactus(i,3).Span_coordinate/max(cactus(i,3).Span_coordinate);


[azimuth, span] = meshgrid(azimuth,span);



subplot(1,3,1)

induction = cactus(i,3).Induction_V;%-cactus(i,5).Induction_W;
Induction_diff = interp2(azimuth, span, induction, azimuth_fine, span_fine);

surf(azimuth_fine, span_fine, Induction_diff, 'edgealpha', 0)
xlim([0,360])
ylim([min(span(:,1)),1])
xlabel('Azimuth \theta [deg]')
ylabel('Blade Span [-]')
xticks([0:90:360])
caxis([cmin,cmax]/2)
title('Pitch -10')
view(2)

subplot(1,3,2)
induction = cactus(i,5).Induction_V;%-cactus(i,5).Induction_W;
Induction_diff = interp2(azimuth, span, induction, azimuth_fine, span_fine);

surf(azimuth_fine, span_fine, Induction_diff, 'edgealpha', 0)
xlim([0,360])
ylim([min(span(:,1)),1])
xlabel('Azimuth \theta [deg]')
ylabel('Blade Span [-]')
xticks([0:90:360])
caxis([cmin,cmax]/2)
title('Pitch 0')
view(2)

subplot(1,3,3)
induction = cactus(i,7).Induction_V;%-cactus(i,5).Induction_W;
Induction_diff = interp2(azimuth, span, induction, azimuth_fine, span_fine);

surf(azimuth_fine, span_fine, Induction_diff, 'edgealpha', 0)
xlim([0,360])
ylim([min(span(:,1)),1])
xlabel('Azimuth \theta [deg]')
ylabel('Blade Span [-]')
xticks([0:90:360])
caxis([cmin,cmax]/2)
title('Pitch 10')
view(2)
cbar = colorbar('eastoutside');
cbar.AxisLocation = 'out';
colorbarpos=cbar.Position;
%colorbarpos(3)=colorbarpos(3)*3.75;
colorbarpos(1) = 0.92;
%colorbarpos(4)=colorbarpos(4)*0.3;
ylabel(cbar,'Lateral induction [-]', 'interpreter', 'latex', 'FontSize', 14)
set(cbar,'Position',colorbarpos);
%saveas(VerticalInductionContour, sprintf('figures/Vertical_Ind_Contour_TSR%g.png',tsr(i)), 'png');


% Draft of WES 2024 Figs. 8 and 9 at lambda = 5, beta = 0 (i = 3, j = 5): blade-integrated normal and
% tangential forces of all models incl. URANS (CENER) and PowerFLOW. The CFD forces are normalised with
% F_non_dim_CENER because those simulations used U_inf = 12.5 m/s instead of 12 m/s. Saving is commented
% out here; the published versions come from plots_for_final_publication_production.m.
%% Comparison with CENER and PFlow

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

xlabel('Azimuth \theta [deg]')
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

xlabel('Azimuth \theta [deg]')
% ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 16)
yticklabels([])
xlim([0,360])
ylim([-0.5, 1])
xticks([0:90:360])
yticks([-0.5:0.5:1]);
grid on

% saveas(NormCENERFig, sprintf('figures/Norm_force_CENER.eps'),'epsc');

% Tangential blade forces
% Plots the blade integrated tangential force at upper and lower blade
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

xlabel('Azimuth \theta [deg]')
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

xlabel('Azimuth \theta [deg]')
% ylabel('$\frac{F_T}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 16)
yticklabels([])
xlim([0,360])
ylim([-0.05, 0.20])
yticks([-0.05:0.05:0.20]);
xticks([0:90:360])
grid on

% saveas(TanCENERFig, sprintf('figures/Tan_force_CENER.eps'),'epsc');
% Diagnostic (not in the paper): blade-integrated torque per blade normalised by 0.5*rho*U^2*A_R*R
% (R = 75 m), i.e. a per-blade torque coefficient.
% NOTE: data are taken from the beta = -10 deg case (j = 3) but plotted against the beta = 0 (j = 5) azimuth
% vectors (same 72-step grid for these models), the y-label reads F_N, and both subplot titles say
% 'Upper Blade'. i is still 3 (lambda = 5) from the previous section.
%% Torque Plot
Torquefig = figure('position',[200,200,900,300],'renderer','Painters');
    subplot(1,2,1)
    plot(ac(i,5).Azimuth,dms(i,3).TorqueUpper/(F_non_dim*75),'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
    title('Upper Blade')
    hold on   
    plot(ac(i,5).Azimuth,ac(i,3).TorqueUpper/(F_non_dim*75),'linewidth',1,'displayname','2DAC','color',orange)
    plot(qblade(i,5).Azimuth,qblade(i,3).TorqueUpper/(F_non_dim*75),'linewidth',1,'displayname','QBlade \beta = -10','color',pastel_blue, 'linestyle', '--')
    plot(cactus(i,5).Azimuth(1,:),cactus(i,3).TorqueUpper/(F_non_dim*75),'linewidth',1,'displayname','CACTUS \beta = -10','color',pastel_blue)

    xlabel('Azimuth \theta [deg]')
    ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 14)
    xlim([0,360])
    xticks([0:90:360])
    ylim([-0.07, 0.12])
    grid on

    subplot(1,2,2)

    plot(ac(i,5).Azimuth,dms(i,3).TorqueLower/(F_non_dim*75),'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
    title('Upper Blade')
    hold on
    plot(ac(i,5).Azimuth,ac(i,3).TorqueLower/(F_non_dim*75),'linewidth',1,'displayname','2DAC','color',orange)
    plot(qblade(i,5).Azimuth,qblade(i,3).TorqueLower/(F_non_dim*75),'linewidth',1,'displayname','QBlade \beta = -10','color',pastel_blue, 'linestyle', '--')
    plot(cactus(i,5).Azimuth(1,:),cactus(i,3).TorqueLower/(F_non_dim*75),'linewidth',1,'displayname','CACTUS \beta = -10','color',pastel_blue)

    legend('location',[0.80,0.775,0.1,0.1],'numcolumns',2, 'fontsize', 7)

    xlabel('Azimuth \theta [deg]')
    
 % Diagnostic (not in the paper): blade-integrated streamwise thrust per blade / (0.5 rho U^2 A_R), beta = -10 deg.
 % NOTE: qblade(i,j).ThrustLower is used below, but benchmark_data_storage.m assigns that quantity to
 % blade(i,j).ThrustLower (typo), so the field may be missing in data_structures/qblade.mat.
 %% Thrust plot

Thrustfig = figure('position',[200,200,900,300],'renderer','Painters');
    subplot(1,2,1)
    plot(ac(i,5).Azimuth,dms(i,3).ThrustUpper/(F_non_dim),'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
    title('Upper Blade')
    hold on   
    plot(ac(i,5).Azimuth,ac(i,3).ThrustUpper/(F_non_dim),'linewidth',1,'displayname','2DAC','color',orange)
    plot(qblade(i,5).Azimuth,qblade(i,3).ThrustUpper/(F_non_dim),'linewidth',1,'displayname','QBlade \beta = -10','color',pastel_blue, 'linestyle', '--')
    plot(cactus(i,5).Azimuth(1,:),cactus(i,3).ThrustUpper/(F_non_dim),'linewidth',1,'displayname','CACTUS \beta = -10','color',pastel_blue)

    xlabel('Azimuth \theta [deg]')
    ylabel('$\frac{F_N}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 14)
    xlim([0,360])
    xticks([0:90:360])
    ylim([-0.5, 0.9])
    grid on

    subplot(1,2,2)

    plot(ac(i,5).Azimuth,dms(i,3).ThrustLower/(F_non_dim),'linewidth',1,'displayname','DMS','color',orange, 'linestyle', '--')
    title('Upper Blade')
    hold on
    plot(ac(i,5).Azimuth,ac(i,3).ThrustLower/(F_non_dim),'linewidth',1,'displayname','2DAC','color',orange)
    plot(qblade(i,5).Azimuth,qblade(i,3).ThrustLower/(F_non_dim),'linewidth',1,'displayname','QBlade \beta = -10','color',pastel_blue, 'linestyle', '--')
    plot(cactus(i,5).Azimuth(1,:),cactus(i,3).ThrustLower/(F_non_dim),'linewidth',1,'displayname','CACTUS \beta = -10','color',pastel_blue)

    legend('location',[0.80,0.775,0.1,0.1],'numcolumns',2, 'fontsize', 7)

    xlabel('Azimuth \theta [deg]')