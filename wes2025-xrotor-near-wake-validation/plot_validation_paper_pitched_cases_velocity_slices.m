% plot_validation_paper_pitched_cases_velocity_slices.m - vertical profiles of u/U_inf, CACTUS vs. stereo-PIV, in
% the near wake of the 1.5 m lab-scale X-Rotor with upper-blade pitch offsets. Produces WES 2025 Fig. 11
% (Giri Ajay, Bensason, De Tavernier, Wind Energ. Sci. 10, 1829-1847): one figure per lateral position
% Y/D (-0.125, 0, 0.25; the paper shows -0.125 and 0.25), 3 x 5 tiles = pitch beta = -10, 0, +10 deg (rows) x
% planes X/D = 0.5, 0.7, 1, 1.4, 1.6 (columns), azimuth theta = 0 only, u/U_inf vs. Z/D, with a rotor inset.
% Inputs (relative to the working directory):
%   data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/CACTUS_X_Rotor_azimuth_0_pitch_<deg>.mat
%   Experimental_data_DBensason/stitched_flow_pitched/stitched_flow/Pitch_<deg>_x_<mm>.mat : PIV planes of
%      Bensason et al. (2024), struct concat_data with fields x, y, z (normalised by R) and Ux (u/U_inf)
%   colour.mat, tud.mat
% Depends on: CACTUS_data_discrete.m, create_XROTOR_3D.m (+ NACA0018.xlsx).
% Output: figures_publication/vel_pitched_slice_y_d_<Y/D>_updated.pdf (600 dpi).
% Same structure as plot_velocity_slices.m (pitch replaces azimuth as the row variable).
%% Script to do the plots for the case with the pitch offsets

clear all

%% Load the colour stuff

load colour.mat
load tud.mat

% Case constants (WES 2025 Table 1); chord, time_step and tsr are not used below.
%% Load constants
D = 1.5;
U = 4;
chord = 0.075;
time_step = 144;
phase_list = 0;   %% The pitched cases were only done for 1 phase
pitch_list = -10:10:10;
tsr = 4;

%% Loading the planes conducted in the experiments
% PIV plane positions X [mm] -> X/D = 0.5, 0.7, 1.0, 1.4, 1.6.
x_planes = [750, 1050, 1500, 2100, 2400];    % This is in mm (which should be converted as and when required)
% Lateral profile positions in units of R (y/R = 2*Y/D), i.e. Y/D = -0.125, 0, 0.25.
yslice_list = 2*[-0.125, 0, 0.25];  %As a function of D


%% Create the geometry render of the X-Rotor
tower_height = 1.5;
tower_diameter = 0.05;
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, 0, "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);


%% Streamwise velocity slices -- comparison with experiments

path_cactus_mat = 'data_CACTUS_discrete_dynamic_stall_72_azimuth_updated/';

%Path for figures
path_figures = 'figures_publication/';

%% Plotting the velocity slice -- all are in a nested loop - each plot corresponds to 1 phase and 1 Y/D location for multiple X/D location

% One figure per lateral position; for the last one (Y/D = 0.25) left labels/legend are hidden (white) so
% that it can be placed next to the first one as in Fig. 11.
for y_slice = 1:length(yslice_list)

    %Figure starts here
    VelocitySlices = figure('position',[50, 100, 475, 500], Renderer='painters');
    tcl = tiledlayout(length(pitch_list), length(x_planes), TileSpacing="tight", Padding="tight");

    for pitch_search = 1:length(pitch_list)

        phase_search  = find(phase_list == 0);
        
        % Looping through all the X/D planes inside 1 figure
        for planes = 1:length(x_planes)
        
            %Function to get the slices
            % CACTUS profile along Z at y = Y/D*D [m], plane X [m], theta = 0, pitch beta. Returns induced velocities [m/s].
            [X_cactus_sim_data, ] = CACTUS_data_discrete(phase_list(phase_search), yslice_list(y_slice)*D/2, x_planes(planes)/1000,  'X-type', 'y/R', path_cactus_mat, pitch_list(pitch_search));
            
            %% Read the corresponding file of the experiments -- 0 pitch only
            folder_exp = 'Experimental_data_DBensason/stitched_flow_pitched/stitched_flow/';
            
            % Loads struct concat_data of the pitched PIV campaign for this pitch and plane.
            load(sprintf(append(folder_exp,'Pitch_%g_x_%g.mat'),pitch_list(pitch_search), x_planes(planes)));
            
            % Get the corresponding slice location
            % PIV points on the line y/R = yslice_list(y_slice) (exact match of the stitched-grid coordinate).
            mask = concat_data.y == yslice_list(y_slice);
            
            %Applying mask to all the experimental variables
            x_exp = concat_data.x(mask);
            % y_exp = y_exp(mask);
            z_exp = concat_data.z(mask);
            U_exp = concat_data.Ux(mask);
        
            %% Converting induced velocity to field velocity value
            X_cactus_sim_data.U = X_cactus_sim_data.U + U;   %% Adding freestream component to get the total streamwise velocity in the field
            
           
            %% Plotting the velocity slices in a loop to vary the X/D location
            ax = nexttile(tcl);
            plot(X_cactus_sim_data.U/U, X_cactus_sim_data.z/D, '-', Color=colour.orange, DisplayName='CACTUS', LineWidth=1.25)
            hold on
            % PIV: z/R / 2 = Z/D; Ux is already u/U_inf.
            plot(U_exp, z_exp/2, 'o-', Color=tud.dark_blue, DisplayName='Exp', MarkerFaceColor=tud.dark_blue, MarkerSize=2, MarkerIndices=1:15:length(U_exp))
            daspect([1 1 1])
            if planes == 1 && pitch_search == 1
                L = legend('orientation', 'horizontal', 'NumColumns', 2, 'AutoUpdate','off');
                L.Layout.Tile = 'north';

                if y_slice == length(yslice_list)
                    set(L,'visible','off')
                end
                
                % Rectangle in the lower-left corner of the first tile (u/U_inf 0.4-0.8, Z/D -0.75 to -0.22); it appears to be the frame of the X-Rotor inset placed there.
                rectangle('Position',[0.4,-0.75,0.4,0.53],'FaceColor','none','EdgeColor',tud.dark_blue,'LineWidth',1.3)
            end
            xlim([0.4, 1.2])
            ylim([-0.75, 0.75])
            xticks([0.4:0.2:1])
            yticks([-0.75:0.5:0.75])
            set(ax,'TickLabelInterpreter', 'latex', 'FontSize', 9)
            x = 1:10;
            grid on

            %Plotting the tips and struts
            % Blade-tip heights: upper tip Z/D = 1*cos(30 deg)/1.5 = 0.5774, lower tip Z/D = -0.65*cos(50 deg)/1.5 = -0.2785.
            yline(0.5774, 'Color', [0.6, 0.7, 0.4, 0.5], 'LineWidth', 0.8, 'LineStyle', '-.'); %Upper tip
            yline(-0.2785, 'Color', [0.6, 0.7, 0.4, 0.5], 'LineWidth', 0.8, 'LineStyle', '-.'); %lower tip

            if planes == 1
                m = ylabel(sprintf('$ \\beta = %g^\\circ $',pitch_list(pitch_search)), Interpreter='latex', FontSize=12);
                if y_slice == length(yslice_list)
                    m.Color = 'w';
                    ax.YAxis.TickLabelColor = 'w';
                end
            else
                yticklabels("")
            end
            if pitch_search == 1
                title(sprintf('X/D = %1.2g', x_planes(planes)/D/1000), FontSize=9, Interpreter='latex');
            end
            if pitch_search ~= length(pitch_list)
                xticklabels("")
            end

            
            %% Adding the inset image inside the first tile for the X-Rotor
            % with pitch offset
            % Inset in the first tile: X-Rotor rendering seen from downstream (view(90,0): camera on the +x axis looking upstream, +Y to the right) with the profile line in green.
            if planes == 1 && pitch_search == 1
                x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);
                %X-Rotor tile
                ax_inset = axes('Position',[0.16 0.665 .0785 .0785]);
                set(get(ax_inset, 'XAxis'), 'Visible', 'off');
                set(get(ax_inset, 'YAxis'), 'Visible', 'off');
                box off
                ax_inset.BoxStyle = 'full';
                set(ax_inset, 'layer', 'top')
            
                hold(ax_inset, 'on');     
                set(ax_inset, 'XColor', 'none','YColor','none', 'ZColor', 'none')
                grid off
                daspect([1 1 1])
                surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
                surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor','k')
                surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor','k')
                
                surf(x_rotor.blade1.x/D,x_rotor.blade1.y/D,x_rotor.blade1.z/D - tower_height/D,'FaceColor','k')
                surf(x_rotor.blade2.x/D,x_rotor.blade2.y/D,x_rotor.blade2.z/D - tower_height/D,'FaceColor','k')
                surf(x_rotor.blade3.x/D,x_rotor.blade3.y/D,x_rotor.blade3.z/D - tower_height/D,'FaceColor','k')
                surf(x_rotor.blade4.x/D,x_rotor.blade4.y/D,x_rotor.blade4.z/D - tower_height/D,'FaceColor','k')
                view(90, 0)
                
                plot3(zeros(10), yslice_list(y_slice)/2*ones(10), linspace(-0.75,0.75,10), Color=tud.dark_green, LineWidth=1.25)
                zlim([-0.75, 0.75])
                ylim([-0.5, 0.5])
                xticklabels("")
                yticklabels("")
                zticklabels("")
            end
            
            set(ax,'GridLineStyle','--', 'GridAlpha', 0.15)
        end
        tcl_label = ylabel(tcl, 'Z/D [-]', 'interpreter', 'latex');
        if y_slice == length(yslice_list)
            tcl_label.Color = 'w';
        end
        xlabel(tcl, '$u/U_{\infty}$ [-]', 'interpreter', 'latex', fontsize = 12)
    end

    exportgraphics(VelocitySlices, sprintf('figures_publication/vel_pitched_slice_y_d_%g_updated.pdf',yslice_list(y_slice)/2), Resolution=600);
end
