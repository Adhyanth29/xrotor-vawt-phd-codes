% plot_velocity_slices.m - vertical profiles of the streamwise velocity u/U_inf, CACTUS vs. stereo-PIV, for the
% non-pitched 1.5 m lab-scale X-Rotor. Produces WES 2025 Fig. 8 (Giri Ajay, Bensason, De Tavernier, Wind Energ.
% Sci. 10, 1829-1847): one figure per lateral position Y/D (-0.125, 0, 0.25; the paper shows -0.125 and 0.25),
% 4 x 4 tiles = azimuths theta = 0, 45, 90, 135 deg (rows) x planes X/D = -0.27, 0.067, 0.27, 0.43 (columns),
% u/U_inf on the horizontal axis vs. Z/D, with an X-Rotor inset showing the profile location.
% Inputs (relative to the working directory):
%   data_CACTUS_discrete_dynamic_stall_72_azimuth/CACTUS_X_Rotor_azimuth_<deg>_pitch_0.mat (convert_CACTUS_csv_mat.m)
%   Experimental_data_DBensason/Stitched_flow_fields_share/Phase_<deg>_x_<mm>.txt : stitched PIV planes
%      (Bensason et al. 2023); columns used: 1-3 x, y, z normalised by R (the code divides by 2 to get /D),
%      4 u/U_inf, 7 streamwise vorticity (read but unused here)
%   colour.mat, tud.mat : colour structs
% Depends on: CACTUS_data_discrete.m, create_XROTOR_3D.m (+ NACA0018.xlsx).
% Output: figures_publication/vel_slice_y_d_<Y/D>_updated.pdf (folder must exist).
%% Plots to show the slices of velocity between CACTUS and experiments

clear all

%% Load the colour stuff

load colour.mat
load tud.mat

% Case constants (WES 2025 Table 1).
%% Load constants
D = 1.5;  % rotor (tip) diameter D [m]
U = 4;  % freestream velocity U_inf [m/s]
time_step = 72;  % CACTUS time steps per revolution [-] (unused below)
phase_list = 0:5:135;  % This is the azimuthal resolution at which the data is saved
pitch_list = -10:10:10;  % upper-blade pitch offsets beta [deg]; only 0 is plotted here
tsr = 4;  % tip-speed ratio lambda [-] (unused below)
rev = 9; %We are taking the values from the 9th revolution. 
% inset_loc: unused below.
inset_loc = [0.725, 0.5, 0.27, 0.045]; % Location set to do the plot inside the other plots

%% Loading the planes conducted in the experiments
% PIV plane positions X [mm] -> X/D = -0.267, 0.067, 0.267, 0.433
x_planes = [-400, 100, 400, 650];    % This is in mm (which should be converted as and when required)
% lateral profile positions y/R (= 2*Y/D), i.e. Y/D = -0.125, 0, 0.25
yslice_list = 2*[-0.125, 0, 0.25];  %As a function of D


%% Create the geometry render of the X-Rotor
tower_height = 1.5;
tower_diameter = 0.05;
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, 0, "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

%% Streamwise velocity slices -- comparison with experiments

path_cactus_mat = 'data_CACTUS_discrete_dynamic_stall_72_azimuth/';

%Path for figures
path_figures = 'figures_publication/';

%% Plotting the velocity slice -- all are in a nested loop - each plot corresponds to 1 phase and 1 Y/D location for multiple X/D location

% One figure per lateral position. For the last one (Y/D = 0.25) the left labels and the legend are made
% white/invisible so that it can be placed to the right of the Y/D = -0.125 figure as in Fig. 8.
for y_slice = 1:length(yslice_list)
% for y_slice = 1:1
    %Figure starts here
    VelocitySlices = figure('position',[50, 100, 500, 800], Renderer='painters');
    tcl = tiledlayout(4, 4, TileSpacing="tight", Padding="tight");

    % Every 9th entry of phase_list (indices 1, 10, 19, 28) -> theta = 0, 45, 90, 135 deg, the PIV azimuths.
    for phase_search = 1:(length(phase_list)-1)/3:length(phase_list)
        pitch_search  = find(pitch_list == 0);
        % Looping through all the X/D planes inside 1 figure
        for planes = 1:length(x_planes)
        
            %Function to get the slices
            % CACTUS profile along Z at y = Y/D*D [m], at plane X [m], azimuth theta, pitch 0. Returns induced velocities [m/s].
            [X_cactus_sim_data, ] = CACTUS_data_discrete(phase_list(phase_search), yslice_list(y_slice)*D/2, x_planes(planes)/1000,  'X-type', 'y/R', path_cactus_mat, pitch_list(pitch_search));
            
            %% Read the corresponding file of the experiments -- 0 pitch only
            folder_exp = 'Experimental_data_DBensason/Stitched_flow_fields_share/';
            
            file_exp = sprintf('Phase_%g_x_%g.txt', phase_list(phase_search), x_planes(planes));
            exp = readmatrix(fullfile(folder_exp,file_exp));
            x_exp = exp(:,1);
            y_exp = exp(:,2);
            z_exp = exp(:,3);
            U_exp = exp(:,4);
            Vortx_exp = exp(:,7);
            
            % Get the corresponding slice location
            % Select the PIV points on the line y/R = yslice_list(y_slice) (exact match of the stitched-grid coordinate).
            mask = y_exp == yslice_list(y_slice);
            
            %Applying mask to all the experimental variables
            x_exp = x_exp(mask);
            % y_exp = y_exp(mask);
            z_exp = z_exp(mask);
            U_exp = U_exp(mask);
        
            %% Converting induced velocity to field velocity value
            X_cactus_sim_data.U = X_cactus_sim_data.U + U;   %% Adding freestream component to get the total streamwise velocity in the field
            
           
            %% Plotting the velocity slices in a loop to vary the X/D location
            ax = nexttile(tcl);
            plot(X_cactus_sim_data.U/U, X_cactus_sim_data.z/D, '-', Color=colour.orange, DisplayName='CACTUS', LineWidth=1.25)
            hold on
            plot(U_exp, z_exp/2, 'o-', Color=tud.dark_blue, DisplayName='Exp', MarkerFaceColor=tud.dark_blue, MarkerSize=2, MarkerIndices=1:15:length(U_exp))  % PIV: z/R / 2 = Z/D; U_exp is already u/U_inf
            daspect([1 1 1])
            if planes == 1 && phase_search == 1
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
            x = 1:10;  % unused
            grid on

            %Plotting the tips and struts
            % Blade-tip heights: upper tip Z/D = 1*cos(30 deg)/1.5 = 0.5774, lower tip Z/D = -0.65*cos(50 deg)/1.5 = -0.2785.
            yline(0.5774, 'Color', [0.6, 0.7, 0.4, 0.5], 'LineWidth', 0.8, 'LineStyle', '-.'); %Upper tip
            yline(-0.2785, 'Color', [0.6, 0.7, 0.4, 0.5], 'LineWidth', 0.8, 'LineStyle', '-.'); %lower tip

            if planes == 1
                m = ylabel(sprintf('$ \\theta = %g^\\circ $', phase_list(phase_search)), Interpreter='latex', FontSize=12);
                if y_slice == length(yslice_list)
                    m.Color = 'w';
                    ax.YAxis.TickLabelColor = 'w';
                end
            else
                yticklabels("")
            end
            if phase_search == 1
                title(sprintf('X/D = %1.2g', x_planes(planes)/D/1000), FontSize=10, Interpreter='latex');
            end
            if phase_search ~= length(phase_list)
                xticklabels("")
            end

            
            %% Adding the inset image inside the first tile for the X-Rotor
            % with phases
            % Inset in the first tile: X-Rotor rendering seen from downstream (view(90,0): camera on the +x axis looking upstream, +Y to the right) with the profile line in green.
            if planes == 1 && phase_search == 1
                x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, phase_list(phase_search), "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);
                %X-Rotor tile
                ax_inset = axes('Position',[.165 0.735 .0725 .0725]);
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

    exportgraphics(VelocitySlices, sprintf('figures_publication/vel_slice_y_d_%g_updated.pdf',yslice_list(y_slice)/2));
end