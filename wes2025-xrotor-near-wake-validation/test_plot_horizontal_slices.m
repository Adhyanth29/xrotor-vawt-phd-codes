% test_plot_horizontal_slices.m - EXPLORATORY/TEST script (not a paper figure): lateral profiles of u/U_inf at fixed
% heights z, CACTUS vs. stereo-PIV, for the pitched cases of the 1.5 m lab-scale X-Rotor (WES 2025, Giri Ajay,
% Bensason, De Tavernier, 2025; cf. Sect. 4.2). One figure per (height, pitch): tile 1 = rotor seen from
% downstream (view(90,0)) with the slice line, tiles 2-6 = planes X/D = 0.5, 0.7, 1, 1.4, 1.6 at azimuth 0.
% Inputs (relative to the working directory):
%   data_CACTUS/CACTUS_X_Rotor.mat : struct array CACTUS_X_Rotor(iPhase, iPitch), dimensional paper frame
%      (read through CACTUS_data_corrected.m, which takes INDICES phase_search, pitch_search)
%   Experimental_data_DBensason/stitched_flow_pitched/stitched_flow/Pitch_<deg>_x_<mm>.mat (struct concat_data:
%      x, y, z normalised by R, Ux = u/U_inf)
%   colour.mat, tud.mat
% Output: figures_test/test_pitched_case_vel_slice_z_d_<Z/D>_pitch_<deg>.png (300 dpi).
% NOTE: work-in-progress plot settings - the tile title says 'Y/D' and the green line is drawn at y although the
% slice is at constant z; xlim [0.4 1.2] / ylim [-1 1] look like velocity / position limits while the axes
% show y/D (x axis) and u/U_inf (y axis), so profiles may fall outside the visible window.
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
% Heights of the horizontal profiles in units of R (z/R = 0 ... 0.6, i.e. Z/D = 0 ... 0.3).
zslice_list = 0:0.15:0.6;  %As a function of R


%% Create the geometry render of the X-Rotor
tower_height = 1.5;
tower_diameter = 0.05;
x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, 0, "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);


%% Streamwise velocity slices -- comparison with experiments

path_cactus_mat = 'data_CACTUS/';

%Path for figures
path_figures = 'figures/';

%% Plotting the velocity slice -- all are in a nested loop - each plot corresponds to 1 phase and 1 Y/D location for multiple X/D location

for z_slice = 1:length(zslice_list)
    for pitch_search = 1:length(pitch_list)

        phase_search  = find(phase_list == 0);
        
        
        %Figure starts here
        VelocitySlices = figure('position',[50, 200, 900, 300], Renderer='painters');
        tcl = tiledlayout(1, 6, TileSpacing="tight");
        
        % Tile 1: rotor rendering seen from downstream (view(90,0): camera on +x looking upstream; cross-beam at Z = 0).
        %X-Rotor tile
        ax(1) = nexttile(1);
        surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
        hold on               
        % daspect([1 1 1])
        surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor','k')
        surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor','k')
        
        surf(x_rotor.blade1.x/D,x_rotor.blade1.y/D,x_rotor.blade1.z/D - tower_height/D,'FaceColor','k')
        surf(x_rotor.blade2.x/D,x_rotor.blade2.y/D,x_rotor.blade2.z/D - tower_height/D,'FaceColor','k')
        surf(x_rotor.blade3.x/D,x_rotor.blade3.y/D,x_rotor.blade3.z/D - tower_height/D,'FaceColor','k')
        surf(x_rotor.blade4.x/D,x_rotor.blade4.y/D,x_rotor.blade4.z/D - tower_height/D,'FaceColor','k')
        view(90, 0)
        
        plot3(zeros(10), zslice_list(z_slice)/2*ones(10), linspace(-1,1,10), Color=colour.green)
        zlim([-1, 1])
        ylim([-0.5, 0.5])
        title(sprintf('Y/D = %1.2g', zslice_list(z_slice)/2))

        % Looping through all the X/D planes inside 1 figure
        for planes = 1:length(x_planes)
        
            %Function to get the slices
            % CACTUS lateral profile at height z = (z/R)*R [m], plane X [m]; phase/pitch passed as indices.
            % Returns induced velocities [m/s].
            [X_cactus_sim_data, ] = CACTUS_data_corrected(phase_search, zslice_list(z_slice)*D/2, x_planes(planes)/1000,  'X-type', 'z/R', path_cactus_mat, pitch_search);
            
            %% Read the corresponding file of the experiments -- 0 pitch only
            folder_exp = 'Experimental_data_DBensason/stitched_flow_pitched/stitched_flow/';
            
            load(sprintf(append(folder_exp,'Pitch_%g_x_%g.mat'),pitch_list(pitch_search), x_planes(planes)));
            
            % Get the corresponding slice location
            % PIV points on the line z/R = zslice_list(z_slice) (exact match).
            mask = concat_data.z == zslice_list(z_slice);
            
            %Applying mask to all the experimental variables
            x_exp = concat_data.x(mask);
            y_exp = concat_data.y(mask);
            % z_exp = concat_data.z(mask);
            U_exp = concat_data.Ux(mask);
        
            %% Converting induced velocity to field velocity value
            X_cactus_sim_data.U = X_cactus_sim_data.U + U;   %% Adding freestream component to get the total streamwise velocity in the field
            
           
            %% Plotting the velocity slices in a loop to vary the X/D location
            ax(planes+1) = nexttile(planes+1);
            % CACTUS: y/D vs. u/U_inf; PIV: y/R / 2 = y/D vs. Ux (already u/U_inf).
            plot(X_cactus_sim_data.y/D, X_cactus_sim_data.U/U, '-', Color=colour.orange, DisplayName='CACTUS')
            hold on
            plot(y_exp/2, U_exp, '--', Color=tud.turquoise, DisplayName='Experiment')
            daspect([1 1 1])
            xlim([0.4, 1.2])
            ylim([-1, 1])
            title(sprintf('X/D = %1.2g', x_planes(planes)/D/1000));
        
            if planes == length(x_planes)
                legend(Location='best')
            end
        end
        title(tcl, sprintf('Pitch = %g', pitch_list(pitch_search)));

        exportgraphics(VelocitySlices, sprintf('figures_test/test_pitched_case_vel_slice_z_d_%g_pitch_%g.png',zslice_list(z_slice)/2, pitch_list(pitch_search)), Resolution=300);
    end
end
