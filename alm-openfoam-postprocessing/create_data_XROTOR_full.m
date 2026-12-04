% create_data_XROTOR_full.m
% Builds the wake-plane data structures of the full-scale X-Rotor ALM simulations (D = 150 m, U_inf = 12 m/s,
% blade pitch offsets beta = -10, 0, +10 deg). Original purpose: WindTech 2023 conference plots; the cross-stream
% planes X/D = 1, 3, 5, 7 are the same set shown in the TORQUE 2024 paper (H vs X wake recovery).
% Simulations: turbinesFoam ALM with the coned-blade modification (now merged into the main turbinesFoam repository,
% github.com/turbinesFoam/turbinesFoam) in OpenFOAM, pimpleFoam URANS with k-epsilon; planes sampled
% and exported to CSV with ParaView.
%
% Expected inputs (relative to the working folder):
%   X_rotor_full/Xrotor_P<beta>/xrotor_Re1.5e7_xd_<n>.csv  cross-stream (YZ) plane at X/D = n, n = 1, 3, 5, 7
%   X_rotor_full/Xrotor_P<beta>/xrotor_Re1.5e7_zh_1.csv    horizontal (XY) plane at fixed Z ('zh_1': height not
%                                                          documented here)
%   P<beta> = blade pitch offset [deg] (positive = leading edge towards the rotation axis); Re1.5e7 = chord Reynolds
%   number of the polars. CSV columns: see ReadALM_X.m / ReadALM_X_xyplanes.m.
%   Only the upper blades are pitched in these WindTech 2023 cases (confirmed by the author); the folder name carries
%   no lower-blade tag (cf. Phys. Fluids 2024, Sec. I: "only the upper blades are pitched" in the earlier work).
% Outputs: data_structures/{x, x_vertical, yq, zq, y_quiver, z_quiver, xq_vertical, yq_vertical}.mat and colour.mat;
% read by plotting_ALM_full.m.
%
% Struct x(i,j): i = downstream plane (X/D = loc(i)), j = pitch case (beta = pitch(j)).
% Struct x_vertical(j): horizontal XY plane for pitch case j, resampled on (xq_vertical, yq_vertical).
% Fields filled from the reader (values at the scattered CSV sample points, column vectors):
%   U, V, W   time-averaged velocity components [m/s]; X streamwise, Y lateral (Y>0 windward, Y<0 leeward), Z vertical
%   epsilon   time-averaged turbulence dissipation rate of the k-epsilon closure [m^2/s^3] (NOT the ALM kernel width)
%   k         modelled turbulence kinetic energy [m^2/s^2]
%   nut       eddy viscosity nu_t [m^2/s] (only where the call requests it, see NOTE on the reader signature)
%   p         pressure as written by pimpleFoam, i.e. kinematic pressure p/rho [m^2/s^2]
%   X, Y, Z   sample-point coordinates [m] (dimensional, rotor-centred as set up in the case)
% Fields added here:
%   F_*       scatteredInterpolant objects (linear; default linear extrapolation outside the sampled points)
%   uq,vq,wq  velocities resampled on the regular grid [m/s] (other '*q' fields likewise for k, epsilon, nut, p)
%   vortq     streamwise vorticity omega_x = dW/dY - dV/dZ [1/s] from MATLAB curl on the regular (Y,Z) grid
%   v_quiver, w_quiver  in-plane velocities on the coarse quiver grid [m/s] (arrow overlays)
% Time averaging is done inside the reader: only snapshots with export time-step index > timestep_mask are used,
% consecutive snapshots are averaged pairwise and weighted by their time interval (start-up transient discarded).
% Points outside |Y| < 1.5D and |Z| < 1.5D (ABL readers: 0 < Z < 2.5D) are dropped by the reader.
% All coordinates stay dimensional [m]; the plotting scripts normalise by D and U_inf.
% Depends on: ReadALM_X.m, ReadALM_X_xyplanes.m.
% How to run: execute as a script from ALM-OpenFOAM/Adhyanth_cases (reader functions ReadALM_*.m live there;
% relative output folders must already exist, otherwise save() fails). Starts with 'clear all'.
%% Code to read the ALM + OpenFOAM data for the full-scale turbines - WindTech2023 Conference plots
clear all

%% Variables
D = 150;  % rotor diameter at the blade tips [m] (full-scale X-Rotor)
U = 12;  % freestream velocity U_inf [m/s] (not used further in this script)
timestep_mask = 7;  % readers average only snapshots with time-step index > 7 (start-up transient removed)
%%
% To read the X data
loc = 1:2:7;  % plane numbers in the CSV names: X/D = 1, 3, 5, 7
pitch = -10:10:10;  % blade pitch offsets beta [deg]
% Loop over cross-stream planes (i) and pitch cases (j).
for i = 1:4
    for j = 1:3
        filename = sprintf('X_rotor_full/Xrotor_P%g/xrotor_Re1.5e7_xd_%g.csv',pitch(j),loc(i));
        % NOTE: the current ReadALM_X.m returns 10 outputs [U,V,W,epsilon,k,nut,p,X,Y,Z]; this call requests 9
        % (no nut). With the current reader, nut would be stored in .p, p in .X, X in .Y and Y in .Z. The script
        % was presumably run with an earlier 9-output version of the reader; check the signature before re-running.
        [x(i,j).U, x(i,j).V, x(i,j).W, x(i,j).epsilon, x(i,j).k, x(i,j).p, x(i,j).X, x(i,j).Y, x(i,j).Z] = ReadALM_X(filename, D, timestep_mask);

    end
end

% Horizontal XY plane per pitch case, read with ReadALM_X_xyplanes (keeps -1.5D < X < 10D, |Y| < 1.5D;
% returns 9 outputs without nut, so this call matches its signature).
for j = 1:3
        filename = sprintf('X_rotor_full/Xrotor_P%g/xrotor_Re1.5e7_zh_1.csv',pitch(j));
        [x_vertical(j).U, x_vertical(j).V, x_vertical(j).W, x_vertical(j).epsilon, x_vertical(j).k, x_vertical(j).p, x_vertical(j).X, x_vertical(j).Y, x_vertical(j).Z] = ReadALM_X_xyplanes(filename, D, timestep_mask);

end


%% Creating interpolant and storing with data structure

% F_* = scatteredInterpolant objects f(Y,Z) built on the scattered CSV points; stored in the struct so the
% plotting scripts can resample other locations.
for i = 1:4
    for j = 1:3

        %Intepolating data of XRotor to be used in custom mesh grid.
        x(i,j).F_u = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).U);
        x(i,j).F_v = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).V);
        x(i,j).F_w = scatteredInterpolant(x(i,j).Y, x(i,j).Z, x(i,j).W);
    end
end

% XY plane: interpolants in (X,Y).
for j = 1:3

        %Intepolating data of XRotor XY plane to be used in custom mesh grid.
        x_vertical(j).F_u = scatteredInterpolant(x_vertical(j).X, x_vertical(j).Y, x_vertical(j).U);
        x_vertical(j).F_v = scatteredInterpolant(x_vertical(j).X, x_vertical(j).Y, x_vertical(j).V);
        x_vertical(j).F_w = scatteredInterpolant(x_vertical(j).X, x_vertical(j).Y, x_vertical(j).W);
end

%% Creating custom meshgrid and interpolating values for the new meshgrid

%Mesh grid - common for both rotors
yq = -1.5*D:0.005*D:1.5*D;  % lateral grid -1.5D..1.5D in steps of 0.005D (601 points) [m]
zq = -1.5*D:0.005*D:1.5*D;  % vertical grid, same range and spacing [m] (Z = 0 at the cross-beam / blade root)
[yq, zq] = meshgrid(yq, zq);  % 601 x 601 grid: rows follow Z, columns follow Y

%Mesh grid for quiver plots overlay - common for both rotors
y_quiver = -1.5*D: 0.125*D: 1.5*D;  % coarse 0.125D grid (25 points) for quiver arrows [m]
z_quiver = -1.5*D: 0.125*D: 1.5*D;
[y_quiver, z_quiver] = meshgrid(y_quiver, z_quiver);

for i = 1:4
    for j = 1:3

        %Creating new velocities based on mesh grid
        x(i,j).uq = x(i,j).F_u(yq, zq);
        x(i,j).vq = x(i,j).F_v(yq, zq);
        x(i,j).wq = x(i,j).F_w(yq, zq);
        [x(i,j).vortq, ] = curl(yq, zq, x(i,j).vq, x(i,j).wq);  % omega_x = dW/dY - dV/dZ [1/s]
        

        %Creating v and w values for both rotors with interpolant
        x(i,j).v_quiver = x(i,j).F_v(y_quiver, z_quiver);
        x(i,j).w_quiver = x(i,j).F_w(y_quiver, z_quiver);
        
    end
end

%% Meshgrid for the XY planes for vertical momentum inflow analysis
xq_vertical = -1.5*D:0.05*D:10*D;  % streamwise grid -1.5D..10D in steps of 0.05D [m]
yq_vertical = -1.5*D:0.005*D:1.5*D;  % lateral grid -1.5D..1.5D in steps of 0.005D [m]

[xq_vertical, yq_vertical] = meshgrid(xq_vertical, yq_vertical);

for j = 1:3

        %Creating new velocities based on mesh grid
        x_vertical(j).uq = x_vertical(j).F_u(xq_vertical, yq_vertical);
        x_vertical(j).vq = x_vertical(j).F_v(xq_vertical, yq_vertical);
        x_vertical(j).wq = x_vertical(j).F_w(xq_vertical, yq_vertical);
        
end



%% Save the data as structures
% Outputs for plotting_ALM_full.m. NOTE: create_data_XROTOR_full_3xinline.m and create_data_structures_ALM.m
% save to the same data_structures/ file names (e.g. x.mat), so the script run last wins.
save('data_structures/x.mat', 'x');
save('data_structures/x_vertical.mat', 'x_vertical');
save('data_structures/yq.mat', 'yq');
save('data_structures/zq.mat', 'zq');
save('data_structures/y_quiver.mat', 'y_quiver');
save('data_structures/z_quiver.mat', 'z_quiver');
save('data_structures/xq_vertical.mat', 'xq_vertical');
save('data_structures/yq_vertical.mat', 'yq_vertical');

% Colour palette (hex strings or RGB triplets) shared by the plotting scripts; saved to colour.mat in the
% working folder (overwritten by every create_* script).
%% Create colour scheme
colour.grey = [0.35, 0.35, 0.35];
colour.cyan = '#00A6D6';
colour.dark_blue = '#0066a2';
colour.light_blue = '#82d7c6';
colour.green = '#00a390';
colour.light_green = '#99d28c';
colour.red = '#c3312f';
colour.orange = '#fd8d3c';
colour.light_orange = '#fdd0a2';
colour.yellow = '#f1be3e';
colour.sea_blue = '#f2fbff';
colour.tiffany_blue = '#00ADBE';
colour.sapphire = '#0F6988';
colour.cetacean = '#031944';
colour.pastel_green = '#33a02c';
colour.pastel_blue = '#2171b5';
colour.pastel_light_blue = '#9ecae1';
colour.pastel_light_green = '#b2df8a';
colour.pastel_dark_blue = '#08306b';
colour.purple = '#8da0cb';
save('colour.mat', 'colour');