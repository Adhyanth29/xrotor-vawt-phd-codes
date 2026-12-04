% convert_cactus_loads_to_femap_input_files.m - converts CACTUS blade-element loads of the full-scale X-Rotor
% into per-element load time series for a FEMAP structural (finite-element) model, as part of the aero-elastic
% modelling work of the XROTOR H2020 project (aero-elastic model deliverables).
% Input : CACTUS_results/xrotor_U12_TSR50_pitch_0_ElementData.csv (U_inf = 12 m/s, lambda = 5, beta = 0 deg).
%         Columns used (CACTUS ElementData): 1 = normalised time [-], 2 = theta [rad] (cumulative), 3 = blade,
%         4 = element, 5 = revolution, 26/27/28 = element force coefficients Fx, Fy, Fz [-] (CACTUS axes,
%         y = rotation axis; normalisation as defined by CACTUS).
% Output: CACTUS_loads_for_FEMAP/xrotor_U12_TSR50_pitch_0_blade_<b>_element_<j>.csv for blades b = 1, 2 and
%         elements j = 1..max(element) (each 'blade' = one upper + one lower blade, elements run over both),
%         header 'Time(-), Theta(deg), Fx(-), Fy(-), Fz(-)', one row per time step of the last revolution,
%         Theta in deg within that revolution (0-360). Loads are still NON-DIMENSIONAL (see the author's note).
% Read by femap_read_apply_loads.py (NOTE: that script expects a file name without '_blade_<b>_').
%% Code to generate CACTUS load inputs for X-ROTOR for FEMAP model
clear all

%% Read the file

filename = sprintf('CACTUS_results/xrotor_U12_TSR50_pitch_0_ElementData.csv');

data = readmatrix(filename);

time = data(:,1);  % normalised time [-]
theta = data(:,2);  % azimuth theta as written by CACTUS [rad], cumulative over revolutions
blade = data(:,3);
element = data(:,4);
rev = data(:,5);  % revolution number
fx = data(:,26);  % element force coefficient, CACTUS x (streamwise) [-]
fy = data(:,27);  % element force coefficient, CACTUS y (vertical / rotation axis) [-]
fz = data(:,28);  % element force coefficient, CACTUS z (lateral) [-]

% I WILL HAVE TO DIMENSIONALISE THIS DATA INPUT AT SOME POINT. CURRENTLY IT
% IS WRITTEN INTO THE FILE NON-DIMENSIONALLY, BUT FEMAP NEEDS DIMENSIONAL
% DATA
% Case parameters (not yet used: intended for dimensionalising the loads)
U = 12;
tsr = 5;
pitch = 0;

%% Masking to only contain the last revolution values

mask = rev == max(rev);  % keep the last revolution only
rev = rev(mask);
theta = theta(mask);
element = element(mask);
blade = blade(mask);
time = time(mask);
fx = fx(mask);
fy = fy(mask);
fz = fz(mask);

%% Writing the values to file

% One output file per element and blade
for j = 1:max(element)
    
    %To write entries for blade 1 (upper and lower combined)
    mask_el = element == j & blade == 1;
    theta_el = theta(mask_el);
    time_el = time(mask_el);
    fx_el = fx(mask_el);
    fy_el = fy(mask_el);
    fz_el = fz(mask_el);
    
    
    filename_destination = sprintf('CACTUS_loads_for_FEMAP/xrotor_U12_TSR50_pitch_0_blade_1_element_%g.csv', j);

    fileid = fopen(filename_destination, 'w');

    title = sprintf('Time(-), Theta(deg), Fx(-), Fy(-), Fz(-)\n');
    fprintf(fileid, title);
    
    for i = 1:length(time_el)
        lines = sprintf('%0.6f, %0.6f, %0.6f, %0.6f, %0.6f\n', time_el(i), rad2deg(theta_el(i))-(360*(rev(1)-1)), fx_el(i), fy_el(i), fz_el(i));  % theta converted to deg and reduced to the current revolution: theta - 360*(rev - 1)
        fprintf(fileid, lines);
    end
    fclose(fileid); 
    
    %To write entries for blade 2 (upper and lower combined)
    mask_el = element == j & blade == 2;
    theta_el = theta(mask_el);
    time_el = time(mask_el);
    fx_el = fx(mask_el);
    fy_el = fy(mask_el);
    fz_el = fz(mask_el);
    
    
    filename_destination = sprintf('CACTUS_loads_for_FEMAP/xrotor_U12_TSR50_pitch_0_blade_2_element_%g.csv', j);

    fileid = fopen(filename_destination, 'w');

    title = sprintf('Time(-), Theta(deg), Fx(-), Fy(-), Fz(-)\n');
    fprintf(fileid, title);
    
    for i = 1:length(time_el)
        lines = sprintf('%0.6f, %0.6f, %0.6f, %0.6f, %0.6f\n', time_el(i), rad2deg(theta_el(i))-(360*(rev(1)-1)), fx_el(i), fy_el(i), fz_el(i));
        fprintf(fileid, lines);
    end
    fclose(fileid); 
end