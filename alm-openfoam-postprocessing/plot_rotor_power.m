% plot_rotor_power.m - bar charts of the rotor-averaged power coefficient C_P and thrust coefficient C_T of each
% X-Rotor in a three-turbine inline ALM array (turbines at X = 0, 4D, 8D) for upper-blade pitch -10/0/+10 deg
% (lower blades pitched +10 deg in all three cases), followed by C_P/C_T of a single full-scale X-Rotor.
% Not linked to a publication (exploratory array study).
% Inputs : turbinesFoam postProcessing output of the case folders listed in pitch_filepath (relative paths, run
%          from the Adhyanth_cases folder): postProcessing/turbines/0/turbine<n>.csv and
%          postProcessing/actuatorLineElements/0/turbine<n>.blade<b>.element<k>.csv.
% Outputs: figure 1 (C_P bars) and figure 2 (C_T bars); struct x for the single-rotor case. Nothing saved.
% Depends on: calculate_xrotor_power_thrust_from_cl_cd.m (array), calculate_power_xrotor.m (single rotor). Both
% integrate the turbinesFoam element forces: C_Q = Q/(0.5 rho U^2 A R) with A = 12870 m^2, R = 75 m,
% C_P = lambda C_Q, C_T = T/(0.5 rho U^2 A). NOTE: in their current form these helpers reference index masks
% that are commented out (array helper) or select an empty time window (time > 540 & time <= 450, single-rotor
% helper), so they may need editing before this script runs (see the NOTES in those two helpers' headers).
% NOTE: in both helpers the moment sums fx_sum, fy_sum are not reset between the upper- and lower-blade loops, so
% the 'lower' torque already contains the upper-blade part and torque = 2*lower + 2*upper counts the upper blades
% twice; the element radius is taken as 25 + 0.5*z (upper) and 25 + 0.766*|z| (lower) with z = column 5 of the
% element file. Check the helpers before using C_P / C_Q from this script quantitatively.
%% Code to plot the Cp of turbine array with and without pitch
clear all

%% Constants
% Operating point of the array simulations (tsr, U) and full-scale X-Rotor geometry (A, D).
tsr = 5;  % tip-speed ratio lambda = omega*R/U at the blade tip [-]
U = 12.5;  % freestream velocity of the array cases [m/s]
A = 12870;  % X-Rotor frontal (swept) area [m^2] (not used below; the helpers hard-code 12870)
D = 150;  % X-Rotor diameter at the tips [m] (not used below)
%% Calculate power, thrust, etc.
% Case folders of the array simulations, ordered by upper-blade pitch -10, 0, +10 deg (index j).

pitch_filepath = ["Xrotor_P-10_lowerP10_0D_4D_8D", "Xrotor_P0_lowerP10_0D_4D_8D", "Xrotor_P10_lowerP10_0D_4D_8D"];


% i is the turbine count, j is the pitch (-10:10:10)

% xrotor(i,j): turbine i (1 = upstream, 2 = at 4D, 3 = at 8D) for pitch case j.
% torque [N m], cq, ct, cp [-] are time-averaged rotor values returned by the helper.
for i = 1:3
    for j = 1:3

        [xrotor(i,j).torque, xrotor(i,j).cq, xrotor(i,j).ct, xrotor(i,j).cp] = calculate_xrotor_power_thrust_from_cl_cd(pitch_filepath(j), tsr, U, i);
    end
end

%% Plot thrust
% Rearrange into matrices cp(j,i), ct(j,i): rows = pitch case, columns = turbine 1..3, so that bar()
% groups the three turbines for each pitch case.
for j = 1:3
    for i = 1:3
        cp(j,i) = xrotor(i,j).cp;
        ct(j,i) = xrotor(i,j).ct;
        
    end
end
X = categorical({'Pitch-10','Pitch 0','Pitch 10'});  % x-axis categories = upper-blade pitch offset
%%

figure(1)
bar(X, cp)  % grouped bars: C_P of turbines 1-3 per pitch case
ylabel('Power coefficient')

figure(2)
bar(X, ct)  % grouped bars: C_T of turbines 1-3 per pitch case
ylabel('Thrust coefficient')

%% For the single rotor case
% Single full-scale X-Rotor at the reference operating point (lambda = 4, U = 12 m/s).

tsr = 4;  % tip-speed ratio [-]
U = 12;  % freestream velocity [m/s]

% pitch_filepath = ["X_rotor_full/Xrotor_P-10_lowerP10", "X_rotor_full/Xrotor_P0_lowerP10", "X_rotor_full/Xrotor_P10_lowerP10"];
% pitch_filepath = ["X_rotor_full/XRotor_P10_lower_P10"];
pitch_filepath = ["X_rotor_full/Xrotor_P10"];
for i = 1:length(pitch_filepath)
    [x(i).torque, x(i).cq, x(i).ct, x(i).cp] = calculate_power_xrotor(pitch_filepath(i), tsr, U, []);  % turb_num = [] -> reads turbine.csv / turbine.blade*.csv (single-turbine naming)
end