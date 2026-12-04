% ReadPFLOWFile.m - reader for the PowerFLOW (lattice Boltzmann, VLES) blade-load time series of the full-scale
% X-Rotor (simulations by Yan Wu, coupled primary + secondary rotors, tower and cross-beam), for the WES 2024
% model comparison (A. Giri Ajay et al., Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024; PFLOW case
% lambda = 5, beta = 0 deg, U_inf = 12.5 m/s; Figs. 6-9, Appendix C). Called by benchmark_data_storage.m ('pflow').
%
% Signature:
%   [cp, ct, power, thrust, Azimuth, Fn_upper, Ft_upper, Fn_lower, Ft_lower] = ReadPFLOWFile(folder)
% Input:
%   folder  string (double-quoted) containing 'Upper_blade_1_force.txt' and 'Lower_blade_1_force.txt'. Each file:
%           9 header rows are skipped, then columns 1 = time-step counter, 2-4 = Fx, Fy, Fz, 5-7 = Mx, My, Mz
%           of the whole blade (integrated over the blade) in PowerFLOW's coordinate system.
% Outputs (column vectors over one revolution, Ns samples):
%   cp       power coefficient from the blade moments about the rotation axis (see NOTE at that line) [-]
%   ct       thrust coefficient T / (0.5 rho U^2 A), rho = 1.225, U = 12.5 m/s, A = 12870 m^2, mean over the
%            revolution [-]
%   power    0 (placeholder, not computed)
%   thrust   streamwise thrust time series -2 (Fx_upper + Fx_lower) [N]: twice the x-force of blade pair 1 at
%            its own azimuth. Its revolution mean equals the mean rotor thrust; it is not the instantaneous
%            rotor thrust, because the second blade pair is 180 deg out of phase.
%   Azimuth  azimuth of the kept revolution [deg], 0-360
%   Fn_upper, Ft_upper, Fn_lower, Ft_lower  blade-integrated normal and tangential forces of one upper and one
%            lower blade [N]
%
% Time-to-azimuth conversion: t = small_time * step, theta = omega * t with omega in DEGREES per second.
function [cp, ct, power, thrust, Azimuth, Fn_upper, Ft_upper, Fn_lower, Ft_lower] = ReadPFLOWFile(folder)

    % small_time: PowerFLOW time step [s] (cf. WES 2024 Table C1, fine grid ~7.19e-6 s)
    % omega: primary-rotor speed [deg/s]; 47.987 deg/s = 0.8375 rad/s, i.e. lambda = omega R / U = 0.8375*75/12.5 = 5
    small_time = 7.19631e-06;
    omega = 47.987220695; %degrees/sec
    
    DataFloat = readmatrix(folder + "/Upper_blade_1_force.txt");
    DataFloat = DataFloat(10:end,1:end);
    TimeRaw = DataFloat(:,1);  % time-step counter (multiplied by small_time to get seconds)
    FxRaw = DataFloat(:,2);
    FyRaw = DataFloat(:,3);  
    FzRaw = DataFloat(:,4);
    MxRaw = DataFloat(:,5);
    MyRaw = DataFloat(:,6);
    MzRaw = DataFloat(:,7);

    clear DataFloat;

    % Physical time [s] and azimuth [deg] (azimuth = 0 at t = 0 in PowerFLOW's reference)
    flow_time = small_time * TimeRaw;
    Azimuth = omega*flow_time;
    revs = Azimuth/360;  % number of revolutions completed
    % Keep only revolution 8 -> 9 (the ninth and last simulated revolution) and shift it to 0-360 deg
    Azimuth = Azimuth(revs >=8 & revs<=9) - 8*360; %End of 8th revolution
    Fx = FzRaw(revs >=8 & revs<=9);   % This is because Yan's coordinate system is different
    Fy = -FyRaw(revs >=8 & revs<=9);
    Fz = FxRaw(revs >=8 & revs<=9);
    Mx = MzRaw(revs >=8 & revs<=9);   % This is because Yan's coordinate system is different
    My = -MyRaw(revs >=8 & revs<=9);
    Mz = MxRaw(revs >=8 & revs<=9);
    
    % Yan's azimuth is phase shifted from other azimuth's by 180 degrees.
    % Rearranging the data to get correct azimuthal orientation
    
    % Circular shift by half the samples (= 180 deg) and sign change of all components to align with the
    % momentum/vortex models' azimuth and axis orientation
    midpoint = floor(length(Fx)/2);
    Fx = -[Fx(midpoint+1:end); Fx(1:midpoint)];
    Fy = -[Fy(midpoint+1:end); Fy(1:midpoint)];
    Fz = -[Fz(midpoint+1:end); Fz(1:midpoint)];
    
    Mx_upper = -[Mx(midpoint+1:end); Mx(1:midpoint)];
    My_upper = -[My(midpoint+1:end); My(1:midpoint)];
    Mz_upper = -[Mz(midpoint+1:end); Mz(1:midpoint)];
    
    %Transforming cartesian coordinates to blade normal and tangential
    % Cartesian -> blade normal/tangential for the upper blade (cone 30 deg from the vertical): radial horizontal
    % component (-Fx sin(theta) + Fy cos(theta)) weighted with sin(30 deg), Fz with cos(30 deg); tangential
    % Ft = Fx cos(theta) + Fy sin(theta).
    % NOTE (open question, code left unchanged): same weighting as ReadCENERFile.m. With the cone angle measured
    % from the vertical (WES 2024 Table 2) the expected form is F_n = F_r cos(30) - F_z sin(30), where
    % F_r = -Fx sin(theta) + Fy cos(theta); the line below uses F_r sin(30) - F_z cos(30). See ReadCENERFile.m.
    Fn_upper = (-Fx.*sind(Azimuth) + Fy.*cosd(Azimuth)).*sind(30) - Fz.*cosd(30); %
    Ft_upper = -(-Fx.*cosd(Azimuth) - Fy.*sind(Azimuth));
    
    Fx_upper = Fx;  % upper-blade x-force kept for the thrust calculation
    
%     temp1 = Mx./Fx;
%     temp2 = My./Fy;
%     
%     radius = sqrt(temp1.^2 + temp2.^2);
    
%     Fn = flip(Fn);
%     Ft = flip(Ft);
    
    % Placeholders (overwritten at the end of the function)
    cp = 0;
    ct = 0;
    power = 0;
    thrust = 0;
    
    
    %Repeat same process for lower blades
    
    
    DataFloat = readmatrix(folder + "/Lower_blade_1_force.txt");
    DataFloat = DataFloat(10:end,1:end);
    TimeRaw = DataFloat(:,1);
    FxRaw = DataFloat(:,2);
    FyRaw = DataFloat(:,3);  
    FzRaw = DataFloat(:,4);
    MxRaw = DataFloat(:,5);
    MyRaw = DataFloat(:,6);
    MzRaw = DataFloat(:,7);

    clear DataFloat;

    flow_time = small_time * TimeRaw;  % lower blade: same time-to-azimuth conversion
    Azimuth = omega*flow_time;
    revs = Azimuth/360;
    Azimuth = Azimuth(revs >=8 & revs<=9) - 8*360; %End of 8th revolution
    Fx = FzRaw(revs >=8 & revs<=9);   % This is because Yan's coordinate system is different
    Fy = -FyRaw(revs >=8 & revs<=9);
    Fz = FxRaw(revs >=8 & revs<=9);
    Mx = MzRaw(revs >=8 & revs<=9);   % This is because Yan's coordinate system is different
    My = -MyRaw(revs >=8 & revs<=9);
    Mz = MxRaw(revs >=8 & revs<=9);
    
    midpoint = floor(length(Fx)/2);
    Fx = -[Fx(midpoint+1:end); Fx(1:midpoint)];
    Fy = -[Fy(midpoint+1:end); Fy(1:midpoint)];
    Fz = -[Fz(midpoint+1:end); Fz(1:midpoint)];
    
    Mx_lower = -[Mx(midpoint+1:end); Mx(1:midpoint)];
    My_lower = -[My(midpoint+1:end); My(1:midpoint)];
    Mz_lower = -[Mz(midpoint+1:end); Mz(1:midpoint)];
    
    % Lower blade (cone 50 deg from the vertical, pointing downwards): F_r sin(50) + F_z cos(50) is used; with
    % the cone angle from the vertical the expected form is F_r cos(50) + F_z sin(50) (same open question).
    Fn_lower = (-Fx.*sind(Azimuth) + Fy.*cosd(Azimuth)).*sind(50) + Fz.*cosd(50); %
    Ft_lower = -(-Fx.*cosd(Azimuth) - Fy.*sind(Azimuth));
    
    % Rotor thrust: x-force of one upper + one lower blade, times 2 for the two blade pairs (correct for the
    % revolution mean used in ct; see header)
    thrust = -2*(Fx_upper + Fx);
    ct = mean(thrust./(0.5*1.225*12.5^2*12870));  % rho = 1.225 kg/m^3, U = 12.5 m/s, A = 12870 m^2
    
    % NOTE: P = Q * Omega; this line divides the summed moments directly by 0.5 rho A U^3 without
    % multiplying by the rotational speed (0.8375 rad/s), so the value is a torque-based quantity [s] unless
    % the Mz columns already contain power. Check before reuse of pflow.cp.
    cp = -2*mean((Mz_upper + Mz_lower)/(0.5*1.225*12870*12.5^3)); %This calculates power from the moments of the rotor

end