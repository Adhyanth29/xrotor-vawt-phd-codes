% ReadPFLOWSecondaryRotorFile.m - script that reads the PowerFLOW force time series of one secondary rotor of
% the full-scale X-Rotor (PowerFLOW simulation by Yan Wu) and plots its thrust, for WES 2024 Appendix C
% (A. Giri Ajay et al., Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024), Fig. C1.
% Input : 'PowerFLOW_Yan/Secondary_rotor_1_force.txt' (9 header rows skipped; col 1 = time-step counter,
%         cols 2-4 = Fx, Fy, Fz in the secondary-rotor frame that rotates with the primary rotor).
% Output: 'figures_publication/Secondary_Rotor_Thrust.eps' (top: streamwise drag of the secondary rotor,
%         bottom: thrust along the secondary-rotor axis, both normalised by 0.5 rho U0^2 A_R).
% Run from the 'Comparison of aerodynamic models' folder. pitch, tsr, rho and SaveFigures are not used.
% NOTE: the author confirms that the plotted azimuth should be the PRIMARY-rotor angle (Fig. C1 of WES 2024 is
% described over the primary rotor's azimuthal cycle; primary omega = 47.987 deg/s in ReadPFLOWFile.m). The stored code
% converts time to angle with the SECONDARY-rotor speed (omega below = 2479.47 deg/s = 43.275 rad/s, Table C2), so
% 'Azimuth'/'revs' and the 8-9 revolution window refer to secondary-rotor revolutions.
% The normalisation uses U0 = 12 m/s while the PowerFLOW case was run at 12.5 m/s.
% code to read the secondary rotor data
clear all
% small_time: PowerFLOW time step [s]; omega: secondary-rotor speed [deg/s] (= 43.275 rad/s, WES 2024 Table C2)
small_time = 7.19631e-06;
omega = 2479.47485843; %degrees/sec

% Primary-rotor frontal area A_R [m^2], reference wind speed [m/s] and air density [kg/m^3]
Area = 12870;
U0 = 12;
rho = 1.225;
SaveFigures = 0;
pitch = -20:5:20;
tsr = 3:5;

% Force normalisation 0.5 rho U0^2 A_R [N]
F_non_dim = (0.5*1.225*U0^2*Area);

% DataFloat = readmatrix("PowerFLOW_Yan/Secondary_rotor_1_bladeonly_force.txt");
DataFloat = readmatrix("PowerFLOW_Yan/Secondary_rotor_1_force.txt");
DataFloat = DataFloat(10:end,1:end);
TimeRaw = DataFloat(:,1);  % time-step counter
FxRaw = DataFloat(:,2);
FyRaw = DataFloat(:,3);  
FzRaw = DataFloat(:,4);
%     MxRaw = DataFloat(:,5);
%     MyRaw = DataFloat(:,6);
%     MzRaw = DataFloat(:,7);

clear DataFloat;

% Time [s] -> angle [deg] using omega in deg/s (secondary-rotor speed as stored; the intended azimuth is the primary-rotor angle, see header);
% keep the 8 -> 9 revolution window and shift it to 0-360 deg
flow_time = small_time * TimeRaw;
Azimuth = omega*flow_time;
revs = Azimuth/360;
Azimuth = Azimuth(revs >=8 & revs<=9) - 8*360; %End of 8th revolution
Fx = FxRaw(revs >=8 & revs<=9);   % This is because the secondary rotor's coordinate system is in the non-inertial frame
Fy = FyRaw(revs >=8 & revs<=9);
% Fz = FxRaw(revs >=8 & revs<=9);
%     Mx = MzRaw(revs >=8 & revs<=9);   % This is because Yan's coordinate system is different
%     My = -MyRaw(revs >=8 & revs<=9);
%     Mz = MxRaw(revs >=8 & revs<=9);

% Yan's azimuth is phase shifted from other azimuth's by 180 degrees.
% Rearranging the data to get correct azimuthal orientation
% 
% midpoint = floor(length(Fx)/2);
% Fx = -[Fx(midpoint+1:end); Fx(1:midpoint)];
% % Fy = -[Fy(midpoint+1:end); Fy(1:midpoint)];
% % Fz = -[Fz(midpoint+1:end); Fz(1:midpoint)];
% 
% %     Mx_upper = -[Mx(midpoint+1:end); Mx(1:midpoint)];
% %     My_upper = -[My(midpoint+1:end); My(1:midpoint)];
% %     Mz_upper = -[Mz(midpoint+1:end); Mz(1:midpoint)];
% %     
% %     %Transforming cartesian coordinates to blade normal and tangential
% %     Fn_upper = (-Fx.*sind(Azimuth) + Fy.*cosd(Azimuth)).*sind(30) - Fz.*cosd(30); %
%     Ft_upper = -(-Fx.*cosd(Azimuth) - Fy.*sind(Azimuth));

%     temp1 = Mx./Fx;
%     temp2 = My./Fy;
%     
%     radius = sqrt(temp1.^2 + temp2.^2);

%     Fn = flip(Fn);
%     Ft = flip(Ft);

% Thrust along the secondary-rotor axis (local x, sign reversed)
thrust = -Fx;

%Transforming load to thrust in the rotor direction
% Project the local x/y forces onto the freestream direction using the angle 'Azimuth' (drag of the
% secondary rotor against the primary-rotor freestream direction, Fig. C1 top)
thrust_streamwise = -(Fx.*cosd(Azimuth) - Fy.*sind(Azimuth));

% thrust = -Fx;
% ct = (thrust_streamwise./(0.5*1.225*12.5^2*12870));
pastel_green = '#33a02c';  % plot colour (hex)
% cp = -2*mean((Mz_upper + Mz_lower)/(0.5*1.225*12870*12.5^3)); %This calculates power from the moments of the rotor
% --- Fig. C1: two stacked tiles, streamwise thrust (top) and rotor-axis thrust (bottom) vs azimuth ---
SecondaryRotorThrust = figure(1);
tcl = tiledlayout(2,1, 'TileSpacing', 'tight');

nexttile(tcl)
plot(Azimuth, thrust_streamwise/(F_non_dim),'linewidth',1,'color',pastel_green)
ylabel('$\frac{T_{streamwise}}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 14)
xlim([0,360])
xticks([])

nexttile(tcl)
plot(Azimuth, thrust/(F_non_dim),'linewidth',1,'color',pastel_green)
ylabel('$\frac{T_{secondary}}{\frac{1}{2}\rho U_{\infty}^{2} A_R}$ [-]', 'interpreter', 'latex', 'fontsize', 14)
xlabel('Azimuth $\theta$ [deg]', 'FontSize', 13, 'interpreter', 'latex')
xlim([0,360])
xticks([0:90:360])
saveas(SecondaryRotorThrust, sprintf('figures_publication/Secondary_Rotor_Thrust.eps'),'epsc');