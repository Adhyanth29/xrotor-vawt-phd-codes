% ReadCENERFile.m - reader for the blade-resolved URANS (OpenFOAM) results of the full-scale X-Rotor supplied
% by CENER, for the WES 2024 model comparison (A. Giri Ajay et al., Wind Energ. Sci. 9, 453-470,
% doi:10.5194/wes-9-453-2024; URANS case: lambda = 5, beta = 0 deg, U_inf = 12.5 m/s, Figs. 6-9).
% Called by benchmark_data_storage.m (structures 'cener_ansys' and 'cener_snappy').
%
% Signature:
%   [cp, ct_new, power, thrust, Span, Azimuth, Fn_upper, Ft_upper, Fn_lower, Ft_lower, Element_length] =
%       ReadCENERFile(folder, azimuth)
% Inputs:
%   folder   string (double-quoted, the code uses folder + "/...") with the CENER files:
%            Fx_upper_<az>.dat, Fy_upper_<az>.dat, Fz_upper_<az>.dat and the same for 'lower', one file per
%            azimuth <az> = 0, azimuth, 2*azimuth, ... [deg] (format %g); each read with importdata, .data
%            column 1 = spanwise station, column 2 = Cartesian force component of one blade at that station;
%            plus cp.dat, ct.dat, power.dat, thrust.dat (returned as read).
%   azimuth  azimuthal step between the force files [deg] (10 in benchmark_data_storage.m)
% Outputs (Nspan x (360/azimuth + 1); the last column repeats the first, i.e. 360 deg = 0 deg):
%   cp, power, thrust  contents of cp.dat, power.dat, thrust.dat as returned by importdata (thrust is
%            overwritten below by the value integrated from Fx)
%   ct_new   thrust coefficient recomputed from the blade Fx forces: T / (0.5 rho U_inf^2 A),
%            rho = 1.225, U_inf = 12.5 m/s, A = 12870 m^2 [-]
%   thrust   azimuth-averaged rotor thrust from the Fx forces of both blades [force units of the files]
%   Span     spanwise station of the LOWER blade files (overwritten by the lower-blade read)
%   Azimuth  meshgrid of 0:azimuth:360 [deg] (square matrix; every row is the azimuth vector)
%   Fn_upper, Ft_upper, Fn_lower, Ft_lower  blade normal and tangential forces of one upper / lower blade
%            [units as in the CENER files; open question: per element or per unit span]
%   Element_length  diff of the UPPER-blade span stations with a leading 0 (computed before Span is overwritten)
%
% NOTE: midpoint uses length() of a 2-D array, which returns the larger dimension; it equals half the number
% of azimuth files only if there are fewer span stations than azimuth files.
function [cp, ct_new, power, thrust, Span, Azimuth, Fn_upper, Ft_upper, Fn_lower, Ft_lower, Element_length] = ReadCENERFile(folder, azimuth)
    
    % --- Upper blade: assemble Nspan x Naz arrays of the Cartesian forces, one column per azimuth file ---
    %Upper blades
    for i = 1:(360/azimuth)
        filenameCENERFx = sprintf(folder + "/Fx_upper_%g.dat",azimuth*(i-1));
        filenameCENERFy = sprintf(folder + "/Fy_upper_%g.dat",azimuth*(i-1));
        filenameCENERFz = sprintf(folder + "/Fz_upper_%g.dat",azimuth*(i-1));
        cener_temp_x = importdata(filenameCENERFx);
        cener_temp_y = importdata(filenameCENERFy);
        cener_temp_z = importdata(filenameCENERFz);
        
        if i==1
            Span = cener_temp_x.data(:,1);
            Fx_upper = cener_temp_x.data(:,2);
            Fy_upper = cener_temp_y.data(:,2);
            Fz_upper = cener_temp_z.data(:,2);
        else
            Fx_upper = horzcat(Fx_upper, cener_temp_x.data(:,2));
            Fy_upper = horzcat(Fy_upper, cener_temp_y.data(:,2));
            Fz_upper = horzcat(Fz_upper, cener_temp_z.data(:,2));
        end
    end
    
    
    % Circularly shift by half a revolution (180 deg) and reverse the sign of all three components to map the
    % CENER azimuth/axes onto the azimuth reference of the momentum and vortex models
    %Doing this as CENER azimuth starts at 180 degrees relative to the
    %momentum and vortex models.
    midpoint = floor(length(Fx_upper)/2);  % half the number of azimuth files (see NOTE in header)
    Fx_upper = -[Fx_upper(:,midpoint+1:end), Fx_upper(:,1:midpoint)];
    Fy_upper = -[Fy_upper(:,midpoint+1:end), Fy_upper(:,1:midpoint)];
    Fz_upper = -[Fz_upper(:,midpoint+1:end), Fz_upper(:,1:midpoint)];
    
    % Append the first column at the end so that the data cover 0-360 deg inclusive
    Fx_upper = [Fx_upper, Fx_upper(:,1)];
    Fy_upper = [Fy_upper, Fy_upper(:,1)];
    Fz_upper = [Fz_upper, Fz_upper(:,1)];
   

    % Cartesian -> blade normal/tangential forces at azimuth theta = azimuth*(i-1) for the upper blade (coned
    % 30 deg from the vertical): the horizontal radial component (-Fx sin(theta) + Fy cos(theta)) is weighted with
    % sin(30 deg) and Fz with cos(30 deg); tangential = Fx cos(theta) + Fy sin(theta).
    % NOTE (open question, code left unchanged): the cone angle is measured from the vertical (WES 2024 Table 2;
    % benchmark_data_storage.m projects the normal force of the other models onto the horizontal with cos(cone)).
    % The unit normal of the upper blade in the (r, z) plane is then (cos 30, -sin 30), which would give
    % F_n = F_r cos(30) - F_z sin(30). The line below uses F_r sin(30) - F_z cos(30) instead, i.e. the normal of a
    % blade inclined 30 deg from the horizontal. ReadPFLOWFile.m uses the same weighting. Whether this is a
    % sin/cos swap or a different angle convention of the supplied data could not be established; check before reuse.
    for i = 1:(360/azimuth + 1)
        Fn_upper(:,i) = (-Fx_upper(:,i).*sind(azimuth*(i-1)).*sind(30) + Fy_upper(:,i).*cosd(azimuth*(i-1)).*sind(30) - Fz_upper(:,i).*cosd(30));
        Ft_upper(:,i) = (Fx_upper(:,i).*cosd(azimuth*(i-1)) + Fy_upper(:,i).*sind(azimuth*(i-1)));
    end


    
    % Rotor-integrated quantities as provided by CENER
    cp = importdata(folder + "/cp.dat");
    ct = importdata(folder + "/ct.dat");
    power = importdata(folder + "/power.dat");
    thrust = importdata(folder + "/thrust.dat");
    % Spacing between span stations of the upper blade (first entry 0)
    diff_Span = diff(Span);
    Element_length = [0.0000; diff_Span];
    
    
    
    
    % --- Lower blade: same procedure as for the upper blade ---
    %Lower Blades
    for i = 1:(360/azimuth)
        filenameCENERFx = sprintf(folder + "/Fx_lower_%g.dat",azimuth*(i-1));
        filenameCENERFy = sprintf(folder + "/Fy_lower_%g.dat",azimuth*(i-1));
        filenameCENERFz = sprintf(folder + "/Fz_lower_%g.dat",azimuth*(i-1));
        cener_temp_x = importdata(filenameCENERFx);
        cener_temp_y = importdata(filenameCENERFy);
        cener_temp_z = importdata(filenameCENERFz);
        
        if i==1
            Span = cener_temp_x.data(:,1);
            Fx_lower = cener_temp_x.data(:,2);
            Fy_lower = cener_temp_y.data(:,2);
            Fz_lower = cener_temp_z.data(:,2);
        else
            Fx_lower = horzcat(Fx_lower, cener_temp_x.data(:,2));
            Fy_lower = horzcat(Fy_lower, cener_temp_y.data(:,2));
            Fz_lower = horzcat(Fz_lower, cener_temp_z.data(:,2));
        end
    end
    
    
    %Doing this as CENER azimuth starts at 180 degrees relative to the
    %momentum and vortex models.
    midpoint = floor(length(Fx_upper)/2);  % NOTE: uses the size of the (already closed) upper-blade array; floor(37/2) = floor(36/2) for 10 deg steps
    Fx_lower = -[Fx_lower(:,midpoint+1:end), Fx_lower(:,1:midpoint)];
    Fy_lower = -[Fy_lower(:,midpoint+1:end), Fy_lower(:,1:midpoint)];
    Fz_lower = -[Fz_lower(:,midpoint+1:end), Fz_lower(:,1:midpoint)];
    
    Fx_lower = [Fx_lower, Fx_lower(:,1)];
    Fy_lower = [Fy_lower, Fy_lower(:,1)];
    Fz_lower = [Fz_lower, Fz_lower(:,1)];
    
    % Azimuth grid [deg] (0:azimuth:360); meshgrid makes a square matrix whose rows are all the azimuth vector
    Azimuth = (0:azimuth:360)';
    [Azimuth, ~] = meshgrid(Azimuth, Azimuth);

    % Cartesian -> normal/tangential for the lower blade (coned 50 deg from the vertical, pointing downwards):
    % radial part weighted with sin(50 deg), Fz with +cos(50 deg). Same open question as for the upper blade:
    % with the cone angle from the vertical the expected form is F_r cos(50) + F_z sin(50).
    for i = 1:(360/azimuth + 1)
        Fn_lower(:,i) = (-Fx_lower(:,i).*sind(azimuth*(i-1)).*sind(50) + Fy_lower(:,i).*cosd(azimuth*(i-1)).*sind(50) + Fz_lower(:,i).*cosd(50));
        Ft_lower(:,i) = (Fx_lower(:,i).*cosd(azimuth*(i-1)) + Fy_lower(:,i).*sind(azimuth*(i-1)));
    end
    
    % Transformation of the cartesian forces to blade normal and tangential
    % is complete. Thrust of the rotor would just be the sum of X-direction forces
    % of upper and lower.

    thrust = -2*(Fx_upper + Fx_lower);  % factor 2 = two blades per blade set (files hold one upper and one lower blade); summed upper + lower
    thrust = mean(sum(thrust,1));  % sum over span stations, then mean over azimuth (includes the duplicated 360 deg column)
    % Rotor area and inflow speed of the URANS/PowerFLOW case (WES 2024: U_inf = 12.5 m/s, A = 12 870 m^2)
    U_inf = 12.5;
    Area = 12870;
    ct_new = thrust/(0.5*1.225*U_inf^2*Area); %non-dimensionalising by 
end