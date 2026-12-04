% StoreQBladeValues.m - script that post-processes QBlade CE v2.0.6 sensitivity runs of the full-scale X-Rotor
% (lambda = 4) and stores them as .mat structures for the WES 2024 model comparison (A. Giri Ajay et al.,
% Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024). Same post-processing as the 'qblade' block in
% benchmark_data_storage.m, but reading with ReadQBladeFileAverage_new.m (v2.0.6 column order).
% Inputs : QBlade_Results/XRotorDefinition.bld (blade definition) and the exports
%          QBlade_Results/XRotor_U12_tsr4_pitch<-beta>_no_turbulence_viscosity_no_2pe.txt (beta = -10, 0, 10 deg)
%          QBlade_Results/XRotor_U12_tsr4_pitch10_wake_zones.txt (beta = -10 deg only).
%          NOTE: the file name uses -pitch (presumably QBlade's pitch sign is opposite to the paper's beta).
% Requires rho [kg/m^3] and Area [m^2] in the workspace (defined in benchmark_data_storage.m, section 1).
% Outputs: data_structures/qblade_ntv.mat (struct qblade_ntv(1, j), j = 1..3 for beta = -10, 0, 10 deg) and
%          data_structures/qblade_2pe.mat (struct qblade_2pe(1,1), beta = -10 deg).
% Fields: see benchmark_data_storage.m ('qblade' structure). The meaning of the run labels
% ('no_turbulence_viscosity', 'no_2pe', 'wake_zones', 'second order wake') is taken from the file names/section
% titles; see the QBlade project settings for details.
%% Section to read through the no turbulence viscosity file cases of QBlade

% Reads through the ReadQBladeFileAverage_new.m as the new QBlade version
% also outputs "timestep [s]" as the second column.
for tsr = 4
    i = 1;
    j = 0;
    % Fixed pitch offsets beta [deg]; j indexes the pitch case
    for pitch = -10:10:10
        j = j + 1;
        % File names for this case (QBlade pitch = -beta)
        filenameTurbDefQB = 'QBlade_Results/XRotorDefinition.bld';
        filenameQBlade_no_turbulence_viscosity = sprintf('QBlade_Results/XRotor_U12_tsr%g_pitch%i_no_turbulence_viscosity_no_2pe.txt',tsr,-pitch);
        [qblade_ntv(i,j).Azimuth,qblade_ntv(i,j).P,qblade_ntv(i,j).T,qblade_ntv(i,j).CP,qblade_ntv(i,j).CT,qblade_ntv(i,j).CL,qblade_ntv(i,j).CD,qblade_ntv(i,j).AoA,qblade_ntv(i,j).ZCoord,qblade_ntv(i,j).NormalForce,qblade_ntv(i,j).TangentialForce,qblade_ntv(i,j).VRel,qblade_ntv(i,j).U0,qblade_ntv(i,j).a] = ReadQBladeFileAverage_new(filenameQBlade_no_turbulence_viscosity,rho,Area,1);  % N = 1: final revolution only
        
        % QBlade blade definition (.bld): col 1 = station height z [m], col 2 = chord [m], col 3 = radius [m];
        % interpolated onto the exported station heights
        qblade_ntv(i,j).TurbData = readmatrix(filenameTurbDefQB,'FileType','text');
        qblade_ntv(i,j).ZRaw = qblade_ntv(i,j).TurbData(:,1);
        qblade_ntv(i,j).ChordRaw = qblade_ntv(i,j).TurbData(:,2);
        qblade_ntv(i,j).RadiusRaw = qblade_ntv(i,j).TurbData(:,3);
        qblade_ntv(i,j).Chord = interp1(qblade_ntv(i,j).ZRaw,qblade_ntv(i,j).ChordRaw,qblade_ntv(i,j).ZCoord).';
        qblade_ntv(i,j).Radius = interp1(qblade_ntv(i,j).ZRaw,qblade_ntv(i,j).RadiusRaw,qblade_ntv(i,j).ZCoord).';
        % Upper blade = stations with z > 0; cone angle from the vertical VA [rad]: 50 deg lower, 30 deg upper
        qblade_ntv(i,j).UpperMask = qblade_ntv(i,j).ZCoord > 0;
        qblade_ntv(i,j).VA = (50/180 * pi) * (~qblade_ntv(i,j).UpperMask) + (30/180 * pi) * (qblade_ntv(i,j).UpperMask);
        % NOTE (open question): the QBlade normal force is divided by cos(cone angle) here, i.e. the exported value
        % is treated as the horizontal projection of the blade normal force; confirm against the QBlade output definition.
        qblade_ntv(i,j).NormalForce = qblade_ntv(i,j).NormalForce./cos(qblade_ntv(i,j).VA.');
        
        % Element length along the blade [m] from central differences of radius and height between neighbouring
        % stations; the end points are closed with the blade tips: r = 75 m, z = -42.1 m (lower tip, ~65.3 cos 50 deg)
        % and z = 86.6 m (upper tip, 100 cos 30 deg). Stations assumed ordered lower tip -> root -> upper tip.
        qblade_ntv(i,j).RadDif = (diff([75;qblade_ntv(i,j).Radius]) + diff([qblade_ntv(i,j).Radius;75])) /2;
        qblade_ntv(i,j).ZDif = (diff([-42.1,qblade_ntv(i,j).ZCoord]) + diff([qblade_ntv(i,j).ZCoord,86.6])).' /2;
        qblade_ntv(i,j).El_Len = sqrt(qblade_ntv(i,j).RadDif.^2 + qblade_ntv(i,j).ZDif.^2);
        qblade_ntv(i,j).LowerElSpan = qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask==false);
        qblade_ntv(i,j).UpperElSpan = qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask);
        % Span: distance of each station from the blade root along the blade [m], positive for both blades
        qblade_ntv(i,j).Span = qblade_ntv(i,j).ZCoord*0;
        qblade_ntv(i,j).Span(qblade_ntv(i,j).UpperMask==false) = flip(cumsum(flip(qblade_ntv(i,j).LowerElSpan)))- qblade_ntv(i,j).LowerElSpan(end)/2;        
        qblade_ntv(i,j).Span(qblade_ntv(i,j).UpperMask) = cumsum(qblade_ntv(i,j).UpperElSpan)- qblade_ntv(i,j).UpperElSpan(end)/2;
%         qblade(i,j).Span = qblade(i,j).ZCoord./cos(qblade(i,j).VA);
%         qblade(i,j).Span(qblade(i,j).ZCoord<0) = -qblade(i,j).Span(qblade(i,j).ZCoord<0);
        
        % Per-unit-span loads: torque contribution Ft*r [N m/m]; streamwise thrust
        % -Ft cos(theta) + Fn cos(cone) sin(theta) [N/m]; normal-force moment about the root Fn*span [N m/m]
        qblade_ntv(i,j).Torque = qblade_ntv(i,j).Radius .* qblade_ntv(i,j).TangentialForce;
        qblade_ntv(i,j).Thrust = -qblade_ntv(i,j).TangentialForce .* cosd(qblade_ntv(i,j).Azimuth.') + qblade_ntv(i,j).NormalForce.* sind(qblade_ntv(i,j).Azimuth.').* cos(qblade_ntv(i,j).VA.');
        qblade_ntv(i,j).NormalMom= qblade_ntv(i,j).NormalForce .* qblade_ntv(i,j).Span.';

        % Integrate over each blade (sum of value x element length) -> one upper and one lower blade, per azimuth:
        % torque [N m], thrust [N], root moment of the normal force [N m], tangential and normal force [N]
        qblade_ntv(i,j).TorqueUpper = sum(qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask).*qblade_ntv(i,j).Torque(qblade_ntv(i,j).UpperMask,:));
       
        qblade_ntv(i,j).TorqueLower = sum(qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask==false).*qblade_ntv(i,j).Torque(qblade_ntv(i,j).UpperMask==false,:));
     
        qblade_ntv(i,j).ThrustUpper =  sum(qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask).*qblade_ntv(i,j).Thrust(qblade_ntv(i,j).UpperMask,:));
 
        qblade_ntv(i,j).ThrustLower =  sum(qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask==false).*qblade_ntv(i,j).Thrust(qblade_ntv(i,j).UpperMask==false,:));

        qblade_ntv(i,j).NormalMomUpper =  sum(qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask).*qblade_ntv(i,j).NormalMom(qblade_ntv(i,j).UpperMask,:));
 
        qblade_ntv(i,j).NormalMomLower =  sum(qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask==false).*qblade_ntv(i,j).NormalMom(qblade_ntv(i,j).UpperMask==false,:));
         
        qblade_ntv(i,j).TangentialForceUpper =  sum(qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask).*qblade_ntv(i,j).TangentialForce(qblade_ntv(i,j).UpperMask,:));
 
        qblade_ntv(i,j).TangentialForceLower =  sum(qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask==false).*qblade_ntv(i,j).TangentialForce(qblade_ntv(i,j).UpperMask==false,:));

        qblade_ntv(i,j).NormalForceUpper =  sum(qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask).*qblade_ntv(i,j).NormalForce(qblade_ntv(i,j).UpperMask,:));
 
        qblade_ntv(i,j).NormalForceLower =  sum(qblade_ntv(i,j).El_Len(qblade_ntv(i,j).UpperMask==false).*qblade_ntv(i,j).NormalForce(qblade_ntv(i,j).UpperMask==false,:));
        
        
   
    end
end
save('data_structures/qblade_ntv.mat', 'qblade_ntv');

%% Section with second order wake

% Reads through the ReadQBladeFileAverage_new.m as the new QBlade version
% changed the output fields.
for tsr = 4
    i = 1;
    j = 0;
    for pitch = -10
        j = j + 1;
        filenameTurbDefQB = 'QBlade_Results/XRotorDefinition.bld';
        filenameQBlade_no_turbulence_viscosity = sprintf('QBlade_Results/XRotor_U12_tsr%g_pitch%i_wake_zones.txt',tsr,-pitch);
        [qblade_2pe(i,j).Azimuth,qblade_2pe(i,j).P,qblade_2pe(i,j).T,qblade_2pe(i,j).CP,qblade_2pe(i,j).CT,qblade_2pe(i,j).CL,qblade_2pe(i,j).CD,qblade_2pe(i,j).AoA,qblade_2pe(i,j).ZCoord,qblade_2pe(i,j).NormalForce,qblade_2pe(i,j).TangentialForce,qblade_2pe(i,j).VRel,qblade_2pe(i,j).U0,qblade_2pe(i,j).a] = ReadQBladeFileAverage_new(filenameQBlade_no_turbulence_viscosity,rho,Area,1);  % N = 1: final revolution only
        
        % QBlade blade definition (.bld): col 1 = station height z [m], col 2 = chord [m], col 3 = radius [m];
        % interpolated onto the exported station heights
        qblade_2pe(i,j).TurbData = readmatrix(filenameTurbDefQB,'FileType','text');
        qblade_2pe(i,j).ZRaw = qblade_2pe(i,j).TurbData(:,1);
        qblade_2pe(i,j).ChordRaw = qblade_2pe(i,j).TurbData(:,2);
        qblade_2pe(i,j).RadiusRaw = qblade_2pe(i,j).TurbData(:,3);
        qblade_2pe(i,j).Chord = interp1(qblade_2pe(i,j).ZRaw,qblade_2pe(i,j).ChordRaw,qblade_2pe(i,j).ZCoord).';
        qblade_2pe(i,j).Radius = interp1(qblade_2pe(i,j).ZRaw,qblade_2pe(i,j).RadiusRaw,qblade_2pe(i,j).ZCoord).';
        % Upper blade = stations with z > 0; cone angle from the vertical VA [rad]: 50 deg lower, 30 deg upper
        qblade_2pe(i,j).UpperMask = qblade_2pe(i,j).ZCoord > 0;
        qblade_2pe(i,j).VA = (50/180 * pi) * (~qblade_2pe(i,j).UpperMask) + (30/180 * pi) * (qblade_2pe(i,j).UpperMask);
        % NOTE (open question): the QBlade normal force is divided by cos(cone angle) here, i.e. the exported value
        % is treated as the horizontal projection of the blade normal force; confirm against the QBlade output definition.
        qblade_2pe(i,j).NormalForce = qblade_2pe(i,j).NormalForce./cos(qblade_2pe(i,j).VA.');
        
        % Element length along the blade [m] from central differences of radius and height between neighbouring
        % stations; the end points are closed with the blade tips: r = 75 m, z = -42.1 m (lower tip, ~65.3 cos 50 deg)
        % and z = 86.6 m (upper tip, 100 cos 30 deg). Stations assumed ordered lower tip -> root -> upper tip.
        qblade_2pe(i,j).RadDif = (diff([75;qblade_2pe(i,j).Radius]) + diff([qblade_2pe(i,j).Radius;75])) /2;
        qblade_2pe(i,j).ZDif = (diff([-42.1,qblade_2pe(i,j).ZCoord]) + diff([qblade_2pe(i,j).ZCoord,86.6])).' /2;
        qblade_2pe(i,j).El_Len = sqrt(qblade_2pe(i,j).RadDif.^2 + qblade_2pe(i,j).ZDif.^2);
        qblade_2pe(i,j).LowerElSpan = qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask==false);
        qblade_2pe(i,j).UpperElSpan = qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask);
        % Span: distance of each station from the blade root along the blade [m], positive for both blades
        qblade_2pe(i,j).Span = qblade_2pe(i,j).ZCoord*0;
        qblade_2pe(i,j).Span(qblade_2pe(i,j).UpperMask==false) = flip(cumsum(flip(qblade_2pe(i,j).LowerElSpan)))- qblade_2pe(i,j).LowerElSpan(end)/2;        
        qblade_2pe(i,j).Span(qblade_2pe(i,j).UpperMask) = cumsum(qblade_2pe(i,j).UpperElSpan)- qblade_2pe(i,j).UpperElSpan(end)/2;
%         qblade(i,j).Span = qblade(i,j).ZCoord./cos(qblade(i,j).VA);
%         qblade(i,j).Span(qblade(i,j).ZCoord<0) = -qblade(i,j).Span(qblade(i,j).ZCoord<0);
        
        % Per-unit-span loads: torque contribution Ft*r [N m/m]; streamwise thrust
        % -Ft cos(theta) + Fn cos(cone) sin(theta) [N/m]; normal-force moment about the root Fn*span [N m/m]
        qblade_2pe(i,j).Torque = qblade_2pe(i,j).Radius .* qblade_2pe(i,j).TangentialForce;
        qblade_2pe(i,j).Thrust = -qblade_2pe(i,j).TangentialForce .* cosd(qblade_2pe(i,j).Azimuth.') + qblade_2pe(i,j).NormalForce.* sind(qblade_2pe(i,j).Azimuth.').* cos(qblade_2pe(i,j).VA.');
        qblade_2pe(i,j).NormalMom= qblade_2pe(i,j).NormalForce .* qblade_2pe(i,j).Span.';

        % Integrate over each blade (sum of value x element length) -> one upper and one lower blade, per azimuth:
        % torque [N m], thrust [N], root moment of the normal force [N m], tangential and normal force [N]
        qblade_2pe(i,j).TorqueUpper = sum(qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask).*qblade_2pe(i,j).Torque(qblade_2pe(i,j).UpperMask,:));
       
        qblade_2pe(i,j).TorqueLower = sum(qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask==false).*qblade_2pe(i,j).Torque(qblade_2pe(i,j).UpperMask==false,:));
     
        qblade_2pe(i,j).ThrustUpper =  sum(qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask).*qblade_2pe(i,j).Thrust(qblade_2pe(i,j).UpperMask,:));
 
        qblade_2pe(i,j).ThrustLower =  sum(qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask==false).*qblade_2pe(i,j).Thrust(qblade_2pe(i,j).UpperMask==false,:));

        qblade_2pe(i,j).NormalMomUpper =  sum(qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask).*qblade_2pe(i,j).NormalMom(qblade_2pe(i,j).UpperMask,:));
 
        qblade_2pe(i,j).NormalMomLower =  sum(qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask==false).*qblade_2pe(i,j).NormalMom(qblade_2pe(i,j).UpperMask==false,:));
         
        qblade_2pe(i,j).TangentialForceUpper =  sum(qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask).*qblade_2pe(i,j).TangentialForce(qblade_2pe(i,j).UpperMask,:));
 
        qblade_2pe(i,j).TangentialForceLower =  sum(qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask==false).*qblade_2pe(i,j).TangentialForce(qblade_2pe(i,j).UpperMask==false,:));

        qblade_2pe(i,j).NormalForceUpper =  sum(qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask).*qblade_2pe(i,j).NormalForce(qblade_2pe(i,j).UpperMask,:));
 
        qblade_2pe(i,j).NormalForceLower =  sum(qblade_2pe(i,j).El_Len(qblade_2pe(i,j).UpperMask==false).*qblade_2pe(i,j).NormalForce(qblade_2pe(i,j).UpperMask==false,:));
        
        
   
    end
end
save('data_structures/qblade_2pe.mat', 'qblade_2pe');