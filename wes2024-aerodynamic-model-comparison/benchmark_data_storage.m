% benchmark_data_storage.m - builds the model-comparison database of the full-scale X-Rotor for WES 2024:
% A. Giri Ajay et al., "Aerodynamic model comparison for an X-shaped vertical-axis wind turbine",
% Wind Energ. Sci. 9, 453-470, 2024, doi:10.5194/wes-9-453-2024 (data set: doi:10.5281/zenodo.8208638).
% Reads the output of every aerodynamic model, brings them to a common azimuth/sign convention, computes
% per-blade integrated loads and saves one .mat structure per model. The structures (in the workspace or
% loaded from the .mat files) are used by plotting_benchmark.m and plots_for_final_publication_production.m.
%
% Cases: tip-speed ratio lambda = 3, 4, 5 (index i) x upper-blade pitch beta = -20:5:20 deg (index j) for 2DAC,
% DMS, CACTUS and QBlade; single cases (lambda = 5, beta = 0, U = 12.5 m/s) for CENER URANS and PowerFLOW.
% Inputs (relative to this folder): 2DAC_results/*.xls, DMS/<pitch>/TSR<tsr>.xlsx, QBlade_Results/*.txt and
% XRotorDefinition.bld, CACTUS_results/*_ElementData, *_RevData and XRot.geom, AerofoilData/*.csv (polars),
% CENER_results/data_ansys and data_snappy, PowerFLOW_Yan/*.txt.
% Readers: ReadCACTUSFile, ReadACFile, ReadDMSFile, ReadQBladeFileAverage (QBlade CE v2.0.3), ReadCENERFile,
% ReadPFLOWFile.
% Outputs: data_structures/{cactus,qblade,ac,dms,pflow}.mat and data_structures_new/{cener_ansys,cener_snappy}.mat.
%
% Main fields per struct(i,j) (Nel x Naz arrays are element x azimuth):
%   Azimuth [deg], AoA [deg], ZCoord [m] (z = 0 at the blade root / cross-beam, > 0 upper blade),
%   NormalForce, TangentialForce [N/m], Radius [m], Span [m] from the root, El_Len element length [m],
%   UpperMask (true = upper blade), VA cone angle from vertical [rad] (30 deg upper, 50 deg lower),
%   Torque = Ft*r [N m/m], Thrust = -Ft cos(theta) + Fn cos(VA) sin(theta) [N/m] (streamwise),
%   NormalMom = Fn*span [N m/m];
%   <Quantity>Upper / <Quantity>Lower = sum over the elements of one upper / lower blade of quantity x El_Len,
%   as a function of azimuth (torque [N m], thrust [N], NormalMom [N m], TangentialForce and NormalForce [N]).
% Possible issues (code left unchanged, see also POSSIBLE_ISSUES.md): see NOTEs at lines with 'blade(i,j).ThrustLower' and 'cener_ansys.Fn'.
%% Function to make the data base and store them as quantities that can be called whenever required.
clear all

%% Section defined initial variables
% Rotor constants: tip radius [m], frontal area A [m^2], freestream speed U0 [m/s], air density [kg/m^3]
radius = 75;
Area = 12870;
U0 = 12;
rho = 1.225;
SaveFigures = 0;  % not used here


%% Section to loop through the files, read, and store values
i = 0;
% Loop over tip-speed ratio (i) and upper-blade pitch offset beta [deg] (j)
for tsr = 3:5
    i = i + 1;
    j = 0;
    for pitch = -20:5:20
        j = j + 1;
        %Initialise figure names to saze
        % Figure names (not used in this script)
        CompFigureName = sprintf('CompPlot_tsr%g_pitch%g.png',tsr,pitch);
        TorqueFigureName = sprintf('TorquePlot_tsr%g_pitch%g.png',tsr,pitch);
        ThrustFigureName = sprintf('ThrustPlot_tsr%g_pitch%g.png',tsr,pitch);
        NormalMomFigureName = sprintf('NormalMomPlot_tsr%g_pitch%g.png',tsr,pitch);
        TangentialFigureName = sprintf('TangentialPlot_tsr%g_pitch%g.png',tsr,pitch);
        NormalFigureName = sprintf('NormalPlot_tsr%g_pitch%g.png',tsr,pitch);
        AoAFigureName = sprintf('AoAPlot_tsr%g_pitch%g.png',tsr,pitch);
        
        % Input files of each model for this (tsr, pitch) case. NOTE: QBlade files are labelled with -pitch
        % (presumably because QBlade's pitch sign is opposite to beta); 2DAC and CACTUS file names use 10*tsr.
        % Generate file addresses to read
        filenameAC = sprintf('2DAC_results/case_XRotor_Uinf_12_tsr_%g._pitch_%g.xls',tsr*10,pitch);
        filenameDMS = sprintf('DMS/%g/TSR%g.xlsx',pitch,tsr);
        filenameQBlade = sprintf('QBlade_Results/XRotor_U12_tsr%g_pitch%i.txt',tsr,-pitch);
        filenameCACTUS = sprintf('CACTUS_results/xrotor_U12_TSR%g_pitch_%g_ElementData',tsr*10,pitch);
        filenamePowerCACTUS = sprintf('CACTUS_results/xrotor_U12_TSR%g_pitch_%g_RevData',tsr*10,pitch);
       
        
        
        filenameTurbDefQB = 'QBlade_Results/XRotorDefinition.bld';
        filenameTurbDefCACTUS = 'CACTUS_results/XRot.geom';
        AerofoilDataFileLocation = 'AerofoilData/';  %Aerofoil Data folder Location  % polar files [AoA (deg), CL, CD] used by ReadACFile
        
        
        % Read CACTUS Data and make moments
        % Arguments: rho, Nel = 36 elements per blade, R = 75 m, U0, beta, 72 azimuths per revolution
        [cactus(i,j).Azimuth,cactus(i,j).AoA,cactus(i,j).ZCoord,cactus(i,j).NormalForce,cactus(i,j).TangentialForce,cactus(i,j).Ur,cactus(i,j).Span,cactus(i,j).Radius, cactus(i,j).El_Len, cactus(i,j).Induction_U, cactus(i,j).Induction_V, cactus(i,j).Induction_W, cactus(i,j).CP, cactus(i,j).CT, cactus(i,j).Span_coordinate] = ReadCACTUSFile(filenameCACTUS,filenameTurbDefCACTUS,filenamePowerCACTUS, rho,36,radius,U0,pitch, 72);  %The 72 here is case specific as this benchmark was done for 72 azimuthal resolutions for CACTUS
        cactus(i,j).UpperMask = cactus(i,j).ZCoord(:,1) > 0;  % upper blade = elements above the root (z > 0)
        cactus(i,j).VA = cactus(i,j).ZCoord(:,1) * 0 + deg2rad(30);  % cone angle from the vertical [rad]: 30 deg upper
        cactus(i,j).VA(~cactus(i,j).UpperMask) = deg2rad(50);  % 50 deg lower
        % Per-unit-span torque, streamwise thrust and normal-force moment about the root (see header)
        cactus(i,j).Torque = (cactus(i,j).TangentialForce).*cactus(i,j).Radius;
        cactus(i,j).Thrust = -cactus(i,j).TangentialForce .* cosd(cactus(i,j).Azimuth) + cactus(i,j).NormalForce .* cos(cactus(i,j).VA) .* sind(cactus(i,j).Azimuth);
        cactus(i,j).NormalMom = cactus(i,j).NormalForce .* cactus(i,j).Span;
       
        
        % Read AC Data and make moments
        [ac(i,j).CT,ac(i,j).CP,ac(i,j).U0,ac(i,j).AoA,ac(i,j).NormalForce,ac(i,j).TangentialForce,ac(i,j).VRel,ac(i,j).ZCoord,ac(i,j).Span,ac(i,j).Radius,ac(i,j).VA,ac(i,j).Azimuth,ac(i,j).Chord,ac(i,j).UpperMask, ac(i,j).El_Len] = ReadACFile(filenameAC,AerofoilDataFileLocation);
        % Same derived quantities for the 2DAC; the (azimuth, z) and (azimuth, span) grids of the 2DAC are the common
        % basis onto which the DMS results are interpolated
        ac(i,j).Torque = (ac(i,j).TangentialForce).*ac(i,j).Radius;
        ac(i,j).Thrust = -ac(i,j).TangentialForce .* cosd(ac(i,j).Azimuth) + ac(i,j).NormalForce .* cos(ac(i,j).VA) .* sind(ac(i,j).Azimuth);
        ac(i,j).NormalMom = ac(i,j).NormalForce .* ac(i,j).Span;
        [ac(i,j).AzimuthGrid,ac(i,j).ZGrid] = meshgrid(ac(i,j).Azimuth,ac(i,j).ZCoord);
        [~,ac(i,j).SpanGrid] = meshgrid(ac(i,j).Azimuth,ac(i,j).Span);
        
        
        %Read DMS data
        [dms(i,j).CT,dms(i,j).CP,dms(i,j).U0,dms(i,j).AoARaw,dms(i,j).NormalForceRaw,dms(i,j).TangentialForceRaw,dms(i,j).VRelRaw,dms(i,j).ZCoord,dms(i,j).Span,dms(i,j).Radius,dms(i,j).VA,dms(i,j).AzimuthRaw,dms(i,j).Chord,dms(i,j).UpperMask, dms(i,j).El_Len] = ReadDMSFile(filenameDMS);
        % Change DMS Azimuth Basis to AC Azimuth Basis and refer to AC
        % velocity
        % DMS azimuth is offset by 90 deg from the AC reference: theta_AC = mod(theta_DMS - 90, 360); then sort each
        % element row by azimuth and re-scale forces with (U0_AC/U0_DMS)^2 and VRel with U0_AC/U0_DMS (both 12 m/s)
        dms(i,j).Azimuth = mod(dms(i,j).AzimuthRaw - 90,360);
        [dms(i,j).Azimuth,Ind] = sort(dms(i,j).Azimuth,2);
        for k = 1:length(dms(i,j).AoARaw(:,1))
            dms(i,j).AoA(k,:) = dms(i,j).AoARaw(k,Ind(k,:));
            dms(i,j).TangentialForce(k,:) = dms(i,j).TangentialForceRaw(k,Ind(k,:)) * (ac(i,j).U0/dms(i,j).U0)^2;
            dms(i,j).NormalForce(k,:) = dms(i,j).NormalForceRaw(k,Ind(k,:)) * (ac(i,j).U0/dms(i,j).U0)^2;
            dms(i,j).VRel(k,:) = dms(i,j).VRelRaw(k,Ind(k,:)) * ac(i,j).U0/dms(i,j).U0;
        end
        %Calculate Torque
        dms(i,j).Torque = dms(i,j).TangentialForce.*dms(i,j).Radius;
        dms(i,j).Thrust = -dms(i,j).TangentialForce .* cosd(dms(i,j).Azimuth) + dms(i,j).NormalForce .* cos(dms(i,j).VA) .* sind(dms(i,j).Azimuth);
        dms(i,j).NormalMom = dms(i,j).Span .* dms(i,j).NormalForce;
        %Generate interpolation function for torque
        % DMS azimuths differ per element -> scattered interpolants in (azimuth, z) to evaluate DMS on the AC grid
        dms(i,j).FTorque = scatteredInterpolant(dms(i,j).Azimuth(:),dms(i,j).ZCoord(:),dms(i,j).Torque(:));
        dms(i,j).FThrust = scatteredInterpolant(dms(i,j).Azimuth(:),dms(i,j).ZCoord(:),dms(i,j).Thrust(:));
        dms(i,j).FNormalMom = scatteredInterpolant(dms(i,j).Azimuth(:),dms(i,j).ZCoord(:),dms(i,j).NormalMom(:));
        dms(i,j).FTangentialForce = scatteredInterpolant(dms(i,j).Azimuth(:),dms(i,j).ZCoord(:),dms(i,j).TangentialForce(:));
        dms(i,j).FNormalForce = scatteredInterpolant(dms(i,j).Azimuth(:),dms(i,j).ZCoord(:),dms(i,j).NormalForce(:));
        
        
        % Reads QBlade data
        % QBlade: average of the final revolution (N = 1), then same geometry post-processing as StoreQBladeValues.m
        [qblade(i,j).Azimuth,qblade(i,j).P,qblade(i,j).T,qblade(i,j).CP,qblade(i,j).CT,qblade(i,j).CL,qblade(i,j).CD,qblade(i,j).AoA,qblade(i,j).ZCoord,qblade(i,j).NormalForce,qblade(i,j).TangentialForce,qblade(i,j).VRel,qblade(i,j).U0,qblade(i,j).a] = ReadQBladeFileAverage(filenameQBlade,rho,Area,1);
        
        % Blade definition (.bld: z [m], chord [m], radius [m]) interpolated onto the QBlade station heights
        qblade(i,j).TurbData = readmatrix(filenameTurbDefQB,'FileType','text');
        qblade(i,j).ZRaw = qblade(i,j).TurbData(:,1);
        qblade(i,j).ChordRaw = qblade(i,j).TurbData(:,2);
        qblade(i,j).RadiusRaw = qblade(i,j).TurbData(:,3);
        qblade(i,j).Chord = interp1(qblade(i,j).ZRaw,qblade(i,j).ChordRaw,qblade(i,j).ZCoord).';
        qblade(i,j).Radius = interp1(qblade(i,j).ZRaw,qblade(i,j).RadiusRaw,qblade(i,j).ZCoord).';
        qblade(i,j).UpperMask = qblade(i,j).ZCoord > 0;
        qblade(i,j).VA = (50/180 * pi) * (~qblade(i,j).UpperMask) + (30/180 * pi) * (qblade(i,j).UpperMask);
        % QBlade exports the horizontal component of the normal force; dividing by cos(cone) gives the blade-normal force (author-confirmed)
        qblade(i,j).NormalForce = qblade(i,j).NormalForce./cos(qblade(i,j).VA.');
        
        % Element lengths from central differences closed at the tips (r = 75 m; z = -42.1 m lower, 86.6 m upper)
        qblade(i,j).RadDif = (diff([75;qblade(i,j).Radius]) + diff([qblade(i,j).Radius;75])) /2;
        qblade(i,j).ZDif = (diff([-42.1,qblade(i,j).ZCoord]) + diff([qblade(i,j).ZCoord,86.6])).' /2;
        qblade(i,j).El_Len = sqrt(qblade(i,j).RadDif.^2 + qblade(i,j).ZDif.^2);
        qblade(i,j).LowerElSpan = qblade(i,j).El_Len(qblade(i,j).UpperMask==false);
        qblade(i,j).UpperElSpan = qblade(i,j).El_Len(qblade(i,j).UpperMask);
        qblade(i,j).Span = qblade(i,j).ZCoord*0;
        qblade(i,j).Span(qblade(i,j).UpperMask==false) = flip(cumsum(flip(qblade(i,j).LowerElSpan)))- qblade(i,j).LowerElSpan(end)/2;        
        qblade(i,j).Span(qblade(i,j).UpperMask) = cumsum(qblade(i,j).UpperElSpan)- qblade(i,j).UpperElSpan(end)/2;
%         qblade(i,j).Span = qblade(i,j).ZCoord./cos(qblade(i,j).VA);
%         qblade(i,j).Span(qblade(i,j).ZCoord<0) = -qblade(i,j).Span(qblade(i,j).ZCoord<0);
        
        qblade(i,j).Torque = qblade(i,j).Radius .* qblade(i,j).TangentialForce;
        qblade(i,j).Thrust = -qblade(i,j).TangentialForce .* cosd(qblade(i,j).Azimuth.') + qblade(i,j).NormalForce.* sind(qblade(i,j).Azimuth.').* cos(qblade(i,j).VA.');
        qblade(i,j).NormalMom= qblade(i,j).NormalForce .* qblade(i,j).Span.';
        
        
        % Calculate and store blade integrated quantities
        % --- Blade-integrated quantities vs azimuth: sum(element length x per-span quantity) over one upper and one
        % lower blade. DMS is first evaluated on the AC (azimuth, z) grid and integrated with the AC element lengths. ---
        dms(i,j).TorqueDMSBaseAC = dms(i,j).FTorque(ac(i,j).AzimuthGrid,ac(i,j).ZGrid);
        dms(i,j).ThrustDMSBaseAC = dms(i,j).FThrust(ac(i,j).AzimuthGrid,ac(i,j).ZGrid);
        dms(i,j).NormalMomDMSBaseAC = dms(i,j).FNormalMom(ac(i,j).AzimuthGrid,ac(i,j).ZGrid);
        dms(i,j).TangentialForceDMSBaseAC = dms(i,j).FTangentialForce(ac(i,j).AzimuthGrid,ac(i,j).ZGrid);
        dms(i,j).NormalForceDMSBaseAC = dms(i,j).FNormalForce(ac(i,j).AzimuthGrid,ac(i,j).ZGrid);

        dms(i,j).TorqueUpper = sum(ac(i,j).El_Len(ac(i,j).UpperMask).*dms(i,j).TorqueDMSBaseAC(ac(i,j).UpperMask,:));
        ac(i,j).TorqueUpper = sum(ac(i,j).El_Len(ac(i,j).UpperMask).*ac(i,j).Torque(ac(i,j).UpperMask,:));
        qblade(i,j).TorqueUpper = sum(qblade(i,j).El_Len(qblade(i,j).UpperMask).*qblade(i,j).Torque(qblade(i,j).UpperMask,:));
        cactus(i,j).TorqueUpper = sum(cactus(i,j).El_Len(cactus(i,j).UpperMask).*cactus(i,j).Torque(cactus(i,j).UpperMask,:));
        
        dms(i,j).TorqueLower = sum(ac(i,j).El_Len(ac(i,j).UpperMask == false).*dms(i,j).TorqueDMSBaseAC(ac(i,j).UpperMask==false,:));
        ac(i,j).TorqueLower = sum(ac(i,j).El_Len(ac(i,j).UpperMask == false).*ac(i,j).Torque(ac(i,j).UpperMask == false,:));
        qblade(i,j).TorqueLower = sum(qblade(i,j).El_Len(qblade(i,j).UpperMask==false).*qblade(i,j).Torque(qblade(i,j).UpperMask==false,:));
        cactus(i,j).TorqueLower = sum(cactus(i,j).El_Len(cactus(i,j).UpperMask==false).*cactus(i,j).Torque(cactus(i,j).UpperMask==false,:));
        
        ac(i,j).ThrustUpper = sum(ac(i,j).El_Len(ac(i,j).UpperMask).*ac(i,j).Thrust(ac(i,j).UpperMask,:));
        dms(i,j).ThrustUpper = sum(ac(i,j).El_Len(ac(i,j).UpperMask).*dms(i,j).ThrustDMSBaseAC(ac(i,j).UpperMask,:));
        qblade(i,j).ThrustUpper =  sum(qblade(i,j).El_Len(qblade(i,j).UpperMask).*qblade(i,j).Thrust(qblade(i,j).UpperMask,:));
        cactus(i,j).ThrustUpper =  sum(cactus(i,j).El_Len(cactus(i,j).UpperMask).*cactus(i,j).Thrust(cactus(i,j).UpperMask,:));
        
        ac(i,j).ThrustLower = sum(ac(i,j).El_Len(ac(i,j).UpperMask == false).*ac(i,j).Thrust(ac(i,j).UpperMask == false,:));
        dms(i,j).ThrustLower = sum(ac(i,j).El_Len(ac(i,j).UpperMask==false).*dms(i,j).ThrustDMSBaseAC(ac(i,j).UpperMask==false,:));
        % NOTE: assigns to 'blade' instead of 'qblade', so qblade(i,j).ThrustLower is not stored by this script.
        blade(i,j).ThrustLower =  sum(qblade(i,j).El_Len(qblade(i,j).UpperMask==false).*qblade(i,j).Thrust(qblade(i,j).UpperMask==false,:));
        cactus(i,j).ThrustLower =  sum(cactus(i,j).El_Len(cactus(i,j).UpperMask==false).*cactus(i,j).Thrust(cactus(i,j).UpperMask==false,:));
        
        ac(i,j).NormalMomUpper = sum(ac(i,j).El_Len(ac(i,j).UpperMask).*ac(i,j).NormalMom(ac(i,j).UpperMask,:));
        dms(i,j).NormalMomUpper = sum(ac(i,j).El_Len(ac(i,j).UpperMask).*dms(i,j).NormalMomDMSBaseAC(ac(i,j).UpperMask,:));
        qblade(i,j).NormalMomUpper =  sum(qblade(i,j).El_Len(qblade(i,j).UpperMask).*qblade(i,j).NormalMom(qblade(i,j).UpperMask,:));
        cactus(i,j).NormalMomUpper =  sum(cactus(i,j).El_Len(cactus(i,j).UpperMask).*cactus(i,j).NormalMom(cactus(i,j).UpperMask,:));
        
        ac(i,j).NormalMomLower = sum(ac(i,j).El_Len(ac(i,j).UpperMask==false).*ac(i,j).NormalMom(ac(i,j).UpperMask==false,:));
        dms(i,j).NormalMomLower = sum(ac(i,j).El_Len(ac(i,j).UpperMask==false).*dms(i,j).NormalMomDMSBaseAC(ac(i,j).UpperMask==false,:));
        qblade(i,j).NormalMomLower =  sum(qblade(i,j).El_Len(qblade(i,j).UpperMask==false).*qblade(i,j).NormalMom(qblade(i,j).UpperMask==false,:));
        cactus(i,j).NormalMomLower =  sum(cactus(i,j).El_Len(cactus(i,j).UpperMask==false).*cactus(i,j).NormalMom(cactus(i,j).UpperMask==false,:));

        ac(i,j).TangentialForceUpper = sum(ac(i,j).El_Len(ac(i,j).UpperMask).*ac(i,j).TangentialForce(ac(i,j).UpperMask,:));
        dms(i,j).TangentialForceUpper = sum(ac(i,j).El_Len(ac(i,j).UpperMask).*dms(i,j).TangentialForceDMSBaseAC(ac(i,j).UpperMask,:));
        qblade(i,j).TangentialForceUpper =  sum(qblade(i,j).El_Len(qblade(i,j).UpperMask).*qblade(i,j).TangentialForce(qblade(i,j).UpperMask,:));
        cactus(i,j).TangentialForceUpper =  sum(cactus(i,j).El_Len(cactus(i,j).UpperMask).*cactus(i,j).TangentialForce(cactus(i,j).UpperMask,:));
        
        ac(i,j).TangentialForceLower = sum(ac(i,j).El_Len(ac(i,j).UpperMask==false).*ac(i,j).TangentialForce(ac(i,j).UpperMask==false,:));
        dms(i,j).TangentialForceLower = sum(ac(i,j).El_Len(ac(i,j).UpperMask==false).*dms(i,j).TangentialForceDMSBaseAC(ac(i,j).UpperMask==false,:));
        qblade(i,j).TangentialForceLower =  sum(qblade(i,j).El_Len(qblade(i,j).UpperMask==false).*qblade(i,j).TangentialForce(qblade(i,j).UpperMask==false,:));
        cactus(i,j).TangentialForceLower =  sum(cactus(i,j).El_Len(cactus(i,j).UpperMask==false).*cactus(i,j).TangentialForce(cactus(i,j).UpperMask==false,:));
        
        ac(i,j).NormalForceUpper = sum(ac(i,j).El_Len(ac(i,j).UpperMask).*ac(i,j).NormalForce(ac(i,j).UpperMask,:));
        dms(i,j).NormalForceUpper = sum(ac(i,j).El_Len(ac(i,j).UpperMask).*dms(i,j).NormalForceDMSBaseAC(ac(i,j).UpperMask,:));
        qblade(i,j).NormalForceUpper =  sum(qblade(i,j).El_Len(qblade(i,j).UpperMask).*qblade(i,j).NormalForce(qblade(i,j).UpperMask,:));
        cactus(i,j).NormalForceUpper =  sum(cactus(i,j).El_Len(cactus(i,j).UpperMask).*cactus(i,j).NormalForce(cactus(i,j).UpperMask,:));
        
        ac(i,j).NormalForceLower = sum(ac(i,j).El_Len(ac(i,j).UpperMask==false).*ac(i,j).NormalForce(ac(i,j).UpperMask==false,:));
        dms(i,j).NormalForceLower = sum(ac(i,j).El_Len(ac(i,j).UpperMask==false).*dms(i,j).NormalForceDMSBaseAC(ac(i,j).UpperMask==false,:));
        qblade(i,j).NormalForceLower =  sum(qblade(i,j).El_Len(qblade(i,j).UpperMask==false).*qblade(i,j).NormalForce(qblade(i,j).UpperMask==false,:));
        cactus(i,j).NormalForceLower =  sum(cactus(i,j).El_Len(cactus(i,j).UpperMask==false).*cactus(i,j).NormalForce(cactus(i,j).UpperMask==false,:));
        
        % Span-length-weighted mean vertical induction (Uz/U_inf) over each CACTUS blade, per azimuth
        cactus(i,j).InductionWUpper = sum(cactus(i,j).El_Len(cactus(i,j).UpperMask).*cactus(i,j).Induction_W(cactus(i,j).UpperMask,:))./sum(cactus(i,j).El_Len(cactus(i,j).UpperMask));
        cactus(i,j).InductionWLower =  sum(cactus(i,j).El_Len(cactus(i,j).UpperMask==false).*cactus(i,j).Induction_W(cactus(i,j).UpperMask==false,:))./sum(cactus(i,j).El_Len(cactus(i,j).UpperMask==false));
        
        
        
    end
end
sprintf("Running complete");

save('data_structures/cactus.mat', 'cactus');
save('data_structures/qblade.mat', 'qblade');
save('data_structures/ac.mat', 'ac');
save('data_structures/dms.mat', 'dms');

sprintf("Saving complete");

%% Section to go through the CENER data and store values

% CENER URANS results for two meshes (folder names: 'data_ansys', 'data_snappy'), 10 deg azimuth files
[cener_ansys.cp, cener_ansys.ct, cener_ansys.power, cener_ansys.thrust, cener_ansys.Span, cener_ansys.Azimuth, cener_ansys.Fn_upper, cener_ansys.Ft_upper, cener_ansys.Fn_lower, cener_ansys.Ft_lower, cener_ansys.El] = ReadCENERFile('CENER_results/data_ansys', 10);
[cener_snappy.cp, cener_snappy.ct, cener_snappy.power, cener_snappy.thrust, cener_snappy.Span, cener_snappy.Azimuth, cener_snappy.Fn_upper, cener_snappy.Ft_upper, cener_snappy.Fn_lower, cener_snappy.Ft_lower, cener_snappy.El] = ReadCENERFile('CENER_results/data_snappy', 10);

% Sum over the span stations of each blade -> blade-integrated Fn, Ft per azimuth.
% NOTE: 'cener_ansys.Fn' is not a field returned by ReadCENERFile (fields are Fn_upper/Fn_lower), so this loop
% errors as written; the CENER structures are saved to 'data_structures_new' (not 'data_structures').
for i = 1:length(cener_ansys.Fn(1,:))
    cener_ansys.NormalForceUpper(:, i) = sum(cener_ansys.Fn_upper(:,i));
    cener_ansys.TangentialForceUpper(:, i) =  sum(cener_ansys.Ft_upper(:,i));
    
    cener_snappy.NormalForceUpper(:, i) =  sum(cener_snappy.Fn_upper(:,i));
    cener_snappy.TangentialForceUpper(:, i) =  sum(cener_snappy.Ft_upper(:,i));
    
    cener_ansys.NormalForceLower(:, i) = sum(cener_ansys.Fn_lower(:,i));
    cener_ansys.TangentialForceLower(:, i) =  sum(cener_ansys.Ft_lower(:,i));
    
    cener_snappy.NormalForceLower(:, i) =  sum(cener_snappy.Fn_lower(:,i));
    cener_snappy.TangentialForceLower(:, i) =  sum(cener_snappy.Ft_lower(:,i));
end
save('data_structures_new/cener_ansys.mat', 'cener_ansys');
save('data_structures_new/cener_snappy.mat', 'cener_snappy');
% cener.data;

%% Section to go through data from PowerFLOW and store values

% PowerFLOW (Yan Wu), last revolution of the coupled primary/secondary rotor simulation
[pflow.cp, pflow.ct, pflow.power, pflow.thrust, pflow.Azimuth, pflow.Fn_upper, pflow.Ft_upper, pflow.Fn_lower, pflow.Ft_lower] = ReadPFLOWFile('PowerFLOW_Yan');
save('data_structures/pflow.mat', 'pflow');

