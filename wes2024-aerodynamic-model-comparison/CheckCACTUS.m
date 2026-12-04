% CheckCACTUS.m - consistency check of the CACTUS post-processing (script, no function).
% Recomputes rotor C_T and C_P by projecting the CACTUS element normal/tangential forces (ElementData file)
% into the rotor frame and integrating them over the blade, and stores them next to the rotor-averaged
% values CACTUS itself writes in its RevData file (CT1/CP1 = own projection, CT2/CP2 = CACTUS output).
% Appears to have been used to check the force-projection convention used for the X-Rotor in the
% WES 2024 model comparison (A. Giri Ajay et al., Wind Energ. Sci. 9, 453-470, doi:10.5194/wes-9-453-2024).
% No figure is produced; compare CT1 vs CT2 and CP1 vs CP2 in the workspace.
% NOTE: the case read here is a straight-bladed H-type VAWT ('hvawt' files in CACTUS_h_rotor/, constant
% chord 6 m, R = 75 m, frontal area 150*300 m^2), not the X-Rotor, so there is no coning-angle projection.
% Inputs (relative to the working folder): CACTUS_h_rotor/hvawt_U12_TSR<10*tsr>_pitch_<pitch>_ElementData
% and ..._RevData (CACTUS csv outputs). Run from the folder that contains CACTUS_h_rotor/.
%% Compare thrust for CACTUS force projection vs CACTUS values
% Case matrix: fixed blade pitch offsets beta [deg] and tip-speed ratios lambda = omega*R/U_inf [-].
pitchlist = -20:5:20;
tsrlist = 4:0.5:5;
% Loop: k indexes tsrlist (rows of the result matrices), j indexes pitchlist (columns).
for k = 1:length(tsrlist)
    for j = 1:length(pitchlist)
        % NOTE: pitch is taken from pitchlist(k) and tsr from tsrlist(j), i.e. the two indices are swapped
        % with respect to the loop limits; with 3 TSRs and 9 pitches tsrlist(j) exceeds its length for j > 3.
        % Kept as in the original - check the intended pairing before re-running.
        pitch = pitchlist(k);
        tsr = tsrlist(j);
        filenameCACTUS_rev = sprintf('CACTUS_h_rotor/hvawt_U12_TSR%g_pitch_%g_RevData',tsr*10,pitch);
        filenameCACTUS = sprintf('CACTUS_h_rotor/hvawt_U12_TSR%g_pitch_%g_ElementData',tsr*10,pitch);
        Nel = 36;  % number of blade elements per blade in the CACTUS H-rotor run
        Chord = 6;  % blade chord [m] (constant, straight blade)
        Uref = 12;  % freestream velocity U_inf [m/s]
        rho = 1.225;  % air density [kg/m^3]
        Area = 150*300;  % reference (frontal) area [m^2] used for this case, 150*300; the X-Rotor value is 12 870 m^2
        R = 75;  % rotor radius [m]; CACTUS positions are normalised by R
        % CACTUS ElementData: one row per (time step, blade, element). Columns used below (1-based):
        % 2 = azimuth [rad], 3 = blade no., 4 = element no., 6/7/8 = element x/y/z position in CACTUS axes normalised by R
        % (CACTUS y = rotation axis, called Z in this script; CACTUS z is called Y here),
        % 9 = angle of attack [deg], 15 = relative velocity Ur normalised by U_inf, 24/25 = normal/tangential
        % force coefficients Cn, Ct (based on the local relative velocity and chord).
        RawData = readmatrix(filenameCACTUS);
        BladeNumber = RawData(:,3);
        ElementNumber = RawData(:,4);
        AoARaw = RawData(:,9);
        CnRaw = RawData(:,24);
        CtRaw = RawData(:,25);
        UrRaw = RawData(:,15) * Uref;  % relative velocity [m/s] (CACTUS gives Ur/U_inf)
        XRaw = RawData(:,6)*R;
        YRaw = RawData(:,8)*R;
        RadLRaw = (XRaw.^2 + YRaw.^2).^(0.5);  % local radius of each element from the rotation axis [m]
        ZRaw = RawData(:,7) * R;
        AzimuthRaw = RawData(:,2)*180/pi;  % azimuth [deg]
        % Only blade 1 is extracted; all elements of that blade are stacked as rows (row = element,
        % column = time step).
        BladeToCheck = 1;
        ElementToCheck = 1:Nel;
        
        
        % Pre-allocate [Nel x Ntime] arrays using the number of time steps of element 1 / blade 1.
        mask = ElementNumber == 1 & BladeNumber == 1;
        Azimuth = zeros(length(ElementToCheck),sum(mask));
        AoA = zeros(length(ElementToCheck),sum(mask));
        Z = zeros(length(ElementToCheck),sum(mask));
        Cn = zeros(length(ElementToCheck),sum(mask));
        Ct = zeros(length(ElementToCheck),sum(mask));
        Ur = zeros(length(ElementToCheck),sum(mask));
        RadL = zeros(length(ElementToCheck),sum(mask));
        
        % Re-arrange the long-format CACTUS table into [element x time] matrices for blade 1.
        for i = 1:length(ElementToCheck)
            Ind = ElementToCheck(i);
            mask = ElementNumber == ElementToCheck(i) & BladeNumber == BladeToCheck;
            Azimuth(Ind,:) = AzimuthRaw(mask);
            AoA(Ind,:) = AoARaw(mask);
            Z(Ind,:) = ZRaw(mask);
            Cn(Ind,:) = CnRaw(mask);
            Ct(Ind,:) = CtRaw(mask);
            Ur(Ind,:) = UrRaw(mask);
            RadL(Ind,:) = RadLRaw(mask);
        end
        %clear AzimuthRaw AoARaw CnRaw CtRaw UrRaw RadLRaw
        % Dimensional element forces per unit span [N/m]: F = 0.5*rho*c*Ur^2*C. Ct is negated so that
        % the tangential force is positive in the direction of rotation (driving torque).
        Normal1 = 0.5 * rho *  Chord .* Ur.^2 .* Cn;
        Tangential1 = 0.5 * rho *  Chord .* Ur.^2 .* -Ct;
        
        % Rotate the forces from the pitched-chord frame to the zero-pitch (blade-tangent) frame:
        % F_n0 = F_n cos(beta) + F_t sin(beta), F_t0 = F_t cos(beta) - F_n sin(beta)
        % (same convention as ReadCACTUSFile.m for the X-Rotor upper blades).
        Normal = Normal1.*cosd(pitch) + Tangential1.*sind(pitch);
        Tangential = Tangential1.*cosd(pitch) - Normal1.*sind(pitch);
        
        % Keep (roughly) the last revolution: time steps within 355 deg of the final azimuth, wrapped to [0,360).
        FinalMask = Azimuth(1,:) > Azimuth(1,end)-355;
        Azimuth = mod(Azimuth(:,FinalMask),360);
        Normal = Normal(:,FinalMask);
        Tangential = Tangential(:,FinalMask);
        AoA = AoA(:,FinalMask);
        Z = Z(:,FinalMask);
        RadL = RadL(:,FinalMask);
        Ur = Ur(:,FinalMask);
        SpanCoord = Z(:,1);
        
        % Sort the retained revolution by azimuth so that all arrays are ordered 0 -> 360 deg.
        [~,I] = sort(Azimuth(1,:));
        Azimuth = Azimuth(:,I);
        Normal = Normal(:,I);
        Tangential = Tangential(:,I);
        AoA = AoA(:,I);
        Z = Z(:,I);
        RadL = RadL(:,I);
        Ur = Ur(:,I);
        % Element height [m]: twice the height of the first element centre, i.e. assumes uniform elements
        % starting at Z = 0 (H-rotor discretisation).
        ElH = Z(1,1)*2;
        
        % Streamwise (thrust) force per unit span of the straight blade: T = F_n sin(theta) + F_t cos(theta),
        % theta = azimuth [deg]. Note the sign of the F_t term differs from the X-Rotor scripts
        % (-F_t cos(theta) in benchmark_data_storage.m). Which sign is right depends on the azimuth origin and rotation
        % sense of this H-rotor run, which cannot be verified from the script; compare CT1 with CT2 to judge.
        Thrust = Normal .* sind(Azimuth) + Tangential .* cosd(Azimuth) ;
        % Torque per unit span [N m/m] = F_t * local radius.
        Torque = Tangential .*RadL;
        
        % Blade-integrated thrust and torque time series [N], [N m]: sum over elements times element height,
        % times 2 for the two blades (second blade assumed identical, phase-shifted by 180 deg).
        Thrust2 = 2 * sum(Thrust * ElH);
        Torque2 = 2* sum(Torque * ElH);
        
        % Revolution-averaged rotor thrust [N] and torque [N m].
        RotorThrust = mean(Thrust2);
        RotorTorque = mean(Torque2);
        
        % C_T = T / (0.5 rho U^2 A) and C_P = Q*omega / (0.5 rho U^3 A) with omega = lambda*U/R (WES 2024 Eqs. 1-2).
        CT1(k,j) = RotorThrust/ (0.5 * rho * Uref^2 * Area);
        CP1(k,j) = RotorTorque * (Uref * tsr / R) / (0.5* rho * Uref^3 * Area);
        
        % CACTUS's own rotor-averaged coefficients from the last row of RevData: column 2 = C_P, column 5 = C_T.
        data = readmatrix(filenameCACTUS_rev);
        CP2(k,j) = data(end,2);
        CT2(k,j) = data(end,5);
    end
end
