% ReadACFile.m - reader for the 2D actuator cylinder (2DAC) model output of the full-scale X-Rotor.
% Part of the model-comparison database for: A. Giri Ajay et al., "Aerodynamic model comparison for an
% X-shaped vertical-axis wind turbine", Wind Energ. Sci. 9, 453-470, 2024 (doi:10.5194/wes-9-453-2024).
% Called by benchmark_data_storage.m (stored as the 'ac' structure).
%
% Signature:
%   [CT,CP,U0,AoA,NormalForce,TangentialForce,VRel,ZCoord,Span,Radius,VA,Azimuth,Chord,UpperMask,ElementLength]
%       = ReadACFile(filename, AerofoilDataFileLocation)
% Inputs:
%   filename                 Excel workbook (.xls) written by the 2DAC code, one per (tsr, pitch) case, e.g.
%                            '2DAC_results/case_XRotor_Uinf_12_tsr_40._pitch_0.xls'. Sheets used:
%                            'Simulation_properties' (col 2: row 6 = U0, row 8 = CP, row 9 = CT, row 10 = power,
%                            row indices as returned by readmatrix), 'Section_pitch_degrees', 'InflowAngle_degrees',
%                            'NormalForce_N_per_m', 'TangentialForce_N_per_m' (each: row 1 = azimuth [deg],
%                            column 1 = element index/label, data from (2,2)), 'Blade_elements_dimensions' and
%                            'Blade_elements_description' (one row per blade element / 2D slice).
%   AerofoilDataFileLocation folder (with trailing '/') holding the polars as .csv files with columns
%                            [AoA (deg), CL, CD]; the file name is taken from the element description sheet
%                            with its 3-character extension replaced by 'csv'.
% Outputs (Nel = number of blade elements over lower + upper blade, Naz = number of azimuth positions):
%   CT, CP          rotor thrust and power coefficients reported by the 2DAC [-]
%   U0              freestream velocity [m/s]
%   AoA             angle of attack = inflow angle + section pitch [deg], Nel x Naz
%   NormalForce     blade normal force per unit span [N/m], Nel x Naz
%   TangentialForce blade tangential force per unit span [N/m], Nel x Naz
%   VRel            relative velocity back-calculated from the normal force and polars [m/s], Nel x Naz
%   ZCoord          element height (column 2 of 'Blade_elements_dimensions') [m], Nel x 1
%   Span            distance of the element centre from the blade root along the blade [m], Nel x 1
%                   (lower-blade entries first, then upper; both measured positive from the root)
%   Radius          local rotor radius of the element [m], Nel x 1
%   VA              column 10 of 'Blade_elements_dimensions'; used downstream as the blade cone angle from the
%                   vertical in radians (cos(VA) projects the normal force onto the horizontal plane)
%   Azimuth         azimuth positions [deg], 1 x Naz (AC azimuth reference; DMS data are shifted onto it)
%   Chord           element chord [m], Nel x 1
%   UpperMask       logical, true for upper-blade ('TopBlade') elements, Nel x 1
%   ElementLength   element length along the blade [m], Nel x 1
function [CT,CP,U0,AoA,NormalForce,TangentialForce,VRel,ZCoord,Span,Radius,VA,Azimuth,Chord,UpperMask,ElementLength] = ReadACFile(filename,AerofoilDataFileLocation)

% Read  Data
        
        % Rotor-integrated quantities (CT, CP, power, U0) from the properties sheet; Power is read but not returned
        DataFloat = readmatrix(filename,'Sheet','Simulation_properties');
        CT = DataFloat(9,2);
        CP = DataFloat(8,2);
        Power = DataFloat(10,2);
        U0 = DataFloat(6,2);
        
        clear DataFloat
        % Section pitch angle per element and azimuth [deg]; row 1 of the sheet holds the azimuth grid [deg]
        DataFloat = readmatrix(filename,'Sheet','Section_pitch_degrees');
        Pitch = DataFloat(2:end,2:end);
        Azimuth = DataFloat(1,2:end);
        clear DataFloat
        % Inflow angle phi per element and azimuth [deg]
        DataFloat = readmatrix(filename,'Sheet','InflowAngle_degrees');
        Inflow = DataFloat(2:end,2:end);
        %Calculate Angle of attack
        AoA = Inflow + Pitch;  % angle of attack alpha = phi + beta_section [deg]
        clear DataFloat
        % Element geometry, one row per blade element (2D slice): col 2 = z [m], col 3 = radius [m],
        % col 4 = element length [m], col 9 = chord [m], col 10 = VA (see header)
        DataFloat = readmatrix(filename,'Sheet','Blade_elements_dimensions');
        ZCoord = DataFloat(1:end,2);
        ElementLength = DataFloat(1:end,4);
        Radius = DataFloat(1:end,3);
        Chord = DataFloat(1:end,9);
        VA = DataFloat(1:end,10);
        % Sectional loads per unit span [N/m] (Nel x Naz)
        DataFloat = readmatrix(filename,'Sheet','NormalForce_N_per_m');
        NormalForce = DataFloat(2:end,2:end);
        clear DataFloat
        DataFloat = readmatrix(filename,'Sheet','TangentialForce_N_per_m');
        TangentialForce = DataFloat(2:end,2:end);
        clear DataFloat
        % Element description sheet read as text: col 2 = blade label ('TopBlade' = upper blade),
        % col 3 = aerofoil polar file name for that element
        DataType = {'char','char','char'};
        opts = spreadsheetImportOptions('NumVariables',3,'Sheet','Blade_elements_description','VariableTypes',DataType);
        DataFloat = readmatrix(filename,opts);
        AerofoilDist = DataFloat(2:end,3);
        UpperMask = strcmp(DataFloat(2:end,2),'TopBlade');  % true for upper-blade elements
        LowerMask = ~UpperMask;  % true for lower-blade elements
        ElementLengthU = ElementLength(UpperMask);
        % Distance from the blade root to the element centre [m]. For the lower blade the cumulative sum is taken
        % from the root outwards (flip-cumsum-flip, assuming the lower elements are stored tip -> root), for the upper
        % blade from the root outwards; half an element length is subtracted to get the element centre
        % (first element length of each blade used).
        Span = [flip(cumsum(flip(ElementLength(LowerMask))))- ElementLength(1)/2 ; cumsum(ElementLength(UpperMask)) - ElementLengthU(1)/2];

        
        % Interpolate CL and CD from each element's polar at the computed angle of attack (not returned)
        for i = 1:length(AerofoilDist)
            Aerodata = readmatrix([AerofoilDataFileLocation,AerofoilDist{i}(1:end-3),'csv']);
            CL(i,:) = interp1(Aerodata(:,1),Aerodata(:,2),AoA(i,:));
            CD(i,:) = interp1(Aerodata(:,1),Aerodata(:,3),AoA(i,:));
        end
        
        % Normal and tangential force coefficients from lift/drag using the inflow angle phi:
        % Cn = CL cos(phi) + CD sin(phi), Ct = CL sin(phi) - CD cos(phi)  (Ct is not used further)
        Cn = CL.*cosd(Inflow) + CD.*sind(Inflow);
        Ct = CL.*sind(Inflow) - CD.*cosd(Inflow);
        % Relative velocity recovered from Fn = 0.5 rho Vrel^2 c Cn with rho = 1.225 kg/m^3:
        % Vrel = sqrt(Fn / (0.5 rho Cn c)) [m/s] (complex/undefined where Fn/Cn < 0)
        VRel = sqrt(NormalForce./(0.5 * 1.225 * Cn.* Chord));