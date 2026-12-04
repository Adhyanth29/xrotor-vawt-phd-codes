% CACTUS_data.m - ORIGINAL (bin-averaged) version of the CACTUS profile extractor, written by D. Bensason and
% modified by A. Giri Ajay. Extracts a 1D velocity profile from a CACTUS volumetric field at a requested
% streamwise position X (linear interpolation between the two nearest CACTUS x-planes) along a line of
% constant y (profile vs. height) or constant z (profile vs. lateral position), averaging the points in bins.
% WES 2025 (Giri Ajay, Bensason, De Tavernier, 2025) context: comparison of CACTUS with stereo-PIV profiles.
% Superseded by CACTUS_data_corrected.m / CACTUS_data_discrete.m, which are the versions called by the
% plotting scripts; no script in this folder calls CACTUS_data.m.
% Expected input data: <path_cactus_mat>/CACTUS_X_Rotor.mat containing a struct array CACTUS_X_Rotor(iPhase, iPitch)
% with fields x_R, y_R, z_R (coordinates NORMALISED by R, CACTUS frame: y vertical, z lateral) and U_uinf, V_uinf,
% W_uinf (induced velocities normalised by U_inf). This is an older format than the dimensional one written by
% create_CACTUS_field_data_structures.m.
% Units of the inputs as used by the code: des_x_slice in mm (divided by R*1000 to get x/R), R in m,
% des_slice in units of R (y/R or z/R). 'phase' and 'pitch' are used as INDICES into the struct array (not degrees).
% Outputs: X_cactus_sim_data with fields z (or y) [in units of R], U = u/U_inf (total, induced + 1), V, W
% (induced, /U_inf); H_cactus_sim_data = 0 for type 'X-type'.
% NOTE: for type 'H-type' the file CACTUS_H_Rotor.mat is loaded but the code still reads the variable
% CACTUS_X_Rotor, so the H-type branch only works if that file contains a variable of that name.
% Function for loading and extracting flowfield data from CACTUS data
% function indluced if we are pulling data for the X-Rotor simulations or
% that for the H-type (scaled) -- author: David Bensason

% Modifications to the code by Adhyanth Giri Ajay - 09/10/2024


function [X_cactus_sim_data,H_cactus_sim_data] = CACTUS_data(phase,des_slice, des_x_slice,R,type,orientation, path_cactus_mat, pitch)
% INPUTS:
%       phase: the phase of the rotor in degrees
%       des_slice: the desired slice in Y or Z from the velocity field
%       des_x_slice: the desired slice in X from the velocity field to
%       compared with experimental data
%       R: radius of the rotor
%       type: Either "X-type" or "H-type"
%       orientation: to either look at Y slices or Z slices - either 'y/R' or
%       'z/R'
%       path: File path to load the mat files from CACTUS
%       pitch: The pitch angles of the blades

%OUTPUTS: 
%       X_cactus_sim_data: a structure containing the desired slice
%       location
%       H_cactus_sim_data: a structure containing the desired slice
%       location for the H-Rotor


    % Load data from path
    folder = path_cactus_mat; 
    
    % Pull data for the H-type or X-Rotor
    if strcmpi('X-type',type)
        file = sprintf('CACTUS_X_Rotor.mat');
    else 
        file = sprintf('CACTUS_H_Rotor.mat');
    end
    full_file = fullfile(folder,file); 
    load(full_file); %Reads all the files

    cactus = CACTUS_X_Rotor(phase,pitch); %Assigns only the required phase and pitch case into variable "cactus"
   
    clear CACTUS_X_Rotor
    
    % Streamwise interpolation: find the two CACTUS x-planes closest to the requested x/R.
    % Find unique values of slice
    x_unique = unique(cactus.x_R);
    x_required = des_x_slice/(R*1000); % Where do I want the slice  % requested x/R (des_x_slice in mm, R in m)

    % Find closests two valuesV_uinf
    d=sort(abs(x_unique-x_required));   
    lowest=find(abs(x_unique-x_required)==d(1));
    sec_lowest=find(abs(x_unique-x_required)==d(2)); 

    % Find the entries at this value 
    % Plane 1: the CACTUS frame is converted to the paper frame here (y_paper = -z_cactus, z_paper = y_cactus;
    % same for the velocity components).
    % Plane 1 
    % Z and Y are flipped for referecne from cactus to global
    index1 = find(cactus.x_R==x_unique(lowest)); 
    x1 = cactus.x_R(index1);
    y1 = -cactus.z_R(index1);
    z1 = cactus.y_R(index1);
    U1 = cactus.U_uinf(index1);
    V1 = -cactus.W_uinf(index1);
    W1 = cactus.V_uinf(index1);

    % Plane 2
    index2 = find(cactus.x_R==x_unique(sec_lowest)); 
    x2 = cactus.x_R(index2);
    y2 = -cactus.z_R(index2);
    z2 = cactus.y_R(index2);
    U2 = cactus.U_uinf(index2);
    V2 = -cactus.W_uinf(index2);
    W2 = cactus.V_uinf(index2);

    % Linear interpolation between plane 1 and plane 2 at x_required:
    % f(x) = (f1*(x2 - x) + f2*(x - x1))/(x2 - x1). The (y,z) grids of both planes are identical.
    % Perform interpolation between the planes 
    alpha = (x_required - x1) ./ (x2 - x1);
    % Linear interpolation for the distance 
    Zq = (1 - alpha) .* z1 + alpha .* z2;
    Yq = (1 - alpha) .* y1 + alpha .* y2;
    % Weighted interpolation for the velocities
    Uq = (U1 .*((x2 - x_required))+ U2 .*(x_required-x1))./(x2 - x1);
    Vq = (V1 .*((x2 - x_required))+ V2 .*(x_required-x1))./(x2 - x1);
    Wq = (W1 .*((x2 - x_required))+ W2 .*(x_required-x1))./(x2 - x1);

    % % Matrix data form
    % Y_mat = reshape(Yq,[101 101]);
    % Z_mat = reshape(Zq,[101 101]);
    % U_mat = reshape(Uq,[101 101]);
    % V_mat = reshape(Vq,[101 101]);
    % W_mat = reshape(Wq,[101 101]);
    % [curlx,cav] = curl(Y_mat',Z_mat',V_mat',W_mat'); 

    
    % Profile along z at fixed y: take all points within +-0.07 R of y = des_slice and average them in bins of
    % 0.07 R in z.
    if strcmpi('y/R',orientation) % Case where we look slice at given y/R location
        % Extract data on a slice 
        y_slice = des_slice; 

        % Find indexes that meet this condition plus a buffer
        index_case  = find(Yq>y_slice-0.07 & Yq<y_slice+0.07);  % this 0.07 is (possibly) half the grid spacing of the laser 
        %Extract data at these columns 
        cond_flowfield = [Yq(index_case)...
        Zq(index_case)...
        Uq(index_case)...
        Vq(index_case)...
        Wq(index_case)];
        
        % Define edges
        max_z = max(cond_flowfield(:,2));
        min_z = min(cond_flowfield(:,2));
        edges = min_z:0.07:max_z+0.21;  % bin edges in z [units of R], bin width 0.07 R
        z_list = []; 
        U_list =[]; 
        V_list = []; 
        W_list = []; 
        % Find averages of flow velocity in each bin 
        for c = 1:length(edges)-1
            indices = find(cond_flowfield(:,2)>edges(c) & cond_flowfield(:,2)<edges(c+1));
            % Mean height_value 
            mean_Z = mean(cond_flowfield(indices,2)); 
            mean_U = mean(cond_flowfield(indices,3));
            mean_V = mean(cond_flowfield(indices,4));
            mean_W = mean(cond_flowfield(indices,5));
            % Append to list
            z_list = [z_list;mean_Z]; 
            U_list = [U_list;mean_U];
            V_list = [V_list;mean_V];
            W_list = [W_list;mean_W];
        end
        U_list = U_list+1; % from induced to normalized
        
        if strcmpi('X-type',type)
            X_cactus_sim_data.z =  z_list;
            X_cactus_sim_data.U = U_list;
            X_cactus_sim_data.V = V_list;
            X_cactus_sim_data.W = W_list;
            
            H_cactus_sim_data =0;
            
        else 
            H_cactus_sim_data.z =  z_list;
            H_cactus_sim_data.U = U_list;
            H_cactus_sim_data.V = V_list;
            H_cactus_sim_data.W = W_list;
            
            X_cactus_sim_data =0;
        end
        
    % Profile along y at fixed z: same procedure with the roles of y and z swapped.
    else % Case where we look slice at given z/R location
        % Extract data on a slice 
        z_slice = des_slice; 
        
        % Find indexes that meet this condition plus a buffer
        index_case  = find(Zq>z_slice-0.07 & Zq<z_slice+0.07);
        %Extract data at these columns 
        cond_flowfield = [Yq(index_case)...
        Zq(index_case)...
        Uq(index_case)...
        Vq(index_case)...
        Wq(index_case)];
    
        % Define edges
        max_y = max(cond_flowfield(:,1));
        min_y = min(cond_flowfield(:,1));
        edges = min_y:0.07:max_y+0.21;  % bin edges in y [units of R], bin width 0.07 R
        y_list = []; 
        U_list =[]; 
        V_list = []; 
        W_list = []; 
        % Find averages of flow velocity in each bin 
        for c = 1:length(edges)-1
            indices = find(cond_flowfield(:,1)>edges(c) & cond_flowfield(:,1)<edges(c+1));
            % Mean height_value 
            mean_Y = mean(cond_flowfield(indices,1)); 
            mean_U = mean(cond_flowfield(indices,3));
            mean_V = mean(cond_flowfield(indices,4));
            mean_W = mean(cond_flowfield(indices,5));
            % Append to list
            y_list = [y_list;mean_Y]; 
            U_list = [U_list;mean_U];
            V_list = [V_list;mean_V];
            W_list = [W_list;mean_W];
        end
        U_list = U_list+1; % from induced to normalized
        
        if strcmpi('X-type',type)
            X_cactus_sim_data.y =  y_list;
            X_cactus_sim_data.U = U_list;
            X_cactus_sim_data.V = V_list;
            X_cactus_sim_data.W = W_list;
            H_cactus_sim_data =0;
        else 
            H_cactus_sim_data.y=  y_list;
            H_cactus_sim_data.U = U_list;
            H_cactus_sim_data.V = V_list;
            H_cactus_sim_data.W = W_list;
            X_cactus_sim_data =0;
            
        end
    end
end