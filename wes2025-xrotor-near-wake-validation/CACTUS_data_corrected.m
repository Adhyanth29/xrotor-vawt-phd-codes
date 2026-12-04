% CACTUS_data_corrected.m - extracts a 1D velocity profile (vs. height or vs. lateral position) from a CACTUS
% volumetric field at a given streamwise position; revised version of CACTUS_data.m (D. Bensason, modified by
% A. Giri Ajay) that works on dimensional coordinates and grid lines instead of bin averages.
% This version loads ALL cases at once from <path_cactus_mat>/CACTUS_X_Rotor.mat, a struct array
% CACTUS_X_Rotor(iPhase, iPitch) in the dimensional paper frame (fields x_R, y_R, z_R [m], U_uinf, V_uinf,
% W_uinf [m/s] induced velocities, as produced by create_CACTUS_field_data_structures.m).
% Called by test_plot_horizontal_slices.m. See CACTUS_data_discrete.m for the per-case-file variant used
% for the published figures. WES 2025 (Giri Ajay, Bensason, De Tavernier, Wind Energ. Sci. 10, 1829-1847).
% [X_cactus_sim_data, H_cactus_sim_data] = CACTUS_data_corrected(phase, des_slice, des_x_slice, type, orientation, path_cactus_mat, pitch)
% Inputs:
%   phase, pitch   : INDICES into the struct array CACTUS_X_Rotor (row = azimuth case, column = pitch case),
%                    not angles (the INPUTS comment below says degrees, but the code indexes with them).
%   des_slice      : position of the profile line [m]: lateral y for orientation 'y/R' (profile vs. height z),
%                    height z for orientation 'z/R' (profile vs. lateral y). Callers pass (y/R)*D/2 or (z/R)*D/2.
%   des_x_slice    : streamwise position X of the plane [m] (callers pass the PIV plane position in mm / 1000)
%   type           : 'X-type' (X-Rotor) or 'H-type'
%   orientation    : 'y/R' -> profile along z at fixed y;  anything else ('z/R') -> profile along y at fixed z
%   path_cactus_mat: folder with the .mat files
% Outputs:
%   X_cactus_sim_data : struct with fields z (or y) [m] (1 x Npts, unique grid coordinates along the line),
%                       U, V, W [m/s] = INDUCED velocity components (freestream NOT added; callers add U_inf to U)
%   H_cactus_sim_data : same for 'H-type'; set to 0 for 'X-type' (and vice versa)
% Method: (1) streamwise - if X does not coincide with a CACTUS x-plane, linear interpolation between the two
% closest x-planes; (2) cross-plane - if the requested y (or z) coincides with a grid line, that line is taken,
% otherwise all points lying between the two closest grid lines are taken and, for every unique z (or y), the
% velocities of those two lines are arithmetically averaged (not distance-weighted). Grid points are matched
% with exact equality (==), which relies on the coordinates being copied unchanged from the CACTUS grid and
% on (1-alpha)*y + alpha*y reproducing y exactly in floating point after the streamwise interpolation.
% NOTE: in the 'y/R' branch for 'H-type', H_cactus_sim_data.z = z_list uses an undefined variable (Z_list is
% the variable filled); the H-type path also reads variable CACTUS_X_Rotor. Only 'X-type' is used in practice.
% Function for loading and extracting flowfield data from CACTUS data
% function indluced if we are pulling data for the X-Rotor simulations or
% that for the H-type (scaled) -- author: David Bensason

% Modifications to the code by Adhyanth Giri Ajay - 09/10/2024


function [X_cactus_sim_data,H_cactus_sim_data] = CACTUS_data_corrected(phase,des_slice, des_x_slice, type,orientation, path_cactus_mat, pitch)
% INPUTS:
%       phase: the phase of the rotor in degrees
%       des_slice: the desired slice in Y or Z from the velocity field
%       des_x_slice: the desired slice in X from the velocity field to
%       compared with experimental data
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
    
    % Streamwise interpolation: the two CACTUS x-planes closest to the requested X [m].
    % Find unique values of slice
    x_unique = unique(cactus.x_R);
    x_required = des_x_slice; % Where do I want the slice  % requested streamwise position X [m]

    % Find closests two valuesV_uinf  (assuming the values do not exactly
    % match)
    [val, d] = mink(abs(x_unique - x_required),2);   
    lowest = d(1);
    sec_lowest= d(2);

    % X does not coincide with a grid plane: interpolate linearly between the two closest planes,
    % f(X) = (f1*(x2 - X) + f2*(X - x1))/(x2 - x1). Coordinates are already in the paper frame (the old
    % 'flipped' comment below refers to CACTUS_data.m).
    if val(1)~=0

        % Find the entries at this value 
        % Plane 1 
        % Z and Y are flipped for referecne from cactus to global
        index1 = find(cactus.x_R==x_unique(lowest)); 
        x1 = cactus.x_R(index1);
        y1 = cactus.y_R(index1);
        z1 = cactus.z_R(index1);
        U1 = cactus.U_uinf(index1);
        V1 = cactus.V_uinf(index1);
        W1 = cactus.W_uinf(index1);
    
        % Plane 2
        index2 = find(cactus.x_R==x_unique(sec_lowest)); 
        x2 = cactus.x_R(index2);
        y2 = cactus.y_R(index2);
        z2 = cactus.z_R(index2);
        U2 = cactus.U_uinf(index2);
        V2 = cactus.V_uinf(index2);
        W2 = cactus.W_uinf(index2);
    
        % Perform interpolation between the planes 
        alpha = (x_required - x1) ./ (x2 - x1);
    
        % Linear interpolation for the distance 
        Zq = (1 - alpha) .* z1 + alpha .* z2;
        Yq = (1 - alpha) .* y1 + alpha .* y2;
    
        % Weighted interpolation for the velocities
        Uq = (U1 .*((x2 - x_required))+ U2 .*(x_required-x1))./(x2 - x1);
        Vq = (V1 .*((x2 - x_required))+ V2 .*(x_required-x1))./(x2 - x1);
        Wq = (W1 .*((x2 - x_required))+ W2 .*(x_required-x1))./(x2 - x1);

    % X coincides with a grid plane: take that plane directly.
    else
        % Find the entries at this value 
        % Plane 1 
        % Z and Y are flipped for referecne from cactus to global
        index1 = find(cactus.x_R==x_unique(lowest)); 
        x1 = cactus.x_R(index1);
        y1 = cactus.y_R(index1);
        z1 = cactus.z_R(index1);
        U1 = cactus.U_uinf(index1);
        V1 = cactus.V_uinf(index1);
        W1 = cactus.W_uinf(index1);

        Zq = z1;
        Yq = y1;
        Uq = U1;
        Vq = V1;
        Wq = W1;
    end

    
    % Profile along z at fixed lateral position y = des_slice.
    if strcmpi('y/R',orientation) % Case where we look slice at given y/R location
        % Extract data on a slice 
        y_slice = des_slice; 

        % Find unique values of slice
        y_unique = unique(cactus.y_R);
        y_required = y_slice; % Where do I want the slice  % requested lateral position y [m]
    
        % Find closests two valuesV_uinf
        [val_y, d_y] = mink(abs(y_unique - y_required),2);   
        lowest_y = d_y(1);
        sec_lowest_y= d_y(2);

        
        if val_y(1) == 0 %If the location matches exactly
            index_case  = find(Yq == y_unique(lowest_y));  % this 0.07 is (possibly) half the grid spacing of the laser 
            
        else %If the value does not match exactly
            index_case  = find(Yq>=min(y_unique(lowest_y),y_unique(sec_lowest_y)) & Yq<=max(y_unique(lowest_y),y_unique(sec_lowest_y)));  % this 0.07 is (possibly) half the grid spacing of the laser 
            
        end
    
    %Extract data at these columns 
        cond_flowfield = [Yq(index_case)...
        Zq(index_case)...
        Uq(index_case)...
        Vq(index_case)...
        Wq(index_case)];

        % For every unique height z, average U, V, W over the selected line(s) (one exact line, or the two
        % lines bracketing y). Arrays are initialised with NaN (0/0) so heights without data stay NaN.
        % The following statements averages between either the two closest
        % planes or the single exact value itself
        z_unique = unique(Zq);
        U_list = zeros(1,length(z_unique))/0; 
        V_list = zeros(1,length(z_unique))/0; 
        W_list = zeros(1,length(z_unique))/0; 
        Z_list = zeros(1,length(z_unique))/0; 

        % Find averages of flow velocity in each set
        for c = 1:length(z_unique)
            z_val = z_unique(c);
            indices = find(z_val == cond_flowfield(:,2));
            % Mean height_value 
            %mean_Z = mean(cond_flowfield(indices,2)); 
            mean_U = mean(cond_flowfield(indices,3));
            mean_V = mean(cond_flowfield(indices,4));
            mean_W = mean(cond_flowfield(indices,5));
            % Append to list
            Z_list(c) = z_val; 
            U_list(c) = mean_U;
            V_list(c) = mean_V;
            W_list(c) = mean_W;
        end
        
        if strcmpi('X-type',type)
            X_cactus_sim_data.z =  Z_list;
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
        
    % Profile along y at fixed height z = des_slice (same procedure with y and z swapped).
    else % Case where we look slice at given z/R location
     
        % Extract data on a slice 
        z_slice = des_slice; 

        % Find unique values of slice
        z_unique = unique(cactus.z_R);
        z_required = z_slice; % Where do I want the slice  % requested height z [m]
    
        % Find closests two valuesV_uinf
        [val_z, d_z] = mink(abs(z_unique - z_required),2);   
        lowest_z = d_z(1);
        sec_lowest_z = d_z(2);

        
        if val_z(1)~=0 %If the location does not match exactly where we want
            index_case  = find(Zq>=min(z_unique(lowest_z),z_unique(sec_lowest_z)) & Zq<=max(z_unique(lowest_z),z_unique(sec_lowest_z)));  % this 0.07 is (possibly) half the grid spacing of the laser 
        
        else %If the value matches exactly, the second lowest value will be equally spaced. So we will have more than one for sec_lowest_y
            index_case  = find(Zq == z_unique(lowest_z));  % this 0.07 is (possibly) half the grid spacing of the laser 
        end

       
        cond_flowfield = [Yq(index_case)...
        Zq(index_case)...
        Uq(index_case)...
        Vq(index_case)...
        Wq(index_case)];

        % For every unique lateral position y, average U, V, W over the selected line(s).
        % The following statements averages between either the two closest
        % planes or the single exact value itself
        y_unique = unique(Yq);
        U_list = zeros(1,length(y_unique))/0; 
        V_list = zeros(1,length(y_unique))/0; 
        W_list = zeros(1,length(y_unique))/0; 
        Y_list = zeros(1,length(y_unique))/0; 

        % Find averages of flow velocity in each set
        for c = 1:length(y_unique)
            y_val = y_unique(c);
            indices = find(y_val == cond_flowfield(:,1));
            % Mean height_value 
            mean_U = mean(cond_flowfield(indices,3));
            mean_V = mean(cond_flowfield(indices,4));
            mean_W = mean(cond_flowfield(indices,5));
            % Append to list
            Y_list(c) = y_val; 
            U_list(c) = mean_U;
            V_list(c) = mean_V;
            W_list(c) = mean_W;
        end
               
        if strcmpi('X-type',type)
            X_cactus_sim_data.y = Y_list;
            X_cactus_sim_data.U = U_list;
            X_cactus_sim_data.V = V_list;
            X_cactus_sim_data.W = W_list;
            H_cactus_sim_data =0;
        else 
            H_cactus_sim_data.y=  Y_list;
            H_cactus_sim_data.U = U_list;
            H_cactus_sim_data.V = V_list;
            H_cactus_sim_data.W = W_list;
            X_cactus_sim_data =0;
            
        end
    end
end