% plot_shed_vort_PAPER.m - 3D kinematic schematic of the tip-vortex trajectories and swept vortex sheets of the
% four blades (B1t, B2t upper; B1b, B2b lower) of the 1.5 m lab-scale X-Rotor at azimuths 0, 45, 90, 135 deg
% (1 x 4 tiles). Companion of WES 2025 Fig. 2 (Giri Ajay, Bensason, De Tavernier, Wind Energ. Sci. 10,
% 1829-1847), which shows the top view of the same construction; used to interpret which blade passage produced
% the vortices seen in the PIV/CACTUS planes (Figs. 6-7). Same model as plot_shed_vort_X_Rotor.m:
% points on the blade move on circles, released vorticity convects with the undisturbed freestream
% (x = r*sin(theta) + U_inf*(1 - a)*t_age, a = 0), no wake expansion or induction.
% Units: trajectories in mm (R = 750 mm, U_inf = 4000 mm/s), normalised by D = 2R; rotor rendering
% (create_XROTOR_3D.m, metres) normalised by D = 1.5 m. No figure is exported.
% Needs create_XROTOR_3D.m and NACA0018.xlsx.
% Description: Plot the x-Rotor with shed vortices behind as a figure 

%% Plot the wake behind the blade 

Vort_schematic = figure();
tcl = tiledlayout(1,4, TileSpacing='tight', Padding='tight');

%Azimuth list
% Azimuths theta [deg] of the four tiles (the PIV phases).
phase_list = [0, 45, 90, 135];

%Start loop to plot the 1x4 plot of the vortex schematic
for i = 1:length(phase_list)

    % Geometry constants: tower_height is only a vertical offset that is subtracted again; R [mm]; D [m]
    % (for the rendering); crossbeam_height = vertical offset of the upper-blade root [mm].
    tower_height = 600;
    R = 750; 
    D = 1.5;
    crossbeam_height = 10;
    des_phase = phase_list(i);
    tower_diameter = 0.05;
    
    
    nexttile()
    % Plotting the X-Rotor in space
     x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, des_phase, "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);
    
    surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off')
    hold on   
    surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off');
    surf(x_rotor.blade1.x/D,x_rotor.blade1.y/D,x_rotor.blade1.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off')
    surf(x_rotor.blade2.x/D,x_rotor.blade2.y/D,x_rotor.blade2.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off')
    surf(x_rotor.blade3.x/D,x_rotor.blade3.y/D,x_rotor.blade3.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off');
    surf(x_rotor.blade4.x/D,x_rotor.blade4.y/D,x_rotor.blade4.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off');
    
    % N = 2 + theta/360 revolutions traced back in time, 200 points per revolution. Blade 1 starts at 0,
    % blade 2 at pi; minus sign = counter-clockwise rotation in x = r*sin(theta), y = r*cos(theta).
    N = 2+(des_phase/360); 
    res_per_cycle = 200; 
    % Blade 1 theta
    th = linspace(0,N*2*pi,N*res_per_cycle);
    theta = -1*th; 
    % Blade 2 theta 
    th2 = linspace(pi,N*(2*pi)+pi,N*res_per_cycle);
    theta2 = -1*th2; 
    
    % Kinematics: Omega = lambda*U_inf/R = 4*4/0.75 [rad/s], one_rot = 2*pi/Omega = period [s].
    TSR = 4; 
    rad_s = TSR*4/0.75; 
    one_rot = 2*pi/rad_s; 
    %time_step = one_rot/res_per_cycle; 
    time = linspace(0,N*one_rot,N*res_per_cycle); 
    % radisus: 10 radii from root (250 mm) to tip (750 mm) for the swept vortex sheets; radius_single: tip only.
    radisus = linspace(250,750,10); 
    radius_single = 750;
    %radisus = [500]
    % Blade 1
    xc_list1 = []; 
    yunit_list1 = []; 
    zunit_list1  = [];
    % Blade 2
    xc_list2 = []; 
    yunit_list2 = []; 
    zunit_list2  = [];
    % Blade 3
    xc_list3 = []; 
    yunit_list3 = []; 
    zunit_list3  = [];
    % Blade 4
    xc_list4 = []; 
    yunit_list4 = []; 
    zunit_list4  = [];

    % Block 1: tip trajectories only (r = R), drawn as lines.
    %PLotting just the tip-vortices
    for w = radius_single
        r = w; 
        % Generate and plot x,y,z for each theta
        % Blade 1
        xunit = r * sin(theta);
        yunit = r * cos(theta);
        % Height on the coned blade: upper Z = crossbeam_height + (r - 250)/tan(30 deg), lower Z = -(r - 250)/tan(50 deg)
        % [mm] (cone angles 30 and 50 deg from vertical). Blades 1 and 2 share the same heights; zunit3 is used for
        % the lower blades (lists 3 and 4).
        zunit = zeros(length(theta),1) + tower_height + crossbeam_height+ (r-250)/tand(30);
        %Blade 3 
        zunit3 = zeros(length(theta),1) + tower_height - (r-250)/tand(50);
        %Blade 2
        xunit2 = r * sin(theta2);
        yunit2 = r * cos(theta2);   
        %h = plot3(xunit, yunit,zunit,'k');
        xlabel('x/D','Interpreter','latex','FontSize',15)
        ylabel('y/D','Interpreter','latex','FontSize',15)
        if i==1
            zlabel('z/D','Interpreter','latex','FontSize',15)
        end
        % Convection over the age of each point (time reversed with flip): x_c = x + t_age*U_inf*(1 - a).
        % Convection 
        xc = []; 
        xc2 = []; 
        %xunit_fliped = flip(xunit); 
        flipped_time = flip(time); 
        induction = 0; 
        % NOTE: this inner loop reuses i, the tile-loop variable; MATLAB restores the outer i at the next tile, but
        % the 'if i==1' zlabel test in block 2 sees the inner value.
        for i = 1:length(flipped_time)
            % Blade 1 
            x = xunit(i)+ flipped_time(i)*4000*(1-induction); 
            xc = [xc;x];  
            % Blade 2 
            x2 = xunit2(i)+ flipped_time(i)*4000*(1-induction); 
            xc2 = [xc2;x2];
            
        end
        % Append trajectories normalised by D = 2R; heights relative to the cross-beam.
        xc_list1 = [xc_list1;xc'/(R*2)]; 
        yunit_list1 = [yunit_list1;yunit/(R*2)];
        zunit_list1 = [zunit_list1;(zunit'-tower_height)/(R*2)];
        
        xc_list2 = [xc_list2;xc2'/(R*2)]; 
        yunit_list2 = [yunit_list2;yunit2/(R*2)];
        zunit_list2 = [zunit_list2;(zunit'-tower_height)/(R*2)];
        
        xc_list3= [xc_list3;xc'/(R*2)]; 
        yunit_list3 = [yunit_list3;yunit/(R*2)];
        zunit_list3 = [zunit_list3;(zunit3'-tower_height)/(R*2)];
        
        xc_list4= [xc_list4;xc2'/(R*2)]; 
        yunit_list4 = [yunit_list4;yunit2/(R*2)];
        zunit_list4 = [zunit_list4;(zunit3'-tower_height)/(R*2)];
    end
    % Tip-vortex lines; colours with alpha = 150/256 (B1t magenta, B2t blue, B1b yellow, B2b dark green).
    plot3(xc_list1, yunit_list1, zunit_list1,'LineWidth', 1.5, 'color',[216 27 96 150]/256,'DisplayName','B1t', HandleVisibility='off')
    plot3(xc_list2, yunit_list2, zunit_list2,'LineWidth', 1.5, 'color',[30 136 229 150]/256,'DisplayName','B2t', HandleVisibility='off')
    plot3(xc_list3, yunit_list3, zunit_list3,'LineWidth', 1.5, 'color',[255 193 7 150]/256,'DisplayName','B1b', HandleVisibility='off')
    plot3(xc_list4, yunit_list4, zunit_list4,'LineWidth', 1.5, 'color',[0 77 64 150]/256,'DisplayName','B2b', HandleVisibility='off')


    % Block 2: points at all 10 radii along the span, appended to the same lists (the tip line stays as row 1),
    % so that the surf calls below draw the vortex sheet swept by each blade.
    %This is for the surf plot
    for w = radisus
        r = w; 
        % Generate and plot x,y,z for each theta
        % Blade 1
        xunit = r * sin(theta);
        yunit = r * cos(theta);
        zunit = zeros(length(theta),1) + tower_height + crossbeam_height+ (r-250)/tand(30);
        %Blade 3 
        zunit3 = zeros(length(theta),1) + tower_height - (r-250)/tand(50);
        %Blade 2
        xunit2 = r * sin(theta2);
        yunit2 = r * cos(theta2);   
        %h = plot3(xunit, yunit,zunit,'k');
        xlabel('x/D','Interpreter','latex','FontSize',15)
        ylabel('y/D','Interpreter','latex','FontSize',15)
        if i==1
            zlabel('z/D','Interpreter','latex','FontSize',15)
        end
        % Convection 
        xc = []; 
        xc2 = []; 
        %xunit_fliped = flip(xunit); 
        flipped_time = flip(time); 
        induction = 0; 
        for i = 1:length(flipped_time)
            % Blade 1 
            x = xunit(i)+ flipped_time(i)*4000*(1-induction); 
            xc = [xc;x];  
            % Blade 2 
            x2 = xunit2(i)+ flipped_time(i)*4000*(1-induction); 
            xc2 = [xc2;x2];
            
        end
        xc_list1 = [xc_list1;xc'/(R*2)]; 
        yunit_list1 = [yunit_list1;yunit/(R*2)];
        zunit_list1 = [zunit_list1;(zunit'-tower_height)/(R*2)];
        
        xc_list2 = [xc_list2;xc2'/(R*2)]; 
        yunit_list2 = [yunit_list2;yunit2/(R*2)];
        zunit_list2 = [zunit_list2;(zunit'-tower_height)/(R*2)];
        
        xc_list3= [xc_list3;xc'/(R*2)]; 
        yunit_list3 = [yunit_list3;yunit/(R*2)];
        zunit_list3 = [zunit_list3;(zunit3'-tower_height)/(R*2)];
        
        xc_list4= [xc_list4;xc2'/(R*2)]; 
        yunit_list4 = [yunit_list4;yunit2/(R*2)];
        zunit_list4 = [zunit_list4;(zunit3'-tower_height)/(R*2)];
    end
    daspect([1 1 1])
    Vort_schematic.Position = [100 100 1300 400];
    % 3D view direction; axes in X/D, Y/D, Z/D.
    v = [3.5 -5 4];
    [caz,cel] = view(v);
    xlim([-0.5 0.5])
    ylim([-0.5 0.5])
    zlim([-0.5 0.75])
    box on 
    xticks([-0.5:0.25:1])
    yticks([-0.5:0.25:0.5])
    zticks([-0.5:0.25:0.75])
    grid on
    %light
    % Semi-transparent sheets swept by each blade (these carry the legend entries).
    surf(xc_list1, yunit_list1, zunit_list1,'edgecolor','none','FaceAlpha',0.15,'facecolor',[216 27 96]/256,'DisplayName','B1t')
    surf(xc_list2, yunit_list2, zunit_list2,'edgecolor','none','FaceAlpha',0.15,'facecolor',[30 136 229]/256,'DisplayName','B2t')
    surf(xc_list3, yunit_list3, zunit_list3,'edgecolor','none','FaceAlpha',0.15,'facecolor',[255 193 7]/256,'DisplayName','B1b')
    surf(xc_list4, yunit_list4, zunit_list4,'edgecolor','none','FaceAlpha',0.15,'facecolor',[0 77 64]/256,'DisplayName','B2b')
    fit = sprintf('Azimuth $\\theta$ = %i$^\\circ$',des_phase);
    set(gca,'TickLabelInterpreter','latex')
    title(fit,'Interpreter','latex','FontSize',15 )


    
end
L = legend('Interpreter','latex', 'Location','east');
L.AutoUpdate = 'off';