% plot_shed_vort_X_Rotor.m - kinematic schematic of the blade-tip trajectories of the 1.5 m lab-scale X-Rotor,
% seen from above, at azimuth theta = 0. Basis of WES 2025 Fig. 2 (Giri Ajay, Bensason, De Tavernier, Wind
% Energ. Sci. 10, 1829-1847: 'Top-view schematic of tip trajectory of the top blades at azimuth 0 ... No wake
% expansion or induction is assumed').
% Model: the tip of each blade moves on a circle of radius R while the released tip vortex is convected
% downstream with the undisturbed freestream, x = R*sin(theta) + U_inf*(1 - a)*t_age with induction a = 0,
% over N = 2 + theta/360 revolutions. Only the upper-blade tips (B1t, B2t) are drawn; lower ones are commented out.
% Units: the trajectory is computed in mm (R = 750 mm, U_inf = 4000 mm/s) and normalised by D = 2R; the rotor
% rendering (create_XROTOR_3D.m, metres) is normalised by D = 1.5 m.
% Needs create_XROTOR_3D.m and NACA0018.xlsx. Export (figures_publication/x-rotor_description.pdf) is commented out.
% Description: Plot the x-Rotor with shed vortices behind as a figure 

%% Plot the wake behind the blade 

Vort_schematic = figure();

%Azimuth list
phase_list = [0];

blade_list = [1, 2, 3, 4];  % unused

%Start loop to plot the 1x4 plot of the vortex schematic
for i = 1:length(phase_list)
    % Geometry constants. tower_height (600) is only an arbitrary vertical offset that is subtracted again.
    tower_height = 600;
    R = 750; 
    D = 1.5;
    crossbeam_height = 10;
    des_phase = phase_list(i);
    tower_diameter = 0.05;
    x_rotor = create_XROTOR_3D(tower_height, tower_diameter, D, 0.5, des_phase, "NACA0018.xlsx", [0.075,0.075], [0.075,0.075], [0.5,0.5], 1, 0.625, 0, 30, 50, 0.01);

    
       
    hold on   
    % Number of revolutions traced back in time and points per revolution.
    N = 2+(des_phase/360); 
    res_per_cycle = 200; 
    % Blade 1 starts at theta = 0, blade 2 at theta = pi; the minus sign gives counter-clockwise rotation in the
    % convention x = r*sin(theta), y = r*cos(theta) (same as create_XROTOR_3D.m).
    % Blade 1 theta
    th = linspace(0,N*2*pi,N*res_per_cycle);
    theta = -1*th; 
    % Blade 2 theta 
    th2 = linspace(pi,N*(2*pi)+pi,N*res_per_cycle);
    theta2 = -1*th2; 
    
    % Rotor kinematics: Omega = lambda*U_inf/R = 4*4/0.75 [rad/s]; one_rot = 2*pi/Omega = period [s].
    TSR = 4; 
    rad_s = TSR*4/0.75; 
    one_rot = 2*pi/rad_s; 
    %time_step = one_rot/res_per_cycle; 
    time = linspace(0,N*one_rot,N*res_per_cycle); 
    % Radii of the traced points [mm]: root (250) to tip (750); overwritten so that only the tip is traced.
    radisus = linspace(250,750,10); 
    radisus = 750;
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
    % For each traced radius: position on the rotor circle and height on the coned blade.
    for w = radisus
        r = w; 
        % Generate and plot x,y,z for each theta
        % Blade 1
        xunit = r * sin(theta);
        yunit = r * cos(theta);
        % Height of the point on the upper blade: Z = crossbeam_height + (r - r_root)/tan(30 deg) [mm]
        % (cone 30 deg from vertical); lower blade: Z = -(r - r_root)/tan(50 deg).
        zunit = zeros(length(theta),1) + tower_height + crossbeam_height+ (r-250)/tand(30);
        %Blade 3 
        zunit3 = zeros(length(theta),1) + tower_height - (r-250)/tand(50);
        %Blade 2
        xunit2 = r * sin(theta2);
        yunit2 = r * cos(theta2);   
        %h = plot3(xunit, yunit,zunit,'k');
        xlabel('X/D [-]','Interpreter','latex','FontSize',12)
        ylabel('Y/D [-]','Interpreter','latex','FontSize',12)
        if i==1
            zlabel('z/D','Interpreter','latex','FontSize',15)
        end
        % Convection of each point by the freestream over its age: time is reversed (flip) so that the earliest
        % released point has travelled furthest: x_c = x + t_age*U_inf*(1 - a), U_inf = 4000 mm/s, a = 0.
        % Convection 
        xc = []; 
        xc2 = []; 
        %xunit_fliped = flip(xunit); 
        flipped_time = flip(time); 
        induction = 0; 
        for j = 1:length(flipped_time)
            % Blade 1 
            x = xunit(j)+ flipped_time(j)*4000*(1-induction); 
            xc = [xc;x];  
            % Blade 2 
            x2 = xunit2(j)+ flipped_time(j)*4000*(1-induction); 
            xc2 = [xc2;x2];
            
        end
        % Store trajectories normalised by D = 2R [mm]; heights relative to the cross-beam.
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
    %     figure(2)
    %     h1 = plot3(xc/R, yunit/R,(zunit-tower_height)/R,'LineWidth',2,'Color',[197/256, 227/256, 126/256, 1]);
    %     hold on
    %     h2 = plot3(xc2/R, yunit2/R,(zunit-tower_height)/R,'LineWidth',2,'Color',[227/256, 132/256, 42/256, 1]);
    %     h3 = plot3(xc/R, yunit/R,(zunit3-tower_height)/R,'LineWidth',2,'Color',[104/256, 159/256, 57/256, 1]);
    %     h4 = plot3(xc2/R, yunit2/R,(zunit3-tower_height)/R,'LineWidth',2,'Color',[252/256, 191/256, 48/256,1]);
    end
    
    % Plotting the X-Rotor in space
    % Draw the rotor at theta = 0 and the tip trajectories of B1t (blade 1 upper) and B2t (blade 2 upper).
    % if blade_list(i) == 1
        surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off')
        surf(x_rotor.blade1.x/D,x_rotor.blade1.y/D,x_rotor.blade1.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off')
        % surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
        plot3(xc_list1, yunit_list1, zunit_list1,'color',[216 27 96]/256,'DisplayName','B1t')
        % title('B1t','Interpreter','latex','FontSize',15 )
    % elseif blade_list(i) == 2
        surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off');
        surf(x_rotor.blade3.x/D,x_rotor.blade3.y/D,x_rotor.blade3.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off')
        % surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
        plot3(xc_list2, yunit_list2, zunit_list2,'color',[30 136 229]/256,'DisplayName','B2t')
        % title('B2t','Interpreter','latex','FontSize',15 )
    % elseif blade_list(i) == 3
        % surf(x_rotor.strut1.x/D,x_rotor.strut1.y/D,x_rotor.strut1.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off')
        surf(x_rotor.blade2.x/D,x_rotor.blade2.y/D,x_rotor.blade2.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off');
        % surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
        % plot3(xc_list3, yunit_list3, zunit_list3,'color',[255 193 7]/256,'DisplayName','B1b')
        % title('B1b','Interpreter','latex','FontSize',15 )        
    % else
        surf(x_rotor.blade4.x/D,x_rotor.blade4.y/D,x_rotor.blade4.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off');
        % surf(x_rotor.strut2.x/D,x_rotor.strut2.y/D,x_rotor.strut2.z/D - tower_height/D,'FaceColor','k','HandleVisibility', 'off');
        % surf(x_rotor.tower.x/D,x_rotor.tower.y/D,x_rotor.tower.z/D - tower_height/D,'FaceColor','k')
        % plot3(xc_list4, yunit_list4, zunit_list4,'color',[0 77 64]/256,'DisplayName','B2b')
        % title('B2b','Interpreter','latex','FontSize',15 )
        
    % end
    daspect([1 1 1])
    Vort_schematic.Position = [100 100 400 400];
    % Top view (looking down the rotation axis).
    v = [0 0 90];
    [caz,cel] = view(v);
    xlim([-0.5 1])
    ylim([-0.75 0.75])
    zlim([-0.5 0.75])
    box on 
    xticks([-0.5:0.25:1])
    yticks([-0.5:0.25:0.5])
    zticks([-0.5:0.25:0.75])
    grid on
    %light
    
    % surf(xc_list2, yunit_list2, zunit_list2,'edgecolor','none','FaceAlpha',0.3,'facecolor',[30 136 229]/256,'DisplayName','B2t')
    % surf(xc_list3, yunit_list3, zunit_list3,'edgecolor','none','FaceAlpha',0.3,'facecolor',[255 193 7]/256,'DisplayName','B1b')
    
    fit = sprintf('Azimuth $\\theta$ = %i$^\\circ$',des_phase);
    set(gca,'TickLabelInterpreter','latex')
    title(fit,'Interpreter','latex','FontSize',12 )
    legend('Interpreter','latex', 'Location','south');
    
end
% exportgraphics(Vort_schematic, sprintf(append('figures_publication/x-rotor_description.pdf')), 'Resolution', 600);
