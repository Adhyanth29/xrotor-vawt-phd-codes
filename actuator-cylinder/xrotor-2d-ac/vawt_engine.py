# vawt_engine.py - quasi-3D wrapper of the 2D actuator cylinder (AC) for a VAWT of arbitrary blade shape (X-Rotor).
# Not used for the published WES 2024 results (those used the ferreira-ac code, i.e. '../Carlos AC Code/Calculations'; confirmed by the author).
#
# The rotor is cut into horizontal slices (one per blade element); each slice is solved as an aerodynamically
# independent 2D AC (actuator_cylinder_x.actuator_cylinder) with its local radius, local tip-speed ratio, local
# chord/radius ratio, local cone angle and a Prandtl tip-loss factor; slice loads and powers are then summed.
# This is the '2DAC' approach described in WES 2024 (Giri Ajay et al., doi:10.5194/wes-9-453-2024, Sect. 2.1.2 and Fig. 3:
# 139 slices, 5 deg azimuthal steps, refinement at tips and root); an AC model of this type is also used in the XROTOR deliverables (D2.3/D2.4).
#
# Functions:
#   define_geometry_blade_description() - refine the blade control-section table into slice elements
#   PrandtlTipRootCorrection()          - tip/root loss factor used per slice
#   model()                             - loop over slices, call the AC, integrate rotor C_P, C_T
#   set_pitch_angle_in_polar()          - per-slice pitch offsets (only blade sections listed as active)
# Called from x_rotor_main.py. Geometry convention of the blade table: Y = height [m] (vertical, along the rotation
# axis), X = radius [m] from the rotation axis.
# Hard-coded output: model() writes cp_ct_height.csv to an absolute Windows/OneDrive folder and
# figures/Cp_CtvsHeight.eps (relative); adapt out_folder before running.



# libraries
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
# NOTE: unused import (sympy.true); kept.
from sympy import true
#plt.style.use('ggplot')
import actuator_cylinder_x as ac

# define_geometry_blade_description(blade_description, refinement=3)
# Inputs : blade_description - DataFrame read from the blade control-point spreadsheet (e.g.
#            XRotor_scaled_blade_control_points.xls), one row per original blade section with columns
#            'Start Y (m)', 'End Y (m)' (heights), 'Start X (m)', 'End X (m)' (radii), 'Start chord (m)',
#            'End chord (m)', 'Airfoil' (polar file name), 'Section' (e.g. 'BottomBlade', 'TopBlade').
#          refinement - number of sub-elements each original section is split into (int, or array with one
#            value per row, as passed from x_rotor_main from the 'Refinement' column).
# Output : dict blade_data with, for N = total number of elements (= number of 2D AC slices):
#    height (N,) [m] mid-height; radius (N,) [m] mid-radius; dheight, dradius (N,) [m] element extent in height and
#    radius; height_end, radius_end (N, 2) [m] start/end values; chord (N,) [m] mid-chord (linear taper);
#    angle (N,) [rad] element inclination from the vertical, atan(dr/dz) (cone angle, sign follows dr/dz);
#    airfoil, section: lists (N) of polar name and section name; bladelength (N,) [-] curvilinear coordinate of the
#    element centre along the whole tabulated blade, normalised to 0..1 (used for the tip-loss factor).
def define_geometry_blade_description(blade_description, refinement=3):
    # builds geometry of blade sections from input data

    # blade_description -> structure that defines each portion of the blade
    # refinement -> number of new section to partion the original blade section length

    nsections_orig = len(blade_description) # number of original sections of the blade  # number of rows in the blade table
    # Number of nodes per original section (refinement + 1). NOTE: int8 limits refinement to < 127.
    refinement_list = np.ones(nsections_orig,dtype='int8')*(refinement+1)
    height = np.array([])
    radius = np.array([])
    dheight = np.array([])
    dradius = np.array([])
    # Dummy first row (np.empty) for the (start, end) arrays, deleted after the loop.
    height_end = np.empty([1,2])
    radius_end = np.empty([1,2])
    chord = np.array([])
    angle_to_normal = np.array([])
    bladelength = np.array([])
    airfoil = []
    section = []

    # Loop over original sections: linear interpolation of height, radius and chord between start and end, element
    # mid-values and extents, and inclination angle from the local slope dr/dz.
    for i in range(nsections_orig):
        # Create linear height nodes
        height_endpoints = np.append(np.array(blade_description['Start Y (m)'][i] ),np.array(blade_description['End Y (m)'][i] ))  # [start, end] height [m]
        radius_endpoints = np.append(np.array(blade_description['Start X (m)'][i] ),np.array(blade_description['End X (m)'][i] ))  # [start, end] radius [m]
        chord_endpoints = np.append(np.array(blade_description['Start chord (m)'][i] ),np.array(blade_description['End chord (m)'][i] ))  # [start, end] chord [m]
        height_temp = np.linspace(height_endpoints[0], height_endpoints[1], refinement_list[i], endpoint=True)
        height= np.append(height, (height_temp[1:]+height_temp[:-1])/2)  # element mid-heights [m]
        dheight= np.append(dheight, (height_temp[1:]-height_temp[:-1]))  # element height extents dz [m]
        height_end= np.append(height_end, np.transpose([height_temp[:-1],height_temp[1:]]),axis=0)
        radius_temp = np.linspace(radius_endpoints[0], radius_endpoints[1], refinement_list[i], endpoint=True)
        radius= np.append(radius, (radius_temp[1:]+radius_temp[:-1])/2)  # element mid-radii [m]
        dradius= np.append(dradius, (radius_temp[1:]-radius_temp[:-1]))  # element radial extents dr [m]
        radius_end= np.append(radius_end, np.transpose([radius_temp[:-1],radius_temp[1:]]),axis=0)
        chord_temp = np.linspace(chord_endpoints[0], chord_endpoints[1], refinement_list[i], endpoint=True)
        chord= np.append(chord, (chord_temp[1:]+chord_temp[:-1])/2)          # element mid-chords [m]
        angle_to_normal_temp = np.arctan(np.gradient(radius_temp)/np.gradient(height_temp))  # inclination from the vertical at the nodes, atan(dr/dz) [rad]
        angle_to_normal= np.append(angle_to_normal, (angle_to_normal_temp[1:]+angle_to_normal_temp[:-1])/2)  # element value = mean of its two nodes
        for m in range(refinement_list[i]-1):
            airfoil.append(blade_description['Airfoil'][i])        
            section.append(blade_description['Section'][i]) 

    height_end = np.delete(height_end, 0, 0)
    radius_end = np.delete(radius_end, 0, 0)
    # dheight = height_end[1:]-height_end[:-1]
    # dradius = radius_end[1:]-radius_end[:-1]
    # Element length along the blade, sqrt(dz^2 + dr^2) [m], and normalised curvilinear position of the element centre:
    #   s_i = (cumsum(ds)_i - ds_i/2) / total length.
    sectionlength = np.sqrt(dheight**2+dradius**2)
    bladelength = np.cumsum(sectionlength)  # cumulative length at element ends [m]
    # bladelength =np.append(np.array([0.000]), bladelength)
    bladelength = (bladelength-sectionlength/2)/np.max(bladelength) # non-dimensioning  # non-dimensional position s of the element centre [0..1]

    blade_data = {'height': height, 'radius': radius, 'dheight': dheight, 'dradius': dradius, 'height_end': height_end, 'radius_end': radius_end,'chord': chord, 'angle': angle_to_normal, 'airfoil': airfoil, 'section':section, 'bladelength': bladelength}
    return blade_data



# PrandtlTipRootCorrection(r_R, rootradius_R, tipradius_R, TSR, NBlades, axial_induction)
# (adapted from a HAWT BEM code). Returns (F_root*F_tip, F_tip, F_root), all with the shape of r_R.
# Formula as implemented (the author's formulation, considered correct as implemented - confirmed by the author; it differs
# from the textbook Prandtl factor by the square root, the fixed a = 0.3 and the loss acting at one end only):
#   F_tip  = [ (2/pi) arccos( exp( -B/2 (r_tip - r)/r sqrt(1 + (TSR r)^2/(1 - a)^2) ) ) ]^0.5
#   F_root = [ (2/pi) arccos( exp(  B/2 (r_root - r)/r sqrt(1 + (TSR r)^2/(1 - a)^2) ) ) ]^0.5
# NaN values (outside the valid range) are set to 0.
# In model() it is called with r_R = normalised blade-length coordinate s (0..1), r_root = 0, r_tip = 1, the LOCAL
# tip-speed ratio of the slice and a fixed a = 0.3. With r_root = 0, (r_root - r)/r = -1 for every s, so
# F_root = [ (2/pi) arccos( exp( -B/2 sqrt(1 + (TSR_local s)^2/(1 - a)^2) ) ) ]^0.5 does not vanish at s = 0: it tends to
# [ (2/pi) arccos(exp(-B/2)) ]^0.5 (= 0.87 for B = 2) for s -> 0 and to 1 for large TSR_local*s. Hence only the s = 1
# end of the blade table gets a factor going to 0 (F_tip); the s = 0 end and the blade root (junction of lower and
# upper blade, somewhere inside 0 < s < 1) do not get a classical tip/root loss.
# The factor is used in the AC as w_induced = k_a * w / F (induced velocities divided by F).
def PrandtlTipRootCorrection(r_R, rootradius_R, tipradius_R, TSR, NBlades, axial_induction):
    """
    This function calcualte steh combined tip and root Prandtl correction at agiven radial position 'r_R' (non-dimensioned by rotor radius), 
    given a root and tip radius (also non-dimensioned), a tip speed ratio TSR, the number lf blades NBlades and the axial induction factor
    """
    temp1 = -NBlades/2*(tipradius_R-r_R)/r_R*np.sqrt( 1+ ((TSR*r_R)**2)/((1-axial_induction)**2))
    Ftip = np.array((2/np.pi*np.arccos(np.exp(temp1)))**0.5)  # tip factor (sqrt of Prandtl's F)
    Ftip[np.isnan(Ftip)] = 0
    temp1 = NBlades/2*(rootradius_R-r_R)/r_R*np.sqrt( 1+ ((TSR*r_R)**2)/((1-axial_induction)**2))
    Froot = np.array((2/np.pi*np.arccos(np.exp(temp1)))**0.5)  # root factor (sqrt of Prandtl's F)
    Froot[np.isnan(Froot)] = 0
    return Froot*Ftip, Ftip, Froot


# model(height, radius, dheight, chord, angle_to_normal, bladelength, blades, n_el, polars, polar_angle_pitch,
#       omega, wind, rho=1.225, ds_flag=0)
# Inputs : geometry arrays (N,) from define_geometry_blade_description() [m, m, m, m, rad, -]; blades [-];
#          n_el [-] azimuthal elements per slice (72 -> 5 deg); polars: ONE polar DataFrame (alpha [deg], cl, cd,
#          cm) used for every slice; polar_angle_pitch (N, n_el) [deg] pitch offset per slice and azimuth
#          (from set_pitch_angle_in_polar); omega [rad/s] rotor speed; wind = U_inf [m/s]; rho [kg/m^3];
#          ds_flag 0/1 dynamic stall off/on.
# Outputs: total_cp, total_ct [-] rotor coefficients based on the summed slice area; area [m^2] frontal area
#          sum(2 r_i dz_i); thetatemp (n_el,) [deg] azimuths; blade_section_fn, blade_section_ft (N, n_el) [N/m] blade
#          normal / tangential force per unit blade span; blade_section_mp (N, n_el) [Nm/m] pitching moment per
#          unit span; blade_section_alpha (N, n_el) [deg] angle of attack incl. pitch offset; cp_local, ct_local (N,)
#          [-] slice coefficients; area_local (N,) [m^2] slice frontal areas.
# Side effects: prints per-slice results, writes cp_ct_height.csv (absolute path below), saves
# figures/Cp_CtvsHeight.eps and shows a C_p/C_t-vs-height plot (plt.show() blocks until closed).
def model(height, radius,dheight, chord, angle_to_normal, bladelength ,  blades, n_el, polars, polar_angle_pitch, omega ,wind, rho = 1.225, ds_flag = 0):
    # Runs the model and returns the overall rotor CP.
    # operates by dividing the turbine into elements specified by the given nodes
    # this is done by taking the midpoint radius of the element, calculating the power of the element
    # summing the total power from each of the elements, and then dividing by the power available using the summed area
    # of the elements.

    
    # determine radius for TSR calculation
    # max_rad = np.max(radius)
    # tipspeed = tsr * wind
    # omega = tipspeed / max_rad
    # TU Delft house-style colours for plotting.
    cyan = '#00A6D6'
    dark_blue = '#0066a2'
    light_blue = '#82d7c6'
    green = '#00a390'
    light_green = '#99d28c'
    red = '#c3312f'
    orange = '#eb7245'
    yellow = '#f1be3e'
    
    # Rotor speed [rpm].
    rpm = omega * 60 / (2 * np.pi)

    # define variables to store info from elements
    # Per-slice storage: performance (N,) and azimuthal loads (N, n_el).
    tsr_local = np.zeros(len(height))
    cp_local = np.zeros(len(height) )
    ct_local = np.zeros(len(height) )
    power_local = np.zeros(len(height) )
    thrust_local = np.zeros(len(height) )
    area_local = np.zeros(len(height) )
    blade_section_fn = np.zeros([len(height),n_el])
    blade_section_ft = np.zeros([len(height),n_el])
    blade_section_mp = np.zeros([len(height),n_el])
    blade_section_alpha = np.zeros([len(height),n_el])
    

    print('calculating for omega = %2.3f' % omega)
    # iterate through elements
    for i in range(len(height)):
        # determine element dimensions
        # Slice geometry: frontal area A_i = 2 r_i dz_i [m^2]; local tip-speed ratio lambda_i = omega r_i / U_inf
        # (written via rpm); c/r of the slice; cone angle; normalised blade-length position for the tip loss.
        height_local = dheight[i]
        radius_local = radius[i]  # slice radius [m]
        area_local[i] = height_local * 2 * radius_local  # slice frontal area [m^2]
        tsr_local[i] = rpm * radius_local / wind * 2 * np.pi / 60  # local tip-speed ratio omega*r/U_inf [-]
        c_r = chord[i] / radius_local  # chord-to-local-radius ratio [-]
        ang_normal = angle_to_normal[i]  # cone angle from the vertical [rad]
        s_bladelength = bladelength[i]  # normalised blade-length coordinate [-]
        # Prandtl factor of this slice (F_root*F_tip), with a = 0.3 assumed.
        tip_correction,_,_=PrandtlTipRootCorrection(s_bladelength, 0, 1, tsr_local[i], blades, 0.3)



        # Same polar for all slices (the per-airfoil list for a tapered blade is commented out in x_rotor_main).
        polarlocal=polars
        print('calculating element: {}'.format(i))
        # run the actuator cylinder model: it returns: ct, cp, theta, alpha, fn, ft
        # only thing needed is cp.
        # 2D AC of the slice; theta_p = 0 (pitch enters through polar_angle_pitch[i, :] in degrees).
        ct_local[i],cp_local[i], thetatemp, alphatemp, fntemp, fttemp, mptemp, __ = ac.actuator_cylinder(blades, tsr_local[i], c_r,ang_normal, polarlocal,polar_angle_pitch[i,:],0, n_el,tip_correction,rho, ds_flag)
        
        # Back to dimensional loads: the AC works with R = U_inf = 1 (rho included), so
        # F [N/m] = F_nd * U_inf^2 * r_i and M_p [Nm/m] = M_nd * U_inf^2 * r_i^2.
        blade_section_fn[i,:]=fntemp*(wind**2*radius_local)
        blade_section_ft[i,:]=fttemp*(wind**2*radius_local)
        blade_section_mp[i,:]=mptemp*(wind**2*radius_local**2)
        blade_section_alpha[i,:]=alphatemp  # angle of attack [deg]
        
        # from the cp determine local power

        # Slice power and thrust: P_i = 0.5 rho C_P,i A_i U^3 [W], T_i = 0.5 rho C_T,i A_i U^2 [N].
        power_local[i] = 0.5 * rho * cp_local[i] * area_local[i] * wind ** 3  # slice power [W]
        thrust_local[i] = 0.5 * rho * ct_local[i] * area_local[i] * wind ** 2  # slice thrust [N]
        print('Height: %2.3fm TSR: %2.3f local CP:%2.3f local Ct:%2.3f local power: %3.3f W, alpha_max: %2.3f, alpha_min: %2.3f' % (height[i] + height_local/2, tsr_local[i], cp_local[i],ct_local[i], power_local[i],np.max(alphatemp),np.min(alphatemp)))

    # Rotor totals: C_P = sum(P_i) / (0.5 rho A U^3), C_T = sum(T_i) / (0.5 rho A U^2), A = sum(A_i).
    power = np.sum(power_local)  # rotor power [W]
    area = np.sum(area_local)  # rotor frontal area [m^2]
    # Calculate total cp
    total_cp = power / (0.5 * area * rho * wind ** 3)  # rotor power coefficient [-]
    total_ct = np.sum(thrust_local) / (0.5 * area * rho * wind ** 2)  # rotor thrust coefficient [-]
    print('Omega: {}, Total Cp: {}, Total Ct: {}, Total Power: {}'.format(omega, total_cp,total_ct, power))
    
    
    # Write slice C_p, C_t vs height. NOTE: hard-coded absolute Windows/OneDrive output folder.
    df= pd.DataFrame({'height': height, 'Cp': cp_local, 'Ct': ct_local})

    # write datafile
    #out_folder = os.getcwd() + '\\to_simcenter\\'
    out_folder = 'C:\\Users\\adhyanthgiriaj\\OneDrive - Delft University of Technology\\PhD Content\\XROTOR Design\\XRotor_beam_elements\\Scaled_model_test\\motion\\'
    df.to_csv(out_folder + 'cp_ct_height.csv')
    
    # Plot slice C_p (left axis) and C_t (right axis) versus height; saved as figures/Cp_CtvsHeight.eps (the folder
    # 'figures' must exist).
    fig, ax = plt.subplots()
    l1, = ax.plot(height, cp_local, cyan, label='Cp', linewidth = 2)
    ax.set_ylabel(r'$C_p$', fontsize = 18)
    ax.set_ylim([0.1, 0.8])
    ax1 = ax.twinx()
    l2, = ax1.plot(height, ct_local, dark_blue, linestyle= 'dashed', label = 'Ct', linewidth = 2)
    ax1.set_ylabel(r'$C_t$', fontsize = 18)
    ax1.set_ylim([0., 0.8])
    ax.set_xlabel('Height h [m]', fontsize = 18)
    plt.legend([l1, l2], [r'$C_p$', r'$C_t$'], fontsize = 12)
    ax.tick_params(axis='both', labelsize = 18)
    plt.tight_layout()
    plt.grid()
    fig.savefig("figures/Cp_CtvsHeight.eps",dpi=1200,  bbox_inches = 'tight',    pad_inches = 0, format = 'eps', transparent = True)
    #fig.savefig("figures/Cp_CtvsHeight.png",dpi=1200,  bbox_inches = 'tight',    pad_inches = 0)
    plt.title("Cp,Ct vs Height")
    plt.show()
    
    return total_cp,total_ct, area , thetatemp, blade_section_fn, blade_section_ft,blade_section_mp, blade_section_alpha,cp_local,ct_local,area_local


# set_pitch_angle_in_polar(sections, list_active_sections, polar_angle, n_el)
# Inputs : sections - list (N) of section names per slice (blade_data['section']); list_active_sections - names of
#          the sections that receive a pitch offset; polar_angle (len(list_active_sections), 1 or n_el) - offset of
#          each active section (degrees, since it is added to the angle of attack in degrees in the AC);
#          n_el - azimuthal elements.
# Output : polar_angle_section_rotation (N, n_el) - per-slice, per-azimuth offset; 0 for sections not listed.
def set_pitch_angle_in_polar(sections,list_active_sections,polar_angle,n_el):
    
    polar_angle_section_rotation = np.zeros([len(sections),n_el])  # output array (N, n_el)


    for i in range(len(sections)):
        local_section = sections[i]

        for j in range(len(list_active_sections)):
            if list_active_sections[j]==local_section:
               polar_angle_section_rotation[i,:]=polar_angle[j,:]




    return polar_angle_section_rotation

# NOTE: compares with 'main' instead of '__main__', so this block never runs when the file is executed.
if __name__ == 'main':
    file_blade_shape = 'XRotor_scaled_blade_control_points.xls'
    blade_description = pd.read_excel(file_blade_shape)
    blade_data = define_geometry_blade_description(blade_description, 3)
