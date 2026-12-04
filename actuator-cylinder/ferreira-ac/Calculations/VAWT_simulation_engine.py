# VAWT_simulation_engine.py - quasi-3D VAWT model built from stacked 2D actuator-cylinder slices.
#
# Original author: Carlos Simao Ferreira (TU Delft); used and adapted by Adhyanth Giri Ajay (TU Delft PhD,
# 2021-2026) for the X-Rotor (two coned blade parts: upper and lower blades joined at the cross-beam).
#
# Purpose: discretises a (possibly coned) blade defined section-by-section into horizontal slices, runs the 2DAC
# solver (Actuator_Cylinder.actuator_cylinder) independently on each slice with a Prandtl tip/root loss factor,
# and integrates slice power and thrust to rotor C_P and C_T. Per-slice, per-azimuth loads (F_n, F_t, M_p) and
# inflow angle are returned for loads analyses. This is the 2DAC model of WES 2024 (Giri Ajay et al.,
# Sect. 2.1.2: X-Rotor decomposed into independent 2D slices along the height, no vertical induction, Prandtl
# tip-loss): the published WES 2024 2DAC results were produced with this code (confirmed by the author), via
# Scritp_calculate_solutions_Primary_Rotor.ipynb; it is also the model of XROTOR deliverable D2.4 (evidence: see the header
# of Actuator_Cylinder.py in this folder; D2.3 not confirmed). Driven by the notebooks in this folder
# (Scritp_calculate_solutions_*.ipynb, Script_evaluate_*.ipynb).
#
# Inputs: a blade description table (pandas DataFrame, typically read from Excel by the notebooks) with columns
# 'Section', 'Start X (m)', 'End X (m)' (radius), 'Start Y (m)', 'End Y (m)' (height), 'Start chord (m)',
# 'End chord (m)', 'Airfoil'; one polar DataFrame (alpha [deg], cl, cd, cm) per slice.
# Outputs: model() writes 'cp_ct_height.csv' (columns height, Cp, Ct per slice) to the current working directory.
# Dependencies: Actuator_Cylinder.py (imported as ac; same folder), numpy, pandas, matplotlib.



# libraries
import numpy as np
import Actuator_Cylinder as ac
import matplotlib.pyplot as plt
import pandas as pd
plt.style.use('ggplot')

# Discretise the blade description into slices (elements) by linear interpolation within each original section.
# Inputs : blade_description DataFrame (columns listed in the file header), one row per original section,
#                            X = radius from the rotation axis [m], Y = height [m]
#          refinement        number of elements each original section is split into [-]; scalar, or an array with
#                            one value per section (the notebooks pass the 'Refinement' column)
# Outputs (one entry per element, n = total number of elements = sum of the refinements):
#   height, radius      element mid-point height and radius [m]
#   dheight, dradius    element extent in height and radius [m]
#   height_end, radius_end  (n, 2) element start/end height and radius [m]
#   chord               element mid-point chord [m] (linear taper within a section)
#   angle_to_normal     arctan(dr/dh): signed inclination of the blade from the vertical (cone angle) [rad];
#                       negative where the radius decreases with height (only its cosine is used by the solver)
#   airfoil, section    lists with the airfoil name and original section label of each element
#   bladelength         normalised spanwise position of the element mid-point along the blade arc length,
#                       0 at the first node, 1 at the last node of the WHOLE table [-] (used for the tip/root loss factor)
def define_geometry_blade_description(blade_description, refinement=3):
    # builds geometry of blade sections from input data

    # blade_description -> structure that defines each portion of the blade
    # refinement -> number of new section to partion the original blade section length

    nsections_orig = len(blade_description) # number of original sections of the blade
    # number of nodes per original section (the int8 array limits a scalar refinement to < 127)
    refinement_list = np.ones(nsections_orig,dtype='int8')*(refinement+1)
    height = np.array([])
    radius = np.array([])
    dheight = np.array([])
    dradius = np.array([])
    # placeholder first row, deleted after the loop
    height_end = np.empty([1,2])
    radius_end = np.empty([1,2])
    chord = np.array([])
    angle_to_normal = np.array([])
    bladelength = np.array([])
    airfoil = []
    section = []

    for i in range(nsections_orig):
        # Create linear height nodes
        height_endpoints = np.append(np.array(blade_description['Start Y (m)'][i] ),np.array(blade_description['End Y (m)'][i] ))
        radius_endpoints = np.append(np.array(blade_description['Start X (m)'][i] ),np.array(blade_description['End X (m)'][i] ))
        chord_endpoints = np.append(np.array(blade_description['Start chord (m)'][i] ),np.array(blade_description['End chord (m)'][i] ))
        height_temp = np.linspace(height_endpoints[0], height_endpoints[1], refinement_list[i], endpoint=True)
        height= np.append(height, (height_temp[1:]+height_temp[:-1])/2)
        dheight= np.append(dheight, (height_temp[1:]-height_temp[:-1]))
        height_end= np.append(height_end, np.transpose([height_temp[:-1],height_temp[1:]]),axis=0)
        radius_temp = np.linspace(radius_endpoints[0], radius_endpoints[1], refinement_list[i], endpoint=True)
        radius= np.append(radius, (radius_temp[1:]+radius_temp[:-1])/2)
        dradius= np.append(dradius, (radius_temp[1:]-radius_temp[:-1]))
        radius_end= np.append(radius_end, np.transpose([radius_temp[:-1],radius_temp[1:]]),axis=0)
        chord_temp = np.linspace(chord_endpoints[0], chord_endpoints[1], refinement_list[i], endpoint=True)
        chord= np.append(chord, (chord_temp[1:]+chord_temp[:-1])/2)        
        angle_to_normal_temp = np.arctan(np.gradient(radius_temp)/np.gradient(height_temp))
        angle_to_normal= np.append(angle_to_normal, (angle_to_normal_temp[1:]+angle_to_normal_temp[:-1])/2)
        for m in range(refinement_list[i]-1):
            airfoil.append(blade_description['Airfoil'][i])        
            section.append(blade_description['Section'][i]) 

    height_end = np.delete(height_end, 0, 0)
    radius_end = np.delete(radius_end, 0, 0)
    # dheight = height_end[1:]-height_end[:-1]
    # dradius = radius_end[1:]-radius_end[:-1]
    # element length along the blade [m] and normalised arc-length coordinate of element mid-points
    sectionlength = np.sqrt(dheight**2+dradius**2)
    bladelength = np.cumsum(sectionlength)
    # bladelength =np.append(np.array([0.000]), bladelength)
    bladelength = (bladelength-sectionlength/2)/np.max(bladelength) # non-dimensioning


    return height, radius, dheight, dradius,height_end, radius_end,chord, angle_to_normal,airfoil,section,bladelength



# Combined Prandtl tip and root loss factor (BEM/HAWT form, here applied along the VAWT blade span).
# r_R: normalised spanwise position (bladelength) [-]; rootradius_R, tipradius_R: normalised root/tip
# positions (model() uses 0 and 1, i.e. losses at both ends of the blade table); TSR: tip-speed ratio (model()
# passes the local value of the slice); NBlades: number of blades; axial_induction: a (model() uses a fixed a = 0.3,
# not the induction of the 2DAC solution).
# As coded: F_tip  = [2/pi * arccos(exp(-B/2 (r_tip - r)/r     * sqrt(1 + TSR^2/(1-a)^2)))]^0.5
#           F_root = [2/pi * arccos(exp(-B/2 (r - r_root)/(1-r) * sqrt(1 + TSR^2/(1-a)^2)))]^0.5
# This is the implemented formulation, considered correct by the author (author-confirmed); note that it takes the
# square root of each factor ((...)**0.5) and uses a fixed a = 0.3, so it differs from the textbook Prandtl factor;
# NaN values are set to 0.
# Since r_R is the arc-length fraction of the whole table, for an X-Rotor table that lists the lower blade tip ->
# root followed by the upper blade root -> tip (as in the example of XROTOR D2.4, Table 11) the two ends are the
# lower and upper blade tips, and no loss is applied at the cross-beam (blade roots).
# Returns F = F_root * F_tip, F_tip, F_root (arrays) [-].
def PrandtlTipRootCorrection(r_R, rootradius_R, tipradius_R, TSR, NBlades, axial_induction):
    """
    This function calcualte steh combined tip and root Prandtl correction at agiven radial position 'r_R' (non-dimensioned by rotor radius), 
    given a root and tip radius (also non-dimensioned), a tip speed ratio TSR, the number lf blades NBlades and the axial induction factor
    """
    temp1 = -NBlades/2*(tipradius_R-r_R)/r_R*np.sqrt( 1+ ((TSR)**2)/((1-axial_induction)**2))
    Ftip = np.array((2/np.pi*np.arccos(np.exp(temp1)))**0.5)
    Ftip[np.isnan(Ftip)] = 0
    temp1 = NBlades/2*(rootradius_R-r_R)/(1-r_R)*np.sqrt( 1+ ((TSR)**2)/((1-axial_induction)**2))
    Froot = np.array((2/np.pi*np.arccos(np.exp(temp1)))**0.5)
    Froot[np.isnan(Froot)] = 0
    return Froot*Ftip, Ftip, Froot


# Run the stacked-slice 2DAC model for one operating point.
# Inputs : height, radius, dheight, chord, angle_to_normal, bladelength  per-element arrays (see
#          define_geometry_blade_description) [m, rad, -]
#          blades            number of blades B [-]
#          n_el              number of azimuthal elements of each actuator cylinder [-]
#          polars            list of polar DataFrames, one per element (alpha [deg], cl, cd, cm)
#          polar_angle_pitch (n_elements, n_el) blade pitch [deg] added to the inflow angle before the polar
#                            lookup (see set_pitch_angle_in_polar and the sign note in Actuator_Cylinder.py)
#          omega             rotor speed [rad/s]
#          wind              freestream speed U_inf [m/s]
#          rho               air density [kg/m^3]
#          ds_flag           1 = Beddoes-Leishman dynamic stall, 0 = static polars
# Outputs: total_cp, total_ct  rotor C_P = P/(0.5 rho A U^3), C_T = T/(0.5 rho A U^2) with A = sum(2 r dh) [-]
#          area                projected frontal area A = sum(2 r dh) [m^2]
#          thetatemp           (n_el,) azimuth of the cylinder elements [deg] (from the last slice)
#          blade_section_fn, blade_section_ft  (n_elements, n_el) normal/tangential force per unit span [N/m]
#                              (fn positive towards the axis, ft positive towards the leading edge, rotor frame)
#          blade_section_mp    (n_elements, n_el) pitching moment per unit span [N m/m]
#          blade_section_alpha (n_elements, n_el) inflow angle [deg] (angle of attack = this + polar_angle_pitch)
#          cp_local, ct_local, area_local  per-slice C_P, C_T [-] and frontal area 2 r dh [m^2]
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
    # rotor speed [rpm]
    rpm = omega * 60 / (2 * np.pi)

    # Per-slice result arrays (one row per element, one column per azimuth)
    # define variables to store info from elements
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
    
    # iterate through elements along height
    for i in range(len(height)):
        # determine element dimensions
        height_local = dheight[i]
        # slice radius [m]
        radius_local = radius[i]
        # slice frontal (projected) area 2 r dh [m^2]
        area_local[i] = height_local * 2 * radius_local
        # local tip-speed ratio of the slice, omega r / U_inf [-]
        tsr_local[i] = rpm * radius_local / wind * 2 * np.pi / 60
        # local chord-to-radius ratio [-]
        c_r = chord[i] / radius_local
        # cone angle of the element [rad]
        ang_normal = angle_to_normal[i]
        # normalised spanwise position along the blade [-]
        s_bladelength = bladelength[i]
        # tip/root loss factor of the slice (ends of the blade table at 0 and 1, a = 0.3 fixed)
        tip_correction,_,_=PrandtlTipRootCorrection(s_bladelength, 0, 1, tsr_local[i], blades, 0.3)



        polarlocal=polars[i] 
        print('calculating element: {}'.format(i))
        # run the actuator cylinder model: it returns: ct, cp, theta, alpha, fn, ft
        # only thing needed is cp.
        # 2DAC solution of the slice; geometric pitch argument = 0 (pitch enters via polar_angle_pitch[i,:]).
        # Non-dimensional loads are rescaled: F [N/m] = F_nondim * U_inf^2 * r (rho already dimensional),
        # M_p [N m/m] = M_nondim * U_inf^2 * r^2.
        ct_local[i], cp_local[i], thetatemp, alphatemp, fntemp, fttemp, mptemp = ac.actuator_cylinder(blades, tsr_local[i], c_r,ang_normal, polarlocal,polar_angle_pitch[i,:],0, n_el, tip_correction, rho, ds_flag)
        blade_section_fn[i,:]=fntemp*(wind**2*radius_local)
        blade_section_ft[i,:]=fttemp*(wind**2*radius_local)
        blade_section_mp[i,:]=mptemp*(wind**2*radius_local**2)
        blade_section_alpha[i,:]=alphatemp
        
        # from the cp determine local power

        # Dimensional slice power P = 0.5 rho C_P A_slice U^3 [W] and thrust T = 0.5 rho C_T A_slice U^2 [N]
        power_local[i] = 0.5 * rho * cp_local[i] * area_local[i] * wind ** 3  # slice power [W]
        thrust_local[i] = 0.5 * rho * ct_local[i] * area_local[i] * wind ** 2  # slice thrust [N]
        print('Height: %2.3fm TSR: %2.3f local CP:%2.3f local Ct:%2.3f local power: %3.3f W, alpha_max: %2.3f, alpha_min: %2.3f' % (height[i] + height_local/2, tsr_local[i], cp_local[i],ct_local[i], power_local[i],np.max(alphatemp),np.min(alphatemp)))

    power = np.sum(power_local)  # rotor power [W]
    area = np.sum(area_local)  # rotor frontal area [m^2]
    # Rotor coefficients based on the summed slice frontal area
    # Calculate total cp
    total_cp = power / (0.5 * area * rho * wind ** 3)
    total_ct = np.sum(thrust_local) / (0.5 * area * rho * wind ** 2)
    print('Omega: {}, Total Cp: {}, Total Ct: {}, Total Power: {}'.format(omega, total_cp,total_ct, power))
    
    # Per-slice C_P, C_T written to cp_ct_height.csv in the working directory
    df= pd.DataFrame({'height': height, 'Cp': cp_local, 'Ct': ct_local})

    # write datafile
    #folder = 'C:\\Users\\adhyanthgiriaj\\OneDrive - Delft University of Technology\\PhD Content\\Actuator Cylinder Codes\\Carlos AC Code\\Calculations\\'
    df.to_csv('cp_ct_height.csv')
    
    # fig, ax = plt.subplots()
    # l1, = ax.plot(height, cp_local, '00A6D6', label=r'$C_p$', linewidth = 2)
    # ax.set_ylabel(r'$C_p$', fontsize = 18)
    # ax.set_ylim([0.1, 0.9])
    # ax1 = ax.twinx()
    # l2, = ax1.plot(height, ct_local, '#c3312f', '--', label = r'$C_t$', linewidth = 2)
    # ax1.set_ylabel(r'$C_t$', fontsize = 18)
    # ax1.set_ylim([0.1, 0.9])
    # ax.set_xlabel('Height [m]', fontsize = 18)
    # plt.legend([l1, l2], [r'$C_p$', r'$C_t$'], fontsize = 12, loc='best', ncol=2)
    # plt.title('Cp & Ct distribution for Full-scale X-Rotor', fontsize = 16)
    # ax.tick_params(axis='both', labelsize = 16)
    # ax1.tick_params(axis = 'y', labelsize = 16)
    # plt.grid(linestyle = '--', alpha = 0.25)
    # plt.tight_layout()
    # #fig.savefig("figures/Cp_CtvsHeight.pdf",dpi=100,  bbox_inches = 'tight',    pad_inches = 0)
    # fig.savefig("figures/Cp_CtvsHeight.png",dpi=1200,  bbox_inches = 'tight',    pad_inches = 0, format = 'png', transparent = 'True')
    # plt.title("Cp, Ct vs Height")
    # plt.show()
    return total_cp,total_ct, area , thetatemp, blade_section_fn, blade_section_ft,blade_section_mp, blade_section_alpha,cp_local,ct_local,area_local


# Map pitch schedules defined per original blade section onto the refined elements.
# Inputs : sections             list with the original section label of each element (from
#                               define_geometry_blade_description)
#          list_active_sections labels of the sections that are pitched
#          polar_angle          (n_active, n_el) or (n_active, 1) pitch angle vs azimuth for each active section [deg]
#                               (a single column is broadcast = constant pitch over the revolution)
#          n_el                 number of azimuthal elements
# Output : (n_elements, n_el) array; rows of non-pitched elements stay 0. Passed to model() as
#          polar_angle_pitch.
def set_pitch_angle_in_polar(sections,list_active_sections,polar_angle,n_el):
    
    polar_angle_section_rotation = np.zeros([len(sections),n_el])


    for i in range(len(sections)):
        local_section = sections[i]

        for j in range(len(list_active_sections)):
            if list_active_sections[j]==local_section:
               polar_angle_section_rotation[i,:]=polar_angle[j,:]




    return polar_angle_section_rotation



