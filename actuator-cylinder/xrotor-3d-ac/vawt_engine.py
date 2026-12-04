# vawt_engine.py - strip-theory driver of the (EXPLORATORY) 3D actuator-cylinder model for a VAWT / X-Rotor.
#
# Splits the blades into height elements (define_geometry_blade_description), runs one actuator-cylinder slice per
# element with the local radius, chord, tip-speed ratio and cone angle (model), and integrates power and thrust.
# Adapted from Carlos Simao Ferreira's VAWT_simulation_engine.py ('Carlos AC Code/Calculations'): geometry returned
# as a dict, Prandtl factor with TSR*r_R, a single polar for all elements and a Cp/Ct-vs-height figure; it imports
# actuator_cylinder_3D instead of the 2D AC (2D counterpart: 'Actuator Cylinder - XROTOR - Adhyanth/vawt_engine.py',
# not used for the published WES 2024 results, which used the ferreira-ac code; author-confirmed).
# Not linked to a publication (exploratory / internal analysis).
# Used by x_rotor_main.py. Units: SI (m, m/s, rad/s, N/m) unless stated.



# libraries
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
plt.style.use('ggplot')
import actuator_cylinder_3D as ac

# Discretise the blade into height elements from a table of straight blade sections.
# Input blade_description: DataFrame (read from e.g. 'XRotor_scaled_blade_control_points.xls') with one row per
#   original section and columns 'Start Y (m)', 'End Y (m)' (height of the section ends), 'Start X (m)',
#   'End X (m)' (radius of the section ends), 'Start chord (m)', 'End chord (m)', 'Airfoil' (polar name),
#   'Section' (label, e.g. 'TopBlade' / 'BottomBlade').
# refinement: number of elements per original section (int, or array with one value per section).
# Returns dict blade_data with per-element arrays: height / radius of the element mid-point [m], dheight, dradius
# [m], height_end / radius_end (start, end) pairs [m] (shape (n, 2)), chord at mid-point [m], 'angle' = angle
# between the element and the vertical (cone angle) [rad], airfoil and section labels (lists), bladelength =
# normalised curvilinear position of the element mid-point along the whole table (0..1) [-].
def define_geometry_blade_description(blade_description, refinement=3):
    # builds geometry of blade sections from input data

    # blade_description -> structure that defines each portion of the blade
    # refinement -> number of new section to partion the original blade section length

    nsections_orig = len(blade_description) # number of original sections of the blade  # number of sections in the input table
    refinement_list = np.ones(nsections_orig,dtype='int8')*(refinement+1)  # number of nodes per section (elements + 1)
    height = np.array([])
    radius = np.array([])
    dheight = np.array([])
    dradius = np.array([])
    height_end = np.empty([1,2])
    radius_end = np.empty([1,2])
    chord = np.array([])
    angle_to_normal = np.array([])
    bladelength = np.array([])
    airfoil = []
    section = []

    # Linear interpolation of height, radius and chord between the section end points; element values are the
    # mid-points of consecutive nodes.
    for i in range(nsections_orig):
        # Create linear height nodes
        height_endpoints = np.append(np.array(blade_description['Start Y (m)'][i] ),np.array(blade_description['End Y (m)'][i] ))
        radius_endpoints = np.append(np.array(blade_description['Start X (m)'][i] ),np.array(blade_description['End X (m)'][i] ))
        chord_endpoints = np.append(np.array(blade_description['Start chord (m)'][i] ),np.array(blade_description['End chord (m)'][i] ))
        height_temp = np.linspace(height_endpoints[0], height_endpoints[1], refinement_list[i], endpoint=True)  # node heights of this section [m]
        height= np.append(height, (height_temp[1:]+height_temp[:-1])/2)
        dheight= np.append(dheight, (height_temp[1:]-height_temp[:-1]))
        height_end= np.append(height_end, np.transpose([height_temp[:-1],height_temp[1:]]),axis=0)
        radius_temp = np.linspace(radius_endpoints[0], radius_endpoints[1], refinement_list[i], endpoint=True)  # node radii of this section [m]
        radius= np.append(radius, (radius_temp[1:]+radius_temp[:-1])/2)
        dradius= np.append(dradius, (radius_temp[1:]-radius_temp[:-1]))
        radius_end= np.append(radius_end, np.transpose([radius_temp[:-1],radius_temp[1:]]),axis=0)
        chord_temp = np.linspace(chord_endpoints[0], chord_endpoints[1], refinement_list[i], endpoint=True)  # node chords of this section [m]
        chord= np.append(chord, (chord_temp[1:]+chord_temp[:-1])/2)        
        # Cone angle of the element: atan(d radius / d height) [rad] (0 for a vertical blade). Signed: negative where the
        # radius decreases with height in the table (matters for the sin(ang_norm) terms of actuator_cylinder_3D).
        angle_to_normal_temp = np.arctan(np.gradient(radius_temp)/np.gradient(height_temp))
        angle_to_normal= np.append(angle_to_normal, (angle_to_normal_temp[1:]+angle_to_normal_temp[:-1])/2)
        for m in range(refinement_list[i]-1):
            airfoil.append(blade_description['Airfoil'][i])        
            section.append(blade_description['Section'][i]) 

    height_end = np.delete(height_end, 0, 0)
    radius_end = np.delete(radius_end, 0, 0)
    # dheight = height_end[1:]-height_end[:-1]
    # dradius = radius_end[1:]-radius_end[:-1]
    # Element length along the blade and normalised curvilinear coordinate of the element mid-points
    # (cumulated over all rows in file order, divided by the total length).
    sectionlength = np.sqrt(dheight**2+dradius**2)
    bladelength = np.cumsum(sectionlength)
    # bladelength =np.append(np.array([0.000]), bladelength)
    bladelength = (bladelength-sectionlength/2)/np.max(bladelength) # non-dimensioning  # normalised mid-point position along the blade [-]

    blade_data = {'height': height, 'radius': radius, 'dheight': dheight, 'dradius': dradius, 'height_end': height_end, 'radius_end': radius_end,'chord': chord, 'angle': angle_to_normal, 'airfoil': airfoil, 'section':section, 'bladelength': bladelength}
    return blade_data



# Prandtl tip and root loss factors (BEM form) at normalised position r_R:
#   F_tip  = sqrt( 2/pi * arccos( exp( -B/2 (R_tip - r)/r * sqrt(1 + (TSR r)^2/(1 - a)^2) ) ) )
#   F_root = sqrt( 2/pi * arccos( exp(  B/2 (R_root - r)/r * sqrt(1 + (TSR r)^2/(1 - a)^2) ) ) )
# (implemented formulation, considered correct by the author; it differs from the textbook factor by the square root). nan values are set to 0. With rootradius_R = 0, as called
# in model(), (R_root - r)/r = -1, so F_root does not go to 0 towards r_R = 0.
# Returns (F_root*F_tip, F_tip, F_root). Used by model() with the normalised blade coordinate as r_R.
def PrandtlTipRootCorrection(r_R, rootradius_R, tipradius_R, TSR, NBlades, axial_induction):
    """
    This function calcualte steh combined tip and root Prandtl correction at agiven radial position 'r_R' (non-dimensioned by rotor radius), 
    given a root and tip radius (also non-dimensioned), a tip speed ratio TSR, the number lf blades NBlades and the axial induction factor
    """
    temp1 = -NBlades/2*(tipradius_R-r_R)/r_R*np.sqrt( 1+ ((TSR*r_R)**2)/((1-axial_induction)**2))
    Ftip = np.array((2/np.pi*np.arccos(np.exp(temp1)))**0.5)
    Ftip[np.isnan(Ftip)] = 0
    temp1 = NBlades/2*(rootradius_R-r_R)/r_R*np.sqrt( 1+ ((TSR*r_R)**2)/((1-axial_induction)**2))
    Froot = np.array((2/np.pi*np.arccos(np.exp(temp1)))**0.5)
    Froot[np.isnan(Froot)] = 0
    return Froot*Ftip, Ftip, Froot


# Run the actuator-cylinder model slice by slice over the rotor height (strip theory in z) and integrate.
# Inputs: element arrays from define_geometry_blade_description (height, radius, dheight [m], chord [m],
# angle_to_normal [rad], bladelength [-]); blades number of blades; n_el azimuthal elements; polars static polar
# DataFrame (same for all elements); polar_angle_pitch pitch per element and azimuth (n_elements, n_el) [deg,
# added to alpha]; omega rotor speed [rad/s]; wind U_inf [m/s]; rho [kg/m^3]; ds_flag dynamic stall on/off.
# Returns total_cp, total_ct (based on the summed projected area), area [m^2], theta [deg] of the last slice,
# per-element-and-azimuth fn, ft [N/m], mp [N m/m], alpha [deg] (shape (n_elements, n_el)), and per-element
# cp_local, ct_local [-] and area_local [m^2].
# Uses actuator_cylinder_3D.actuator_cylinder (EXPLORATORY 3D AC). The 2D counterpart is
# 'Actuator Cylinder - XROTOR - Adhyanth/vawt_engine.py' (not used for the published WES 2024 2DAC results; author-confirmed).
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
    rpm = omega * 60 / (2 * np.pi)  # rotor speed [rpm]

    # Storage per height element.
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
    # iterate through elements
    # Loop over height elements (horizontal AC slices).
    for i in range(len(height)):
        # determine element dimensions
        height_local = dheight[i]  # element height dh [m]
        radius_local = radius[i]  # element mid-point radius r [m]
        area_local[i] = height_local * 2 * radius_local  # projected frontal area of the slice 2 r dh [m^2]
        tsr_local[i] = rpm * radius_local / wind * 2 * np.pi / 60  # local tip-speed ratio omega*r/U_inf [-]
        c_r = chord[i] / radius_local  # local chord/radius [-]
        ang_normal = angle_to_normal[i]  # local cone angle [rad]
        s_bladelength = bladelength[i]  # normalised blade coordinate [-]
        # Prandtl tip correction evaluated with a fixed a = 0.3. NOTE: the result is NOT used - the call below passes
        # tip_correction = 1 to actuator_cylinder.
        tip_correction,_,_=PrandtlTipRootCorrection(s_bladelength, 0, 1, tsr_local[i], blades, 0.3)



        polarlocal=polars  # same polar for every element (straight-blade test)
        print('calculating element: {}'.format(i))
        # run the actuator cylinder model: it returns: ct, cp, theta, alpha, fn, ft
        # only thing needed is cp.
        ct_local[i],cp_local[i], thetatemp, alphatemp, fntemp, fttemp, mptemp, __ = ac.actuator_cylinder(blades, tsr_local[i], c_r, ang_normal, polarlocal, n_el,polar_angle_pitch[i,:], 0, 1, rho, ds_flag)
        
        #b, tsr, c_r, ang_norm, polar, n, polar_pitch = 0, theta_p = 0, tip_correction = 1, rho = 1.225, ds_flag = 0
        
        # Dimensionalise the normalised AC loads (computed with U_inf = r = 1): F = f * U_inf^2 * r [N/m],
        # M = m * U_inf^2 * r^2 [N m/m].
        blade_section_fn[i,:]=fntemp*(wind**2*radius_local)
        blade_section_ft[i,:]=fttemp*(wind**2*radius_local)
        blade_section_mp[i,:]=mptemp*(wind**2*radius_local**2)
        blade_section_alpha[i,:]=alphatemp
        
        # Local power and thrust of the slice: P = 0.5 rho C_P A U^3, T = 0.5 rho C_T A U^2 (A = 2 r dh).
        # from the cp determine local power

        power_local[i] = 0.5 * rho * cp_local[i] * area_local[i] * wind ** 3  # local power [W]
        thrust_local[i] = 0.5 * rho * ct_local[i] * area_local[i] * wind ** 2  # local thrust [N]
        # NOTE: 'height' is already the element mid-point, so the printed height is mid-point + dh/2.
        print('Height: %2.3fm TSR: %2.3f local CP:%2.3f local Ct:%2.3f local power: %3.3f W, alpha_max: %2.3f, alpha_min: %2.3f' % (height[i] + height_local/2, tsr_local[i], cp_local[i],ct_local[i], power_local[i],np.max(alphatemp),np.min(alphatemp)))

    # Rotor totals: C_P = sum(P) / (0.5 rho A U^3), C_T = sum(T) / (0.5 rho A U^2), A = sum of the slice areas.
    power = np.sum(power_local)  # total power [W]
    area = np.sum(area_local)  # total projected area [m^2]
    # Calculate total cp
    total_cp = power / (0.5 * area * rho * wind ** 3)
    total_ct = np.sum(thrust_local) / (0.5 * area * rho * wind ** 2)
    print('Omega: {}, Total Cp: {}, Total Ct: {}, Total Power: {}'.format(omega, total_cp,total_ct, power))
    
    # Figure: local C_P and C_T of each slice vs height; saved to figures/Cp_CtvsHeight.pdf/.png
    # (the 'figures' folder must exist in the working directory).
    fig, ax = plt.subplots()
    l1, = ax.plot(height, cp_local, '#00A6D6', label='Cp')
    ax.set_ylabel('Cp')
    ax.set_ylim([0.1, 0.8])
    ax1 = ax.twinx()
    l2, = ax1.plot(height, ct_local, '#0066a2', label = 'Ct')
    ax1.set_ylabel('Ct')
    ax1.set_ylim([0.1, 0.8])
    ax.set_xlabel('Height [m]')
    plt.legend([l1, l2], ['Cp', 'Ct'])
    ax.tick_params(axis='both', labelsize=18)
    plt.tight_layout()
    plt.title("Cp,Ct vs Height")
    fig.savefig("figures/Cp_CtvsHeight.pdf",dpi=100,  bbox_inches = 'tight',    pad_inches = 0)
    fig.savefig("figures/Cp_CtvsHeight.png",dpi=100,  bbox_inches = 'tight',    pad_inches = 0, transparent = True)
    plt.show()
    
    return total_cp,total_ct, area , thetatemp, blade_section_fn, blade_section_ft,blade_section_mp, blade_section_alpha,cp_local,ct_local,area_local


# Assign a pitch angle per element and azimuth according to its section label.
# Inputs: sections (list of section labels per element), list_active_sections (labels to pitch),
# polar_angle (len(list_active_sections), n_el or 1) pitch values added to alpha in actuator_cylinder [deg],
# n_el azimuthal elements. Returns array (len(sections), n_el); elements of other sections get 0.
def set_pitch_angle_in_polar(sections,list_active_sections,polar_angle,n_el):
    
    polar_angle_section_rotation = np.zeros([len(sections),n_el])


    for i in range(len(sections)):
        local_section = sections[i]

        for j in range(len(list_active_sections)):
            if list_active_sections[j]==local_section:
               polar_angle_section_rotation[i,:]=polar_angle[j,:]




    return polar_angle_section_rotation

# NOTE: '__name__ == 'main'' is never true (should be '__main__'), so this block never runs.
if __name__ == 'main':
    file_blade_shape = 'XRotor_scaled_blade_control_points.xls'  # blade geometry table (not in the repository)
    blade_description = pd.read_excel(file_blade_shape)
    blade_data = define_geometry_blade_description(blade_description, 3)
