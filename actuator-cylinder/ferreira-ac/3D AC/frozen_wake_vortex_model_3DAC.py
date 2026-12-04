# frozen_wake_vortex_model_3DAC.py - frozen-wake vortex model of a 3D actuator cylinder wake (closed vortex loops).
# Not linked to a publication of this repository's author (code by C. Simao Ferreira kept for reference; exploratory / internal analysis).
#
# Original author: Carlos Simao Ferreira (TU Delft); used by Adhyanth Giri Ajay (TU Delft PhD, 2021-2026) to
# compare against the 3D actuator cylinder (Comparison_between_3DAC_and_3D_frozen_wake_vortex_model.ipynb).
#
# Purpose: the load of each half (upwind or downwind) of a cylinder of given diameter and height is represented by
# closed vortex loops: two straight vertical filaments at the lateral edges (y = -D/2 and y = +D/2, x = 0) and two
# semicircular filaments on the top (z = +H/2) and bottom (z = -H/2) edges following the upwind (x <= 0) or the
# downwind (x >= 0) half of the cylinder. One loop per time step i, of circulation Gamma[i], is shed and convected
# rigidly downstream by dtimepos[i] (frozen wake: prescribed, non-deforming convection). The functions return the
# velocity induced by each loop at a target point.
#
# EXTERNAL DEPENDENCY: imports vortxl2008 from a module 'vortexmodels' that is NOT included in this folder. From its
# use, vortxl2008(Gamma, x1, y1, z1, x2, y2, z2, xt, yt, zt) returns the velocity [u, v, w] induced at (xt, yt, zt)
# by straight vortex filament(s) of strength Gamma from (x1, y1, z1) to (x2, y2, z2) (Biot-Savart), vectorised over
# filament end points. Obtain it from the original author to run this file.
# Whether vortxl2008 applies a vortex-core cut-off cannot be seen from this file.
# Units: consistent (the comparison notebook uses non-dimensional geometry).
import numpy as np
from vortexmodels import vortxl2008 as vorfil3D


# Induction of the frozen wake shed by the UPWIND half of the cylinder.
# Inputs : diameter, height  cylinder diameter D and height H
#          Gamma     (Ntimesteps,) circulation of the loop shed at each time step
#          dtimepos  (Ntimesteps,) streamwise displacement (x) of each loop from the rotor plane (x = 0)
#          Ncurve    number of straight segments used to discretise each semicircular filament
#          xt, yt, zt  target point coordinates (scalars)
# Output : [ux, vy, wz], each (Ntimesteps,): velocity induced at the target by each shed loop (sum over the
#          array for the total induced velocity).
def induction3Dupwindwake(diameter, height, Gamma,dtimepos,Ncurve,xt, yt, zt):
    Ntimesteps = np.size(Gamma)  # number of shed loops (time steps)
    # Define straight vortices aligned in z direction. These vortices are shed at the sides of the actuator
    # Straight vertical filament at y = -D/2 (from bottom to top) and at y = +D/2 (top to bottom)
    vym_x1= np.array(0)
    vym_y1= np.array(-1)*diameter/2
    vym_z1= np.array(-1)*height/2
    vym_x2= np.array(0)
    vym_y2= np.array(-1)*diameter/2
    vym_z2= np.array(1)*height/2

    vyp_x1= np.array(0)
    vyp_y1= np.array(1)*diameter/2
    vyp_z1= np.array(1)*height/2
    vyp_x2= np.array(0)
    vyp_y2= np.array(1)*diameter/2
    vyp_z2= np.array(-1)*height/2

    # Semicircle angles: top filament from 3pi/2 to pi/2, bottom from pi/2 to 3pi/2 (opposite direction to close
    # the loop); x = R cos(angle) <= 0 -> upwind half
    dangle = -np.pi/Ncurve
    anglet = np.arange(np.pi*3/2,np.pi*1/2+dangle/2,dangle)  # top-edge semicircle node angles [rad]
    anglet1 = anglet[:-1]
    anglet2 = anglet[1:]
    angleb = np.arange(np.pi*1/2,np.pi*3/2-dangle/2,-dangle)  # bottom-edge semicircle node angles [rad]
    angleb1 = angleb[:-1]
    angleb2 = angleb[1:]

    vt_x1= np.cos(anglet1)*diameter/2
    vt_y1= np.sin(anglet1)*diameter/2
    vt_z1= vt_y1*0+height/2
    vt_x2= np.cos(anglet2)*diameter/2
    vt_y2= np.sin(anglet2)*diameter/2
    vt_z2= vt_y2*0+height/2

    vb_x1= np.cos(angleb1)*diameter/2
    vb_y1= np.sin(angleb1)*diameter/2
    vb_z1= vb_y1*0-height/2
    vb_x2= np.cos(angleb2)*diameter/2
    vb_y2= np.sin(angleb2)*diameter/2
    vb_z2= vb_y2*0-height/2


    uym = np.zeros(Ntimesteps)
    vym = np.zeros(Ntimesteps)
    wym = np.zeros(Ntimesteps)
    uyp = np.zeros(Ntimesteps)
    vyp = np.zeros(Ntimesteps)
    wyp = np.zeros(Ntimesteps)
    ut = np.zeros(Ntimesteps)
    vt = np.zeros(Ntimesteps)
    wt = np.zeros(Ntimesteps)
    ub = np.zeros(Ntimesteps)
    vb = np.zeros(Ntimesteps)
    wb = np.zeros(Ntimesteps)


    # Velocity induced at the target by the four filaments of each convected loop
    for i in range(Ntimesteps):
        vel = vorfil3D(Gamma[i], vym_x1+dtimepos[i], vym_y1, vym_z1, vym_x2+dtimepos[i], vym_y2, vym_z2, xt, yt, zt)
        uym[i] = vel[0] 
        vym[i] = vel[1] 
        wym[i] = vel[2] 

        vel = vorfil3D(Gamma[i], vyp_x1+dtimepos[i], vyp_y1, vyp_z1, vyp_x2+dtimepos[i], vyp_y2, vyp_z2, xt, yt, zt)
        uyp[i] = vel[0] 
        vyp[i] = vel[1] 
        wyp[i] = vel[2]     

        vel= vorfil3D(Gamma[i], vt_x1+dtimepos[i], vt_y1, vt_z1, vt_x2+dtimepos[i], vt_y2, vt_z2, xt, yt, zt)
        ut[i] = np.sum(vel[0]) 
        vt[i] = np.sum(vel[1]) 
        wt[i] = np.sum(vel[2])     

        vel= vorfil3D(Gamma[i], vb_x1+dtimepos[i], vb_y1, vb_z1, vb_x2+dtimepos[i], vb_y2, vb_z2, xt, yt, zt)
        ub[i] = np.sum(vel[0]) 
        vb[i] = np.sum(vel[1]) 
        wb[i] = np.sum(vel[2])     

#     ux=(sum(uym)+sum(uyp)+sum(ut)+sum(ub))
#     vy=(sum(vym)+sum(vyp)+sum(vt)+sum(vb))
#     wz=(sum(wym)+sum(wyp)+sum(wt)+sum(wb))

    # Per-loop induced velocity (sum of the four filaments)
    ux=((uym)+(uyp)+(ut)+(ub))
    vy=((vym)+(vyp)+(vt)+(vb))
    wz=((wym)+(wyp)+(wt)+(wb))
     
    
#     return [ux, vy, wz, sum(uym),sum(uyp),sum(ut),sum(ub)]
    return [ux, vy, wz]




# Induction of the frozen wake shed by the DOWNWIND half of the cylinder. Same inputs/outputs as
# induction3Dupwindwake; the semicircles are mirrored to x = -R cos(angle) >= 0 (downwind half).
def induction3Ddownwindwake(diameter, height, Gamma,dtimepos,Ncurve,xt, yt, zt):
    Ntimesteps = np.size(Gamma)  # number of shed loops (time steps)
    # Define straight vortices aligned in z direction. These vortices are shed at the sides of the actuator
    vym_x1= np.array(0)
    vym_y1= np.array(-1)*diameter/2
    vym_z1= np.array(-1)*height/2
    vym_x2= np.array(0)
    vym_y2= np.array(-1)*diameter/2
    vym_z2= np.array(1)*height/2

    vyp_x1= np.array(0)
    vyp_y1= np.array(1)*diameter/2
    vyp_z1= np.array(1)*height/2
    vyp_x2= np.array(0)
    vyp_y2= np.array(1)*diameter/2
    vyp_z2= np.array(-1)*height/2

    dangle = -np.pi/Ncurve
    anglet = np.arange(np.pi*3/2,np.pi*1/2+dangle/2,dangle)
    anglet1 = anglet[:-1]
    anglet2 = anglet[1:]
    angleb = np.arange(np.pi*1/2,np.pi*3/2-dangle/2,-dangle)
    angleb1 = angleb[:-1]
    angleb2 = angleb[1:]

    # Mirrored semicircles (x >= 0): downwind half of the cylinder
    vt_x1= -np.cos(anglet1)*diameter/2
    vt_y1= np.sin(anglet1)*diameter/2
    vt_z1= vt_y1*0+height/2
    vt_x2= -np.cos(anglet2)*diameter/2
    vt_y2= np.sin(anglet2)*diameter/2
    vt_z2= vt_y2*0+height/2

    vb_x1= -np.cos(angleb1)*diameter/2
    vb_y1= np.sin(angleb1)*diameter/2
    vb_z1= vb_y1*0-height/2
    vb_x2= -np.cos(angleb2)*diameter/2
    vb_y2= np.sin(angleb2)*diameter/2
    vb_z2= vb_y2*0-height/2


    uym = np.zeros(Ntimesteps)
    vym = np.zeros(Ntimesteps)
    wym = np.zeros(Ntimesteps)
    uyp = np.zeros(Ntimesteps)
    vyp = np.zeros(Ntimesteps)
    wyp = np.zeros(Ntimesteps)
    ut = np.zeros(Ntimesteps)
    vt = np.zeros(Ntimesteps)
    wt = np.zeros(Ntimesteps)
    ub = np.zeros(Ntimesteps)
    vb = np.zeros(Ntimesteps)
    wb = np.zeros(Ntimesteps)


    for i in range(Ntimesteps):
        vel = vorfil3D(Gamma[i], vym_x1+dtimepos[i], vym_y1, vym_z1, vym_x2+dtimepos[i], vym_y2, vym_z2, xt, yt, zt)
        uym[i] = vel[0] 
        vym[i] = vel[1] 
        wym[i] = vel[2] 

        vel = vorfil3D(Gamma[i], vyp_x1+dtimepos[i], vyp_y1, vyp_z1, vyp_x2+dtimepos[i], vyp_y2, vyp_z2, xt, yt, zt)
        uyp[i] = vel[0] 
        vyp[i] = vel[1] 
        wyp[i] = vel[2]     

        vel= vorfil3D(Gamma[i], vt_x1+dtimepos[i], vt_y1, vt_z1, vt_x2+dtimepos[i], vt_y2, vt_z2, xt, yt, zt)
        ut[i] = np.sum(vel[0]) 
        vt[i] = np.sum(vel[1]) 
        wt[i] = np.sum(vel[2])     

        vel= vorfil3D(Gamma[i], vb_x1+dtimepos[i], vb_y1, vb_z1, vb_x2+dtimepos[i], vb_y2, vb_z2, xt, yt, zt)
        ub[i] = np.sum(vel[0]) 
        vb[i] = np.sum(vel[1]) 
        wb[i] = np.sum(vel[2])     

#     ux=(sum(uym)+sum(uyp)+sum(ut)+sum(ub))
#     vy=(sum(vym)+sum(vyp)+sum(vt)+sum(vb))
#     wz=(sum(wym)+sum(wyp)+sum(wt)+sum(wb))

    ux=((uym)+(uyp)+(ut)+(ub))
    vy=((vym)+(vyp)+(vt)+(vb))
    wz=((wym)+(wyp)+(wt)+(wb))
     
    
#     return [ux, vy, wz, sum(uym),sum(uyp),sum(ut),sum(ub)]
    return [ux, vy, wz]
