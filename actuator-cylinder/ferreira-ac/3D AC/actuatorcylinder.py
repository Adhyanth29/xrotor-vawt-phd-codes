# -*- coding: utf-8 -*-
# actuatorcylinder.py - building blocks of Carlos Simao Ferreira's 3D actuator cylinder (3D AC) / actuator surface model.
# Not linked to a publication of this repository's author (code by C. Simao Ferreira kept for reference; exploratory / internal analysis).
#
# Original author: Carlos Simao Ferreira (TU Delft, created Jan 2019); used by Adhyanth Giri Ajay (TU Delft PhD,
# 2021-2026) as the basis of his 3D AC explorations for the X-Rotor (see the notebooks in this folder).
#
# Purpose: analytical (linearised, inviscid) pressure and velocity fields induced by force distributions acting on
# surface elements - a 2D actuator surface element and a 3D one (whose terms in 1/(r - x) are singular on the line
# downstream of the element, along +x, i.e. a trailing wake of the lateral force components) - plus a generator for a
# cylindrical actuation surface split into panels.
# Summing the contributions of all panels gives the induced field of a 3D actuator cylinder.
# Units: consistent but arbitrary (the notebooks use non-dimensional values, e.g. R = 1, U_inf = 1); fx, fy, fz are
# force per unit area (normalised the same way as the returned p, u, v, w).
# Dependencies: numpy only. Imported by the notebooks Check_3DAC_2022*.ipynb, Scr_01_*.ipynb and
# Comparison_between_3DAC_and_3D_frozen_wake_vortex_model.ipynb.
"""
Created on Tue Jan  8 22:06:14 2019

@author: csimaoferreira
"""

import numpy as np




# we now define the equation for the velocity field of the 2D actuator surface

# 2D actuator surface element: pressure p and velocities u, v induced at target point(s) (xt, yt) by a force per
# unit area (fx, fy) acting on an element of size 'area' centred at (eta, zeta) (2D linearised Euler, source/
# doublet-like kernel ~ 1/(2 pi r)). corenormalization is added to r^2 to avoid division by zero.
# As coded u = -p (no wake term), so the result holds outside the wake of the element.
# Inputs may be numpy arrays (broadcast). Returns p, u, v.
def actuator_surface(xt,yt,eta,zeta,fx,fy,area, corenormalization = 10e-15):
    # this function calculates the pressure and velocity field at a point xt,yt
    # induced by a force distribution per unit area fx,fy located at point eta,zeta in a element with area

    p = -1/(2*np.pi)*(-fx*(xt-eta)-fy*(yt-zeta))/((xt-eta)**2+(yt-zeta)**2+corenormalization)*area
    u = -1/(2*np.pi)*(+fx*(xt-eta)+fy*(yt-zeta))/((xt-eta)**2+(yt-zeta)**2+corenormalization)*area
    v = -1/(2*np.pi)*(-fy*(xt-eta)+fx*(yt-zeta))/((xt-eta)**2+(yt-zeta)**2+corenormalization)*area

    return p,u,v








# Earlier (commented-out) 3D formulation, kept by the original author and labelled 'incorrect'.
# # we define the velocity and pressure induced by the 3D actuator surface
# def incorrect_actuator_surface3D(xt,yt,zt,x0,y0,z0,fx,fy,fz,area, corenormalization = 10e-35):
#     # this function calculates the pressure and velocity field at a point xt,yt,zt
#     # induced by a force distribution per unit area fx,fy,fz located at point x0,y0,z0 in a element with area
#     # corenormalization is to avoid the divide by zero problem of the function

#     x = xt-x0
#     y = yt-y0
#     z = zt-z0

#     p = (fx*x+fy*y+fz*z)/(4*np.pi*(x**2+y**2+z**2)**(3/2))*area # - dp*(x>0)*(y**2<.00001)*(z**2<.00001)
#     u = - (fx*x+fy*y+fz*z)/(4*np.pi*(x**2+y**2+z**2)**(3/2))*area # - dp*(x>0)*(y**2<.00001)*(z**2<.00001)
# #    v1 = (-fx*y**5+2*fy*x*y**4+(-2*fx*z**2+3*fz*x*z)*y**3+x*fy*(x**2+z**2)*y**2+(-fx*z**4+2*fz*x**3*z+3*fz*x*z**3)*y-x*z**2*fy*(x**2+z**2))
# #    v2 = ((x**2+y**2+z**2)**(3/4)*(y**2+z**2))
# #    v3 = 1/(4*np.pi)*area
# #    v = (np.sqrt(np.abs(v1))/v2)**2*np.sign(v1)*v3
#     v = (-fx*y**5+2*fy*x*y**4+(-2*fx*z**2+3*fz*x*z)*y**3+x*fy*(x**2+z**2)*y**2+(-fx*z**4+2*fz*x**3*z+3*fz*x*z**3)*y-x*z**2*fy*(x**2+z**2))/(4*(x**2+y**2+z**2+corenormalization)**(3/2)*(y**2+z**2+corenormalization)**2*np.pi)*area
#     w = -(fx*z**5-2*fz*x*z**4+(2*fx*y**2-3*fy*x*y)*z**3-x*fz*(x**2+y**2)*z**2+(fx*y**4-2*fy*x**3*y-3*fy*x*y**3)*z+x*y**2*fz*(x**2+y**2))/(4*(x**2+y**2+z**2+corenormalization)**(3/2)*(y**2+z**2+corenormalization)**2*np.pi)*area



#     return p,u,v,w






# we define the velocity and pressure induced by the 3D actuator surface
# 3D actuator surface element: pressure p and induced velocities u, v, w at target point(s) (xt, yt, zt) due to
# a force per unit area (fx, fy, fz) applied on an element of size 'area' at (x0, y0, z0).
# p = (f . r_vec) / (4 pi r^3) * area (pressure field of a point force acting on the flow). The velocity has a
# potential part of opposite sign to p (for a purely streamwise force u = -p) plus terms with 1/(r - x), singular on
# the axis downstream of the element (+x = freestream direction): the trailing wake of the element. As coded these
# wake terms contain only the lateral force components fy, fz; fx contributes the potential part only (its
# concentrated wake deficit on the downstream line is not represented).
# Returns p, u, v, w (same shape as the broadcast inputs).
def actuator_surface3D(xt,yt,zt,x0,y0,z0,fx,fy,fz,area, corenormalization = 10e-15):
    # this function calculates the pressure and velocity field at a point xt,yt,zt
    # induced by a force distribution per unit area fx,fy,fz located at point x0,y0,z0 in a element with area
    # corenormalization is to avoid the divide by zero problem of the function

    x = xt-x0
    y = yt-y0
    z = zt-z0 
    
    # normalize core for issues of divide-by-zero
    
    # Shift relative coordinates by a tiny amount away from zero (keeps sign) to avoid 0/0 on the element and on
    # its downstream wake axis
    x = x+2*np.sign(x)*corenormalization+corenormalization
    y = y+2*np.sign(y)*corenormalization+corenormalization
    z = z+2*np.sign(z)*corenormalization+corenormalization
    rsquared = x**2+y**2+z**2  # |r|^2
    r=np.sqrt(rsquared)+corenormalization  # distance |r| (with core offset)

    p = (fx*x+fy*y+fz*z)/(4*np.pi*(r)**(3))*area 
    u = (-fx*x/(4*np.pi*(r)**(3))+(fy*y+fz*z)*x/(4*np.pi*(r)**(3)*(r-x))+(fy*y+fz*z)*(x/r-1)/(4*np.pi*r*(r-x)**2))*area 
    v=(-fx*y/(4*np.pi*(r)**(3))-fy/(4*np.pi*r*(r-x))+(fy*y+fz*z)*y/(4*np.pi*r**(3)*(r-x))+(fy*y+fz*z)*y/(4*np.pi*(rsquared)*(r-x)**2))*area 
    w=(-fx*z/(4*np.pi*r**(3))-fz/(4*np.pi*r*(r-x))+(fy*y+fz*z)*z/(4*np.pi*r**(3)*(r-x))+(fy*y+fz*z)*z/(4*np.pi*(rsquared)*(r-x)**2))*area

    return p,u,v,w






# we now define the surface of actuation

# Container for a list of actuation-surface panels (corner coordinates, area, control points, forces, pressure
# jump dp). NOTE: the lists are class attributes, i.e. shared between all instances of the class.
class actuation_surface:
    x = []
    y = []
    z = []
    area = []
    xcp = []
    ycp = []
    zcp = []
    fx = []
    fy = []
    fz = []
    dp = []
    def app(self,x,y,z,area,xcp,ycp,zcp,fx,fy,fz,dp):
        self.x.append(x)
        self.y.append(y)
        self.z.append(z)
        self.area.append(area)
        self.xcp.append(xcp)
        self.ycp.append(ycp)
        self.zcp.append(zcp)
        self.fx.append(fx)
        self.fy.append(fy)
        self.fz.append(fz)
        self.dp.append(dp)




# Cylindrical actuation surface split into panels.
# Inputs : nz       number of panels in height [-]
#          ntheta   number of panels in azimuth between ang1 and ang2 [-]
#          ang1, ang2  azimuth range [rad]; azimuth measured from the +x axis (x = R cos th, y = R sin th)
#          diameter cylinder diameter; height cylinder height (z from -height/2 to +height/2)
# Outputs: x, y, z  (nz+1, ntheta+1) panel corner coordinates
#          area     (nz, ntheta) panel areas  (R dtheta dz)
#          xcp, ycp, zcp (nz, ntheta) panel centres (mean of opposite corners)
def generate_actuation_surface(nz,ntheta, ang1, ang2, diameter, height):


    # panel height normalised by height/2 (z runs from -1 to 1 before scaling)
    dz = 2/nz
    dtheta = (ang2-ang1)/ntheta  # azimuthal panel width [rad]

    # generate 2 2d grids for the x & y bounds
    z, theta = np.mgrid[slice(-1., 1. + dz, dz),
                    slice(ang1,  ang2+ dtheta, dtheta)]

    z = z*height/2

    x = np.cos(theta)*diameter/2
    y = np.sin(theta)*diameter/2

    zcp = (z[:-1,:-1]+z[1:,1:])/2
    xcp = (x[:-1,:-1]+x[1:,1:])/2
    ycp = (y[:-1,:-1]+y[1:,1:])/2

    area = (-theta[:-1,:-1]+theta[1:,1:])*diameter/2*(-z[:-1,:-1]+z[1:,1:])

    return x,y,z,area,xcp,ycp,zcp
