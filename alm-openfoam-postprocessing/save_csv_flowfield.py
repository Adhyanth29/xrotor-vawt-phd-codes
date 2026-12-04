# save_csv_flowfield.py - ParaView (pvpython / ParaView Python shell) script that exports cross-stream slices of an
# ALM (turbinesFoam/OpenFOAM) case to CSV for the MATLAB post-processing (ReadALM_X.m / ReadALM_H.m).
# Prerequisite: the case (here opened as 'p0.foam') is loaded in ParaView and a Slice filter with normal along X is
# the active source. The script moves the slice origin from X = 0 to X = 10 D in steps of D (D = 150 m, X-Rotor)
# and writes, for every plane, ALL time steps (WriteTimeSteps=1) with the time-step index and time as extra columns
# (AddTimeStep=1, AddTime=1). The resulting CSV layout (TimeStep, Time, coordinates, U, epsilon, force.turbine, k,
# nut, p, vorticity) is what the ReadALM_* readers index by column number.
# Output: O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_P-10_lower_P10/xrotor_Re1.5e7_xd_<X/D>.csv
# NOTE: hard-coded absolute output path (Windows network drive) and case name; edit before use.
# Other plane sets (X/L planes of PoF 2024, lateral yD_ / vertical zD_ planes) need the origin, normal and file name edited.
# trace generated using paraview version 5.12.0
#import paraview
#paraview.compatibility.major = 5
#paraview.compatibility.minor = 12

#### import the simple module from the paraview
from paraview.simple import *
#### disable automatic camera reset on 'Show'
paraview.simple._DisableFirstRenderCameraReset()

# find source
p10foam = FindSource('p0.foam')  # OpenFOAM reader of the case (not used further; the slice below is the exported source)

# get active source.
slice1 = GetActiveSource()  # the Slice filter selected in the pipeline browser

# Properties modified on slice1.SliceType

# Streamwise position of the current slice [m].
current_x_coord = 0.0

slice1.SliceType.Origin = [current_x_coord, 0.0, 0.0]

diameter = 150  # rotor diameter D [m] (full-scale X-Rotor)

# Loop over the planes X = 0, D, 2D, ..., 10D.
while current_x_coord <=diameter*10:

    file_name = 'O:/ALM-OpenFOAM/Adhyanth_cases/X_rotor_full/XRotor_P-10_lower_P10/xrotor_Re1.5e7_xd_' + str(int(current_x_coord / diameter)) + ".csv"
    # save data
    SaveData(file_name, proxy=slice1, WriteTimeSteps=1,
        PointDataArrays=['U', 'epsilon', 'force.turbine', 'k', 'nut', 'p', 'vorticity'],
        CellDataArrays=['U', 'epsilon', 'force.turbine', 'k', 'nut', 'p', 'vorticity'],
        FieldDataArrays=['CasePath'],
        AddTimeStep=1,
        AddTime=1)
    
    # Increase the x-coordinate value by 150
    current_x_coord += diameter
    slice1.SliceType.Origin = [current_x_coord, 0.0, 0.0]
    print("Next plane", current_x_coord)
    
print("Data saved successfully as CSV files with time and time steps.")