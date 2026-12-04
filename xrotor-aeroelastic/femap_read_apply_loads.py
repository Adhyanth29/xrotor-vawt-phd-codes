# femap_read_apply_loads.py - start of a script to apply CACTUS aerodynamic loads to the FEMAP structural model
# of the X-Rotor (XROTOR H2020 aero-elastic model). It connects to the running FEMAP model and reads one
# load file written by convert_cactus_loads_to_femap_input_files.m; applying the loads is not implemented yet.
# NOTE: the file name read here lacks the '_blade_<b>_' part used by the MATLAB converter
# ('..._blade_1_element_1.csv'). Windows only; needs PyFemap.py, pywin32, pandas and an open FEMAP model.
### BENINGING ###
import pythoncom
import PyFemap
from PyFemap import constants
import sys
import pandas as pd

### Connecting to FEMAP ###
try:
    existObj = pythoncom.connect(PyFemap.model.CLSID) #Grabs active model
    femap = PyFemap.model(existObj)#Initializes object to active mode
    femap.feAppMessage(0, "Python connected to FEMAP")
    #femap.feFileNew()
except:
    sys.exit("FEMAP not open") #Exits program if there is no active femap model
    
    
    
### Main commands to control stuff inside FEMAP model go here ###

load_data = pd.read_csv(r'CACTUS_loads_for_FEMAP\xrotor_U12_TSR50_pitch_0_element_1.csv')  # columns: Time(-), Theta(deg), Fx(-), Fy(-), Fz(-) (non-dimensional loads)

