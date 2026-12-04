# convert_femap_tlb_python_lib.py - one-off setup step for the XROTOR H2020 aero-elastic model: generates the
# Python wrapper module PyFemap.py from the FEMAP COM type library (femap.tlb) with pywin32's makepy, so that
# femap_api_test.py and femap_read_apply_loads.py can 'import PyFemap'. Windows only; requires pywin32 and
# FEMAP (path hard-coded to Siemens Femap 2022.2). Run once: python convert_femap_tlb_python_lib.py
# These lines of code create a Python library called ‘PyFemap’
import sys
from win32com.client import makepy
# Emulate the command line 'makepy -o PyFemap.py <femap.tlb>' and run makepy
sys.argv = ['makepy', '-o PyFemap.py', r'C:\Program Files\Siemens\Femap 2022.2\femap.tlb']
makepy.main()