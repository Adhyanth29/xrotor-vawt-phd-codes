# Third-party code and data

## Not redistributed (install separately)
The MATLAB scripts call these File Exchange / open-source packages, which were used unmodified and are not included:

| Package | Used for | Source |
|---|---|---|
| brewermap, preset_colormap (S. Cobeldick) | ColorBrewer colour maps | MATLAB File Exchange #45208 |
| colorcet (P. Kovesi) | perceptually uniform colour maps | https://colorcet.com |
| matlab2tikz (incl. cleanfigure, m2t*, figure2dot) | TikZ export of figures | https://github.com/matlab2tikz/matlab2tikz |
| export_fig (append_pdfs, ghostscript, user_string; O. Woodford, Y. Altman) | PDF export / concatenation | https://github.com/altmany/export_fig |
| tightfig | trimming figure margins | MATLAB File Exchange #34055 |
| hatchfill2 | hatched patches | MATLAB File Exchange #53593 |
| shadowplot (M. Hirsch) | shadows in 3D plots | MATLAB File Exchange |
| IDvortex toolbox (IDvortexLoc, IDvortexSize, Gamma-1 vortex finder) | vortex identification | MATLAB File Exchange |
| circular_arrow | arrows in schematic figures | MATLAB File Exchange |
| AirfoilPrep.py (NREL) | polar extrapolation in `create_polar.ipynb` | https://github.com/WISDEM/AirfoilPreppy |
| XFOIL (M. Drela) | aerofoil polars | https://web.mit.edu/drela/Public/web/xfoil/ |
| `vortexmodels.vortxl2008` (C. Simao Ferreira) | Biot-Savart routine of the frozen-wake model | not public |

## Included code by other authors
* `actuator-cylinder/ferreira-ac/` — Carlos Simao Ferreira (TU Delft), released here with his permission.
* `wes2025-xrotor-near-wake-validation/CACTUS_data*.m` — based on a profile-extraction script by David Bensason.
* `actuator-cylinder/xrotor-2d-ac/` and `xrotor-3d-ac/` build on the 2D actuator-cylinder implementations of
  C. Simao Ferreira and B. LeBlanc (TU Delft).

## Included data by other authors
* `datasets_PMelani_NACA0021_paper.csv` — NACA0021 low-Reynolds-number polars digitised from P. F. Melani et al.
  (2019); please cite the original publication.
* `NACA0021_Re80e3_sanvito.txt` — NACA0021 polar attributed to A. Sanvito (from the file name); confirm the source before reuse.
