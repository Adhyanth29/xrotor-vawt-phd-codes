# xrotor-vawt-phd-codes

Research codes from the PhD of **Adhyanth Giri Ajay** (Wind Energy Section, Faculty of Aerospace Engineering,
TU Delft, 2021–2026) on the aerodynamics, wakes and wake recovery of vertical-axis wind turbines (VAWTs), in
particular the X-shaped **X-Rotor** and the straight-bladed **H-Rotor**.

The codes are released **as they were used** in the publications listed below. They have been documented with
comments only: every file has a header describing its purpose, inputs, outputs, dependencies and (where there is
evidence) the publication and figures it supports, and functions, variables and equations are explained inline.
**No code was changed** for this release. Where a comment flags something with `NOTE`, it describes the code as
stored (for example a hard-coded path, a script that needs a prepared workspace, or a possible issue); it is not a
fix.
Possible issues noticed while documenting the code, including ones that may affect published figures, are
collected in [POSSIBLE_ISSUES.md](POSSIBLE_ISSUES.md).

Not every script belongs to a publication. File headers say either which paper a script supports, and why, or
"Not linked to a publication (exploratory / internal analysis)".

## Repository layout

| Folder | Language | Content |
|---|---|---|
| `actuator-cylinder/xrotor-2d-ac/` | Python | 2D actuator-cylinder (AC) model applied to the coned X-Rotor as a stack of horizontal slices (Madsen's AC with the modified linear solution, Prandtl tip correction, optional Beddoes–Leishman dynamic stall), polar generation (XFOIL + Viterna extrapolation), and load export for structural (Simcenter) models. |
| `actuator-cylinder/xrotor-3d-ac/` | Python, Jupyter | Exploratory 3D actuator-cylinder / actuator-surface models (cone, tilted plate, semi-cylinder, wing tests) and an X-Rotor driver. Unfinished research code; used for the WESC 2023 presentation. |
| `actuator-cylinder/ferreira-ac/` | Python, Jupyter | Actuator-cylinder solver, VAWT simulation engine, 3D AC and frozen-wake vortex model by **Carlos Simão Ferreira** (TU Delft), with the calculation notebooks for the X-Rotor primary rotor (performance and loads vs tip-speed ratio, pitch and wind speed). Included with the author's permission. |
| `alm-openfoam-postprocessing/` | MATLAB, Python | Post-processing of actuator-line (turbinesFoam / OpenFOAM) simulations: CSV plane readers, data-structure builders, rotor performance from blade-element loads, wake displacement, available power, streamwise momentum budgets, mean-kinetic-energy and Reynolds-stress fluxes, and the plotting scripts of the ALM papers. Aerofoil polars for turbinesFoam are in `resources/foilData/`. |
| `wes2024-aerodynamic-model-comparison/` | MATLAB | Readers for DMS, 2DAC, CACTUS, QBlade, URANS (CENER) and PowerFLOW output, the benchmark database builder, and the figure scripts of the WES 2024 model-comparison paper. |
| `wes2025-xrotor-near-wake-validation/` | MATLAB | CACTUS free-wake vortex model vs stereo-PIV of the 1.5 m scaled X-Rotor: data loaders, Q-criterion, polar handling, and the figure scripts of the WES 2025 paper. |
| `xrotor-0p6m-alm-validation/` | MATLAB | Polar comparison for the 0.6 m lab-scale X-Rotor ALM study (unpublished). |
| `thesis-figures/` | MATLAB, Python | Illustration scripts for the PhD thesis (VAWT/HAWT sketches, 3D rotor geometry, flip-book footer). |
| `xrotor-aeroelastic/` | MATLAB, Python | Conversion of CACTUS blade loads into FEMAP load files and FEMAP API helpers (XROTOR H2020 project). |

## Publications

* A. Giri Ajay, L. Morgan, Y. Wu, D. Bretos, A. Cascales, O. Pires, C. Ferreira, "Aerodynamic model comparison for
  an X-shaped vertical-axis wind turbine", *Wind Energ. Sci.* 9, 453–470 (2024),
  [doi:10.5194/wes-9-453-2024](https://doi.org/10.5194/wes-9-453-2024).
* A. Giri Ajay, C. Simão Ferreira, "A numerical investigation of wake recovery for an H- and X-shaped vertical-axis
  wind turbine with wake control strategies", *Phys. Fluids* 36, 127161 (2024),
  [doi:10.1063/5.0244810](https://doi.org/10.1063/5.0244810).
* A. Giri Ajay, D. Bensason, D. De Tavernier, "Validation of the near wake of a scaled X-Rotor vertical-axis wind
  turbine predicted by a free-wake vortex model", *Wind Energ. Sci.* 10, 1829–1847 (2025),
  [doi:10.5194/wes-10-1829-2025](https://doi.org/10.5194/wes-10-1829-2025).
* A. Giri Ajay, D. De Tavernier, "Enhancing wake recovery in vertical-axis wind farms through blade pitching",
  *J. Renewable Sustainable Energy* 18, 033302 (2026), [doi:10.1063/5.0315056](https://doi.org/10.1063/5.0315056).
* A. Giri Ajay, C. Simão Ferreira, "Numerical study on wake recovery of vertical-axis wind turbines through fixed
  blade pitch offsets: H vs X rotors", *J. Phys.: Conf. Ser.* 2767, 072010 (2024), TORQUE 2024,
  [doi:10.1088/1742-6596/2767/7/072010](https://doi.org/10.1088/1742-6596/2767/7/072010).
* A. Giri Ajay, PhD thesis, Delft University of Technology (2026).

Related: the actuator-line simulations used [turbinesFoam](https://github.com/turbinesFoam/turbinesFoam); the
coned-blade support developed for the X-Rotor has since been merged into the main turbinesFoam repository. The WES 2024
benchmark data set is available at [doi:10.5281/zenodo.8208638](https://doi.org/10.5281/zenodo.8208638).

## Using the code

* **Data are not included** except small inputs (aerofoil polars, blade geometry tables, colour maps). Simulation
  outputs (ParaView CSV exports, turbinesFoam `postProcessing/`, CACTUS / QBlade / partner model results, processed
  `.mat` structures of up to several GB) are not part of this repository. Each script header lists the files and
  folder layout it expects.
* Many scripts contain **hard-coded absolute Windows paths** (`O:\`, `D:\`, OneDrive) and expect output folders
  (`figures/`, `data_structures*/`) to exist; adapt these before running. Several long plotting scripts are meant to
  be run section by section (`%%` cells) with a prepared workspace.
* **Python**: written for Python 3.7–3.9 with NumPy < 2 (`np.trapz`), SciPy < 1.14 (`integrate.trapz`, `interp2d`),
  matplotlib < 3.5 and pandas < 2 with `xlrd`/`xlwt` for `.xls` files. A matching environment, for example
  `python=3.9 numpy=1.23 scipy=1.10 matplotlib=3.4 pandas=1.5 xlrd xlwt openpyxl`, is recommended.
* **MATLAB**: R2021b or later. Some scripts use MATLAB File Exchange packages that are not redistributed here; see
  [THIRD_PARTY.md](THIRD_PARTY.md).
* **ALM simulations** used OpenFOAM v2106 / v2306 with turbinesFoam (including the coned-blade support).

## Coordinate and sign conventions (ALM and vortex-model papers)

Rotor centred at X = Y = 0 (X-Rotor: Z = 0 at the blade root / cross-beam; H-Rotor: mid-height; wind-farm cases:
Z measured from the ground). X streamwise, Y lateral with Y > 0 the windward side, Z vertical. Azimuth θ = 0 where
the blade leading edge faces the freestream with the chord parallel to it, counter-clockwise rotation positive.
Positive blade pitch β pitches the leading edge towards the rotation axis. Cone angles are measured from the
vertical (X-Rotor: 30° upper blades, 50° lower blades).

## Licence and citation

MIT licence, see [LICENSE](LICENSE). If you use these codes, please cite the relevant publication above and this
repository (see [CITATION.cff](CITATION.cff)). Third-party material is listed in [THIRD_PARTY.md](THIRD_PARTY.md).

## Contact

Adhyanth Giri Ajay — ORCID [0000-0002-3339-6596](https://orcid.org/0000-0002-3339-6596),
GitHub [@Adhyanth29](https://github.com/Adhyanth29).

Questions about the code or problems running it: please open a
[GitHub Issue](https://github.com/Adhyanth29/xrotor-vawt-phd-codes/issues).
