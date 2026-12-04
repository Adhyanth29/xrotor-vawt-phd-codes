# Possible issues

The codes in this repository are released exactly as they were used; nothing was changed when the comments were
added. While documenting them, a number of **possible issues** were noticed in the code as stored. They are listed
here so that users can take them into account. They have not been confirmed as errors and have not been fixed; each
is also described in a `NOTE` comment at the relevant line.

"As stored" means the file as it is in this repository, which may differ in small ways from the version that
produced a figure.

Abbreviations: WES 2024 = *Wind Energ. Sci.* 9, 453 (2024); WES 2025 = *Wind Energ. Sci.* 10, 1829 (2025);
PoF 2024 = *Phys. Fluids* 36, 127161 (2024); JRSE 2026 = *J. Renew. Sustain. Energy* 18, 033302 (2026);
D2.4 = XROTOR project deliverable D2.4.

## 1. Possible issues related to published results

| # | Publication / figure | File | Observation in the code as stored | Possible effect |
|---|---|---|---|---|
| 1 | JRSE 2026, Figs. 7 and 8 (kinetic-energy and Reynolds-stress flux through S1–S4) | `alm-openfoam-postprocessing/calculate_flux_kinetic_energy_farm.m`, `calculate_flux_Reynolds_stresses_farm.m` | `yq = yq.*mask` sets the coordinates outside the integration surface to zero instead of removing those points before `trapz`. | `trapz` then adds edge contributions of the same order as the integral (in a synthetic test, a uniform integrand returned about half its integral on the lateral surfaces and zero on the vertical surfaces). Integrating only the points inside the surface, e.g. `trapz(z(in), f(in,:))`, avoids this. |
| 2 | PoF 2024, Fig. 12 (kinetic-energy flux) | `alm-openfoam-postprocessing/calculate_flux_kinetic_energy.m` | `mask` is used, but its definition is commented out, so the function stops with an error as stored. | To run it, re-activate the `mask` definition and the masking of `uq`, but not `yq = yq.*mask` (see item 1). |
| 3 | PoF 2024, Fig. 10 (turbulent-transport term of the momentum budget) | `alm-openfoam-postprocessing/calculate_streamwise_momentum_budgets.m` | `[u_zz,] = gradient(u_z, grid_z)` returns the derivative along Y, so the term is d²u/dy² + d²u/dydz rather than the Laplacian. | Second part of the turbulent-transport term. |
| 4 | PoF 2024, Fig. 4, Table II, Figs. 13–14; JRSE 2026, Figs. 10–11 | `calculate_hrotor_performance_parameters.m`, `calculate_xrotor_performance_parameters.m`, `calculate_hrotor_performance_parameters_farm.m` | The normal/tangential forces of every blade element are projected with the angle of attack of the last element. | Largest for the X-Rotor, where the angle of attack varies most along the span. |
| 5 | PoF 2024, Fig. 4 | `alm-openfoam-postprocessing/plotting_ALM_full_lower_pitched.m` | The X-Rotor β = 0° loads are read from the case folder without the `_corrected` suffix, while the ±10° cases use the `_corrected` folders. | β = 0° X-Rotor curve. |
| 6 | WES 2024, Fig. 6 (PowerFLOW power coefficient) | `wes2024-aerodynamic-model-comparison/ReadPFLOWFile.m` | `cp = -2 mean(Mz)/(0.5 ρ A U³)` uses the moment `Mz` without multiplying by the rotor speed Ω (0.8375 rad/s). | PowerFLOW C_P, unless it was computed elsewhere for the figure. |
| 7 | WES 2024, Fig. C1 (secondary-rotor thrust) | `wes2024-aerodynamic-model-comparison/ReadPFLOWSecondaryRotorFile.m` | Time is converted to angle with the secondary-rotor speed, while the plot is meant to show the primary-rotor azimuth; U₀ = 12 m/s is used although the case ran at 12.5 m/s. | Horizontal axis and normalisation of Fig. C1. |
| 8 | WES 2024, Figs. 13–14 (induction); WES 2025 if induction is plotted | `ReadCACTUSFile.m` (all copies) | The induced velocities are not re-ordered by the azimuth sort that is applied to all other outputs. | One azimuth step (5°) shift for runs whose last revolution is not already in ascending order. |
| 9 | WES 2025, Appendix A (increased-lift polar case) | `wes2025-xrotor-near-wake-validation/write_polar_CACTUS_format.m` | The polar is scaled by a factor 1.5; the published case is +15 %. The Leishman–Beddoes header values are not scaled. | Which polar was used for that case. |
| 10 | WES 2025, Appendix A | `wes2025-xrotor-near-wake-validation/test_bound_trailing_vort_dynamic_stall.m` | The default case is read with 144 azimuthal steps per revolution, while the paper's settings use 72. | Description of the default case. |
| 11 | JRSE 2026, Fig. 8 | `calculate_flux_Reynolds_stresses_farm.m`, `plot_ALM_windfarm_ABL.m` | The "lateral"/"vertical" labels appear swapped relative to the XY/XZ stress components used; only the resolved part of the Reynolds stress (`UPrime2Mean`) is included, not the modelled part. | Labels; the figure shows the resolved share of the turbulent flux. |
| 12 | JRSE 2026, Figs. 10–11 | `alm-openfoam-postprocessing/plot_ALM_windfarm_rotor_performance.m` | The β = +10° blade-force series is circularly shifted by half a revolution; the reason is not documented. | Azimuth alignment of that case. |
| 13 | XROTOR D2.4, bending-moment figures | `actuator-cylinder/ferreira-ac/Calculations/Script_01_evaluate_loads_windspeed_curve.ipynb`, cell 6 | The lower-blade bending moments use the lever arm measured from the blade tip; the upper-blade values are exact only at the root. | Lower-blade moment distribution. |

## 2. Scripts that do not run as stored

* `alm-openfoam-postprocessing/`: `ReadALM_X.m` / `ReadALM_H.m` now return 10 outputs, while six older
  `create_data_*` scripts request 9, which shifts the fields from `.p` onwards.
  `create_data_structures_ALM_wind_farm_H_rotor_ABL.m` contains an undefined variable (`h_habl`).
  `plotting_ALM_full_lower_pitched.m`: the sections behind the published figures run with the
  `data_structures_comparison/*.mat` files; five older sections need extra variables (see the "How to run" note in
  its header). `plotting_ALM_X_vs_H.m`, `plotting_ALM_Ming_full_H.m`, `plot_ALM_windfarm.m` and `plotting_poster.m`
  contain sections that rely on variables from other scripts' workspaces.
* `wes2024-aerodynamic-model-comparison/`: `benchmark_data_storage.m` (field `cener_ansys.Fn` does not exist;
  `blade(i,j).ThrustLower` where `qblade` is meant); `CheckCACTUS.m` (TSR and pitch indices swapped);
  several scripts call `ReadCACTUSFile` with an older signature; `PlotForceDistribution.m` (undefined figure handles).
* `wes2025-xrotor-near-wake-validation/`: H-Rotor branch of `CACTUS_data*.m`;
  `plot_validation_paper_1p5D_xrotor_induction_vol.m` (exploratory, undefined variables);
  `computeQCriterion.m` uses one grid spacing for all directions and half the rotation term (exploratory plots only).
* `actuator-cylinder/xrotor-2d-ac/` and `xrotor-3d-ac/` (exploratory code, not used for the WES 2024 results):
  `actuator_cylinder_x.py` uses `qn[n - j]` in the downwind wake term where the reference codes use `qn[n - 1 - j]`;
  `ac_mesh_disk.py` and `actuator_cylinder_3D_pres_load.py` are unfinished; the `__main__` blocks of
  `actuator_cylinder_x.py` and `vawt_engine.py` do not run.
* Dynamic-stall routine (all copies, used only when dynamic stall is switched on; all published 2DAC results ran
  without it): the loop variable `a` overwrites the speed of sound `a = 343`, and the angle increment has the opposite
  sign to the usual definition.
* `actuator-cylinder/ferreira-ac/`: `Scritp_calculate_solutions_Primary_Rotor_September_2021.ipynb`
  (`polar_angle_pitch` not computed), `script_check_polars.ipynb` (`os` not imported), and the copy of the
  comparison notebook in `3D AC/` (older and incomplete; use the one in the parent folder).
* `thesis-figures/create_vortex.m` needs MATLAB R2024a or later (local function before script code).

## 3. Environment and data

* Hard-coded absolute Windows paths and required output folders: see the README.
* Python codes need NumPy < 2, SciPy < 1.14, matplotlib < 3.5 and pandas < 2 with `xlrd`/`xlwt`.
* Several output `.mat` files are written under the same name by different scripts (for example `x_eps2.mat`
  and the files in `data_structures/`); the last script run determines their content.
