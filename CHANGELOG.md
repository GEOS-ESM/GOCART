# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Removed

### Added

- Added a short repository map (`docs/ARCHITECTURE.md`: codemap, structure, contracts with the rest of GEOS, invariants, cross-cutting concerns, `AERO` callbacks) and an agent guide (`AGENTS.md`: scope, rules, status and to-dos, known traps, build and test) for the MAPL3 line, where only GOCART2G is available. They replace the per-directory architecture documents and `docs/decisions.md`.
- Added support for the symbolic MAMnet implementation in GEOS, including export of MAMnet-predicted aerosol mode number concentrations for accumulation, Aitken, dust, sea salt, and primary carbonaceous modes.
- Diagnostics for the vertical profile of fine mode (PM1) dust and sea salt
- setZeroKlid for non-radiatively active tracers in Run0

### Changed
- CI: added a `workflow_dispatch` trigger and a spack refs note to the GitHub Actions workflow (from `develop`, #496)
- CI: GitHub Actions builds with ifort and gfortran-15 (was ifx and gfortran-15); CircleCI still builds with gfortran and ifx and runs `ctest -L REGRESSION` (`.github/workflows/workflow.yml`)
- Replaced the `gocart+seasalt+dust+sulfate`, `...+nitrate` and `...+nitrate+carbon-bc` GOCART2G regression cases with a single `gocart` case that runs the production children (DU, SS, SU, NI, CA_oc, CA_bc, CA_br).
- GOCART2G regression configurations no longer connect a data component's `internal` item directly to an import
  (MAPL3 requires `export -> import`). Each connected item is now re-exported in the data component's own config
  (`src_intent: internal`, `dst_intent: export`, `<self>` -> `<self>`), and the `root.yaml` connection is a plain export -> import.
- Removed the period from GOCART2G instance names in favour of underscores.
  The carbonaceous instances `CA.oc`/`CA.bc`/`CA.br` become
  `CA_oc`/`CA_bc`/`CA_br`, and the data-driven variants `DU.data`,
  `SS.data`, `SU.data`, `NI.data`, `CA.oc.data`, `CA.bc.data` (plus
  `DU.test`) become `DU_data`, `SS_data`, `SU_data`, `NI_data`,
  `CA_oc_data`, `CA_bc_data` and `DU_test`. The period conflicted with
  MAPL3 History's `<gridcomp>.<variable>` dive-down delimiter, which
  `HistoryGridComp_private.F90` documents as not permitted in gridcomp
  names, and it forced `.` into MAPL's global `is_valid_name` grammar;
  composed names such as `CA.oc.data` were unparseable under History's
  first-dot-wins rule. The rename covers the child/instance names, the
  `CA2G_instance_*` resource filenames (and their symlinks), ESMF field,
  state and info-key names, the `GOCART2G_StateSpecs.rc` CA import rows,
  the `carbon-bc-sa` and `...+carbon-bc` regression harnesses, and
  `g2g_rst_generator.py`. The data-driven variants remain commented out
  and unwired; the `index(name, "data")` dispatch is unaffected. The
  unported legacy `GOCART_GridComp` (1G), which is excluded from the
  build and keys off its own `modifier = '.data'`, was deliberately left
  alone. Not zero-diff for I/O: checkpoint, restart and History variable
  names change accordingly, so regression baselines and existing restarts
  must be renamed or regenerated.
- CI: removed the GOCART-only builds from GitHub Actions (`build_gocart`, `spack_build_gocart`) and CircleCI (`build-GOCART2G`, `build-GOCART2G-like-UFS`)
- CI: the CircleCI GEOSgcm build now runs `ctest -L REGRESSION`
- Changes to use the split CAP.yaml linked to MAPL PR #5371 and Issue #5355
- MAPL3 renames
- Updated MAPL\_GridCompAddCHild to new interface that just takes a procedure
- Updated MAPL\_GridCompAddSpec calls to new interface
- Pushed rename of MAPL entities down into MAPL.
- Remove direct `MAPL.generic3g` CMake link dependency from GA_Environment,
  SS2G_GridComp, and DU2G_GridComp (closes #451). The target has been renamed
  to `MAPL.generic` in MAPL and all symbols remain accessible transitively
  via `MAPL`. Also removes spurious `MAPL.field` (invalid target),
  `MAPL.utilities`, and `MAPL.field_bundle` sub-target dependencies from
  SS2G_GridComp, DU2G_GridComp, and ESMF/Shared respectively. Zero-diff
  structural change.
- Replace internal MAPL module references with `USE MAPL` in `aop_calculator.F90`
  (`MAPL_LatLonGridFactoryMod`), `CA2G_GridCompMod.F90`, `DU2G_GridCompMod.F90`,
  and `SU2G_GridCompMod.F90` (`MAPL_StringTemplate`, `MAPL_PackedTimeMod`). All
  MAPL symbols now accessed via the public `MAPL` or `MAPL_Constants` wrapper
  modules (closes #449).
- Replace all `use mapl3g_*` statements with `use MAPL` (umbrella) or
  `use mapl_*` (for symbols not yet re-exported by the umbrella) following
  the MAPL Phase 9 `mapl3g_` → `mapl_` module rename. `UngriddedDim` is
  accessed directly via `use mapl_UngriddedDim` since it is not re-exported
  by the MAPL umbrella. Affected files: `DU2G_GridCompMod.F90`,
  `SS2G_GridCompMod.F90`, `GOCART2G_GridCompMod.F90`,
  `Chem_AeroGeneric.F90`, `GA_EnvironmentMod.F90`
- Replace remaining `use mapl3g_UngriddedDim` and `use mapl3g_UserSetServices`
  with `use MAPL` now that `UngriddedDim` and `user_setservices` are
  re-exported by the MAPL umbrella (closes #447). Affected files:
  `DU2G_GridCompMod.F90`, `SS2G_GridCompMod.F90`, `GOCART2G_GridCompMod.F90`,
  `Chem_AeroGeneric.F90`
- Remove `MAPL2` from `Chem_Shared2G` and `DU2G_GridComp` CMake dependencies; replace with `MAPL` (#437)
- Migrate `SS2G_GridCompMod.F90` from `use MAPL_MaplGrid` to `use MAPL` for `mapl_GridGetGlobalCellCountPerDim`; `dims` made allocatable (MAPL#4875)
- Migrate `DU2G_GridCompMod.F90` from `use MAPL_BaseMod`/`use mapl_MaplGrid` to `use MAPL` for `mapl_GridGetGlobalCellCountPerDim` (MAPL#4857)
- Migrate `GOCART2G_GridCompMod.F90`, `DU2G_GridCompMod.F90`, `SS2G_GridCompMod.F90` from `MAPL_GetPointer` to `MAPL_StateGetPointer` (calls remain commented out pending full diagnostic port)
- Migrate `GOCART_GridCompMod.F90` and `Aerosol_GridComp.F90` from `MAPL_AllocateCoupling` to `MAPL_FieldEmptyComplete` (MAPL3 replacement)
- Migrate `DU2G_GridCompMod.F90`, `SU2G_GridCompMod.F90`, `CA2G_GridCompMod.F90` from `MAPL_PackTime` to `MAPL_PackedDateCreate`/`MAPL_PackedTimeCreate` from `MAPL_PackedTimeMod`
- Migrate `ReplenishAlarm.F90`: remove `MAPL_UnpackTime`; inline HHMMSS arithmetic directly into `ESMF_TimeIntervalSet`
- Migrate `ReplenishAlarm.F90` from bare `use MAPL2` to `use MAPL` + `use MAPL2, only: MAPL_UnpackTime`; replace `MAPL_GetObjectFromGC`/`MAPL_GetResource` with `MAPL_GridCompGetResource`
- Changed the Process_Library GOCART_MieMod and MieQuery files to handle dimension
  reordered aerosol optical property LUTs.
- Changed pointer in XX2G_instance rc files to v2.x.x aerosol optical property
  LUTs now based on GEOSmie and with dimensions renamed and reordered as above
- Updated version of volcanic sulfur emissions for AMIP configuration to v202601
- Update aerosol optics bands files to default to RRTMGP bands, rather than RRTMG (as GEOSgcm v12 has switched to RRTMGP)
  - NOTE: This means users needing RRTMG bands will need to update at run time. See https://github.com/GEOS-ESM/GEOSgcm_App/pull/878 for changes needed at run-time for GEOSgcm

- Introduce new function to add fields to callback state and reference field when retrieving by long
  name, attribute logic was unnecessary

### Fixed

- Removed the duplicated `connections` list from the `data-for-gocart2g.yaml` files of the sulfate, nitrate and carbon-bc GOCART2G regression cases; it failed the YAML validation check.
- Fixed ifx compilation errors in legacy GOCART GridComps (Ops emissions path):
  - Changed `intent(in)` to `intent(inout)` on `w_c` (`Chem_Bundle`) arguments in `Aero`, `CFC`, `CH4`, `CO`, `CO2`, and `Rn` GridComps, as sub-components temporarily modify registry indices
- Additional fixes in `CO_GridCompMod.F90`:
  - Initialize `eCO_bioburn_` to `0.0` to prevent use of uninitialized data when `diurnal_bb` is false
  - Guard `DEALLOCATE` of `ier` with an `ALLOCATED` check
  - Add local `ios` variable in `CO_Emission` to prevent host-association aliasing under optimization

## [v2.6.8] - 2026-10-01

### Fixed

- Restore L72 `fwet` value for dust to 0.8 `DU2G_instance_DU.rc`. The 1.0 values were for
  L181 and were mistakenly applied to L72. `gcm_setup` will select the L72 values when
  a 72-level experiment is created. This is non-zero-diff for L72 runs, but zero-diff for non-L72 runs.

## [v2.6.7] - 2026-09-30

### Changed

- Introduce new function to add fields to callback state and reference field when retrieving by long name, attribute logic was unneccessary
- Update `components.yaml` to match that of GEOSgcm `main` as of 2026-09-30
  - ESMA_env v5.25.2
  - ESMA_cmake v4.49.1
  - ecbuild geos/v3.15.2
  - GMAO_Shared v3.0.2
  - MAPL v2.71.0
- Update CI to latest workflows and add `ifx`

## [v2.6.6] - 2026-08-26

### Fixed

- Fixed ifx compilation errors in legacy GOCART GridComps (Ops emissions path):
  - Changed `intent(in)` to `intent(inout)` on `w_c` (`Chem_Bundle`) arguments in `Aero`, `CFC`, `CH4`, `CO`, `CO2`, and `Rn` GridComps, as sub-components temporarily modify registry indices
- Additional fixes in `CO_GridCompMod.F90`:
  - Initialize `eCO_bioburn_` to `0.0` to prevent use of uninitialized data when `diurnal_bb` is false
  - Guard `DEALLOCATE` of `ier` with an `ALLOCATED` check
  - Add local `ios` variable in `CO_Emission` to prevent host-association aliasing under optimization

## [v2.6.5] - 2026-05-15

### Fixed

- Fixed an issue with data-driven SU and `PSO4`
  - `PSO4` is only an export of computational SU but an Export was being added in the data-driven SU instance.

## [v2.6.4] - 2026-05-12

### Changed

- ExtData yaml files for CA, NI, SU, and CO to use QFED3 files beginning 1/15/2026 for OPS emissions and 3/1/2023 for AMIP emissions
- Updated `GOCART2G_GridComp.rc` to output AOD profile at 470 nm and 870 nm
  for JEDI (in addition to the existing 550 nm vertically integrated AOD),
  without changing behavior for the PSAS AOD analysis

## [v2.6.3] - 2026-05-11

### Fixed

- There was a bug where the degassing lat/lon were used to assign emission points for
  explosive volcanic SO2 emissions; this has been corrected.
- There was a bug where the scaling of explosive volcanic SO2 emissions was mistakenely
  being applied to the degassing (effectively further doubling the degassing and not
  correctly scaling the explosive; this has been corrected.

## [v2.6.2] - 2026-03-09

### Changed

- Corrected `pressure_lid_in_hPa` values from integers to floats in CA2G (bc, br, oc), DU2G, NI2G, SU2G (default, AMIP, AMIP.20C), and SS2G instance RC files
- Updated SS2G `emission_scale` values (still not finalized)
- Removed unused pointer variables (`int_ptr`, `ple`) from `SU2G_GridCompMod.F90`

### Fixed

- Added floating-point protection (TINY/EPS guards) in molality calculation in `GOCART2G_Process.F90` to avoid potential division-by-zero or zero-power operations

## [v2.6.1] - 2026-02-17

### Fixed

- Fix missing `GMI_HNO3` entry in `AMIP/NI2G_GridComp_ExtData.yaml` file
- Fix start-stop regression failure in SU GridComp

## [v2.6.0] - 2026-02-05

### Changed

- Updated RC configuration settings for GEOSgcm v12
  - Adjusted pressure_lid_in_hPa values for various components (CA2G: 0.01→10 hPa for bc/br/oc, NI2G: 0.01→10 hPa, DU2G: 0.01→10 hPa, SS2G: 0.01→40 hPa, SU2G: 0.01→1 hPa)
  - Switched dust (DU2G) emission coefficients (Ch_DU) from L072 to L181 values
  - Updated dust (DU2G) fwet parameter from 0.8 to 1.0 for all bins
  - Switched sea salt (SS2G) emission_scale from L072 to L181 values

## [v2.5.0] - 2026-02-05

### Changed

- Cleaned up SU AMIP instance RC files; fixed path for degassing volcanic emissions
  in AMIP.20C and removed unneccessary rhFlag from both AMIP dirs
- Calculation of surface area density and effective radius for connection to chemistry
  now comes from optics tables
- Changed effective radius in MieQuery.H to remove in place units scaling; made
  corresponding change in Chem_SettlingSimple
- Updated optics lookup tables to accommodate area and effective radius calculation
- Check userRC in ESMF_GridCompRun in GOCART2G gridcomp
- The pressure lid change associated with the introduction of run0 to set 0 above the lid
- Fwet value in dust modified from 0.8 to 1.0
- Dust and Sea salt Emission scale factors updated for L181
- Several changes in the DT alarm logic
  - GOCART reference time removed in `GOCART2G_GridCompMod.F90`
  - Heartbeat time step removed and `timeToWork` logical added
- Modified filepaths for the optics files to no longer link to a personal nobackup directory
- Added logic to ensure the alarm accounts for skipping heartbeat in `NI` and `SU` components
- Update CI to use reusable workflows
- Update `components.yaml` to match that of GEOSgcm main as of 2026-01-15
  - ESMA_env v5.17.0
  - ESMA_cmake v3.69.0
  - GMAO_Shared v2.1.6
  - MAPL v2.64.1
- fwet removed from children GridCompMod and placed in respective instance RC files
- Updated settling routine and calls to allow settling velocity diagnostics in output field
- Updated pressure lids in instance.rc files for use in GCMv12

### Fixed

- In SU an incorrect (older) optics table was specified in AMIP/AMIP.20C sub-directories.
  This is corrected from v1_3 to v1_6
- In DU2G_GridCompMod.F90 remove unnecessary "if(associated())" check for DU_SRC
  to future proof for application of new MAPL filtering
- Units error in sulfate surface area density calculation in Process Library corrected
- Removed erroneous/extraneous friendly attributes to internal state for DU and NI
  when in data_driven mode
- typo in filepath for BR optics file
- Units error for dust and sea salt radius in NIheterogenousChem in Process Library corrected.
- stochiometric coefficent correction for heterogenous production diagnostic NI_phet
  in NIheterogenousChem in Process Library.
- corrected references for RH factor for hno3 uptake on dust in NIheterogenousChem in Process Library.
- units error for external data hno3 corrected in NI instance file and in Process Library.
- corrected units error for hno3 column diagnostic in Process Library.
- Bug fix for "WetRemovalUFS"

### Added

- Added effective radius and surface area density to aerosol states for use in chemistry
- Added logic in SU2G_GridCompMod.F90 through SU2G_instance_SU.rc to allow one-way
  coupling of GMI OH, NO3, H2O2 to sulfur chemistry mechanism
- Added a callback to allow a chemistry module to call for optical properties needed
  for photolysis calculation; currently used for GMI with CloudJ
- Added 3d diagnostics for nitrate production.
- Added logic in NI2G_GridCompMod.F90 through NI2G_instance_NI.rc to allow two-way
  coupling of GMI HNO3 to nitrate chemistry mechanism.
- Implementation of the "WetRemovalUFS" option for sulfate

## [v2.4.3] - 2025-07-21

### Changed
-Filepath for CEDS has been updated in the ExtData yaml and rc files. Note the old version had an incorrect seasonal cycle.

- Added new SettlingSolver scheme `SettlingSolverUFS` and rolled back the previous `SettlingSolver`

### Fixed

- fix UFS settling solver for numerical instability under certain convective conditions

### Added

 - Added option for choosing SettlingSolver
   - 'gocart' - Default GOCART Settling scheme | 'ufs' - New Settling scheme

## [v2.4.2] - 2025-06-12

### Fixed

- fix SettlingSolver
  - ensuring no division by zero
  - ensuring mass conservation through pressure weighted mass transfer
  - avoid negative concentrations

## [v2.4.1] - 2025-05-28

### Changed

- Update `components.yaml` to match that of GEOSgcm v11.7.1
  - ESMA_env v4.35.0
  - GMAO_Shared v2.0.0
  - MAPL v2.54.1
  - HEMCO geos/v2.3.0
- Updates to couple GOCART to the NOAA/UFS system after the ESMF 8.8.0 and MAPL 2.53.0 update

### Fixed

- fixed a bug that avoids dividing nSubsteps = 0

### Added

- Added GitHub Action CI tests
- Added new drag partition options for FENGSHA to use modeled GVF or LAI for drag partition following Darmenova (2011) and Martecorena (2005) (see https://github.com/GEOS-ESM/GOCART/pull/305)

## [v2.4.0] - 2025-03-26

### Removed

- Removed all ExtData.rc files

### Changed

- Modified the file paths in carbon, sulfate, and nitrate ExtData.yaml files to used the revised version of the CEDS anthropogenic emissions. Note the previous version has an incorrect seasonal cycle.
- Sulfate surface area density calculation in SU_Compute_Diags was incorrectly being passed the effective radius used for settling along with the sigma width of the number distribution.
  Properly it should be passed the number median radius, also present in the RC file. Added a hook to read that field from the RC file ("particle_radius_number"), store in SU grid comp, and pass to SU_Compute_Diags.
  This change is zero-diff to the SU internal state. It changes value of export SO4AREA.
- Changed DMS concentration data holder from ExtData provided (SU_DMSO) to local copy (dmso_conc).
  This is relevant since if we run source tagged instances where we don't want DMS emissions we would zero out dmso_conc and that is what should be passed to DMSemission subroutine. This is zero diff except in that case.
- Changed SU2G_instance_SU.rc to now have separate filename inputs for explosive and degassing volcanoes
- It changes the formulation of the hydrophobic to hydrophilic conversion for carbon species, now defined by a time scale specified in the instance RC file.
  This is now specified by providing an e-folding time in days. This moves the time constant from outside the fortran to the run-time configurable RC file.
  This is not quite zero-diff with original code because of the precision of the specification, but testing shows nearly zero-diff result.
- Also now present in the carbon instance RC files is a run-time configurable optional parameterized loss rate (e-folding time in days) per species and per mode.
  Default value for all is set to "-1" which means no use of this function.

### Fixed

- Use 'CA' component name to identify carbonaceous contributions to PM in UFS diagnostic calculations. These contributions were missing due to changes in field names.
- Add replay import patch for ozone.
- corrected reading variable 'rhod' from files ( it was mispelled as 'rhop') - it is reverted now
- Silenced unwarranted error messages from wavelength/channel retrieval functions occurring when 470nm and/or 870nm channels are not included in GOCART resource file.
- Add explicit `find_package()` calls for missing dependencies for MAPL for builds with spack-stack. Will eventually be fixed in MAPL in later versions
- Corrected the units of the gravimetric soil moisture to percent instead of fractional in the FENGSHA dust scheme.
- Fix issue of GOCART/GEOSgcm circular CMake dependencies when used as external project
- Fix UFS/Standalone CMake issue
- Fix type of `k` in `SUvolcanicEmissions`

### Added

- Additional tuning parameters for the soil moisture and drylimit calculations for application specific tuning.
- Required attributes for the 2D GOCART export fields in AERO_DP bundle have been set in subroutine append_to_bundle in Chem_AeroGeneric.F90.
  These export fields are imported by OBIO via Surface GC, and the missing of the attributes was causing the writing of surface import checkpoint to fail.
  The issue has been explained in detail on https://github.com/GEOS-ESM/GOCART/issues/258
- Added export line to GOCART2G_GridCompMod to couple allow use of GOCART
  SU sulfate production tendency elsewhere in Chemistry, specifically for
  CARMA
- Update ESMF CMake target to `ESMF::ESMF`
- Moved present volcanic emission inventories to one or the other line for these new entries; set other
  line /dev/null; this is stop gap until next time we update volcanic emission inventories, at which
  point will provide (for AMIP and AMIP.20C) separate explosive and degassing emissions
- Made accommodating changes for above in SU2G_GridCompMod.F90 and in the Process Library
- Verified zero diff in current configuration (this is true of tracers and restarts, but not diagnostics:
  until an actual split is made in the input emissions then the volcanic emissions are being assigned to
  one or the other emission diagnostics (explosive or degassing).
- Changed Chem_SettlingSimple in the process library to call Mie Query for radius and rhop inputs to the settling velocity calculation.
  The calls to Chem_SettlingSimple were then changed accordingly in each of the species' grid comps.
  Since the RH flag is no longer needed, it was removed from GA_EnvironmentMod.F90 and each of the instance RC files.
- State Spec RC files for GOCART2G, CA, DU, NI, SU, and SS were updated such that the long names for AOD are more intuitive
- Modified ExtData.yaml files to persist as climatological anthropogenic emissions after the end of the CEDS dataset in 2019.
  Analogous rc files removed as this capability is only available with ExtData2G
- Update `components.yaml` to match that of GEOSgcm v11.6.1
  - ESMA_env v4.29.0 (Baselibs 7.24.0, Updates for SLES15 at NCCS, various fixes)
  - ESMA_cmake v3.48.0 (Fixes for NAS, debug flags, Updates for SLES15 at NCCS, MPI detection, ESMF and MPI CMake fixes for Spack)
  - GMAO_Shared v1.9.8 (Bug fix for MITgcm, CI fixes, SLES15 Updates)
  - MAPL 2.47.1 (Various fixes and features, support for Spack)
- Update CI to use Baselibs by default from CircleCI Orb
- Correct soil moisture parameterization in FENGSHA
- Add `soil_moisture_factor` to the DU2G_instance_DU.rc (same name used in the K14 scheme) and DU2G_GridCompMod.F90 files for FENGSHA
- Add `soil_drylimit_factor` to the DU2G_instance_DU.rc and DU2G_GridCompMod.F90 files for FENGSHA
- Moved process library macros to header file.

## [v2.3.1] - 2026-03-10

### Changed

- ExtData yaml files for CA, NI, SU, and CO to use QFED3 files beginning 1/15/2026 for OPS emissions and 3/1/2023 for AMIP emissions

## [v2.3.0] - 2025-01-16

### Changed

- Filepath for CEDS has been updated in the ExtData yaml and rc files. Note the old version had an incorrect seasonal cycle.
- State Spec RC files for GOCART2G, CA, DU, NI, SU, and SS were updated such that the long names for AOD are more intuitive
- Updated CI to use v4 orb
- Update components.yaml to match GEOSgcm `main` as of 2025-01-16

## [v2.2.1] - 2023-05-30

### Fixed

- In dust and sea-salt, changed dimensions back to `globalCellCountPerDim` since these are needed to determine emission tuning parameters, not to allocate arrays.

## [v2.2.0] - 2023-05-18

### Fixed

- Made needed code changes in `SS2G_GridCompMod.F90` and `CA2G_GridCompMod.F90` to permit data instances of of GOCART aerosols to run
- Added missing brown carbon (BR) climatology hooks to yaml and rc files for data driven instances
- Changed pointers to climatological deposition inputs in yaml and rc files to `/dev/null` since the files pointed to didn't provide them anyway, and in any case they are being used presently in the model
- Changed pointers to climatological nitrate inputs in yaml and rc files to `/dev/null` since pointing to FP files was inconsistent with MERRA-2 files used for other species
- Ensured zero-diff in performance of yaml vs. rc files for ExtData2G vs. ExtData1g for data driven aerosols
- To do: remove hooks to old (legacy) GOCART.data instances in CHEM and setup scripts
- Fixed rc file in legacy O3 component.
- Fixed issue #223 where Global dimension was being used for allocating a local array
- This fixes a long standing issue that one can not start and stop the model in anything less than 3 hour increments to test start/stop regression because of GOCART.
- Fix issue with scattering coefficient calculation with oc
- Fix a long standing issue that one can not start and stop the model in anything less than 3 hour increments to test start/stop regression because of GOCART.

### Changed

- Comment out ASSERT to allow `GOCART_DT` to not match the `HEARTBEAT_DT`
- Single-moment moist changes from Donifan
- Change names of microphysics schemes to match refactored physics
- Set `SS_SCALE` default to 0.0
- Updates in CA2G for OpenMP
- Updates for CI
  - Update BCs version
  - Update components to match GEOSgcm v11.0.0

## [2.1.4] - 2023-05-12

### Fixed

- Fix in GOCART2G parent so that it can run with nitrates turned off. This patch of general utility was contributed by NOAA.

## [2.1.3] - 2023-02-27

### Added

- Added `*` to CA State specs file to allow for ACG to substitute in the long name
- Changes were made so GOCART2G and its children can be run with component level
OpenMP threading. The key change is to create the data structure ThreadWorkspace
to hold variables that should be private to each thread to avoid race conditions.
Additionally spatially distributed arrays that are not in any of the ESMF states
were added to the ESMF internal state so they could be properly handled when
the 'mini' ESMF sates are created. Those arrays are xhno3 for NI2G, h202_init
for SU2G, and deep_lakes_mask for SS2G. All of these arrays have MAPL_RestartSkip
option so they are not written to restart.
- Aerosol single scattering backscatter coefficient for each instances and total at wavelengths_profile
- Total (molecular + aerosols) attenuated backscatter coefficient from TOA and sfc at 532nm

### Changed

- Moved to use GitHub Action for label enforcement
- For OPS configuration: removal of links, change of QFED paths from vNRT/ to v2.5r1-nrt/ (note after November 2021, files are v2.6r1)
- For AMIP configuration: update of QFED from v2.5r1 to v2.6r1
- Update of climatological paths from MERRAero to MERRA-2
- Updated CircleCI image to use Baselibs 7.7.0
- Update `components.yaml` to reflect GEOSgcm
- CA restarts will have a change in longname for `philic` and `phobic` variables due to addition of `*` in the CA State specs file
  for the Internal state variables

## [2.1.2] - 2022-10-07

## Added

- Extinction/Scattering profile exports at model RH at wavelengths_profile
- Extinction/Scattering profile exports with RH=20% and RH=80% at wavelengths_profile

## [2.1.1] - 2022-09-16

### Fixed

- Remove GOCART requirement for gFTL, pFlogger and yaFyaml. These are requirements of MAPL. (#184)
- Update BCs version in CI for GEOSgcm run

### Added

- Added CI test for building GOCART like UFS does

## [2.1.0] - 2022-08-24

### Added

- Add `.editorconfig` file
  - This matches the styles currently used in MAPL (2 space indents in CMake and yaml, 4 spaces for Python)
- Add YAML validator GitHub Action
  - This action makes sure all YAML files are valid (to a relaxed standard)
- Initial implementation of offline simulator for 3D profiles of extinction based on the new GOCART2G-Mie interface. Work for the 2D simulator in progress.

### Fixed

- Added protection guard for pointer DU_SRC. fixed issue #148
- Initialized pointers by allocation instead of assignment. fixed issue #127
- Removed ExtData2G yaml files from all AMIP.20C directories as these are not needed anymore
- Removed declaration of Disable_Convection, no longer needed
- Added extra `esmf` to CMake files for UFS

### Changed
- Fixed typo in PM2.5 calculation (check if nitrate is active for not double counting ammonium)
- Removed nbinsDU and nbinsSS arguments from subroutine NIheterogenousChem
- Updated ExtData2G yaml files to handle AMIP magic date
- Fix bug in getAerosolSum
- more hard-coded name changes for Issue #93
- Fixed bug in MieQuery.H, shape of not present variable is used
- remove logic dinosaur "goto"
- Removed some print statements that have been commented out.
- Update `CODEOWNERS` file to make approvals less restrictive
- Updated the CircleCI to use circleci-tools v1 orb
  - Moves CI to use Baselibs 6.2.13 needed by MAPL development
- Update `components.yaml` to be in line with GEOSgcm v10.22.4
- Updates to support Spack
- Changed the handling of state variable names in multiple instances of component (see Issue #93)
- Major refactoring of Mie table class. (see Issue #96)
   - Renamed Chem_MieTableMod.F90 --> GOCART2G_Mie2GMod.F90
   - Renamed module Chem_MieTableMod2G --> GOCART2G_Mie2GMod
   - Introduced object oriented design with type-bound methods
   - renamed some components/arguments for clarity
   - eliminated extraneous container data type that is not needed under new GOCART design.
- Cleaned up optional keyword arguments in call to Mie calculator for aerosol
  radiative forcing calculation; zero diff change
- Simplified loading of radiation MieTables.
- Added SetVM in UFS Aerosol Cap for ESMF managed threading

## [2.0.7] - 2021-04-29

### Fixed

- Added a restart column to all statespec.rc files in GOCART2G. Variables being provided by ExtData must be MAPL_RestartSkip

## [2.0.6] - 2021-04-28

### Fixed

- Initialize allocatable variables in Process Library. Fixes #130

## [2.0.5] - 2021-03-14

### Added

- Added AMIP.20C ExtData configs to allow AMIP GOCART runs to work before Y2000 (during the transition from HFED to QFED)
  - Note 1: This is not a *new* scenario but rather a stopgap until Extdata is updated to allow time ranges to be specified.
  - Note 2: Temporarily, this will allow runs before Y2000 using magic-data scripting in `gcm_run.j` (a la MERRA2 in GOCART1).

### Fixed

- Fix for bad entries in `DU2G_GridComp_ExtData.rc` (see Issue #109)

## [2.0.4] - 2021-02-18

### Fixed

- Fix for layout regression failure (see Issue #103)

## [2.0.3] - 2021-02-14

### Fixed

- Fixes to allow GNU to run GOCART2G
  - Changes to `if (present(foo)) .and. associated(foo))` construct which is ambiguous Fortran

### Changed

- Updated FENGSHA dust flux according to Webb et al., Aeolian Res. 42 (2020) 100560

## [2.0.2] - 2021-01-07

### Changed

- Update CI to Baselibs 6.2.8 and GCC 11.2
- Updated dust emissions tuning to be consistent with current Ginoux default.

## [2.0.1] - 2021-10-20

### Changed

- Several updates in preparation for release for GEOS-FP, x-experiments,
etc.
- Updated rc files to reflect new ExtData structure

## Removed

- Removed aerosols from legacy GOCART

### Fixed

- Added `CONFIGURE_DEPENDS` to the `GLOB` calls in GOCART2G

## [2.0.0-rc.1] - 2021-08-06

### Changed

- Added callbacks needed for GAAS2G. Removed diagnostic prints statements. Fixed bug with
  the creation of Diagnostic Mie tables.

- Updated `CODEOWNERS` to reflect changes in staffing
- Updated `components.yaml`
  - Added fixture block
  - Added ESMA_env 3.3.0
  - Updated ESMA_cmake to 3.5.0
  - Updated GMAO_Shared to 1.4.3
  - Updated MAPL to v2.7.0
- Updated CircleCI to use `large` resource and v6.2.4 Baselibs
- Rename BUILD_UFS CMake flag as UFS_GOCART
- Rename UFS target as UFS_Aerosols
- Add CMake macros replacing ecBuild and ESMA_cmake for the UFS
- Relax PFLOGGER dependency requirement outside Baselibs
- Refactored UFS Aerosols: introduced dynamic tracer mapping and limited unit conversion

### Fixed

- Fixes to CMake to build with UFS and with no Baselibs
- Fixed return code handling
- Fixed uninitialized rc in Cubic in process library
- Fixed build issue with GNU 9.2.0

### Removed

- Removed Soil Erosion Potential Distribution from FENGSHA dust scheme

### Added

- Compute and export PM2.5 and PM10 diagnostic tracers in UFS interface
- Add NOAA/ARL FENGSHA dust scheme

## [1.0.1] - 2021-03-22

### Fixed

- Corrected CircleCI configuration
- Added CHANGELOG enforcer

## [1.0.0] - 2021-03-17

This release of GOCART is aimed at moving GOCART from GEOSchem_GridComp to its own repository. At the moment the only code here that is verified as correct is the "GOCART Legacy" code which is code that came from GEOSchem_GridComp v1.4.3.

To use this release, you need to use GEOSchem_GridComp v1.4.4 which has the changes necessary to move GOCART Legacy to this separate repository.

Identical in code to v1.0.0-beta.1

## [1.0.0-beta.1] - 2021-03-01

### Changed

- Pull in updates from `develop`. In GEOSgcm setup, this is zero-diff for both GOCART actual and climatological (e.g., not GOCART2G).

## [1.0.0-beta] - 2021-02-23

### Added

- Added GOCART legacy source code which is been pulled out of the GEOSchem_GridComp v1.4.2.

## [0.9.1] - 2020-09-29

### Changed

- Switched StrTemplate from using the one provided by `GMAO_MPEU` to one provided by `MAPL`

### Fixed

- Fixed bugs in the process library
- Bug with how some optional `rc` arguments where handled in the Process Library.

### Added

- CircleCI configuration added

## [0.9.0] - 2020-09-03

### Added

- Initial release of GOCART repository
