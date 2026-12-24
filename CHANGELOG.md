# CHANGELOG

## v1.4.0, xxxx-xx-xx

- Solver, matrix assembly, and runtime performance improvements
- Build system, dependency compatibility (PETSc 3.17–3.24+, SUNDIALS 7, json-fortran 9), and documentation modernization
- Subsumes skipped v1.3.1 bugfixes

### Breaking Changes

- Require PETSc >= 3.17 for COO matrix assembly (`MatSetPreallocationCOO` / `MatSetValuesCOO`), CMake >= 3.18, and SUNDIALS >= 7.0
- Removed deprecated HYPRE `euclid` preconditioner default in `initPETScContFromJSON` (`hyprePC` now defaults to `""`)
- Removed hard-coded ksp flag for initial guess
- Removed dead `skipPattern` JSON/model option after migrating to PETSc COO matrix assembly
- Changed `unknownVec` from `intent(out)` to `intent(inout)` in `PETScController%linearSolve` and `Modeller%linearSolvePETSc` to support KSP warm-starting

### New Features

- Added opt-in PETSc preconditioner reuse (`reusePreconditioner` JSON option) for `PicardBDEIntegrator`, with automatic fresh-PC retry on reused-PC divergence
- Added opt-in distributed Type-II Anderson acceleration (`andersonDepth` JSON option) for `PicardBDEIntegrator`
- Added relative-reduction inexact KSP solves (`rtol = 1e-2`) on intermediate Picard BDE iterations with per-group `KSPConvergedDefault` delegation and exact-tolerance verification before declaring convergence
- Enabled PETSc KSP warm-start initial guesses (`KSPSetInitialGuessNonzero`, bypassed for `KSPPREONLY`) and zero-copy local `VecGetArray`/`VecGetArrayF90` vector writes
- Replaced row-by-row `MatSetValues` with pre-registered PETSc COO assembly (`MatSetValuesCOO`), private contiguous CSR buffers in `MatrixTerm`, and upfront matrix row allocation
- Replaced sparse matrix buffer in `IJIntDerivation` with $O(N_v)$ prefix/suffix sums
- Added static coordinate profile caching, fused indexed power gathers (`mulIndexedPower`), and centralized near-unit power fast paths (`powerWithUnitSnap` / `unitPowerTolerance`) in `GeneralMatrixTerm` and `PolyFunDeriv`
- Reduced hot-loop allocations and copies via in-place `RealArray` copy helpers, copy-free `term_moment` / `copyTerm` updates, on-demand term-moment stencil buffers, reusable MPI halo buffers (skipping single-rank row broadcasts), and rank-0-only JSON DOM mutations during startup
- Added `energyInterpolationGrid` JSON option to CRM `inelasticGridData`
- Added `--version` / `-v` CLI flag and dynamic CLI argument allocation (removing the 128-character truncation limit on `-with_config_path=`)
- Added PETSc 3.17–3.24+ (including prefix installs without `PETSC_ARCH` and PETSc >= 3.23 typed Fortran enums), SUNDIALS 7.4 / MPICH 4.2, and json-fortran 8.2.5+ / 9.x compatibility
- Modernized CMake build/install/export (relocatable `ReMKiT1DConfig.cmake`, `BUILD_TESTING`/`CTest`, dropped unused HDF5 `HL` requirement), consolidated multi-arch Ubuntu 24.04 `Dockerfile`, added `CITATION.cff`, and updated FORD docs and CI workflows

### Bug Fixes

- Fixed startup hangs on cyclic derivations and reported unknown derivation inputs in release builds
- Applied build-type Fortran compiler flags consistently across all CMake module targets (`basic_integrators`, `mpi_support`, `parameters`, `solver_support`)
- Added proper `MPI_Finalize` shutdown in `MPIController` and `ReMKiT1D` executable
- Modernized `CVODEIntegrator` with standard-conforming module-level `bind(C)` callbacks, SUNDIALS error checking, lazy context initialization, and proper resource cleanup on finalization
- Added HDF5 error checking across `HDF5Controller`, fixed `loadRestartFiles` read datatype (`h5kind_to_type`), moved `broadcastLogical(varFound)` outside the variable loop in `loadVarsSerial`, and fixed assertion messages
- Fixed Fortran 2018 procedure conformance in `assertion_utility` and `status_printing`, and fixed `initPETScController` assertion to check `mpiCont%isDefined()`
- Hardened `get_code_cov.sh` and auto-detected compiler-matching `gcov-<major>`
- Fixed bug with modelbound data used as column variable
- Fixed bounds error causing issues with gfortran-11.5.0
- Fixed vacuum permeability constant `mu0` exponent (`1d-17` -> `1d-7`)
- Fixed 1D linear interpolation assertions at grid nodes and upper boundary clamping in `findNearestPoints`
- Fixed MPI row distribution buffer sizing when `xHaloWidth /= 1`
- Fixed multi-model `TermEvaluator` matrix updates and `ModelboundData` update deduplication
- Fixed `momentumMoment = .false.` handling in CRM transitions and cross-section derivation wiring in JSON `variableECSTransition` setup
- Tightened energy-cost and interpolation-grid assertions in CRM transitions and variable Boltzmann stencils, and removed unused `mbData` argument from `initVariableBoltzmannStencil*`
- Fixed parity check in `initKinDiagonalStencilTemplateDirect` (`mod` -> `modulo`) so staggered interpolation is applied for negative odd `harmonicOffset`
- Fixed `PicardBDEIntegrator` substep retries starting from a corrupted `this%buffer` by saving accepted substeps to `outputVars`
- Fixed `Timeloop%loop` dumping stale `this%bufferVars` to restart files on non-output steps by copying current variable values from `modellerObj` first
- Fixed out-of-bounds write and last-cell overwrite in `calcScalingLBCVals` when `coCell == size(res)` by writing only the single-cell cutoff contribution to match `boundaryHarmonic` and skipping the trailing last-cell loop

## v1.3.0, 2025-06-24

- Bugfixes
- BDE integrator refactor
- Improvements to kinetic stencils

### Breaking Changes

- BDE integrator will now ignore old config keys, internal step control and consolidation are done differently

### New Features

- BDE integrator refactor to enable more flexible adaptive timestepping
- Added option to have Jacobian in kinetic spatial difference stencil
- Added option to have off-diagonal harmonics in kinetic diagonal stencil

### Bug Fixes

- Fixed bug where Coulomb log was not calculated for halo cells, leading to issues with interpolation
- Fixed bug where the requested timestep wasn't rescaled, leading to different behaviour between stepping modes


## v1.2.1, 2025-01-15

- Added an option to remove the logLei discontinuity in NRL formulary fit
- Added more output to BDE integrator
- Added more unary transforms
- Added key for controlling BDE integrator consolidation
- Added 0-length timestep at the start of all simulations to fix extractor manipulator bug
- Added option to ignore Jacobian in diffusion stencil

### Breaking Changes

- N/A

### New Features

- New standard textbook option to remoge logLei discontinuity in NRL formularly fit by moving branch cutoff to e^2 * Z^2 eV
- BDE integrator now outputs the current number of substeps and progress through those
- New "step" unary transform. 1 if the node evaluates > 0, 0 otherwise.
- New "filterWithin" unary transform. 0 if the value of the node is not within the first two passed realParams, otherwise no effect.
- New "BDEConsolidationInterval" key to set the number of timesteps for the integrator to attempt consolidation after. Defaults to 50 (old hardcoded value).
- Some generators now explicitly output information about terms as they are generated
- "ignoreJacobian" now valid option for diffusion stencil JSON interface

### Bug Fixes

- Fixed extractor manipulator bug with CRM models by performing a 0 length timestep at the start of all simulations before any output
- Added a call to update all modelbound data before the 0-length timestep to avoid some edge-case model failure
- Fixed bug where unsorted ingoing states in some transitions lead to the wrong required density variables being identified in some generators
- Fixed bug with integrators that allow time evolution incrementing time twice when there is only one integration step
- Fixed bug where composite integrator global timestep's requested size is overwritten if a timestep controller is used, leading to performance issues if output-driven timestepping is used.

## v1.2.0, 2024-09-19

- Added CVODE integrator as an option
- Added new derivation-based explicit term
- Added new unary transformations
- New variable and manipulator features
- New timeloop mode - output-driven timeloop
- New restart option - initial output index
- Support for under- and over-relaxation in BDE integrator
- Updated documentation
- Bug fixes

### Breaking Changes

- Due to the need to now differentiate between term types in JSON input, pre v1.2.0 config files will not work with 1.2.0
- New explicit term interface incompatible with the previous one (relevant only for existing tests)

### New Features

- Basic CVODE integrator added
- Derivation-based explicit term added. This takes a derivation and an optional modelbound variable and evaluates to the product of the derivation result and the variable
- Added slope limiter related unary transformations 
- Variables can now be copied into/from arrays by passing a list of variable names to the container
- Manipulators now called before first time step
- The term evaluator manipulator can now accumulate values into the evaluation variable instead of overwriting it
- The term evaluator can now also explicitly request model and term updates (less fine-grained control than integrators)
- Variables can now be zeroed with a passed list of names
- Added option to explicitly change the maximum number of BDE integrator restarts (still hard-capped to 10)
- Another timeloop mode has been added where the output points are set, and the code makes sure they coincide with integrator steps. If the output point is sufficiently far away, the standard timestep behaviour is recovered. 
- It is now possible to set the initial output index. This is useful when restarting, allowing the user to avoid overwriting previous output files.
- New unary transform for flooring variables
- Timeloops now state which output index is written to
- BDE integrators can now have under- and over-relaxation set through a relaxation weight argument. A value <1 is under-relaxation, and >1 is over-relaxation.

### Bug Fixes

- Fixed bugs with unary contract and expand. Added tests for non-trivial unary operators. 
- Fixed segfault on finalize when no PETSc obj used
- Fixed weird segfault caused by having 0 implicit terms and adding a second general term to a group
- Fixed missing communication call in RK integrator
- Fixed wrong order of arguments in electron energy source term generator

## v1.1.0, 2024-02-02

- Solver and integrator improvements
- Debug mode bug fixes
- Multilinear interpolation support
- Support for some CRM features with non-default electron species ID
- Default support for release build assertions during startup

### New Features

- The BDE integrator internal controller now attempts to reduce the number of substeps back to 1 after every 50 successful integrations
- The BDE integrator now also has a hard maximum of attempted restarts regardless of whether consolidation happens. this avoids crashes due to allocating too much memory for the timestep size buffer
- The BDE integrator now prints the approximate convergence bottleneck variable (feature not completely reliable)
- Command line PETSc support for setting up the KSP solver object has been implemented. The command line ksp_type takes precedent over the integrator options. This now allows for command line customization of the KSP object. Note that tolerances are still set from config options. 
- New derivation type nDLinInterpDerivation - linear interpolation on n-dimensional data
- ModelboundCRMData can now have an associated non-default electron species ID (useful for multiple flux tube models). Note that Janev transitions still have hardcoded values. 
- Added the option to reset the value of the time variable upon loading from restart files
- Assertions are now run in release mode during simulation startup

### Bug Fixes

- Fixed a number of bugs in the code where divide-by-zero FPEs would be raised in debug mode. Some still remain.
- Fixed a bug with gfortran-11.4 which caused bound changes in an MPI buffer
- Some tests were failing when run on an M2 Mac due to FPE differences. This has been fixed. 

## v1.0.0, 2023-06-21

- Initial release

### Breaking Changes

- N/A

### Deprecations

- N/A

### New Features

- N/A

### Bug Fixes

- N/A
