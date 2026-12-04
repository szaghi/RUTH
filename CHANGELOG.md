# Changelog

All notable changes to this project are documented here.
Versions follow [Semantic Versioning](https://semver.org/).
Format follows [Keep a Changelog](https://keepachangelog.com/).

## [0.2.0] — 2026-12-04
### Added
- **euler**: The system layer at FLUME's widths, public per-width instances

- **baro**: LLF, HLL, HLLC for a barotropic gas, the equation of state the caller's

- **mhd**: Flux, frame and eigensystem of ideal MHD, bitwise FLUME's

- **mhd**: LLF, HLL and HLLD, bitwise FLUME's

- **glm**: GLM and EGLM face solves and the Wu positivity backbone

- **mhd**: Isothermal and barotropic LLF, HLL, HLLD, bitwise FLUME's

- **euler**: HLLEM and the two-shock solver

- **euler**: Roe with entropy fixes and a fallback flag

- **euler**: Low-Mach HLLC corrections


### Changed
- **euler**: The eigensystem and the primitive conversion in the shared system body


### Documentation
- The Sumi family identity, Aze · Akane, and the README in the family's form

- **hlld**: Cite the wiki's isothermal HLLD, and where the port departs from Mignone (2007)

- **device**: The phase-6 device test on an A30

- **adam**: FLUME's ideal-gas Euler models on RUTH, the in-solver record (#1 4.2)


### Fixed
- The ifx line-length warnings of 3.8, and claims the evidence does not carry

- **tests**: Bitwise comparisons in single precision compare the values' own bytes

- **tests**: The mirror check compares by value, a zero equal to a zero of the other sign

- **tests**: The mirror count without a real comparison

- **ci**: Waive the phase-5 harness lines the separation check flags

- **euler**: HLLEM and Roe without a device-heap copy of the eigenvectors

- **tests**: No division by a vanishing flux in the phase-6 checks

- **tests**: Drop an unused parameter of ruth_test_lowmach

- **ci**: No expected-failure program in fpm.toml


### Performance
- **euler**: HLLC with one reciprocal per density, measured per backend


## [0.1.0] — 2026-12-01
### Added
- Scaffold RUTH, the Riemann solvers library for HPC

- **conventions**: The state layout and the kernel naming, FLUME's indices

- **euler**: Flux, conversions and eigensystem, bitwise FLUME's

- **exact**: The exact Euler Riemann solver with vacuum, the reference of the suite

- **speeds**: Einfeldt, Davis and Batten wave speeds as kernels

- **euler**: LLF, HLL and HLLC, bitwise FLUME's, with speeds-in and waves-out twins

- **dispatch**: The Euler solver chosen by id inside a device kernel


### Documentation
- **claude**: Add agent guidance for building, testing and the plan

- **audit**: Every Riemann routine of ADAM, its callers and its defects

- **guide**: The design decisions of the plan, and where phase 1 stands

- The status after phase 2, and a quick start with a solver in it

- **performance**: D3 closed on per-width instances, the nvfortran CPU cell accepted


### Fixed
- **tests**: Check the exactly-zero entries of L R, without real equality

- **tests**: Fpm test builds again, the FLUME wrappers in a directory of their own

- **tests**: Drop an unused counter from the exact solver's flux checks


### Performance
- **bench**: Ns per face of ADAM's Euler Riemann kernels, the GPU baseline

- **bench**: The core baseline on one core of a medooza node

- **euler**: Price the nv dummy and the dispatcher against FLUME

- **euler**: Core kernels read the auxiliary state, as FLUME does

- **euler**: Per-width instances of LLF, HLL and HLLC from one body



