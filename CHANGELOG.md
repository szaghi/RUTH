# Changelog

All notable changes to this project are documented here.
Versions follow [Semantic Versioning](https://semver.org/).
Format follows [Keep a Changelog](https://keepachangelog.com/).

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



