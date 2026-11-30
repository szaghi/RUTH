---
layout: home

hero:
  name: RUTH
  text: Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems
  tagline: Exact and approximate Riemann solvers for HPC, in modern Fortran
  actions:
    - theme: brand
      text: Guide
      link: /guide/
    - theme: alt
      text: API Reference
      link: /api/
    - theme: alt
      text: View on GitHub
      link: https://github.com/szaghi/RUTH

features:
  - title: Two states in, one flux out
    details: Each solver is one kernel on the two states at a cell face. The grid, the reconstruction and the loop over the faces stay the caller's.
  - title: The exact solution as the reference
    details: The exact solution of the Riemann problem is part of the library, and every approximate solver is tested against it.
  - title: CPU and GPU
    details: Kernels are pure and device-callable, with no dynamic dispatch where the faces are swept; the build and the tests run with gfortran, nvfortran and ifx, OpenACC with nvfortran.
---
