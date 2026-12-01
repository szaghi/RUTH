---
layout: home

hero:
  name: RUTH
  text: Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems
  tagline: Exact and approximate Riemann solvers for HPC, in modern Fortran
  image:
    light: /logo.svg
    dark: /logo-dark.svg
    alt: "RUTH: two paddies, the ridge between them, water crossing it in madder"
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
    details: Toro's exact Riemann solver, vacuum included, is part of the library, and every approximate solver is tested against it.
  - title: FLUME's solvers, bit for bit
    details: LLF, HLL and HLLC and the Euler system layer are ADAM's arithmetic operation for operation, 0 of 1,092,000,000 values different from ADAM's frozen kernels.
  - title: CPU and GPU, at ADAM's speed
    details: Kernels are pure and device-callable, compiled once per width ADAM uses; on an A30 they run at most at 1.012 of the time of ADAM's own (the one cell above 3 % is LLF at width 6 under nvfortran on a CPU). gfortran, nvfortran, ifx and OpenACC.
  - title: Verified in a scheme
    details: Each solver drives 1-D and 2-D Euler with SETH's WENO5 and SELAH's SSP-RK3, the host and the GPU agree bitwise with FMA contraction off, and every planted defect of the mutation runs is caught.
  - title: Multi-licensed
    details: Choose GPL-3.0-or-later, BSD-2-Clause, BSD-3-Clause or MIT.
---
