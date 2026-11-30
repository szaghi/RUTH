# RUTH

**R**iemann solvers and **U**pwind fluxes for **T**wo-state **H**yperbolic problems: exact and approximate Riemann
solvers for HPC, in modern Fortran.

[![CI](https://github.com/szaghi/RUTH/actions/workflows/ci.yml/badge.svg)](https://github.com/szaghi/RUTH/actions/workflows/ci.yml)
[![Matrix](https://github.com/szaghi/RUTH/actions/workflows/matrix.yml/badge.svg)](https://github.com/szaghi/RUTH/actions/workflows/matrix.yml)

RUTH is the library of the Riemann problem for the solvers of [ADAM](https://github.com/szaghi/adam): from the two
states at a cell face to the numerical flux between them, with the exact solution as the reference every approximate
solver is tested against. It follows the conventions of [SETH](https://github.com/szaghi/SETH),
[SELAH](https://github.com/szaghi/SELAH) and [GIDEON](https://github.com/szaghi/GIDEON): one `pure`, device-callable
kernel per solver, no dynamic dispatch where the faces are swept, one source for the CPU and the GPU. It is the
successor of [FORESEER](https://github.com/szaghi/FORESEER).

**Status.** The exact Riemann solver and the Euler system layer are in the library; the approximate solvers (LLF,
HLL, HLLC, FLUME's bit for bit) come next. The plan is [issue #1](https://github.com/szaghi/RUTH/issues/1).

```bash
fobis fetch && fobis build --mode tests-gnu && bash scripts/run_tests.sh
```

Documentation: https://szaghi.github.io/RUTH. License: your choice of GPL-3.0-or-later, BSD-2-Clause,
BSD-3-Clause or MIT.
