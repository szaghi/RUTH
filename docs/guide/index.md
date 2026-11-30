# About

RUTH (**R**iemann solvers and **U**pwind fluxes for **T**wo-state **H**yperbolic problems) is the library of the
Riemann problem: from the two states at a cell face to the numerical flux between them, for the compressible Euler
equations first and ideal magnetohydrodynamics after them, with the exact solution as the reference every approximate
solver is tested against.

It is to be the single source of truth for the Riemann solvers of ADAM, which today live in its FLUME application, and
it follows the conventions of SETH, SELAH and GIDEON: one `pure`, device-callable kernel per solver, no dynamic
dispatch where the faces are swept, one source for the CPU and the GPU. RUTH is the successor of FORESEER, whose
solvers work on polymorphic states and cannot run on a device.

The name comes from the Book of Ruth. Ruth "gleaned in the field after the reapers" (Ruth 2:3), at the edges the law
leaves unreaped (Leviticus 19:9): the kernels work after the reconstruction, at the faces of the cells, on the two
states it leaves there. And "where you go I will go" (Ruth 1:16) is upwinding: the flux follows the wave.

## Status

The repository is seeded: the build, the tests and the CI are in place, and no solver is in the library yet. The
plan, from the audit of ADAM's solvers to the first release, is
[issue #1](https://github.com/szaghi/RUTH/issues/1).
