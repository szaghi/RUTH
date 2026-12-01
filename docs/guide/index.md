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

## Design

The decisions that shape every kernel, taken on 2026-11-30 and recorded with their reasons in
[issue #1](https://github.com/szaghi/RUTH/issues/1), §3:

| | Question | Decision |
|---|---|---|
| D1 | What RUTH owns | The system layer too: physical flux, conversions, eigenvalues and eigenvectors, Roe average, wave speeds. Projecting a stencil onto the eigenvectors stays the caller's. |
| D2 | The arithmetic of the first release | FLUME's, operation for operation: the regression gate against the [frozen kernels](../verification/adam) is bitwise, so any difference at integration is a plumbing bug. Faster arithmetic comes later, measured per backend. |
| D3 | Advected components (5, 6, 9 or 10 variables) | One kernel with an `nv` dummy, its locals sized by a named cap; if it costs more than 3 % against a fixed-width instance, per-width kernels generated from one body. |
| D4 | Run-time selection | A `pure`, device-callable dispatcher per system (Euler, barotropic Euler, MHD), never one across systems, next to the named kernels. |
| D5 | The equation of state | Three layers: core kernels on each side's state, pressure, sound speed and outer speeds, with no equation of state inside; speed kernels per equation of state; ideal-gas entry points that call the core. No procedure dummies: they are not device code. |
| D6 | Sums independent of the axis order | Adopted after v0.1.0, as MHD has them, unless they cost more than 3 %. |
| D7 | The mark | *Aze*, two paddies and the ridge between them, water crossing it in madder (*akane*). |

What ADAM holds today, and what is wrong with it, is in the
[audit of its Riemann code](https://github.com/szaghi/RUTH/blob/main/notes/adam-riemann-audit.md); the papers it cites
are listed in [Sources](./sources).

## Status

Phase 1 of the [plan](https://github.com/szaghi/RUTH/issues/1) is done: ADAM's Riemann code is audited, FLUME's
kernels are frozen in the repository as the reference of the port, and their cost per face is measured on an RTX 4070
and on one core of a medooza node (see [Performance](../reference/performance)). Phase 2 laid the ground every solver
stands on: the [conventions](./conventions), the [Euler system layer](../reference/euler) (bitwise FLUME's) and the
[exact Riemann solver](../reference/exact), the reference of the suite. Phase 3, released as v0.1.0, brought FLUME's
three approximate solvers, [LLF, HLL and HLLC](../reference/hll), bitwise FLUME's on every compiler and on the GPU,
compiled once per width FLUME uses and no slower than ADAM's own (see [Performance](../reference/performance)), the
[wave speeds](../reference/speeds) and a [run-time dispatcher](../cookbook/run-time-solver). Phase 4 puts them into
ADAM: [szaghi/adam#167](https://github.com/szaghi/adam/issues/167).
