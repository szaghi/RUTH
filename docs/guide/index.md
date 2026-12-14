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
| D6 | Sums independent of the axis order | Adopted after v0.1.0, as MHD has them, unless they cost more than 3 %. Tried at step 6.5 (2026-12-13): rotation-exact, but 1.08–1.32 of FLUME's kernels on a core and up to 1.09 on an A30, so not adopted ([the record](https://github.com/szaghi/RUTH/blob/main/notes/axis-order-sums-6.5.md)). |
| D7 | The mark | *Aze*, two paddies and the ridge between them, water crossing it in madder (*akane*). |

What ADAM holds today, and what is wrong with it, is in the
[audit of its Riemann code](https://github.com/szaghi/RUTH/blob/main/notes/adam-riemann-audit.md); the papers it cites
are listed in [Sources](./sources).

## What RUTH is not

RUTH is deliberately scoped to the face, and to one source per operator in the family:

- **No reconstruction.** It takes the two states at a face; finding them from the cells around it is
  [SETH](https://github.com/szaghi/SETH)'s, and RUTH's integration harness takes SETH's WENO5 and
  [GIDEON](https://github.com/szaghi/GIDEON)'s face derivatives rather than writing its own.
- **No time integration.** The harness steps with [SELAH](https://github.com/szaghi/SELAH)'s SSP-RK3.
- **No characteristic projection.** RUTH gives the eigenvalues and the left and right eigenvectors of the face
  (decision D1 of the [plan](https://github.com/szaghi/RUTH/issues/1)); projecting a stencil onto them is the caller's.
- **No grid, no loop over the faces.** One kernel, one face: the caller sweeps.
- **Not a solver.** The 1-D and 2-D Euler codes of the [verification](../verification/euler1d) are harnesses that
  exercise the fluxes in a scheme, not a product.

`scripts/check_separation.py`, the same file in RUTH, SETH, SELAH and GIDEON, holds the line: it finds a Runge-Kutta
step or a stencil written in RUTH's tests, and a Riemann solver written in the siblings', and the CI of each runs it
(`scripts/ci/matrix.sh`). A finding that is not a second copy of an operator (the conservative difference of the face
fluxes, the characteristic projection) is waived by name, with the reason, in the script.

## Status

Phase 1 of the [plan](https://github.com/szaghi/RUTH/issues/1) is done: ADAM's Riemann code is audited, FLUME's
kernels are frozen in the repository as the reference of the port, and their cost per face is measured on an RTX 4070
and on one core of a medooza node (see [Performance](../reference/performance)). Phase 2 laid the ground every solver
stands on: the [conventions](./conventions), the [Euler system layer](../reference/euler) (bitwise FLUME's) and the
[exact Riemann solver](../reference/exact), the reference of the suite. Phase 3, released as v0.1.0, brought FLUME's
three approximate solvers, [LLF, HLL and HLLC](../reference/hll), bitwise FLUME's on every compiler and on the GPU,
compiled once per width FLUME uses and within 3 % of ADAM's own but for one accepted cell, LLF at width 6 under
nvfortran on a CPU (see [Performance](../reference/performance)), the
[wave speeds](../reference/speeds) and a [run-time dispatcher](../cookbook/run-time-solver). Phase 4 puts them into
ADAM: [szaghi/adam#167](https://github.com/szaghi/adam/issues/167).
