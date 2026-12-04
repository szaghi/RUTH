# RUTH in ADAM

How ADAM's FLUME takes its ideal-gas Euler solvers and system layer from RUTH
([szaghi/adam#167](https://github.com/szaghi/adam/issues/167)); the pattern for any code whose kernels are written at a
fixed width.

## Fetch, and keep ADAM's own names out of the scan

ADAM fetches RUTH like its other libraries, tracking `main` (its `fobos` `[dependencies]`), and leaves out of its
source scan every RUTH directory that is not the library:

```ini
[dependencies]
RUTH = https://github.com/szaghi/RUTH

[template-base]
exclude_dirs = RUTH/docs/ RUTH/notes/ RUTH/scripts/ RUTH/src/bench/ RUTH/src/tests/ RUTH/src/third_party/
```

`RUTH/notes/adam-reference/` and `RUTH/src/tests/adam_reference/` hold frozen copies of ADAM's own modules under ADAM's
module names ([ADAM's kernels, frozen](/verification/adam)): scanned, they would shadow ADAM's modules. RUTH computes in
PENF's `R_P`; ADAM defines no `-D_R_P_IS_*` macro, so both compute in double precision (RUTH's `KIND_CHECK` stops the
build if they disagree).

## Import the instances under the caller's names

Each of FLUME's four ideal-gas libraries imports the nine routines at its own width and re-exports them, so no call
site changes (RUTH's dummies have FLUME's names):

```fortran
module adam_flume_euler_de_library          ! width 6: euler-de
use :: ruth, only : compute_eigenvalues=>ruth_euler_eigenvalues_nv6,                     &
                    compute_eigenvectors=>ruth_euler_eigenvectors_nv6,                   &
                    compute_flux=>ruth_euler_flux_nv6,                                   &
                    compute_riemann_hll=>ruth_euler_hll_nv6,                             &
                    compute_riemann_hllc=>ruth_euler_hllc_nv6,                           &
                    compute_riemann_llf=>ruth_euler_llf_nv6,                             &
                    compute_roe_average=>ruth_euler_roe_average_nv6,                     &
                    conservative_to_auxiliary=>ruth_euler_conservative_to_auxiliary_nv6, &
                    primitive_to_conservative=>ruth_euler_primitive_to_conservative_nv6
public :: compute_flux, compute_riemann_hllc  ! ... the existing public list
```

The dummies are explicit-shape at a compile-time width: an instance of another width compiles and reads past its
arrays. ADAM's gate checks that each library names only its own width (`grep -c '_nv6\b'` equals 9 and no other width
appears).

## Prove it bitwise, then time it

The swap changes no arithmetic, so the proof is an A/B of whole runs: ADAM's `src/tests/regression-ab.sh` runs one
case with the executable built before the change and the one after, and compares every history and checkpoint bit for
bit. The committed cases ran only width 5 through the solvers, so `src/tests/regression-ab-riemann.sh` adds the matrix
of every model with every solver through `--set` overlays of one input, and a planted defect proved that the matrix
fails when a solver is wrong. Two regression cases keep HLL and width 10 under ADAM's regression for good, since RUTH is
tracked on `main`. The result is in [the verification page](/verification/adam#in-adam-flume-s-ideal-gas-euler-models-on-ruth).
