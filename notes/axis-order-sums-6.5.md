# Step 6.5, Euler sums independent of the axis order: tried and dropped (2026-12-13)

Plan #1 step 6.5 (szaghi/adam#167 step 3.2, decision D9 A) asked the Euler kernels to sum three terms as the MHD ones
do (`ruth_mhd_sum3`: (smallest + largest) + median), so that a problem rotated from x to y or z runs the same
arithmetic, under RUTH's D6: adopted "unless they cost more than 3 %". It costs more. The owner dropped the step on
2026-12-14 (adam#167 decoupled: 6.5's fate is RUTH#1's, D6 = B).

## What the candidate did

`axis-order-sums-6.5.patch` (applies with `git apply` to 56b1b7d): a private `ruth_euler_sum3` included in the ten
Euler modules that sum three terms (17 sums: the pressure of `conservative_to_auxiliary`, the Roe sound speed, the
eigenvector entries, `primitive_to_conservative`, the fast HLLC, the low-Mach HLLC, Roe's star pressure, the two-shock
and exact solvers), `ruth_test_euler_rotation` (new), and the FLUME comparison tests moved from bitwise to a bound.

- **The property holds.** `ruth_test_euler_rotation`, 10^6 random pairs per width (5, 6, 9, 10), LLF, HLL and HLLC,
  each pair solved along x and, rotated cyclically, along y and z: 0 of 1.8e8 values differ from the rotated flux.
  The base (x, y, z order) differs on 2,556,125 (LLF), 3,171,378 (HLL) and 3,418,795 (HLLC).
- **The cost does not** (`ruth_bench_euler`, ratio to FLUME's frozen x, y, z kernels, the `inst_*` instances; medooza,
  base job 1373506, candidate job 1373503; outputs in `bench-runs/2026-12-13-axis-sums/`):

  | | base 56b1b7d | candidate |
  |---|---|---|
  | A30, `bench-nvf-oac-lto` `iac nofma` | 0.989 – 1.011 | 0.999 – 1.094 (HLLC, nv 9: 1.094) |
  | one core, `bench-gnu` (gfortran 16.2) | 0.998 – 1.015 | 1.079 – 1.321 (every kernel over 1.03) |

  The sorted sum's `min`/`max` chain costs more than the three additions it replaces.
- **The "4 ulp of FLUME" clause cannot hold for any order of the sum.** Where the kinetic energy dwarfs the pressure,
  $(\gamma - 1)(E - \rho|u|^2/2)$ cancels and amplifies a one-ulp change of $|u|^2$ by about $E/p$: the candidate's
  fluxes differ from FLUME's frozen ones by up to 6,144 ulp of the flux's size, 7.0e-13 relative (1.69e7 of 1.092e9
  values); the wave speeds by 8.4e-16, the system layer by 6.5e-16 relative.

## If rotation invariance is wanted later

Summing in the face's frame order (normal, tangent 1, tangent 2) is invariant under the cyclic rotations at no cost:
the rotation maps normal to normal and tangents to tangents. `conservative_to_auxiliary` has no direction (a cell
value), so its pressure would still depend on the x, y, z order unless the frame reaches it. The rotated-pair test of
the patch is the gate any such design must pass, together with the bench above.
