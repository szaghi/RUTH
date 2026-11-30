# The exact solver

The exact solver is the reference of every approximate one, so it is verified against what does not depend on it:
the book's table, the closed form of the vacuum cases, and a second solution computed another way.
`src/tests/ruth_test_exact.F90` holds the four checks; `src/tests/ruth_vv_riemann.F90` samples the solutions drawn
below. Double precision, gfortran 16.2, 2026-11-30.

## (a) Toro's five tests

The star pressure, velocity and densities against Toro (2009), Table 4.3, each within half a unit of its last printed
digit (20 of 20 values):

| Test | $p_*$ | $u_*$ | $\rho_{*L}$ | $\rho_{*R}$ |
|---|---|---|---|---|
| 1 (Sod) | 0.30313018 | 0.92745262 | 0.42631943 | 0.26557371 |
| 2 (123 problem) | 0.0018938734 | 0 | 0.021852118 | 0.021852118 |
| 3 (left blast wave) | 460.89379 | 19.597451 | 0.57506230 | 5.9992407 |
| 4 (right blast wave) | 46.095044 | −6.1963282 | 5.9924169 | 0.57511279 |
| 5 (collision) | 1691.6417 | 8.6897550 | 14.282330 | 31.042568 |

**Test 5 is solved from unrounded data.** It collides the shocks of tests 3 and 4, and its data in Table 4.1 are
their star states rounded to six digits. Table 4.3 solves the unrounded states: from the rounded data the star
pressure is 1691.6470 and the velocity 8.689774, outside half a unit of the table's 1691.64 and 8.68975. The test
therefore takes test 5's data from this solver's own solutions of tests 3 and 4.

## (b) Vacuum

Four cases, each sampled at 2,001 points from $s = -12$ to $12$. In every region the closed form holds: the data
states outside the waves; in a fan, the Riemann invariant of the wave, the isentrope of its data state and the
characteristic $u \mp a = s$; zero density, velocity and pressure in the vacuum.

| Case | Data $(\rho, u, p)_L$, $(\rho, u, p)_R$ | Largest error |
|---|---|---|
| vacuum generated, symmetric | (1, −4, 0.4), (1, 4, 0.4) | 5.6e-16 |
| vacuum generated, asymmetric | (1, −6, 1), (0.5, 6, 0.2) | 1.1e-15 |
| vacuum on the right | (1, 0.5, 1), vacuum | 1.1e-15 |
| vacuum on the left | vacuum, (0.5, −0.3, 0.2) | 8.5e-16 |

The gate is 1e-12.

## (c) 1,000 random problems

Densities and pressures log-uniform in [0.1, 10], velocities in [−2, 2], problems that generate vacuum excluded.

- The residual of the pressure function at the computed star pressure is at most 4.5e-16 of the speeds
  $a_L + a_R + |u_R - u_L|$ (the pressure function is a velocity). The gate is 1e-12.
- An independent solution agrees: the iteration on the contact velocity of FORESEER, RUTH's predecessor, rewritten in
  the test. It finds the velocity where the pressures of the two wave curves meet, each from its own curve (the shock
  relation inverted in closed form), by bisection. The two agree to 3.1e-13 in $p_*$ and 4e-16 in $u_*$ (relative to
  the speeds). The gate is 1e-10.

The random problems are drawn anew on every run, so the largest errors vary from run to run, within the gates.

## (d) The iteration cap

No problem of (a) or (c) needed more than 6 Newton steps; the cap is 50.

## In single precision

The same program runs in R4P against the R4P twins of the gates (`src/tests/ruth_test_parameters.F90`): vacuum errors
up to 8.3e-7, residual 2.7e-7, cross-check 1.9e-6, at most 5 Newton steps. Table 4.3 is matched to half a unit plus
16 units of roundoff of the value.

## The five solutions

Density, velocity, pressure and specific internal energy at Toro's output times, $x_0 = 0.5$. Drawn by
`docs/scripts/make_doc_figures.py` from `ruth_vv_riemann` (the rounded data of Table 4.1).

```bash
exe/ruth_vv_riemann /tmp/vv
PYTHONNOUSERSITE=1 python3 docs/scripts/make_doc_figures.py --data /tmp/vv
```

<img class="light-only" src="/verification/exact-test1-light.png" alt="Exact solution of Toro's test 1"><img class="dark-only" src="/verification/exact-test1-dark.png" alt="Exact solution of Toro's test 1">

<img class="light-only" src="/verification/exact-test2-light.png" alt="Exact solution of Toro's test 2"><img class="dark-only" src="/verification/exact-test2-dark.png" alt="Exact solution of Toro's test 2">

<img class="light-only" src="/verification/exact-test3-light.png" alt="Exact solution of Toro's test 3"><img class="dark-only" src="/verification/exact-test3-dark.png" alt="Exact solution of Toro's test 3">

<img class="light-only" src="/verification/exact-test4-light.png" alt="Exact solution of Toro's test 4"><img class="dark-only" src="/verification/exact-test4-dark.png" alt="Exact solution of Toro's test 4">

<img class="light-only" src="/verification/exact-test5-light.png" alt="Exact solution of Toro's test 5"><img class="dark-only" src="/verification/exact-test5-dark.png" alt="Exact solution of Toro's test 5">
