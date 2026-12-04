# Euler 1D: RUTH in a scheme

A Riemann solver is used inside a scheme, so it is verified inside one (plan step 2.4). The harness solves the Euler
equations with operators taken from the rest of the family, and its only own code is the glue:

| Part | From |
|---|---|
| reconstruction: WENO5 interpolation of the characteristic variables to each face | SETH (`seth_weno5_js_interp`) |
| the even derivatives of the flux at the face, for the fifth-order correction | GIDEON (`gideon_fd_face_d2_c4`, `gideon_fd_face_d4_c2`) |
| positivity: each face flux blended with the first-order one (Hu, Adams & Shu 2013) | SETH (`seth_positivity_euler`) |
| time integration: SSP-RK(3,3), two-register Shu-Osher form | SELAH (`stepper`) |
| the eigenvectors of the face, and **the face flux** | RUTH |

SETH, SELAH, GIDEON and FUNDAL are **test-only** dependencies: the library modes build `ruth.F90`'s tree, which uses
none of them. The harness programs are left out of the single-precision modes (a fifth order is not measurable within
single precision on these grids) and of the OpenACC modes (their fields are host memory).

The scheme is the alternative formulation of the WENO finite differences (Shu & Osher 1988; Jiang, Shu & Zhang 2013):
point values at the cell centres, the face flux of the two interpolated states, corrected to fifth order,

$$
\hat F_{i+1/2} = F(q^-_{i+1/2}, q^+_{i+1/2}) - \frac{h^2}{24}\,f_{xx} + \frac{7h^4}{5760}\,f_{xxxx}.
$$

Finite differences, not finite volumes: a dimension-by-dimension finite-volume scheme is second order in 2D, this one
is fifth (see [Euler 2D](./euler2d)). First order is the face flux of the two cell states. The code is
`src/tests/harness/ruth_vv_harness.F90`; the program is `src/tests/harness/ruth_vv_euler1d.F90`.

## Gates and results

Every gate was fixed before the first run, and runs for each flux: the exact solver's Godunov flux (step 2.3), LLF,
HLL and HLLC (step 3.2): **96 of 96 gates**. The tables give the exact flux's numbers; the others' follow them. gfortran
16.2, double precision, 2026-11-30.

**Smooth density wave**, $\rho = 1 + 0.2\sin 2\pi x$, $u = p = 1$, periodic, one period:

| Scheme | Grids | L1 density errors | Order (gate) | Conservation drift (gate) |
|---|---|---|---|---|
| first order, CFL 0.5 | 100, 200, 400 | 2.28e-2, 1.20e-2, 6.13e-3 | 0.965 (1 ± 0.1) | 1.1e-13 (1e-12) |
| fifth order, CFL 0.5 (h/h₂₀)^(2/3) | 20, 40, 80 | 3.23e-4, 1.02e-5, 3.17e-7 | 5.004 (≥ 4.5) | 5.5e-14 (1e-12) |

The CFL number of the fifth-order runs falls as $h^{2/3}$, so the time error of RK3 falls as $h^5$ with the space error.
The other fluxes: first order 0.925 (LLF), 0.958 (HLL), 0.965 (HLLC, equal to the exact flux on this pure contact
wave); fifth order 4.999, 5.004, 5.004; conservation drift at most 1.1e-13.

**Toro's five tests** (Table 4.1, $x_0 = 0.5$, transmissive boundaries, the book's output times, CFL 0.5): the L1
density error against the exact solution falls from 100 to 200 to 400 cells at both orders (fifth with the limiter),
and no stage of any run has a cell with $\rho \le 0$ or $p \le 0$:

| Test | First order: 100, 200, 400 | Fifth order: 100, 200, 400 | Fifth-order faces fallen back |
|---|---|---|---|
| 1 Sod | 2.18e-2, 1.39e-2, 8.92e-3 | 5.11e-3, 2.66e-3, 1.46e-3 | 0 |
| 2 123 problem | 4.40e-2, 3.05e-2, 2.08e-2 | 1.11e-2, 6.49e-3, 3.54e-3 | 45 |
| 3 left blast wave | 2.60e-1, 2.03e-1, 1.38e-1 | 1.21e-1, 7.33e-2, 3.39e-2 | 1,389 |
| 4 right blast wave | 2.48e-1, 1.93e-1, 1.34e-1 | 1.14e-1, 6.90e-2, 3.46e-2 | 1,220 |
| 5 shock collision | 1.12, 7.05e-1, 4.68e-1 | 3.89e-1, 2.32e-1, 1.35e-1 | 586 |

A fifth-order face state with $\rho \le 0$ or $p \le 0$ falls back to the two cell states; the count is over all
stages of the three runs. The positivity limiter then keeps every update admissible. LLF, HLL and HLLC pass the same
gates on all five tests: every error falls with the resolution, every stage is admissible. At first order and 400
cells, on tests 1, 3, 4 and 5 LLF's errors are the largest and HLLC's the smallest of the three (test 1: 1.30e-2,
9.51e-3, 9.10e-3, the exact flux 8.92e-3); on test 2, two rarefactions and no contact, the order reverses (1.91e-2,
1.99e-2, 2.00e-2).

```bash
fobis fetch && fobis build --mode tests-gnu && exe/ruth_vv_euler1d
exe/ruth_vv_euler1d /tmp/vv && PYTHONNOUSERSITE=1 python3 docs/scripts/make_doc_figures.py --data /tmp/vv
```

## The density at 200 cells

<img class="light-only" src="/verification/euler1d-test1-light.png" alt="Toro's test 1 in the harness"><img class="dark-only" src="/verification/euler1d-test1-dark.png" alt="Toro's test 1 in the harness">

<img class="light-only" src="/verification/euler1d-test2-light.png" alt="Toro's test 2 in the harness"><img class="dark-only" src="/verification/euler1d-test2-dark.png" alt="Toro's test 2 in the harness">

<img class="light-only" src="/verification/euler1d-test3-light.png" alt="Toro's test 3 in the harness"><img class="dark-only" src="/verification/euler1d-test3-dark.png" alt="Toro's test 3 in the harness">

<img class="light-only" src="/verification/euler1d-test4-light.png" alt="Toro's test 4 in the harness"><img class="dark-only" src="/verification/euler1d-test4-dark.png" alt="Toro's test 4 in the harness">

<img class="light-only" src="/verification/euler1d-test5-light.png" alt="Toro's test 5 in the harness"><img class="dark-only" src="/verification/euler1d-test5-dark.png" alt="Toro's test 5 in the harness">

## Phase 6 fluxes

The phase-6 kernels joined the harness (harness ids, as they have no dispatcher id): HLLEM, the two-shock solver, Roe
with Harten and Hyman's fix, Thornber's and Chen's low-Mach HLLC and the tuned HLLC. The same gates, unchanged:
**240 of 240 gates** with the ten fluxes (gfortran 16.2, 2026-12-04).

* The smooth wave is a pure contact, which each of them resolves exactly: their errors equal the exact flux's (first
  order 0.965, fifth 5.004, drift at most 1.1e-13).
* Toro's five tests, fifth order with the limiter, L1 density error at N = 400: within 2 % of HLLC's on every test
  (test 1: two-shock 2.65e-3, the low-Mach variants 2.58–2.60e-3, HLLEM, Roe and the tuned HLLC 2.77–2.86e-3; test 5:
  2.28–2.31e-1). Every stage admissible for every flux, Roe's and HLLEM's included on the near-vacuum test 2.
