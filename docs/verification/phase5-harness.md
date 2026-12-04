# Barotropic Euler and MHD in the harness

Steps 5.1, 5.3 and 5.4 ask that their solvers join the integration harness of step 2.4. Phase 5's systems run in
`src/tests/harness/ruth_vv_harness_sys.F90`, which has the same scheme as the Euler harness: point values,
characteristic WENO5 from SETH (`seth_weno5_js_interp`) on RUTH's eigenvectors, GIDEON's even-derivative correction of
the face flux to fifth order, and SELAH's SSP-RK(3,3). The isothermal gas uses RUTH's barotropic eigenvectors on the
Roe average. MHD uses the eigenvectors of the face average, plus the $(B_n, \psi)$ block under GLM, with Dedner's
damping $\psi\, e^{-\Delta t\, c_h / 0.18}$ after each step. There is no positivity limiter, because SETH's is Euler's.
Each program fixed its gates before its first run.

## `ruth_vv_baro1d`: isothermal LLF, HLL, HLLC ($c_0 = 1$)

**Shear wave.** $\rho = 1$, $u = 0.5$, $v = 0.1 \sin 2\pi x$, periodic, run for one period ($t = 2$). The exact
solution is the initial state. Gates: the order of the L1 error of $v$ between the two finest grids is within 0.1 of 1
at first order and at least 4.5 at fifth order, and conservation holds to $10^{-12}$.

| Solver | First order (N = 200, 400, 800) | Order | Fifth order (N = 20, 40, 80) | Order |
|---|---|---|---|---|
| LLF  | 1.63e-2, 8.76e-3, 4.54e-3 | 0.948 | 4.52e-4, 1.48e-5, 4.58e-7 | 5.012 |
| HLL  | 1.14e-2, 5.98e-3, 3.07e-3 | 0.965 | 3.08e-4, 9.88e-6, 3.06e-7 | 5.013 |
| HLLC | 5.98e-3, 3.07e-3, 1.55e-3 | 0.982 | 1.59e-4, 4.99e-6, 1.54e-7 | 5.015 |

Two changes after the first runs, both recorded in the program. (1) The first run used $u = c_0 = 1$. There
Einfeldt's $S_L$ is exactly 0, so HLL and HLLC both took the upwind branch and gave the same numbers; with a subsonic
$u$ HLLC's error is half of HLL's. (2) At N = 100, 200, 400, LLF measured order 0.897. Its error ratios were still
rising (1.74, then 1.86), and its dissipation speed $|u| + c_0$ is three times the wave speed. The first-order grids
moved one level finer; the gate itself did not change.

**Isothermal shock tube.** $\rho = 1 \mid 0.25$, $u = 0$, transmissive, $t = 0.2$. The L1 density error against a
first-order HLLC reference at N = 6400 falls from N = 100 to 200 to 400, at first and at fifth order (HLLC, fifth
order: 3.1e-3, 1.2e-3, 4.8e-4), and every stage is admissible. **24 of 24 gates pass.**

## `ruth_vv_mhd1d`: LLF, HLL, HLLD, GLM-HLLD

**Circularly polarised Alfvén wave.** $\rho = 1$, $p = 0.1$, $B_x = 1$, $(B_y, B_z) = 0.1(\sin, \cos)\, 2\pi x$,
$(u_y, u_z) = -(B_y, B_z)$, $\gamma = 5/3$, one period. This is an exact nonlinear solution. Every solver passes:
first-order order 0.964–0.965 (N = 100, 200, 400) and fifth-order order 5.009–5.016 (N = 20, 40, 80). The HLLD
errors at fifth order are 2.18e-4, 6.88e-6, 2.14e-7. Conservation holds to $3 \times 10^{-14}$.

**Brio & Wu.** The L1 density error against a first-order HLLD reference at N = 6400 falls with the grid for every
solver, at both orders. HLLD at fifth order gives 8.9e-3, 4.2e-3, 2.1e-3. No stage is inadmissible. **32 of 32 gates
pass.** In 1D with a uniform $B_x$, GLM-HLLD equals HLLD, as it should: the $(B_n, \psi)$ subsystem has no jump to solve.

## `ruth_vv_mhd2d`: the Orszag–Tang vortex

$64^2$ cells, periodic, $\gamma = 5/3$, CFL 0.4, run to $t = 0.5$. GLM uses $c_h$ equal to the largest signal speed of
the initial state.

| Solver, order | Admissible | Conservation drift | $\|\nabla\cdot\mathbf B\|_1$ at $t = 0.5$ |
|---|---|---|---|
| HLLD, 5 | yes | 7.6e-14 | 0.536 |
| GLM-HLLD, 5 | yes | 7.8e-14 | 0.158 |

Both solvers also pass at first order. GLM cleaning lowers the divergence error by a factor of 3.4, which is step
5.4's evidence that the face solve of the $(B_n, \psi)$ subsystem and the damping carry divergence errors away.
**9 of 9 gates pass.**

All figures are from gfortran 16.2, R8P, 2026-12-03.
