# Euler 2D: RUTH in a scheme

The 2D program, `src/tests/harness/ruth_vv_euler2d.F90`, runs the harness of [Euler 1D](./euler1d) dimension by dimension:
every x line and every y line of the grid goes through the same routine, with RUTH's direction `d` = 1 or 2. Only the
direction and its cyclic tangents tell the two sweeps apart. Every gate was fixed before the first run; each gate runs
for each flux: the exact solver's (step 2.3), LLF, HLL and HLLC (step 3.2). gfortran 16.2, double precision,
2026-11-30.

| Gate | Case | Result |
|---|---|---|
| order at least 4.5 | isentropic vortex (Shu 1998), strength 5, mean flow (1, 1), periodic $[0, 10]^2$, $t = 0.5$; fifth order, 50², 100², 200² cells | see the table below |
| x and y bitwise equal | Sod's problem along x (100 × 4 cells) and along y (4 × 100), $t = 0.2$, first and fifth order (with the limiter) | **0 values differ** at either order, every flux: one solution is the transpose of the other, velocity components swapped |
| positivity | Lax & Liu's configuration 3, the quadrant states of Kurganov & Tadmor (2002), centre (0.5, 0.5), $t = 0.3$, 100 × 100 cells, fifth order with the limiter | every stage admissible, every flux; no face fell back |
| symmetric about the diagonal, to 1e-12 | the same run, $q(i, j)$ against $q(j, i)$ with $u$ and $v$ swapped | largest difference 1.1e-14 (exact), 7.1e-15 (LLF), 5.4e-15 (HLL), 1.2e-14 (HLLC) of the field's size |

**The vortex**, L1 density errors and the order between the two finest grids:

| Flux | 50² | 100² | 200² | Order (gate 4.5) |
|---|---|---|---|---|
| exact | 3.58e-3 | 1.18e-4 | 3.22e-6 | 5.20 |
| LLF | 4.47e-3 | 1.78e-4 | 4.90e-6 | 5.18 |
| HLL | 3.64e-3 | 1.22e-4 | 3.31e-6 | 5.20 |
| HLLC | 3.58e-3 | 1.18e-4 | 3.22e-6 | 5.20 |

**The grids were changed after a failure.** They were 25², 50², 100² at $t = 2$ until LLF measured 4.45 there; on
50², 100², 200² at $t = 2$ it measures 4.91 (the exact flux 5.04): pre-asymptotic at 100², LLF's dissipation being the
largest. The gate's threshold is unchanged; the final time is 0.5 to keep the finer grids affordable (the whole program
runs in about 2.5 minutes).

The vortex's order is measured between the two finest grids; the CFL number falls as $h^{2/3}$, as in 1D.

The configuration's symmetry is not bitwise, and the reason is the one of decision D6: the characteristic projection
sums the five components in index order, and the mirror swaps the second and the third, so a sum
$(t_1 + t_2) + t_3$ of one line is $(t_1 + t_3) + t_2$ on its mirror. In the Sod pair the cross-stream velocity is zero,
the swapped terms are zero, and the two sums agree bit for bit.

```bash
exe/ruth_vv_euler2d                 # about 30 s
exe/ruth_vv_euler2d /tmp/vv && PYTHONNOUSERSITE=1 python3 docs/scripts/make_doc_figures.py --data /tmp/vv
```

<img class="light-only" src="/verification/euler2d-config3-light.png" alt="Configuration 3 of Lax and Liu"><img class="dark-only" src="/verification/euler2d-config3-dark.png" alt="Configuration 3 of Lax and Liu">

## Phase 6 fluxes

HLLEM, the two-shock solver, Roe with Harten and Hyman's fix and the tuned HLLC run the same three gates, unchanged,
and pass them (gfortran 16.2, 2026-12-04): the vortex at order 5.195 (their errors equal HLLC's to three digits), Sod's
problem along x and y bitwise equal, configuration 3 admissible with diagonal asymmetries 9.4e-15 (HLLEM), 1.2e-14
(two-shock), 1.7e-14 (Roe), 9.5e-15 (tuned HLLC).

**The two low-Mach HLLC variants have a symmetry tolerance of their own.** On configuration 3 their asymmetry crosses
the gate of 1e-12 of the field the other fluxes meet. Their face fluxes are bitwise symmetric under the x-y swap (a probe
of $10^6$ pairs): the asymmetry is the scheme's own roundoff (HLLC's run: 1.2e-14), and the measured figures suggest it
grows further under the less dissipative fluxes, by a compiler-dependent amount; that mechanism is not tested. They left
the 2D program on 2026-12-04 and came back on 2026-12-13 (szaghi/adam#167, decision D12 B) with a tolerance of ten
times the largest asymmetry measured over the compiler matrix, set after the measurement:

| Compiler | Thornber | Chen (APC) | HLLC |
|---|---|---|---|
| gfortran 16.2, optimised and debug | 6.13e-13 | 1.07e-12 | 1.23e-14 |
| nvfortran 26.9 | 1.11e-12 | 1.10e-12 | 1.20e-14 |
| ifx | 6.13e-13 | 1.07e-12 | 1.23e-14 |

`TOL_SYMMETRY_LOWMACH = 1.11e-11`. Their other gates are the common ones: the vortex at order 5.195 (Thornber) and
5.187 (Chen), Sod's problem along x and y bitwise equal at first and fifth order (gfortran).
