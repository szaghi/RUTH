# Euler 2D: RUTH in a scheme

The 2D program, `src/tests/harness/ruth_vv_euler2d.F90`, runs the harness of [Euler 1D](./euler1d) dimension by dimension:
every x line and every y line of the grid goes through the same routine, with RUTH's direction `d` = 1 or 2. Only the
direction and its cyclic tangents tell the two sweeps apart. Every gate was fixed before the first run; the flux is the
exact solver's (step 2.3). gfortran 16.2, double precision, 2026-11-30.

| Gate | Case | Result |
|---|---|---|
| order at least 4.5 | isentropic vortex (Shu 1998), strength 5, mean flow (1, 1), periodic $[0, 10]^2$, $t = 2$; fifth order, 25², 50², 100² cells | L1 density errors 1.05e-1, 7.80e-3, 3.30e-4: **order 4.56** |
| x and y bitwise equal | Sod's problem along x (100 × 4 cells) and along y (4 × 100), $t = 0.2$, first and fifth order (with the limiter) | **0 values differ** at either order: one solution is the transpose of the other, velocity components swapped |
| positivity | Lax & Liu's configuration 3, the quadrant states of Kurganov & Tadmor (2002), centre (0.5, 0.5), $t = 0.3$, 100 × 100 cells, fifth order with the limiter | every stage admissible; no face fell back |
| symmetric about the diagonal, to 1e-12 | the same run, $q(i, j)$ against $q(j, i)$ with $u$ and $v$ swapped | largest difference **1.1e-14** of the field's size |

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
