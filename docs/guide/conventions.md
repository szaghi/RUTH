# Conventions

A RUTH kernel works on **one face**: it takes the two states the reconstruction left there and returns what the
caller asks for, a flux, the wave speeds or the eigensystem. This page fixes the shape of every such call, before the
first solver exists (plan step 2.1). The layout is FLUME's, so ADAM hands its arrays to RUTH without a copy; the
check is `src/tests/ruth_test_layout.F90`, 13 of 13 indices equal to the frozen `adam_flume_parameters`.

## The state

Two arrays describe a state, both indexed by the constants of `ruth_parameters` (re-exported by `ruth`):

| Index | Conservative `q(nv)` | Index | Auxiliary `qa(nv + 3)` |
|---|---|---|---|
| `RUTH_IQ_R` = 1 | density $\rho$ | `RUTH_IA_R` = 1 | density $\rho$ |
| `RUTH_IQ_RU` = 2 | momentum $\rho u$ | `RUTH_IA_U` = 2 | velocity $u$ |
| `RUTH_IQ_RV` = 3 | momentum $\rho v$ | `RUTH_IA_V` = 3 | velocity $v$ |
| `RUTH_IQ_RW` = 4 | momentum $\rho w$ | `RUTH_IA_W` = 4 | velocity $w$ |
| `RUTH_IQ_RE` = 5 | total energy per unit volume $E$ | `RUTH_IA_P` = 5 | pressure $p$ |
| 6 ... `nv` | advected components $\rho s_k$ | `RUTH_IA_T` = 6 | temperature $T$ |
| | | `RUTH_IA_H` = 7 | total specific enthalpy $H = (E + p)/\rho$ |
| | | `RUTH_IA_A` = 8 | speed of sound $a$ |
| | | `RUTH_IA_S` = 9 ... `nv + 3` | specific advected components $s_k$ |

The **advected components** are carried by the flow and add nothing else to the physics: the entropy of a dual-energy
model, passive scalars. Their eigenvalue is the normal velocity, and in every solver they cross the contact with
their specific value. FLUME's widths are `nv` = 5 (Euler), 6 (dual energy), 9 (four passive scalars) and 10 (both).

**`nv` is a dummy argument** of every kernel (decision D3): one kernel serves every width, for any
`RUTH_NV_EULER <= nv <= RUTH_NV_MAX`. A device routine cannot have automatic arrays, so a kernel that needs a local
state sizes it by `RUTH_NV_MAX` (10, FLUME's widest) and uses its first `nv` entries. If the `nv` dummy turns out to
cost more than 3 % against a fixed-width instance (step 3.6), the fallback is one generated kernel per width.

The temperature takes the gas constant `R`, which only the conversion uses; a flux never reads it.

## Directions, left and right

A face is normal to direction `d` = 1, 2, 3 (x, y, z). Its tangents are taken **cyclically**: `mod(d, 3) + 1` and
`mod(d + 1, 3) + 1`, so (y, z) for x, (z, x) for y, (x, y) for z. The normal velocity is `qa(RUTH_IA_U + d - 1)`, the
normal momentum `q(RUTH_IQ_RU + d - 1)`.

**Left** is the side of smaller coordinate, the state reconstructed from cell $i$ at the face $i + 1/2$; **right** is
the side of cell $i + 1$. A positive flux goes from left to right. Arguments come in the order left, right: `qL`,
`qR`.

## Names and arguments

A kernel's name is `ruth_<system>_<what>`: `ruth_euler_flux`, `ruth_euler_hllc`, `ruth_euler_exact_star`. The system
is the equation set (`euler`, later `euler_baro`, `mhd`); the rest names the quantity or the solver.

Arguments follow one order: **sizes, equation-of-state parameters, direction, inputs, outputs**. For instance

```fortran
call ruth_euler_eigenvectors(nv, gamma, d, qa, el, er)
call ruth_euler_hllc(nv, gamma, d, qL, qR, f)              ! from step 3.2
```

Two suffixes name the variants of a solver (step 3.2):

| Suffix | Variant |
|---|---|
| none | the entry point: computes the wave speeds itself |
| `_speeds` | takes the outer wave speeds `sL`, `sR` as inputs (another estimate, or one the caller already has) |
| `_waves` | also returns the waves it used: the outer speeds and, for HLLC, the contact speed |

Every kernel is `pure`, `!$acc routine seq` and `!$omp declare target`; none has an `optional` argument, an automatic
array or an `error stop` (none is device code). An invalid input gives a NaN result, never a stop.

## What stays the caller's

RUTH computes at one face. The caller owns everything around it:

- the loops over the faces, and their parallelisation;
- the reconstruction of the two states, and the projection of a stencil onto the characteristic fields: RUTH supplies
  the eigenvectors (decision D1), the caller applies them;
- the choice of solver, when it is made outside the loop (a dispatcher inside the loop comes with step 3.3);
- the time integration, the positivity of the update, the boundary conditions.

The equation of state is the caller's in the core kernels of step 3.2 (decision D5): they take each side's pressure
and sound speed, and the ideal-gas entry points compute them.
