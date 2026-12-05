# Maxwell's equations

`ruth_maxwell` holds the system layer and the two solvers of Maxwell's equations, and `ruth_maxwell_dispatch` their
run-time dispatcher. They replace the Riemann solvers of ADAM's PRISM (`adam_prism_riemann_library`), which ADAM never
called (see [ADAM's solvers](#adam-s-solvers-and-why-they-are-not-the-reference)). Maxwell's equations are a system of
their own, with their own dispatcher (decision D4): no Euler or MHD solver serves them, and none of theirs serves
Euler or MHD.

## The state and the medium

The state is **PRISM's**, so that ADAM passes its arrays without a copy: the electric displacement $\mathbf D$ and
the magnetic induction $\mathbf B$, not $\mathbf E$ and $\mathbf H$.

| Index | `RUTH_IM_DX` | `RUTH_IM_DY` | `RUTH_IM_DZ` | `RUTH_IM_BX` | `RUTH_IM_BY` | `RUTH_IM_BZ` |
|---|---|---|---|---|---|---|
| Variable | $D_x$ | $D_y$ | $D_z$ | $B_x$ | $B_y$ | $B_z$ |

The width is `RUTH_NV_MAXWELL` = 6. The indices are named `RUTH_IM_*` because `RUTH_IQ_B*` are MHD's. PRISM's
layout is that of `adam_prism_physics_object` (ADAM e47afa81, `VAR_DX` … `VAR_BZ` = 1 … 6). Its currents
$\mathbf J$ and its divergence-cleaning scalars are sources and extra fields that the caller handles: RUTH's system
is the six fields alone.

The medium is linear, isotropic and uniform across the face: $\mathbf E = \mathbf D/\varepsilon$,
$\mathbf H = \mathbf B/\mu$. The permittivity `eps` and the permeability `mu` are arguments of every kernel, so no
constant of ADAM is inside RUTH. PRISM's dimensional model passes its `EPS0` and `MU0`; its adimensional model passes
`eps = mu = 1`, and RUTH's flux is then PRISM's `_adim` flux. The speed of light of the medium is

$$
c = \frac{1}{\sqrt{\varepsilon\mu}},
$$

computed by `ruth_maxwell_light_speed(eps, mu)` as `sqrt(1 / (eps * mu))`, the operations of ADAM's LLF.

## The equations

Without sources,

$$
\partial_t \mathbf D - \nabla\times\mathbf H = 0, \qquad \partial_t \mathbf B + \nabla\times\mathbf E = 0 .
$$

In direction $\mathbf n = \mathbf e_d$, with the tangents taken cyclically, $\mathbf t_1 = \mathbf e_{(d \bmod 3)+1}$
and $\mathbf t_2 = \mathbf e_{((d+1) \bmod 3)+1}$ (a right-handed frame for every $d$, RUTH's convention), the
physical flux is

| Component | $D_n$ | $D_{t_1}$ | $D_{t_2}$ | $B_n$ | $B_{t_1}$ | $B_{t_2}$ |
|---|---|---|---|---|---|---|
| Flux | $0$ | $H_{t_2}$ | $-H_{t_1}$ | $0$ | $-E_{t_2}$ | $E_{t_1}$ |

The flux is linear in $\mathbf q$, $\mathbf f = A_d \mathbf q$. Its eigenvalues are the same in every direction,

$$
\lambda = (-c,\ -c,\ 0,\ 0,\ +c,\ +c),
$$

the two transverse polarisations travelling at $\mp c$ and the normal components standing still. With the impedance
$Z = \sqrt{\mu/\varepsilon}$, the right eigenvectors are

| Wave | $r_1$ ($-c$) | $r_2$ ($-c$) | $r_3$ (0) | $r_4$ (0) | $r_5$ ($+c$) | $r_6$ ($+c$) |
|---|---|---|---|---|---|---|
| Components | $D_{t_1} = 1,\ B_{t_2} = -Z$ | $D_{t_2} = 1,\ B_{t_1} = Z$ | $D_n = 1$ | $B_n = 1$ | $D_{t_1} = 1,\ B_{t_2} = Z$ | $D_{t_2} = 1,\ B_{t_1} = -Z$ |

and the left ones $l_{1,5} = \tfrac12(\mathbf e_{D_{t_1}} \mp \mathbf e_{B_{t_2}}/Z)$,
$l_{2,6} = \tfrac12(\mathbf e_{D_{t_2}} \pm \mathbf e_{B_{t_1}}/Z)$, $l_3 = \mathbf e_{D_n}$, $l_4 = \mathbf e_{B_n}$,
so that $LR = I$. These are RUTH's; they are not compared with PRISM's tables `ER` and `EL`.

## Routines

| Routine | Computes |
|---|---|
| `ruth_maxwell_light_speed(eps, mu)` | $c = \sqrt{1/(\varepsilon\mu)}$ |
| `ruth_maxwell_flux(eps, mu, d, q, f)` | the physical flux in direction `d`, the normal components $+0$ |
| `ruth_maxwell_eigenvalues(eps, mu, lambda)` | $(-c, -c, 0, 0, c, c)$ |
| `ruth_maxwell_eigenvectors(eps, mu, d, el, er)` | left (rows) and right (columns) eigenvectors, in the order of the eigenvalues |
| `ruth_maxwell_llf(eps, mu, c, d, qL, qR, f)` | LLF (Rusanov) with the caller's speed `c` |
| `ruth_maxwell_hll(eps, mu, c, d, qL, qR, f)` | HLL with the outer speeds $-c$ and $+c$ |
| `ruth_maxwell_hll_speeds(eps, mu, d, qL, qR, sL, sR, f)` | HLL with the caller's outer speeds |
| `ruth_maxwell_riemann(id, eps, mu, c, d, qL, qR, f)` | the solver `RUTH_MAXWELL_SOLVER_LLF` or `_HLL`; a NaN flux for an unknown id |

Every routine is `pure`, device-callable (`!$acc routine seq`, `!$omp declare target`), computes in `R_P` and takes
explicit-shape arrays of width 6.

## The solvers

$$
\mathbf F_{\text{LLF}} = \tfrac12\left(\mathbf f_L + \mathbf f_R - c\,(\mathbf q_R - \mathbf q_L)\right), \qquad
\mathbf F_{\text{HLL}} = \frac{s_R\mathbf f_L - s_L\mathbf f_R + s_L s_R(\mathbf q_R - \mathbf q_L)}{s_R - s_L},
$$

HLL taking $\mathbf f_L$ when $s_L \ge 0$ and $\mathbf f_R$ when $s_R \le 0$. With $s_L = -c$, $s_R = c$ HLL is LLF
with the speed $c$, to roundoff (not bit for bit: HLL computes $(c\mathbf f_L + c\mathbf f_R - c^2[\mathbf q])/(2c)$).

The speed is the caller's. A caller passes `c = ruth_maxwell_light_speed(eps, mu)`, computed once, or a larger speed
for more dissipation. With the light speed, both solvers are the exact (Godunov) flux of the linear system on the
**transverse** components: the jump there lies entirely in the waves at $\mp c$, and on that subspace
$|A_d| = cI$, so Godunov's flux $\tfrac12(\mathbf f_L + \mathbf f_R) - \tfrac12|A_d|[\mathbf q]$ is LLF's.

On the **normal** components $D_n$ and $B_n$ (eigenvalue 0), Godunov's flux is exactly 0 and the two solvers are not:
they give $-\tfrac{c}{2}[q_n]$, a dissipation of the normal jump at the light speed. In the continuum $B_n$ is
continuous across any surface ($\nabla\cdot\mathbf B = 0$), and $D_n$ jumps only across a surface charge, so at a face
the term acts on the jump the reconstruction leaves. Whether that helps or hurts a given discretisation is not
measured here. A caller that wants the exact upwind flux sets the two normal components of the flux to zero after the
call.

## ADAM's solvers, and why they are not the reference

PRISM's `adam_prism_riemann_library.F90` (frozen at ADAM e47afa81 in `notes/adam-reference/prism/`) has two solvers,
and nothing in ADAM calls either: PRISM reaches only the physical fluxes, through a procedure pointer.

* `compute_riemann_maxwell_llf` is LLF, but its speed `lmax` is an `optional, intent(out)` dummy that it assigns
  without `present()`: a call without it writes through an absent argument. Called with `lmax`, it is RUTH's LLF bit
  for bit, and it is RUTH's reference for LLF (`ruth_test_adam_maxwell`).
* `compute_riemann_maxwell_hll` is not HLL. Its dissipation term is `lmax*lmin*(F4-F1)`, a jump of the **fluxes**,
  where HLL has the jump of the **states** `q4-q1`; with $-c$, $+c$ it gives
  $\tfrac12(\mathbf f_L + \mathbf f_R) - \tfrac{c}{2}(\mathbf f_R - \mathbf f_L)$, which mixes $\mathbf D$ with
  $\mathbf H$ and is not dimensionally a flux. Its `lmax` and `lmin` are optional dummies assigned without `present()`,
  and it is missing from the module's public list, so it could not be called from outside. RUTH's HLL is checked
  against Godunov's flux instead.

CHASE, a deprecated application, has a near copy of the same library (`adam_chase_riemann_library.F90`).

## Verification

| Program | Checks | Result (gfortran 16.2, R8P; nvfortran 26.9 and ifx the same counts) |
|---|---|---|
| `ruth_test_adam_maxwell` | the flux against PRISM's `compute_convective_fluxes_maxwell` (with `EPS0`, `MU0`) and `_adim` (with 1, 1), and LLF (named and dispatched) against `compute_riemann_maxwell_llf` with its `lmax`, $10^6$ states or pairs, three directions | **0 of 72,000,000 values differ** bit for bit; the null components are $+0$ |
| `ruth_test_maxwell` | the eigensystem ($LR = I$, $A R = R\Lambda$); consistency $F(q, q) = f(q)$; HLL($-c$, $c$) against LLF($c$); LLF and HLL against Godunov's flux on the transverse components, and $-\tfrac{c}{2}[q_n]$ on the normal ones; LLF($2c$) against Godunov's plus $-\tfrac{c}{2}[\mathbf q]$; cyclic invariance bit for bit; HLL's upwind branches; the dispatcher (NaN for unknown ids). $10^5$ pairs, three directions, three media (random, SI vacuum, adimensional) | largest errors 4.4e-16 (eigensystem), 3.8e-16 (consistency), 2.2e-16 (HLL against LLF), 3.3e-16 (Godunov), relative to the terms' magnitudes (R4P: 2.4e-7, 2.2e-7, 1.2e-7, 1.8e-7); tolerances 1e-12 (R4P 5e-4) |
| `ruth_test_device_maxwell` | every kernel and the dispatcher, host against device, $10^5$ pairs, three directions | bitwise on an RTX 4070, with and without FMA ([Host against device](../verification/device)) |

The reference for the flux and LLF is a transcription, not a byte copy: PRISM's library does not compile under
`-std=f2018` (eight of its lines add a term with a leading unary minus, `a + -b * c`, an extension), and its module
uses `adam_prism_physics_object`, whose dependencies RUTH cannot build. `src/tests/adam_open/ruth_test_prism_open.F90`
copies the three routines line for line with those eight terms parenthesised, as the extension parses them; the frozen
`adam_prism_parameters.F90` (`EPS0`, `MU0`) is compiled byte for byte from `src/tests/adam_reference/prism/`. See
[ADAM's kernels, frozen](../verification/adam).

RUTH's integration harness has no Maxwell system, and none was built for these solvers: their transverse flux is
Godunov's, checked pointwise above. The mutation run of these kernels (15 mutants, all killed) is on
[Mutation testing](../verification/mutation#maxwell-s-equations).
