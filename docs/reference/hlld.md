# MHD solvers: LLF, HLL, HLLD

`ruth_mhd_solvers` holds FLUME's `adam_flume_mhd_riemann_library` solvers, operation for operation, and `ruth_mhd_baro`
holds their twins for a barotropic gas. Every solver works in the frame of the face (see [MHD system](./mhd)): the
primitive state is $w = (\rho, u_n, u_{t1}, u_{t2}, p, B_n, B_{t1}, B_{t2})$ and the conservative state is
$U = (\rho, \rho u_n, \rho u_{t1}, \rho u_{t2}, E, B_n, B_{t1}, B_{t2})$. The total pressure is
$p_T = p + |\mathbf B|^2/2$.

| Solver | Ideal gas | GLM | EGLM | Barotropic (caller's EOS) | Isothermal |
|---|---|---|---|---|---|
| LLF | `ruth_mhd_llf(gamma, d, qL, qR, f)` | `ruth_mhd_glm_llf(ch, gamma, ...)` | `ruth_mhd_eglm_llf` | `ruth_mhd_baro_llf(d, qL, qR, pL, pR, aL, aR, f)` | `ruth_mhd_iso_llf(c02, ...)` |
| HLL | `ruth_mhd_hll` | `ruth_mhd_glm_hll` | `ruth_mhd_eglm_hll` | `ruth_mhd_baro_hll` | `ruth_mhd_iso_hll` |
| HLLD | `ruth_mhd_hlld(..., f, fallback)` | `ruth_mhd_glm_hlld` | `ruth_mhd_eglm_hlld` | `ruth_mhd_baro_hlld` | `ruth_mhd_iso_hlld` |
| dispatcher | `ruth_mhd_riemann(id, gamma, d, qL, qR, f, fallback)` | `ruth_mhd_glm_riemann` | `ruth_mhd_eglm_riemann` | `ruth_mhd_baro_riemann`, `_baro_glm_riemann` | `ruth_mhd_iso_riemann`, `_iso_glm_riemann` |

The ids are `RUTH_MHD_SOLVER_LLF`, `_HLL` and `_HLLD`. Every dispatcher carries HLLD's `fallback` flag, which LLF and
HLL return as `.false.`.

`ruth_mhd_hlld_fan(gamma, d, qL, qR, s, us, fallback)` returns the HLLD wave fan of the ideal solver without divergence
control: the speeds $s = (S_L, S^*_L, S_M, S^*_R, S_R)$ and the states $U^*_L, U^{**}_L, U^{**}_R, U^*_R$ in the layout
of `qL` (`fallback` as `ruth_mhd_hlld`'s, the fan then undefined). A diagnostic for tests, not called by any solver and
with no device directive: the flux alone cannot show a wrong intermediate state that leaves every isolated
discontinuity exact (szaghi/adam#176), the fan's integral can.

## Wave speeds

The outer speeds are Miyoshi & Kusano's (2005, eq. 67):
$S_L = \min(u_{nL}, u_{nR}) - \max(c_{fL}, c_{fR})$ and $S_R = \max(u_{nL}, u_{nR}) + \max(c_{fL}, c_{fR})$. LLF uses
$\max(|u_n| + c_f)$. Without divergence control, LLF and HLL give each state its own $B_n$: the $B_n$ flux is zero and
its jump is dissipated. HLLD uses the average $B_n$ for both states.

## HLLD, the ideal gas (Miyoshi & Kusano 2005)

Between $S_L$ and $S_R$ there are four states, separated by the rotational speeds $S^*_L$, $S^*_R$ and the contact
$S_M$. With $d_a = S_a - u_{na}$ ($a = L, R$):

$$
S_M = \frac{d_R \rho_R u_{nR} - d_L \rho_L u_{nL} - p_{TR} + p_{TL}}{d_R \rho_R - d_L \rho_L}, \qquad
p_T^* = \frac{d_R \rho_R\, p_{TL} - d_L \rho_L\, p_{TR} + \rho_L \rho_R d_R d_L (u_{nR} - u_{nL})}{d_R \rho_R - d_L \rho_L}.
$$

**Star states** ($a = L, R$), with $e_a = \rho_a d_a (S_a - S_M) - B_n^2$:

$$
\rho^*_a = \rho_a \frac{d_a}{S_a - S_M}, \qquad
\mathbf v^*_{t,a} = \mathbf v_{t,a} - B_n \mathbf B_{t,a} \frac{S_M - u_{na}}{e_a}, \qquad
\mathbf B^*_{t,a} = \mathbf B_{t,a} \frac{\rho_a d_a^2 - B_n^2}{e_a},
$$

$$
E^*_a = \frac{d_a E_a - p_{Ta} u_{na} + p_T^* S_M + B_n (\mathbf u_a \cdot \mathbf B_a - \mathbf u^*_a \cdot \mathbf B^*_a)}{S_a - S_M},
$$

with $u^*_n = S_M$ and $B^*_n = B_n$. **Degenerate star**: when
$|e_a| \le$ `RUTH_MHD_EPS_HLLD` $(|\rho_a d_a (S_a - S_M)| + B_n^2)$ the star state keeps the outer transverse velocity
and field. This happens where the fast wave becomes the Alfvén wave ($\mathbf B_t = 0$, $B_n^2 > \gamma p$).

**Rotational speeds**: $S^*_L = S_M - |B_n|/\sqrt{\rho^*_L}$ and $S^*_R = S_M + |B_n|/\sqrt{\rho^*_R}$.

**Double-star states**, reached only when $B_n \ne 0$. With $s = \operatorname{sign}(B_n)$:

$$
\mathbf v^{**}_t = \frac{\sqrt{\rho^*_L}\,\mathbf v^*_{tL} + \sqrt{\rho^*_R}\,\mathbf v^*_{tR} + (\mathbf B^*_{tR} - \mathbf B^*_{tL})\, s}{\sqrt{\rho^*_L} + \sqrt{\rho^*_R}}, \qquad
\mathbf B^{**}_t = \frac{\sqrt{\rho^*_L}\,\mathbf B^*_{tR} + \sqrt{\rho^*_R}\,\mathbf B^*_{tL} + \sqrt{\rho^*_L \rho^*_R}\,(\mathbf v^*_{tR} - \mathbf v^*_{tL})\, s}{\sqrt{\rho^*_L} + \sqrt{\rho^*_R}},
$$

$$
E^{**}_{L,R} = E^*_{L,R} \mp \sqrt{\rho^*_{L,R}}\,(\mathbf u^*_{L,R} \cdot \mathbf B^*_{L,R} - \mathbf u^{**} \cdot \mathbf B^{**})\, s,
$$

with $\rho^{**} = \rho^*$, $u^{**}_n = S_M$ and $B^{**}_n = B_n$.

**Flux**: $F^*_a = F_a + S_a (U^*_a - U_a)$ between $S_a$ and $S^*_a$. Between $S^*_a$ and $S_M$ it is
$F^{**}_a = F^*_a + S^*_a (U^{**}_a - U^*_a)$.

**Ties at zero** (FLUME's since ADAM 337aa512, #138): a face and its mirror image must take mirrored branches, and
$-0 \ge 0$ would send both to the same side. Where the choice is a tie, the two candidate fluxes agree in exact
arithmetic and their mean is taken: $\tfrac12(F^*_L + F^*_R)$ when $S^*_L = S^*_R = 0$ ($B_n = 0$ and $S_M = 0$), and
$\tfrac12(F^{**}_L + F^{**}_R)$ when $S_M = 0$ between the double-star states. $S_M$ adds the total-pressure jump as one
difference, $(p_{TL} - p_{TR})$, and $p_T^*$ multiplies $d_R d_L$ as one factor, so that the mirror image rounds alike.

**HLL fallback**: HLL is used instead, and `fallback` is set, when a star state has $\rho^* \le 0$ or pressure
$E^* - \rho^*|\mathbf u^*|^2/2 - |\mathbf B^*|^2/2 \le 0$, or when the speeds are out of order
($S_L < S^*_L \le S_M \le S^*_R < S_R$ fails). FLUME measured this on 0.4–1.8 % of random faces, mostly
$S^*_L \le S_L$: there the speed estimate no longer bounds the Alfvén wave.

## HLLD, the barotropic gas (Mignone 2007)

There is no energy equation, so the slot is inert and there is no contact: three states lie between the outer speeds.
$\rho^*$, $m^*_n$ and the first two flux components are the HLL averages, and $u^* = F^{hll}_\rho/\rho^*$. The
rotational speeds are $S^*_{L,R} = u^* \mp |B_n|/\sqrt{\rho^*}$. The outer star states ($a = L, R$), with
$D_a = (S_a - S^*_L)(S_a - S^*_R)$:

$$
(\rho \mathbf v_t)^*_a = \rho^* \mathbf v_{t,a} - B_n \mathbf B_{t,a}\frac{u^* - u_{na}}{D_a}, \qquad
\mathbf B^*_{t,a} = \frac{\mathbf B_{t,a}}{\rho^*} \frac{\rho_a (S_a - u_{na})^2 - B_n^2}{D_a}.
$$

When $|D_a|\,\rho^* \le$ `RUTH_MHD_EPS_HLLD` $(\rho_a (S_a - u_{na})^2 + B_n^2)$ the outer transverse state is kept
(Mignone's degenerate case). The **centre state** is reached only when $B_n \ne 0$. With
$\chi = \sqrt{\rho^*}\operatorname{sign}(B_n)$:

$$
(\rho\mathbf v_t)^c = \tfrac12\big((\rho\mathbf v_t)^*_L + (\rho\mathbf v_t)^*_R\big) + \tfrac12\chi\,(\mathbf B^*_{tR} - \mathbf B^*_{tL}), \qquad
\mathbf B^c_t = \tfrac12(\mathbf B^*_{tL} + \mathbf B^*_{tR}) + \tfrac{1}{2\chi}\big((\rho\mathbf v_t)^*_R - (\rho\mathbf v_t)^*_L\big),
$$

and its flux is $F_\rho^{hll}$, $F_{m_n}^{hll}$, $(\rho \mathbf v_t)^c u^* - B_n \mathbf B^c_t$, and
$\mathbf B^c_t u^* - B_n (\rho\mathbf v_t)^c/\rho^*$. HLL is used, and `fallback` set, when $\rho^* \le 0$ or
$S_L < S^*_L$, $S^*_R < S_R$ fails. An isolated rotational discontinuity is resolved exactly, and with $\mathbf B = 0$
the flux is the isothermal HLLC's. As in the ideal gas, a tie at zero ($S^*_L = S^*_R = 0$: $B_n = 0$ and $u^* = 0$)
takes the mean of the two outer star fluxes, and $\rho^*$, $m^*_n$ add the flux jump as one difference, so that a face
and its mirror image round alike (ADAM 337aa512).

The construction is Mignone's (2007, J. Comput. Phys. 225, 1427), compiled in the literature wiki as
[isothermal-hlld-solver](https://szaghi.github.io/llm-wiki/bundles/div-free-amr/methods/isothermal-hlld-solver)
(source page `div-free-amr/sources/mignone-2007-b`). The kernel follows the paper in the HLL-averaged density, normal
momentum and their fluxes; the fan velocity $u^* = F^{hll}_\rho/\rho^{hll}$, which Mignone shows is the only choice
that lets the transverse velocities be passively advected when $\mathbf B \to 0$; the rotational speeds, forced by
the compatibility of the inner jump conditions; the outer and centre states (his eqs. 30–37); the flux (eq. 38); and
the degenerate case of a vanishing $D_a$. It differs from the paper in two places, both FLUME's (decision D2 keeps
them):

* **Outer speeds.** Miyoshi & Kusano's eq. 67, $S_L = \min(u_{nL}, u_{nR}) - \max(c_{fL}, c_{fR})$ and its mirror,
  where Mignone adopts Davis's estimate from the fast speeds of both sides (his eq. 39; it prints `min` for $S_R$
  too, a slip: Davis's estimate takes the maximum).
* **HLL fallback.** The paper has none: it calls positivity "trivial" because $\rho^*$ is the HLL average. The kernel
  falls back to HLL when $\rho^* \le 0$ or the speeds are out of order.

At $B_n = 0$ the exact solution has one tangential discontinuity moving with $u^*$; this solver, unlike the ideal-gas
HLLD, keeps the HLL density across it and resolves only the tangential jumps (Mignone, p. 1433).

## Verification

| Program | Compared with | Values | Differing |
|---|---|---|---|
| `ruth_test_adam_mhd` | `mhd_riemann_llf`, `_hll`, `_hlld` (+ dispatcher), $10^6$ pairs × 3 directions | 144,000,000 | 0 |
| `ruth_test_adam_mhd_baro` | the isothermal and barotropic libraries, every solver, wrapper and dispatcher | 1,674,000,000 | 0 |

The fallback flags are equal on every pair. A test probe repeats FLUME's branch decisions on FLUME's own frame
quantities. It shows that every HLLD branch of the ideal gas is taken (per $3 \times 10^6$ faces): outer states
36,324 / 36,452, HLL fallback 2,737, single star 1,701,639, double star 1,222,848, degenerate star 98,990, and
$B_n = 0$ 199,172 (FLUME's arithmetic of ADAM e47afa81; at 3532240738 the fallback was 2,797, the double star
1,222,788, the degenerate star 98,930).

`ruth_test_mhd_solver_properties` checks the solvers' properties with FLUME's states and tolerances (FLUME's RV-0, moved
here by szaghi/adam#176), for LLF, HLL and HLLD without divergence control, with GLM and with EGLM: consistency
$F(q, q) = f(q)$, HLLD exact on an isolated contact, tangential and rotational discontinuity (1e-12 of the round-off
scale $\max(1, |f|, s |q|)$), cyclic invariance bit for bit, the first-order update of LLF and HLL positive at
$\Delta t / \Delta x = 1 / (2 s)$, and EGLM equal to GLM bit for bit at $\psi = 0$ with one $B_n$. On random pairs with
one $B_n$ it checks the HLLD fan (`ruth_mhd_hlld_fan`): the flux rebuilt from its states at the face equals
`ruth_mhd_hlld`'s (1e-12; measured 3.5e-16), and its integral equals HLL's,
$\sum_k (s_{k+1} - s_k) U_k = S_R U_R - S_L U_L - (F_R - F_L)$ (1e-12 of $\max(1, |F|, (S_R - S_L) |U|)$; measured
4.3e-15), the jump conditions of every wave together. On isolated discontinuities the star states equal the outer ones;
on random pairs they do not, and a star energy without its $B_n(\mathbf u \cdot \mathbf B - \mathbf u^* \cdot
\mathbf B^*)$ term misses the integral by 0.32 (the mutant `star-energy-bn-term`).
