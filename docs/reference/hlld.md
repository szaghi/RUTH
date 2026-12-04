# MHD solvers: LLF, HLL, HLLD

`ruth_mhd_solvers` holds FLUME's `adam_flume_mhd_riemann_library` solvers, operation for operation. Every solver works in the frame of the face (see [MHD system](./mhd)): the
primitive state is $w = (\rho, u_n, u_{t1}, u_{t2}, p, B_n, B_{t1}, B_{t2})$ and the conservative state is
$U = (\rho, \rho u_n, \rho u_{t1}, \rho u_{t2}, E, B_n, B_{t1}, B_{t2})$. The total pressure is
$p_T = p + |\mathbf B|^2/2$.

| Solver | Ideal gas | GLM | EGLM |
|---|---|---|---|
| LLF | `ruth_mhd_llf(gamma, d, qL, qR, f)` | `ruth_mhd_glm_llf(ch, gamma, ...)` | `ruth_mhd_eglm_llf` |
| HLL | `ruth_mhd_hll` | `ruth_mhd_glm_hll` | `ruth_mhd_eglm_hll` |
| HLLD | `ruth_mhd_hlld(..., f, fallback)` | `ruth_mhd_glm_hlld` | `ruth_mhd_eglm_hlld` |
| dispatcher | `ruth_mhd_riemann(id, gamma, d, qL, qR, f, fallback)` | `ruth_mhd_glm_riemann` | `ruth_mhd_eglm_riemann` |

The ids are `RUTH_MHD_SOLVER_LLF`, `_HLL` and `_HLLD`. Every dispatcher carries HLLD's `fallback` flag, which LLF and
HLL return as `.false.`.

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

**HLL fallback**: HLL is used instead, and `fallback` is set, when a star state has $\rho^* \le 0$ or pressure
$E^* - \rho^*|\mathbf u^*|^2/2 - |\mathbf B^*|^2/2 \le 0$, or when the speeds are out of order
($S_L < S^*_L \le S_M \le S^*_R < S_R$ fails). FLUME measured this on 0.4–1.8 % of random faces, mostly
$S^*_L \le S_L$: there the speed estimate no longer bounds the Alfvén wave.

## Verification

| Program | Compared with | Values | Differing |
|---|---|---|---|
| `ruth_test_adam_mhd` | `mhd_riemann_llf`, `_hll`, `_hlld` (+ dispatcher), $10^6$ pairs × 3 directions | 144,000,000 | 0 |

The fallback flags are equal on every pair. A test probe repeats FLUME's branch decisions on FLUME's own frame
quantities. It shows that every HLLD branch of the ideal gas is taken (per $3 \times 10^6$ faces): outer states
36,324 / 36,452, HLL fallback 2,797, single star 1,701,639, double star 1,222,788, degenerate star 98,930, and
$B_n = 0$ 199,172.
