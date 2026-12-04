# Equations of state

The two-state solvers do not own an equation of state (decision D5). They are built in three layers:

1. **core kernels** (`ruth_<system>_<solver>_speeds`) take each side's conservative state `q`, its auxiliary state `qa`
   and the outer wave speeds. They read the velocities, the pressure and the sound speed in `qa`, and contain no
   equation of state;
2. **speed kernels** compute the outer speeds from the two auxiliary states. Einfeldt's speeds need the sound speed of
   the Roe average, which depends on the gas law;
3. **entry points** compute the pressure, the sound speed and the speeds with FLUME's operations, then call the core.
   This is what makes the bitwise gate against FLUME hold.

Whoever fills `qa` owns the equation of state. An equation of state passed as a procedure argument is excluded,
because a procedure dummy is not device code.

## The ideal gas

`ruth_euler_*` (see [Euler system](./euler)): $p = (\gamma - 1)(E - \tfrac12 \rho |\mathbf u|^2)$,
$a = \sqrt{\gamma p / \rho}$. The sound speed of the Roe average is $\sqrt{(\gamma - 1)(\tilde H - \tilde u^2/2)}$.

## The barotropic gas

`ruth_euler_baro_*` and `ruth_euler_iso_*` (module `ruth_euler_baro`), FLUME's `adam_flume_euler_iso_library_body.INC`
operation for operation. The pressure is a function of the density alone, $P = P(\rho)$, and the sound speed is
$a = \sqrt{dP/d\rho}$. There is no energy equation: the fifth slot of the state is **inert**. Its flux is $+0$ from
every routine, its eigenvalue is 0 and its eigenvector is the unit vector. The state has width 5, the only one at
which FLUME instantiates its barotropic kernels.

| Gas | Entry points | The equation of state comes from |
|---|---|---|
| isothermal, $P = c_0^2 \rho$ | `ruth_euler_iso_llf(c02, d, qL, qR, f)`, `_hll`, `_hllc` | FLUME's argument `c02` $= c_0^2$ |
| any $P(\rho)$ | `ruth_euler_baro_llf(d, qL, qR, pL, pR, aL, aR, f)`, `_hll(..., aRoe, f)`, `_hllc(..., aRoe, f)` | the caller: each side's $P$ and $a$, and the Roe sound speed |

The sound speed of the barotropic Roe average is the secant

$$
\tilde a = \sqrt{\frac{P_R - P_L}{\rho_R - \rho_L}},
$$

the only speed for which the Roe matrix satisfies $[\mathbf F] = \tilde A [\mathbf U]$ for any $P(\rho)$. When
$P$ increases with $\rho$ the secant is positive and lies between the two one-sided speeds. Below a relative density
gap `RUTH_BARO_SECANT_MIN` it loses digits to cancellation (an error of about $\epsilon / \text{gap}$), while the speed
at the mean density errs by $O(\text{gap}^2)$. Below the gap, FLUME therefore takes $c(\bar\rho)$ with
$\bar\rho = (\rho_L + \rho_R)/2$:

| Routine | Computes |
|---|---|
| `ruth_euler_baro_secant_ok(rhoL, rhoR)` | `abs(rhoR - rhoL) > RUTH_BARO_SECANT_MIN * max(rhoL, rhoR)` |
| `ruth_euler_baro_secant(rhoL, rhoR, pL, pR)` | the secant |
| `ruth_euler_baro_mean_density(rhoL, rhoR)` | $\bar\rho$, FLUME's operations |
| `ruth_euler_baro_roe_sound_speed(rhoL, rhoR, pL, pR, aMean)` | the secant, or the caller's `aMean` $= c(\bar\rho)$ |

`RUTH_BARO_SECANT_MIN` is FLUME's `1e-6` in double precision, where both errors stay below `2e-10`. In single
precision it is `5e-3`, which is $\epsilon^{1/3}$, the gap at which the two errors are equal. When `c` is costly (a
table), a caller tests `ruth_euler_baro_secant_ok` first and evaluates `c` only when the secant is rejected. For the
isothermal gas $\tilde a = c_0$.

### The system layer

| Routine | Computes |
|---|---|
| `ruth_euler_baro_conservative_to_auxiliary(q, p, t, a, qa)` | `qa(8)` with the caller's pressure, temperature and sound speed; `H = 0` |
| `ruth_euler_iso_conservative_to_auxiliary(c02, R, q, qa)` | the same for the isothermal gas: $p = c_0^2\rho$, $T = c_0^2/R$, $a = c_0$ |
| `ruth_euler_baro_primitive_to_conservative(r, u, v, w, q)` | the slot set to 0 |
| `ruth_euler_baro_flux(d, q, qa, f)` | $\rho u_d (1, \mathbf u, 0) + p (0, \mathbf e_d, 0)$ |
| `ruth_euler_baro_eigenvalues(d, qa, lambda)` | $(u_n - a,\ 0,\ u_n,\ u_n,\ u_n + a)$ |
| `ruth_euler_baro_eigenvectors(d, qa, el, er)` | $r_1 = (1, \mathbf u - a\mathbf n, 0)$, $r_2 = \mathbf e_5$, $r_{3,4}$ the cyclic tangents, $r_5 = (1, \mathbf u + a\mathbf n, 0)$ |
| `ruth_euler_baro_roe_average(qaL, qaR, a, p, roe)`, `ruth_euler_iso_roe_average(c02, qaL, qaR, roe)` | $\sqrt\rho$-weighted velocity, $\tilde\rho = \sqrt{\rho_L\rho_R}$, the caller's $\tilde a$ and $P(\tilde\rho)$ |

### The solvers

* **LLF**: $\mathbf F = \tfrac12(\mathbf f_L + \mathbf f_R) - \tfrac12 s (\mathbf q_R - \mathbf q_L)$, with
  $s = \max(|u_n| + a)$ (`ruth_euler_baro_speed_rusanov`).
* **HLL**: Einfeldt's speeds $S_L = \min(u_{nL} - a_L, \tilde u_n - \tilde a)$ and
  $S_R = \max(u_{nR} + a_R, \tilde u_n + \tilde a)$ (`ruth_euler_baro_speeds_einfeldt`).
* **HLLC**: HLL for the mass and the normal momentum. Each transverse momentum flux is the HLL mass flux times the
  upwind tangential velocity. The contact is the only wave between the acoustic ones, and it carries the tangential
  velocity and nothing else, so no star pressure is needed.

The cores are `ruth_euler_baro_llf_speeds(d, qL, qaL, qR, qaR, s, f)` and `ruth_euler_baro_hll_speeds` /
`ruth_euler_baro_hllc_speeds(d, qL, qaL, qR, qaR, sL, sR, f)`. The dispatchers (decision D4: one per system) are
`ruth_euler_iso_riemann(id, c02, d, qL, qR, f)` and `ruth_euler_baro_riemann(id, d, qL, qR, pL, pR, aL, aR, aRoe, f)`,
with the Euler ids `RUTH_EULER_SOLVER_LLF`, `_HLL` and `_HLLC`. An unknown id gives a NaN flux.

### Verification

`ruth_test_adam_baro` runs $10^6$ random pairs in each of the three directions. It compares the isothermal gas
against the frozen `adam_flume_euler_iso_library`: the system layer and every entry point, core and dispatcher. It
compares a three-segment piecewise polytrope, registered in the frozen table library, against the frozen
`adam_flume_euler_baro_library`, through the caller-EOS entry points. One pair in eight takes the $c(\bar\rho)$ branch.
Result: **0 values differ** out of 514,000,000, and all 21,000,000 slot fluxes are $+0$ bit for bit (gfortran 16.2, R8P).

## Barotropic MHD

`ruth_mhd_baro_*` and `ruth_mhd_iso_*` (module `ruth_mhd_baro`, step 5.5) port FLUME's
`adam_flume_mhd_iso_library_body.INC` on the same contract. The caller-EOS routines take each side's pressure and sound
speed (`pL, pR, aL, aR`), and the face average takes those of the average density. The isothermal routines take
FLUME's `c02`. FLUME's fast speed evaluates its EOS hook on the frame state. RUTH instead carries each side's sound
speed in a ninth slot of the frame state and squares it there: for the isothermal gas both compute
`sqrt(c02)**2`, bit for bit. The formulas are in [MHD solvers](./hlld).

| Routine | The equation of state comes from |
|---|---|
| `ruth_mhd_baro_conservative_to_auxiliary(q, p, t, a, qa)` | the caller |
| `ruth_mhd_iso_conservative_to_auxiliary(c02, R, q, qa)` | $p = c_0^2\rho$, $T = c_0^2/R$, $a = c_0$ |
| `ruth_mhd_baro_face_average(qaL, qaR, p, a, avg)` | the caller, at $\bar\rho = (\rho_L + \rho_R)/2$ |
| `ruth_mhd_iso_face_average(c02, qaL, qaR, avg)` | $c_0$ |
| `ruth_mhd_baro_{llf,hll,hlld}(d, qL, qR, pL, pR, aL, aR, f[, fallback])`, `_glm_*`, `_backbone_flux` | the caller |
| `ruth_mhd_iso_{llf,hll,hlld}(c02, d, qL, qR, f[, fallback])`, `_glm_*`, `_backbone_flux` | $c_0$ |

`ruth_test_adam_mhd_baro` compares these routines against the frozen isothermal library (`c02`) and against the frozen
barotropic library, the latter through a three-segment table whose $P$ and $a$ the test computes as a caller would:
**0 of 1,674,000,000 values differ**, and the fallback flags are equal on every pair.
