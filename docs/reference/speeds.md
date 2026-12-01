# Wave speeds

`ruth_euler_speeds` holds the wave-speed estimates as kernels of their own (plan step 3.1): the solvers of step 3.2
take them as inputs in their `_speeds` variants, and a caller can price an estimate or replace it. All are `pure`,
`!$acc routine seq` and `!$omp declare target`.

| Routine | Estimate | Source | Equation of state |
|---|---|---|---|
| `ruth_euler_speeds_einfeldt(nv, gamma, d, qaL, qaR, sL, sR)` | $S_L = \min(u_{nL} - a_L,\ \tilde u_n - \tilde a)$, $S_R = \max(u_{nR} + a_R,\ \tilde u_n + \tilde a)$, $\tilde{\ }$ the Roe average | Einfeldt (1988), Einfeldt et al. (1991); FLUME's | ideal gas (the Roe average) |
| `ruth_euler_speeds_davis(unL, aL, unR, aR, sL, sR)` | $S_L = \min(u_{nL} - a_L,\ u_{nR} - a_R)$, $S_R = \max(u_{nL} + a_L,\ u_{nR} + a_R)$ | Davis (1988) | none |
| `ruth_euler_speed_contact(rL, unL, pL, rR, unR, pR, sL, sR, sM)` | $S_M = \dfrac{p_R - p_L + \rho_L u_{nL}(S_L - u_{nL}) - \rho_R u_{nR}(S_R - u_{nR})}{\rho_L(S_L - u_{nL}) - \rho_R(S_R - u_{nR})}$ | Batten et al. (1997); FLUME's operations | none |

Einfeldt's speeds need the Roe average, an equation-of-state formula, so they belong to the ideal gas (decision D5,
layer 2); Davis's and Batten's take each side's values and work for any gas. Batten et al. (1997) is not yet compiled
in the literature wiki ([Sources](../guide/sources)).

## What is and is not proved

- **Roe's property** (proved, and checked): for two states joined by a single shock, the Roe-average eigenvalue of
  the shock's family is the shock speed. `ruth_test_speeds` builds 2,000 isolated shocks from the Rankine–Hugoniot
  relations (both families, Mach numbers 1.01 to 10, random pre-shock states, transverse velocity and advected
  components carried through) and finds $\tilde u_n \mp \tilde a$ equal to the shock speed to **1.0e-15** (gate 1e-12).
  This is why Einfeldt's estimate resolves an isolated shock exactly.
- **Two equal states:** Davis's speeds are $u_n \mp a$ exactly. Einfeldt's are within 4 units of the roundoff of the
  Roe-average sound speed, $\varepsilon(\gamma - 1)(H + |\mathbf{u}|^2/2)/a$: that speed is computed from
  $H - |\mathbf{u}|^2/2$, which cancels when $|\mathbf{u}| \gg a$, and agrees with $a$ only to that roundoff
  (measured: 2.3 units, 14.7 ulps of $|u_n| + a$). Batten's contact speed is $u_n$ within the same.
- **Bounding the fan** (not proved, and false): no estimate bounds the exact solution's fastest waves in general.

The exact fastest waves (a shock's speed, or a rarefaction's head) against the estimates, on Toro's five tests
(computed by `ruth_test_speeds` with the exact solver of step 2.3):

| Test | exact $S_L$, $S_R$ | Einfeldt $S_L$, $S_R$ | bounds | Davis $S_L$, $S_R$ | bounds |
|---|---|---|---|---|---|
| 1 Sod | −1.1832, 1.7522 | −1.1832, 1.1519 | **no** | −1.1832, 1.1832 | **no** |
| 2 123 problem | −2.7483, 2.7483 | −2.7483, 2.7483 | yes | −2.7483, 2.7483 | yes |
| 3 left blast wave | −37.4166, 23.5175 | −37.4166, 26.4576 | yes | −37.4166, 37.4166 | yes |
| 4 right blast wave | −7.4375, 11.8322 | −8.3670, 11.8322 | yes | −11.8322, 11.8322 | yes |
| 5 shock collision | 0.7896, 12.2508 | −2.9104, 16.3189 | yes | −9.4780, 29.9684 | yes |

On Sod's problem the right-moving shock (1.75) outruns both estimates (1.15 and 1.18): HLL and HLLC with either
speed place their outer wave behind it. How much that costs is measured against the exact flux in step 3.2.

## Verification

- `ruth_test_speeds`: the three properties above, in double and single precision (R4P: Roe's property to 9.6e-7).
- `ruth_test_adam_speeds`: Einfeldt's speeds against FLUME's private `compute_einfeldt_speeds` (opened by
  `ruth_test_flume_open5`/`10` around the frozen body, unchanged) on 10^6 random pairs per width (5 and 10) in the three
  directions: **0 of 12,000,000 values differ bitwise**.
