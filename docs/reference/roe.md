# Roe and entropy fixes

Roe's flux for the ideal-gas Euler equations, with Harten's and Harten and Hyman's entropy fixes and an HLL fallback
(plan step 6.2), in `src/lib/ruth_euler_solver_roe.F90`:

```fortran
call ruth_euler_roe(nv, gamma, d, fix, eps, qL, qR, f, fallback)
```

`fix` is `RUTH_ROE_FIX_NONE`, `RUTH_ROE_FIX_HARTEN` or `RUTH_ROE_FIX_HARTEN_HYMAN`; `eps` is Harten's width (read by
`RUTH_ROE_FIX_HARTEN` only); `fallback` is set when HLL replaced Roe. An unknown `fix` gives a NaN flux. The width is a
dummy, `5 <= nv <= RUTH_NV_MAX`; the advected components are fields of the contact family. Like HLLEM it is not in
`ruth_euler_riemann`.

## The flux

With the eigenvalues $\lambda_k$ and eigenvectors $\mathbf l_k$, $\mathbf r_k$ at the Roe average and
$\alpha_k = \mathbf l_k \cdot (\mathbf q_R - \mathbf q_L)$ (Roe 1981; Toro 2009, eq. 11.29; wiki
[roe-solver](https://szaghi.github.io/llm-wiki/bundles/div-free-amr/methods/roe-solver)):

$$
\mathbf F = \tfrac12(\mathbf f_L + \mathbf f_R) - \tfrac12 \sum_k Q_k\, \alpha_k\, \mathbf r_k ,
$$

with $Q_k = |\lambda_k|$ unless a fix changes it on the acoustic fields $k = 1$ ($u_n - a$) and $k = 5$ ($u_n + a$).

* **Harten** (1983, eq. 5.4): $Q(x) = x^2/(4\delta) + \delta$ for $|x| < 2\delta$, $|x|$ otherwise. Harten's width acts
  on the Courant number, which a face kernel does not know; RUTH takes $\delta = \varepsilon\,(|\tilde u_n| + \tilde a)$
  at the Roe average, Harten's width at a Courant number of 1 (Harten chose $\varepsilon = 0.1$ for the genuinely
  nonlinear fields). It also widens the dissipation of shocks slower than $2\delta$.
* **Harten and Hyman** (as Toro 2009 presents it, §11.4.2): the linearisation's star states
  $\mathbf q^*_L = \mathbf q_L + \alpha_1 \mathbf r_1$, $\mathbf q^*_R = \mathbf q_R - \alpha_5 \mathbf r_5$ give the
  speeds on either side of each acoustic wave (eqs. 11.135–11.139); a transonic wave, $\lambda^L < 0 < \lambda^R$, is
  split in two and travels at $\bar\lambda_1 = \lambda^L_1 (\lambda^R_1 - \lambda_1)/(\lambda^R_1 - \lambda^L_1)$
  (eq. 11.128; the mirror for the 5-wave, 11.133) in Toro's one-sided flux. RUTH writes it in the centred form with the
  same value, $Q_1 = \lambda_1 - 2\bar\lambda_1$, $Q_5 = 2\bar\lambda_5 - \lambda_5$.
* **Fallback.** A linearised solver cannot be positively conservative (Einfeldt et al. 1991). When $\mathbf q^*_L$ or
  $\mathbf q^*_R$ has $\rho \le 0$ or $p \le 0$, the flux is HLL's with Einfeldt's speeds and `fallback` is set. It is
  not rare: on random pairs whose velocity jump is of the order of the sound speed (density and pressure within a
  factor of 4), 22 of 10,000 star states were inadmissible; on weak waves none.

## What the fixes do at a sonic point

On three pairs of states of one left rarefaction straddling its sonic point ($u - a = \mp\theta a_s$,
$\theta = 0.25, 0.5, 0.75$; `ruth_test_roe_cases`), two measures of the flux $\mathbf F$ against Godunov's
$\mathbf F_{ex}$, each relative to the central average's defect $\tfrac12(\mathbf f_L + \mathbf f_R) - \mathbf F_{ex}$:

| Fix | $\max\lvert\mathbf F - \mathbf F_{ex}\rvert$ (pre-registered) | $\mathbf l_1 \cdot (\mathbf F - \mathbf F_{ex})$ (entropy: $\le 0$) |
|---|---|---|
| none | 0.67, 0.39, 0.17 | +0.75, +0.52, +0.31 |
| Harten, $\varepsilon = 0.1$ | 0.66, 0.10, 0.13 | −0.59, +0.16, +0.27 |
| Harten and Hyman | 1.06, 1.04, 0.91 | −0.99, −0.94, −0.80 |

The first measure was frozen before the kernel (`BUDGET_ROE_SONIC = 0.5`), as plan step 6.2's gate asks ("within its
frozen budget of the exact flux"). It cannot tell an entropy fix from none: Harten and Hyman's flux lies as far from
Godunov's as the unfixed one, on the dissipative side. In the scalar analogue, Burgers' equation with
$u_L = -u_R = -\theta$, Roe gives the central $\theta^2/2$, Harten and Hyman $-\theta^2/2$, Godunov 0. The second
measure is the entropy property itself, Osher's E-flux condition ($F \le f(u_{sonic})$ across a rarefaction) reduced to
the system along the sonic wave's left eigenvector: the test's reduction, not a theorem of the sources. Harten and
Hyman's flux meets it on every pair; Roe's unfixed flux on none (`ruth_xfail_roe_nofix`); Harten's where the straddle
fits its band, $\theta a_s \le 2\delta$, the scalar condition (the parabola's flux $\theta^2/2 - \delta\theta$ is below
0 iff $\theta \le 2\delta$). A wider straddle needs a wider width. Step 6.2's gate is the second measure (amended by
the owner, 2026-12-13, [adam#167](https://github.com/szaghi/adam/issues/167) D8 A): Harten and Hyman's flux an entropy
flux on the sonic wave on the three pairs and their mirrors, Harten's on the pairs inside its band, the unfixed flux
failing. The first measure stays printed, unchecked, as the record.

## Verification

| Check | Program | Result |
|---|---|---|
| consistency $\mathbf F(\mathbf q, \mathbf q) = \mathbf f(\mathbf q)$, every fix, `nv` 5, 6, 9, 10 | `ruth_test_roe` | 0 (gate 1e-12) |
| exact on an isolated shock of either family, Mach 1.1–5, moving either way, no fix and Harten–Hyman | `ruth_test_roe` | 2.2e-15 (gate 1e-12) |
| entropy flux at the sonic pairs (above) | `ruth_test_roe`, `ruth_xfail_roe_nofix` | Harten–Hyman all three, Harten inside its band; no fix fails as expected |
| fallback on Einfeldt et al.'s low-density pair ($u = \mp 3$, $\rho = 1$, $p = 0.4$): HLL's flux | `ruth_test_roe` | set, 0 difference |
| HLLEM with the Roe average's $u_n \mp a$ is Roe's flux (step 6.1's gate) | `ruth_test_roe` | 1.1e-15 on 20,384 faces (gate 1e-12) |
| an unknown fix | `ruth_test_roe` | NaN |
