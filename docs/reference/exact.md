# Exact Riemann solver

`ruth_euler_exact` solves the Riemann problem of the ideal-gas Euler equations exactly: the reference every
approximate solver of RUTH is tested against (plan step 2.3). The method is Toro's (2009, chapter 4), as compiled in
the wiki page
[exact-riemann-solver](https://szaghi.github.io/llm-wiki/bundles/high-order-capturing-schemes/methods/exact-riemann-solver).
Every routine is `pure`, `!$acc routine seq` and `!$omp declare target`, so the exact solution can be evaluated on the
device, face by face.

## Routines

| Routine | Computes |
|---|---|
| `ruth_euler_exact_star(gamma, rL, uL, pL, rR, uR, pR, p_star, u_star, iterations)` | the pressure and velocity of the star region |
| `ruth_euler_exact_sample(gamma, rL, uL, pL, rR, uR, pR, p_star, u_star, s, r, u, p, side)` | the solution at $s = x/t$, and the side of the contact it belongs to |
| `ruth_euler_exact_flux(nv, gamma, d, qL, qR, f)` | Godunov's flux: the physical flux of the solution at $s = 0$ |

The 1D problem is posed on the density, the normal velocity and the pressure of each side. The flux kernel takes two
conservative states of any width: the tangential velocity and the advected components cross the face with the values
of the side of the contact the face lies on, as the exact solution carries them.

## The star region

The star pressure $p_*$ is the root of the pressure function

$$
f(p) = f_L(p) + f_R(p) + u_R - u_L, \qquad
f_K(p) =
\begin{cases}
(p - p_K)\sqrt{\dfrac{A_K}{p + B_K}}, & p > p_K \ \text{(shock)},\\[2ex]
\dfrac{2 a_K}{\gamma - 1}\left[\left(\dfrac{p}{p_K}\right)^{\frac{\gamma - 1}{2\gamma}} - 1\right], & p \le p_K \ \text{(rarefaction)},
\end{cases}
$$

with $A_K = 2/((\gamma + 1)\rho_K)$ and $B_K = p_K(\gamma - 1)/(\gamma + 1)$; then
$u_* = \tfrac12(u_L + u_R) + \tfrac12\left(f_R(p_*) - f_L(p_*)\right)$.

**Newton's iteration** starts from Toro's adaptive guess: the primitive-variable estimate (PVRS) when the pressure
ratio is below 2 and the estimate lies between the data pressures, the two-rarefaction one (TRRS) when it lies below
both, the two-shock one (TSRS) otherwise. It stops when the relative change of the pressure is below
`RUTH_EXACT_TOLERANCE` (1e-12 in double precision, 1e-5 in single), and it never takes more than
`RUTH_EXACT_ITERATIONS_MAX` = 50 steps: a device routine needs a bound. `iterations` returns the steps taken, or the
cap plus one if the iteration did not converge. On 1,000 random problems and Toro's five tests no problem took more
than 6.

$f$ is increasing and concave, so Newton from below the root stays below it; a step from above can land at or below
zero. Toro resets such an iterate to his tolerance, a tiny pressure from which Newton crawls back ($f'$ is unbounded at
$p = 0$). RUTH remembers the largest pressure known to be below the root and replaces a step that does not exceed it,
or a NaN step, by the midpoint of the two: the iterate stays positive and the iteration keeps its pace. Neither of the
two defects of ADAM's uncalled exact solver (an unbounded loop, a NaN accepted as converged; audit item I) can occur.

## Vacuum

There is no star region in three cases, all in closed form (Toro 2009, section 4.6); `ruth_euler_exact_star` returns
`iterations = 0` and `p_star = u_star = 0` for them:

| Case | Structure |
|---|---|
| vacuum on the right ($\rho_R = 0$) | a left rarefaction into the vacuum, its front at $u_L + 2a_L/(\gamma - 1)$ |
| vacuum on the left ($\rho_L = 0$) | a right rarefaction into the vacuum, its front at $u_R - 2a_R/(\gamma - 1)$ |
| vacuum generated, $\frac{2}{\gamma - 1}(a_L + a_R) \le u_R - u_L$ | two rarefactions and a vacuum between their fronts |

In a vacuum the sampled density, velocity and pressure are zero and `side` is 0; Godunov's flux through a vacuum is
zero.

## Sampling

At $s = x/t$ left of the contact ($s \le u_*$): the left data state before the left wave; behind a shock of speed
$u_L - a_L\sqrt{\frac{\gamma+1}{2\gamma}\frac{p_*}{p_L} + \frac{\gamma-1}{2\gamma}}$ the star density
$\rho_L\frac{p_*/p_L + (\gamma-1)/(\gamma+1)}{(\gamma-1)/(\gamma+1)\,p_*/p_L + 1}$; inside a rarefaction fan

$$
a = \frac{2}{\gamma + 1}\left(a_L + \frac{\gamma - 1}{2}(u_L - s)\right), \quad
\rho = \rho_L\left(\frac{a}{a_L}\right)^{\frac{2}{\gamma - 1}}, \quad
u = \frac{2}{\gamma + 1}\left(a_L + \frac{\gamma - 1}{2}u_L + s\right), \quad
p = p_L\left(\frac{a}{a_L}\right)^{\frac{2\gamma}{\gamma - 1}},
$$

and past its tail $u_* - a_L (p_*/p_L)^{(\gamma - 1)/(2\gamma)}$ the star density $\rho_L (p_*/p_L)^{1/\gamma}$. The
right side mirrors it. Verification: [The exact solver](../verification/exact).
