# Euler system layer

`ruth_euler` holds what every Euler solver of RUTH, and every characteristic projection of a caller, is built on:
the conversions between conservative and auxiliary variables, the physical flux, the eigenvalues and eigenvectors of
the flux Jacobian, and the Roe average (decision D1). Every routine is FLUME's operation for operation, with the width
a dummy `nv` (decisions D2, D3): in double precision the results are FLUME's **bit for bit**.

## The gas

A calorically perfect ideal gas with ratio of specific heats $\gamma$ and gas constant $R$:

$$
p = (\gamma - 1)\left(E - \tfrac{1}{2}\rho |\mathbf{u}|^2\right), \qquad
T = \frac{p}{\rho R}, \qquad
H = \frac{E + p}{\rho}, \qquad
a = \sqrt{\gamma p / \rho},
$$

with `nv - 5` advected components $\rho s_k$ (the layout is in [Conventions](../guide/conventions)).

## Routines

| Routine | Computes |
|---|---|
| `ruth_euler_conservative_to_auxiliary(nv, gamma, R, q, qa)` | `qa(nv+3)` from `q(nv)` |
| `ruth_euler_primitive_to_conservative(nv, gamma, r, u, v, w, p, q)` | the five Euler components of `q`; the advected ones are the caller's and are left as they are |
| `ruth_euler_flux(nv, d, q, qa, f)` | $\mathbf{F}_d = \rho u_d\,(1, \mathbf{u}, H, s_k) + p\,(0, \mathbf{e}_d, 0, 0)$ |
| `ruth_euler_eigenvalues(nv, d, qa, lambda)` | $(u_n - a,\ u_n,\ u_n,\ u_n,\ u_n + a,\ u_n, \ldots)$ |
| `ruth_euler_eigenvectors(nv, gamma, d, qa, el, er)` | left eigenvectors as rows, right ones as columns |
| `ruth_euler_roe_average(nv, gamma, qaL, qaR, roe)` | the Roe average of two auxiliary states |

All are `pure`, `!$acc routine seq` and `!$omp declare target`. The six have one body, `src/lib/ruth_euler_system.INC`,
compiled here with the width a dummy and once per width in the solvers' modules, where the width is a constant (see
[Performance](./performance)).

**The instances of FLUME's widths.** A caller whose width is a compile-time constant, as FLUME's face kernels are,
calls the instance of its width: `ruth_euler_<routine>_nv<w>` for the six routines above and $w$ = 5, 6, 9, 10 (24
names, public in `ruth_euler_solvers_nv<w>` and re-exported by `ruth`). They take the same arguments without `nv`,
under FLUME's dummy names, so FLUME's keyword calls carry over with an import (szaghi/adam#167):

```fortran
use ruth, only : conservative_to_auxiliary => ruth_euler_conservative_to_auxiliary_nv5, &
                 compute_flux => ruth_euler_flux_nv5, compute_eigenvectors => ruth_euler_eigenvectors_nv5
call compute_eigenvectors(gamma=gamma, d=d, qa=roe, el=el, er=er)
```

The arrays are explicit-shape, so an instance of one width silently accepts a longer array of another: import the
instance of the caller's own width. Each instance returns bit for bit what its run-time twin returns (both
precisions) and what FLUME's routine of that width returns (double precision); the solvers call the instances of their
own module, so the whole face still inlines.

## The eigensystem as written

In direction $d$: normal $\mathbf{n} = \mathbf{e}_d$, tangents $\mathbf{t}_1 = \mathbf{e}_{\mathrm{mod}(d,3)+1}$ and
$\mathbf{t}_2 = \mathbf{e}_{\mathrm{mod}(d+1,3)+1}$, $u_n = \mathbf{u}\cdot\mathbf{n}$,
$b_2 = (\gamma - 1)/a^2$ and $b_1 = b_2 |\mathbf{u}|^2 / 2$. Components ordered as the conservative variables
$(\rho, \rho\mathbf{u}, E)$:

| $k$ | $\lambda_k$ | right eigenvector $\mathbf{r}_k$ | left eigenvector $\mathbf{l}_k$ |
|---|---|---|---|
| 1 | $u_n - a$ | $(1,\ \mathbf{u} - a\mathbf{n},\ H - a u_n)$ | $\tfrac12\,(b_1 + u_n/a,\ -b_2\mathbf{u} - \mathbf{n}/a,\ b_2)$ |
| 2 | $u_n$ | $(1,\ \mathbf{u},\ \lvert\mathbf{u}\rvert^2/2)$ | $(1 - b_1,\ b_2\mathbf{u},\ -b_2)$ |
| 3 | $u_n$ | $(0,\ \mathbf{t}_1,\ \mathbf{u}\cdot\mathbf{t}_1)$ | $(-\mathbf{u}\cdot\mathbf{t}_1,\ \mathbf{t}_1,\ 0)$ |
| 4 | $u_n$ | $(0,\ \mathbf{t}_2,\ \mathbf{u}\cdot\mathbf{t}_2)$ | $(-\mathbf{u}\cdot\mathbf{t}_2,\ \mathbf{t}_2,\ 0)$ |
| 5 | $u_n + a$ | $(1,\ \mathbf{u} + a\mathbf{n},\ H + a u_n)$ | $\tfrac12\,(b_1 - u_n/a,\ -b_2\mathbf{u} + \mathbf{n}/a,\ b_2)$ |

An advected component $v > 5$ with specific value $s$ rides the acoustic and entropy waves, $r_k(v) = s$ for
$k = 1, 2, 5$, and has its own wave $\mathbf{e}_v$ at speed $u_n$: $\mathbf{r}_v = \mathbf{e}_v$,
$\mathbf{l}_v = \mathbf{e}_v - s\,\mathbf{e}_1$.

**Storage.** `el(k,:)` is the row $\mathbf{l}_k$, `er(:,k)` the column $\mathbf{r}_k$. Projection onto the
characteristic fields: `w(k) = sum(el(k,:) * q)`; back to conservative variables: `q(v) = sum(er(v,:) * w)`.

## The Roe average

$$
\tilde\rho = \sqrt{\rho_L \rho_R}, \qquad
\tilde\phi = \frac{\sqrt{\rho_L}\,\phi_L + \sqrt{\rho_R}\,\phi_R}{\sqrt{\rho_L} + \sqrt{\rho_R}}
\quad (\phi = \mathbf{u}, H, s_k), \qquad
\tilde a = \sqrt{(\gamma - 1)\left(\tilde H - \tfrac12 |\tilde{\mathbf{u}}|^2\right)}, \qquad
\tilde p = \tilde\rho\,\tilde a^2/\gamma,
$$

with the temperature of the average set to zero (it is not defined). `roe` is an auxiliary state, so
`ruth_euler_eigenvectors(nv, gamma, d, roe, el, er)` gives the Roe eigenvectors of a face.

## Verification

- `ruth_test_euler_system`, on 10,000 random states (density and pressure in [0.1, 10], velocity in [-2, 2]), in
  the three directions and for `nv` = 5, 6, 9, 10:
  - `L R = I`, each entry measured against the size of its summands: largest error 4.3e-16 (gate 1e-12);
  - `L F(q) = Λ L q`, which holds because the flux is homogeneous of degree one, $\mathbf{F} = A\mathbf{q}$: largest
    error 3.2e-16 (gate 1e-12);
  - `R Λ L` against central differences of the flux: largest error 3.6e-9 of the largest entry (gate 1e-6);
  - cyclic invariance: the flux and both eigenvector matrices in direction $d$ equal those in direction 1 of the
    state whose velocity is cyclically permuted, components permuted back: largest error at most 5.7e-14 of the
    largest entry over 200 runs (gate 1e-12). It is the check that sees eigenvectors transposed or rotated wrongly:
    a tangent basis of $z$ mis-rotated (a valid eigensystem, not the rotated image of $x$'s) leaves the three checks
    above at round-off and fails this one on exactly the 40,000 $z$ checks;
  - the Roe average of a state with itself is the state (density, velocity, total enthalpy, speed of sound, pressure,
    advected components): largest error at most 3.1e-15 of `max(1, |value|)` over 200 runs (gate 1e-12).

  Both last checks come from FLUME's unit test (`check_cyclic`, `check_roe`), which FLUME drops with the routines
  (szaghi/adam#167). A failing one prints its width, direction and state, the only way to replay a rare failure of an
  unseeded test.

  In single precision the same program measures 2.3e-7, 1.6e-7 and 2.4e-3, against 5e-4, 5e-4 and 2e-2, and the
  cyclic and Roe checks at most 3.1e-5 and 1.7e-6 over 200 runs, against 5e-4. It also
  compares every instance of each width with its run-time twin on 10,000 random pairs: 0 of 31,980,000 values differ
  bitwise, in double precision (gfortran, nvfortran, ifx) and in single (gfortran), the one check of the instances in
  single precision, where the FLUME comparison does not build.
- `ruth_test_adam_euler_system` compares every value with the frozen FLUME routine of the same width, on 10,000
  random pairs in the three directions, both forms (the run-time routines and the instances of the width, the latter
  called with FLUME's keywords): **0 of 63,760,000 values differ bitwise** (gfortran, double precision).
