---
layout: home

hero:
  name: RUTH
  text: "Two states in, one flux out: the Riemann problem, on every CPU and GPU"
  tagline: "Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems: Exact and approximate Riemann solvers for HPC, in modern Fortran: one pure, device-callable kernel per solver, the exact solution as the reference every approximate solver is tested against, no dynamic dispatch where the faces are swept."
  image:
    light: /logo.svg
    dark: /logo-dark.svg
    alt: "RUTH (Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems), two rice paddies, the ridge between them and water crossing it in madder"
  actions:
    - theme: brand
      text: Quick start
      link: /guide/quickstart
    - theme: alt
      text: Cookbook
      link: /cookbook/run-time-solver
    - theme: alt
      text: Reference
      link: /reference/euler
    - theme: alt
      text: API
      link: /api/
    - theme: alt
      text: Verification
      link: /verification/
    - theme: alt
      text: View on GitHub
      link: https://github.com/szaghi/RUTH

features:
  - icon:
      light: /icons/exact.svg
      dark: /icons/exact-dark.svg
      width: 44
      height: 44
    title: The exact solution as the reference
    details: "Toro's exact Riemann solver for the ideal-gas Euler equations, vacuum included: the star state, the sampled solution at any x/t and Godunov's flux. Every approximate solver is tested against it, and so is every new one."
    link: /reference/exact
    linkText: Exact solver
  - icon:
      light: /icons/bitwise.svg
      dark: /icons/bitwise-dark.svg
      width: 44
      height: 44
    title: Bitwise against a frozen reference
    details: "The Euler and MHD system layers and their solvers (LLF, HLL, HLLC, HLLD, GLM and EGLM, for the ideal and the barotropic gas) are compared value by value with a frozen reference implementation: none of the 5.6 billion values compared differs, under gfortran, nvfortran and ifx."
    link: /verification/adam
    linkText: Equivalence
  - icon:
      light: /icons/loops.svg
      dark: /icons/loops-dark.svg
      width: 44
      height: 44
    title: Called from inside your loops
    details: "Every kernel is pure, acc routine seq and omp declare target, compiled once for each of the widths 5, 6, 9 and 10 and once for any width; a run-time dispatcher costs at most 3 % of a static call. On an A30 the Euler solvers run at most at 1.012 of the time of the reference kernels."
    link: /reference/performance
    linkText: Performance
  - icon:
      light: /icons/layers.svg
      dark: /icons/layers-dark.svg
      width: 44
      height: 44
    title: Layered for any gas
    details: "Core kernels on each side's state and auxiliary state with no equation of state inside, speed kernels per equation of state, ideal-gas entry points on top. The systems: ideal and barotropic Euler, ideal and barotropic MHD with GLM and EGLM cleaning, Maxwell's equations; for Euler also HLLEM, Roe with two entropy fixes, a two-shock solver and two low-Mach HLLC."
    link: /reference/eos
    linkText: Equations of state
  - icon:
      light: /icons/scheme.svg
      dark: /icons/scheme-dark.svg
      width: 44
      height: 44
    title: Verified in a scheme
    details: "Each solver drives 1-D and 2-D Euler with SETH's WENO5, GIDEON's face derivatives and SELAH's SSP-RK3: fifth order on the vortex, Toro's five tests, configuration 3, positivity, x and y bitwise; the MHD solvers drive the Alfvén wave, Brio & Wu and Orszag–Tang. Host and GPU agree bitwise with FMA contraction off (the exact flux to 1e-13); golden files hold the numbers across compilers and releases."
    link: /verification/euler1d
    linkText: Euler 1-D
  - icon:
      light: /icons/cpu-gpu.svg
      dark: /icons/cpu-gpu-dark.svg
      width: 44
      height: 44
    title: Three compilers, CPU and GPU
    details: "gfortran, nvfortran and ifx, debug and optimised, double and single precision, plus the OpenACC build with device link-time optimisation; built with FoBiS or fpm. Every mutation run ends with every planted defect caught, 85 of 85 in the largest."
    link: /guide/installation
    linkText: Installation
---

<script setup>
import { VPTeamMembers } from 'vitepress/theme-without-fonts'

const authors = [
  {
    avatar: 'https://github.com/szaghi.png',
    name: 'Stefano Zaghi',
    title: 'Chief Yak Shaver & Serial Library Resurrector',
    desc: 'Named a library of Riemann solvers after a gleaner, then let it glean nothing but the two states left at a face.',
    links: [{ icon: 'github', link: 'https://github.com/szaghi' }],
  },
  {
    avatar: 'https://github.com/anthropics.png',
    name: 'Claude',
    org: 'Anthropic',
    orgLink: 'https://claude.ai',
    title: 'Omniscient Code Oracle & Tireless Rubber Duck',
    desc: "AI pair programmer, responsible for comparing billions of fluxes bit for bit and for running mutants all night so humans don't have to.",
  },
]
</script>

## Quick start

Each solver is one kernel on the two states at a cell face; the grid, the reconstruction and the loop over the faces
stay the caller's. Build the library and run the tests, or pull RUTH into your own project.

::: code-group

```bash [Build and test]
git clone https://github.com/szaghi/RUTH && cd RUTH
fobis fetch                                                   # PENF, and the test-only SETH, SELAH, GIDEON, FUNDAL
fobis build --mode static-gnu                                 # lib/gnu/static/libruth.a
fobis build --mode tests-gnu && bash scripts/run_tests.sh     # the 35 test programs
```

```bash [One-line installer]
# the latest release, built with FoBiS or fpm, installed under ~/.local
curl -fsSL https://github.com/szaghi/RUTH/releases/latest/download/install.sh | bash
```

```ini [FoBiS dependency]
# fobos of your project; then: fobis fetch && fobis build
[dependencies]
deps_dir = src/third_party
PENF     = https://github.com/szaghi/PENF :: branch=master   # RUTH's own dependency: fobis fetch is not transitive
RUTH     = https://github.com/szaghi/RUTH :: branch=main
```

```toml [fpm dependency]
# fpm.toml of your project
[dependencies]
RUTH = { git = "https://github.com/szaghi/RUTH", branch = "main" }
```

:::

The flux across a face in direction `d`, from the conservative states on its two sides:

```fortran
use ruth
real(R_P) :: qL(5), qR(5), f(5)   ! (rho, rho u, rho v, rho w, E)

call ruth_euler_hllc(nv=5, gamma=1.4_R_P, d=1, qL=qL, qR=qR, f=f)             ! HLLC
call ruth_euler_exact_flux(nv=5, gamma=1.4_R_P, d=1, qL=qL, qR=qR, f=f)       ! Godunov's flux, the exact solution
call ruth_euler_riemann(RUTH_EULER_SOLVER_HLL, 5, 1.4_R_P, 1, qL, qR, f)      ! the solver chosen at run time
```

The [cookbook](./cookbook/run-time-solver) chooses the solver at run time and picks the kernel to call; the
[reference](./reference/hll) lists every kernel, its arguments and its layers; the
[installation](./guide/installation) page has every build mode.

## Gallery

Every figure is a run of RUTH's own programs, drawn by `docs/scripts/make_doc_figures.py`; each title opens the page
that explains it, and the [verification catalogue](./verification/) lists every program.

**[The exact solution](./verification/exact)**: Sod's problem, the reference of every solver.

<img class="light-only" src="/verification/exact-test1-light.png" alt="The exact solution of Sod's problem: density, velocity, pressure and specific internal energy at t = 0.25"><img class="dark-only" src="/verification/exact-test1-dark.png" alt="The exact solution of Sod's problem: density, velocity, pressure and specific internal energy at t = 0.25">

**[In a scheme](./verification/euler1d)**: the left blast wave at 200 cells, first and fifth order against the exact
solution.

<img class="light-only" src="/verification/euler1d-test3-light.png" alt="Toro's test 3, the left blast wave, at 200 cells: first and fifth order against the exact solution"><img class="dark-only" src="/verification/euler1d-test3-dark.png" alt="Toro's test 3, the left blast wave, at 200 cells: first and fifth order against the exact solution">

**[In two dimensions](./verification/euler2d)**: Lax and Liu's configuration 3 at fifth order, every stage
admissible.

<img class="light-only" src="/verification/euler2d-config3-light.png" alt="Lax and Liu's configuration 3 at t = 0.3, fifth order, density contours"><img class="dark-only" src="/verification/euler2d-config3-dark.png" alt="Lax and Liu's configuration 3 at t = 0.3, fifth order, density contours">

## Authors

<VPTeamMembers size="medium" :members="authors" />

Contributions are welcome: see [Contributing](./guide/contributing).

## License

RUTH is available under your choice of license:

| License | SPDX | File |
|---|---|---|
| GNU General Public License v3 | `GPL-3.0-or-later` | [LICENSE.gpl3.md](https://github.com/szaghi/RUTH/blob/main/LICENSE.gpl3.md) |
| BSD 2-Clause | `BSD-2-Clause` | [LICENSE.bsd-2.md](https://github.com/szaghi/RUTH/blob/main/LICENSE.bsd-2.md) |
| BSD 3-Clause | `BSD-3-Clause` | [LICENSE.bsd-3.md](https://github.com/szaghi/RUTH/blob/main/LICENSE.bsd-3.md) |
| MIT | `MIT` | [LICENSE.mit.md](https://github.com/szaghi/RUTH/blob/main/LICENSE.mit.md) |

© [Stefano Zaghi](https://github.com/szaghi)
