<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)"  srcset="docs/public/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="docs/public/logo.svg">
  <img src="docs/public/logo.svg" alt="RUTH, two rice paddies, the ridge between them and water crossing it in madder" width="320">
</picture>

#### *Two states in, one flux out: the Riemann problem, on every CPU and GPU*

### **R**iemann solvers and **U**pwind fluxes for **T**wo-state **H**yperbolic problems

> Exact and approximate Riemann solvers for HPC, in modern Fortran: one `pure`, device-callable kernel per solver, the
> exact solution as the reference every approximate solver is tested against, no dynamic dispatch where the faces are
> swept. The Riemann solvers of [ADAM](https://github.com/szaghi/adam), and the successor of FORESEER.

[![Version](https://img.shields.io/github/v/release/szaghi/RUTH?label=version)](https://github.com/szaghi/RUTH/releases)
[![CI](https://github.com/szaghi/RUTH/actions/workflows/ci.yml/badge.svg)](https://github.com/szaghi/RUTH/actions/workflows/ci.yml)
[![Matrix](https://github.com/szaghi/RUTH/actions/workflows/matrix.yml/badge.svg)](https://github.com/szaghi/RUTH/actions/workflows/matrix.yml)
[![Fortran](https://img.shields.io/badge/Fortran-modern-734f96?logo=fortran&logoColor=white)](https://fortran-lang.org/)
[![License: GPL v3](https://img.shields.io/badge/license-GPL%20v3-blue)](LICENSE.gpl3.md)
[![License: BSD-2](https://img.shields.io/badge/license-BSD--2--Clause-blue)](LICENSE.bsd-2.md)
[![License: BSD-3](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE.bsd-3.md)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE.mit.md)

<div>
<table>
<tr>
<td><b>🌊 The exact solution as the reference</b><br><sub>Toro's exact Riemann solver for the ideal-gas Euler equations, vacuum included: the star state, the sampled solution at any <code>x/t</code> and Godunov's flux. Every approximate solver is tested against it, and so is every new one. <a href="https://szaghi.github.io/RUTH/reference/exact">Exact solver</a></sub></td>
<td><b>🎯 FLUME's solvers, bit for bit</b><br><sub>LLF, HLL and HLLC with Einfeldt's and Batten's speeds, and the Euler system layer (conversions, physical flux, eigenvectors, Roe average): ADAM's arithmetic operation for operation, 0 of 1,092,000,000 values different from ADAM's frozen kernels under gfortran, nvfortran and ifx. <a href="https://szaghi.github.io/RUTH/reference/hll">LLF, HLL, HLLC</a> · <a href="https://szaghi.github.io/RUTH/verification/adam">Equivalence</a></sub></td>
</tr>
<tr>
<td><b>⚡ Called from inside your loops</b><br><sub>Every kernel is <code>pure</code>, <code>!$acc routine seq</code> and <code>!$omp declare target</code>, compiled once per width ADAM uses (5, 6, 9, 10 components) and once for any width; a run-time dispatcher costs nothing measurable. On an A30 every solver runs at most at 1.012 of the time of ADAM's own. <a href="https://szaghi.github.io/RUTH/reference/performance">Performance</a> · <a href="https://szaghi.github.io/RUTH/cookbook/run-time-solver">Run-time choice</a></sub></td>
<td><b>🧭 Layered for any gas</b><br><sub>Core kernels on each side's state and auxiliary state with no equation of state inside, speed kernels per equation of state, ideal-gas entry points on top: the barotropic and MHD solvers of ADAM come next on the same core. <a href="https://szaghi.github.io/RUTH/reference/speeds">Wave speeds</a></sub></td>
</tr>
<tr>
<td><b>🔬 Verified in a scheme</b><br><sub>Each solver drives 1-D and 2-D Euler with SETH's WENO5, GIDEON's face derivatives and SELAH's SSP-RK3: fifth order on the vortex, Toro's five tests, configuration 3, positivity, x and y bitwise. Host and GPU agree bitwise; a golden file holds the numbers across compilers and releases. <a href="https://szaghi.github.io/RUTH/verification/euler1d">Euler 1-D</a> · <a href="https://szaghi.github.io/RUTH/verification/euler2d">Euler 2-D</a></sub></td>
<td><b>🧰 Three compilers, CPU and GPU</b><br><sub>gfortran, nvfortran and ifx, debug and optimised, double and single precision, plus the OpenACC build with device link-time optimisation; built with FoBiS or fpm. Mutation runs catch every planted defect, 55 of 55 in the last. <a href="https://szaghi.github.io/RUTH/guide/installation">Installation</a> · <a href="https://szaghi.github.io/RUTH/verification/mutation">Mutation testing</a></sub></td>
</tr>
</table>
</div>

**[Full documentation](https://szaghi.github.io/RUTH/)**: [start](https://szaghi.github.io/RUTH/guide/) · [cookbook](https://szaghi.github.io/RUTH/cookbook/run-time-solver) · [reference](https://szaghi.github.io/RUTH/reference/euler) · [verification](https://szaghi.github.io/RUTH/verification/adam) · [API](https://szaghi.github.io/RUTH/api/)

</div>

---

## Quick start

```bash
git clone https://github.com/szaghi/RUTH && cd RUTH
fobis fetch                                                   # PENF, and the test-only SETH, SELAH, GIDEON, FUNDAL
fobis build --mode static-gnu                                 # lib/gnu/static/libruth.a
fobis build --mode tests-gnu && bash scripts/run_tests.sh     # the 16 test programs
```

as a FoBiS dependency, in the `fobos` of your project (then `fobis fetch && fobis build`):

```ini
[dependencies]
deps_dir = src/third_party
PENF     = https://github.com/szaghi/PENF :: branch=master   # RUTH's own dependency: fobis fetch is not transitive
RUTH     = https://github.com/szaghi/RUTH :: branch=main
```

Exclude `RUTH/notes/`, `RUTH/src/tests/` and `RUTH/src/bench/` from your build: they hold frozen copies of ADAM's
modules under ADAM's names, the reference of RUTH's bitwise tests. Or as an fpm dependency, in your `fpm.toml`:

```toml
[dependencies]
RUTH = { git = "https://github.com/szaghi/RUTH", branch = "main" }
```

The flux across a face in direction `d`, from the conservative states on its two sides:

```fortran
use ruth
real(R_P) :: qL(5), qR(5), f(5)   ! (rho, rho u, rho v, rho w, E)

call ruth_euler_hllc(nv=5, gamma=1.4_R_P, d=1, qL=qL, qR=qR, f=f)             ! HLLC
call ruth_euler_exact_flux(nv=5, gamma=1.4_R_P, d=1, qL=qL, qR=qR, f=f)       ! Godunov's flux, the exact solution
call ruth_euler_riemann(RUTH_EULER_SOLVER_HLL, 5, 1.4_R_P, 1, qL, qR, f)      ! the solver chosen at run time
```

The [reference](https://szaghi.github.io/RUTH/reference/hll) lists every kernel, its arguments and its layers; the
[plan](https://github.com/szaghi/RUTH/issues/1) is the roadmap.

## Authors

**[Stefano Zaghi](https://github.com/szaghi)** · stefano.zaghi@gmail.com
> *Chief Yak Shaver & Serial Library Resurrector* — wrote FORESEER, then took its Riemann solvers back out of ADAM so that every solver of the family has one source

**[Claude](https://claude.ai)** (Anthropic)
> *Omniscient Code Oracle & Tireless Rubber Duck* — AI pair programmer, responsible for proving every kernel bitwise against ADAM's and for running mutants all night so humans don't have to

## License

RUTH is available under your choice of license:

| License | SPDX | File |
|---|---|---|
| GNU General Public License v3 | `GPL-3.0-or-later` | [LICENSE.gpl3.md](LICENSE.gpl3.md) |
| BSD 2-Clause | `BSD-2-Clause` | [LICENSE.bsd-2.md](LICENSE.bsd-2.md) |
| BSD 3-Clause | `BSD-3-Clause` | [LICENSE.bsd-3.md](LICENSE.bsd-3.md) |
| MIT | `MIT` | [LICENSE.mit.md](LICENSE.mit.md) |

© [Stefano Zaghi](https://github.com/szaghi)
