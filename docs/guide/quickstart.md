# Quick Start

```fortran
use ruth, only : I4P, R_P, ruth_euler_exact_flux

real(R_P) :: qL(5), qR(5), f(5)   ! conservative states (rho, rho u, rho v, rho w, E), the flux
! ... fill qL and qR ...
call ruth_euler_exact_flux(nv=5, gamma=1.4_R_P, d=1, qL=qL, qR=qR, f=f)   ! Godunov's flux across an x face
```

Everything comes through `use ruth`: the working kinds, the [state layout](./conventions), the
[Euler system layer](../reference/euler) and the [exact solver](../reference/exact). The approximate solvers (LLF,
HLL, HLLC) come with phase 3 of the plan.

## Tests

```bash
fobis fetch
fobis build --mode tests-gnu && bash scripts/run_tests.sh
fobis build --mode tests-gnu-r4 && bash scripts/run_tests.sh --exe-dir exe-r4   # single precision
fobis rule --ex makecoverage-analysis   # what CI runs: coverage into docs/public/coverage.json
```
