# Quick Start

```fortran
use ruth, only : R_P, RUTH_EULER_SOLVER_HLLC, ruth_euler_exact_flux, ruth_euler_hllc, ruth_euler_hllc_nv5, &
                 ruth_euler_riemann

real(R_P) :: qL(5), qR(5), f(5)   ! conservative states (rho, rho u, rho v, rho w, E), the flux
! ... fill qL and qR ...
call ruth_euler_exact_flux(nv=5, gamma=1.4_R_P, d=1, qL=qL, qR=qR, f=f)   ! Godunov's flux across an x face
call ruth_euler_hllc(nv=5, gamma=1.4_R_P, d=1, qL=qL, qR=qR, f=f)         ! HLLC, any width
call ruth_euler_hllc_nv5(gamma=1.4_R_P, d=1, qL=qL, qR=qR, f=f)           ! HLLC, the width fixed at compile time
call ruth_euler_riemann(RUTH_EULER_SOLVER_HLLC, 5, 1.4_R_P, 1, qL, qR, f)  ! the solver chosen at run time
```

Everything comes through `use ruth`: the working kinds, the [state layout](./conventions), the
[Euler system layer](../reference/euler), the [exact solver](../reference/exact), the [wave speeds](../reference/speeds)
and [LLF, HLL and HLLC](../reference/hll) with their [run-time dispatcher](../cookbook/run-time-solver).

## Tests

```bash
fobis fetch
fobis build --mode tests-gnu && bash scripts/run_tests.sh
fobis build --mode tests-gnu-r4 && bash scripts/run_tests.sh --exe-dir exe-r4   # single precision
fobis rule --ex makecoverage-analysis   # what CI runs: coverage into docs/public/coverage.json
```
