# Verification catalogue

Every program in `src/tests/` and `src/tests/harness/`, with what it checks and where it builds. Unless a program is
marked "R8P only", it builds in every `tests-*` mode. The R8P-only programs compare against the frozen copies of ADAM's
kernels (R8P) and are excluded from the `-r4` modes. The harness programs are built only in the CPU test modes,
because SETH, SELAH and GIDEON are test-only dependencies. `fpm test` runs the programs listed in `fpm.toml`.

## Equivalence with FLUME (bitwise, R8P only)

| Program | Checks | Page |
|---|---|---|
| `ruth_test_adam_reference` | the frozen copies build, link, and give $F(q, q) = f(q)$ | [ADAM's kernels](./adam) |
| `ruth_test_layout` | the state layout is FLUME's, index by index | [ADAM's kernels](./adam) |
| `ruth_test_adam_euler_system` | the Euler system layer and its instances, bit for bit | [ADAM's kernels](./adam) |
| `ruth_test_adam_speeds` | Einfeldt's speeds, bit for bit | [ADAM's kernels](./adam) |
| `ruth_test_adam` | Euler LLF, HLL, HLLC, their twins and cores, widths 5, 6, 9, 10 | [ADAM's kernels](./adam) |
| `ruth_test_adam_baro` | barotropic Euler: isothermal and table gas, system layer, solvers, cores, dispatchers; the slot flux $+0$ | [Equations of state](../reference/eos) |
| `ruth_test_mhd_system` | the MHD system layer, bit for bit; the rotation invariance MV-4 | [MHD system](../reference/mhd) |
| `ruth_test_adam_mhd` | MHD LLF, HLL, HLLD and the dispatcher; fallback flags equal; every HLLD branch taken (probe `adam_open/ruth_test_mhd_probe`) | [MHD solvers](../reference/hlld) |
| `ruth_test_adam_glm` | GLM and EGLM solvers, the two Wu backbones, dispatchers; equal states give the physical flux | [GLM, EGLM](../reference/glm) |
| `ruth_test_adam_mhd_baro` | isothermal and barotropic MHD: system layer, solvers, GLM, backbone, dispatchers | [MHD solvers](../reference/hlld) |
| `ruth_test_adam_maxwell` | the Maxwell flux (PRISM's dimensional and adimensional models) and LLF, named and dispatched, against PRISM's routines (ADAM e47afa81, transcribed: see the page) | [Maxwell's equations](../reference/maxwell) |

## Properties of the kernels

| Program | Checks | Page |
|---|---|---|
| `ruth_test_kinds` | the working kinds reach a client through `use ruth` | |
| `ruth_test_euler_system` | the Euler system layer is an eigensystem of its flux; cyclic invariance; the Roe average | [Euler system](../reference/euler) |
| `ruth_test_exact` | the exact Riemann solver is exact (Toro's five tests, vacuum, every wave in its place) | [The exact solver](./exact) |
| `ruth_test_speeds` | the wave-speed kernels | [Wave speeds](../reference/speeds) |
| `ruth_test_euler_fluxes` | LLF, HLL, HLLC, HLLEM, the two-shock solver: consistency, mirror symmetry, exact contacts, Toro's five tests | [LLF, HLL, HLLC, HLLEM](../reference/hll) |
| `ruth_test_roe` | Roe with Harten's and Harten and Hyman's fixes: exact shocks, entropy fluxes at a sonic point, the HLL fallback; HLLEM with Roe's speeds is Roe | [Roe](../reference/roe) |
| `ruth_xfail_roe_nofix` | expected failure: Roe without a fix is not an entropy flux at a sonic point | [Roe](../reference/roe) |
| `ruth_test_lowmach` | Thornber's and Chen's corrections: momentum dissipation linear in the Mach number, HLLC's constant; equal to HLLC above Mach 1 | [Low-Mach HLLC](../reference/low-mach) |
| `ruth_test_hllc_fast` | the tuned HLLC twin against the verbatim HLLC, widths 5, 6, 7, 9, 10, $10^6$ pairs | [Performance](../reference/performance) |
| `ruth_test_mhd_properties` | R8P only (FLUME's tolerances). The MHD system layer is an eigensystem of its flux: `L R = I`, the 7x7 core against the finite-difference Jacobian, the GLM block, conversions, the face average, GLM cyclic invariance, the degenerate states, EGLM, the accuracy of $\alpha_f$, $\alpha_s$ against quadruple precision (FLUME's MV-0, szaghi/adam#176) | [MHD system](../reference/mhd) |
| `ruth_test_mhd_solver_properties` | R8P only. MHD LLF, HLL, HLLD with and without GLM, EGLM: consistency, HLLD exact on isolated contacts, tangential and rotational discontinuities, bitwise cyclic invariance, first-order positivity of LLF and HLL, EGLM = GLM at $\psi = 0$ bitwise (FLUME's RV-0, szaghi/adam#176); the HLLD wave fan (`ruth_mhd_hlld_fan`): it rebuilds the HLLD flux and its integral equals HLL's | [MHD solvers](../reference/hlld) |
| `ruth_test_mhd_mirror` | R8P only. MHD, GLM, EGLM and isothermal LLF, HLL, HLLD: the flux of the mirrored pair is the mirrored flux, bit for bit where FMA contraction is off (gfortran; the OpenACC modes with `--varset nofma`), within `TOL_MIRROR_HLLC` with it on, four mirrors, 2-D and 3-D states (FLUME's mirror test, szaghi/adam#176) | [MHD system](../reference/mhd) |
| `ruth_test_dispatch` | the Euler dispatcher gives its solver's flux, bit for bit; an unknown id gives NaN | [Run-time solver](../cookbook/run-time-solver) |
| `ruth_test_dispatch_phase5` | the eight dispatchers of phase 5: each id gives the named solver, an unknown id gives NaN | |
| `ruth_test_maxwell` | Maxwell: the eigensystem, consistency, HLL($-c$, $c$) = LLF($c$) to roundoff, Godunov's flux on the transverse components and $-c[q_n]/2$ on the normal ones, cyclic invariance, the dispatcher | [Maxwell's equations](../reference/maxwell) |
| `ruth_test_device` | Euler kernels: host against device (`--varset nofma`: bitwise) | [Host against device](./device) |
| `ruth_test_device_phase5` | the 25 kernels of phase 5: host against device | [Host against device](./device) |
| `ruth_test_device_phase6` | the phase-6 kernels: host against device (`--varset nofma`: bitwise but HLLEM and the two-shock solver) | [Host against device](./device) |
| `ruth_test_device_maxwell` | the Maxwell kernels and their dispatcher: host against device (`--varset nofma`: bitwise) | [Host against device](./device) |
| `ruth_test_amos` | Euler, 8-wave MHD, 9-wave GLM/EGLM and Maxwell consistency against [AMOS](https://github.com/szaghi/AMOS) 3-D states; rotated Becker fast-MHD shock Rankine-Hugoniot jumps and HLLD wave-fan integral; fused cross-library OpenACC LTO host against device (`R8P` and `R4P`, Clenshaw bitwise under `--varset nofma`) | [Host against device](./device) |
| `ruth_test_golden` | Euler fluxes against `golden/ruth_golden_v1.txt` | [Golden values](./golden) |
| `ruth_test_golden_phase5` | phase-5 fluxes and HLLD's flag against `golden/ruth_golden_phase5_v1.txt` | [Golden values](./golden) |

## Integration harness (CPU test modes)

| Program | Checks | Page |
|---|---|---|
| `ruth_vv_euler1d` | smooth wave orders 1 and 5; Toro's five tests against the exact solution | [Euler 1D](./euler1d) |
| `ruth_vv_euler2d` | 2D Euler at fifth order | [Euler 2D](./euler2d) |
| `ruth_vv_baro1d` | isothermal shear wave orders 1 and 5; isothermal shock tube | [Barotropic Euler, MHD](./phase5-harness) |
| `ruth_vv_mhd1d` | circularly polarised Alfvén wave orders 1 and 5; Brio & Wu | [Barotropic Euler, MHD](./phase5-harness) |
| `ruth_vv_mhd2d` | Orszag–Tang: admissibility, conservation, GLM lowers div B | [Barotropic Euler, MHD](./phase5-harness) |
| `ruth_vv_amos3d` | 3D fifth-order convergence across all 10 Euler fluxes, 8-wave MHD, 9-wave non-solenoidal GLM telegraph, and oblique 3D Maxwell against AMOS; SELAH `st%stage_time(k)` third-order temporal forcing | [3D fifth-order with AMOS](./amos3d) |
| `ruth_vv_riemann` | samples the exact solution of Toro's tests for the figures (no gate) | [The exact solver](./exact) |

Support modules: `ruth_test_parameters` (tolerances and budgets per kind) and `ruth_test_random` (seeded random
inputs; `RUTH_TEST_SEED` overrides the seed).

The suite's power to catch defects is measured by [mutation testing](./mutation).

Inside ADAM the same kernels are checked by ADAM's own programs, whole runs A against B: every FLUME regression case
and a matrix of every ideal-gas model with every solver, bitwise on the CPU and on an A30
([in ADAM](./adam#in-adam-flume-s-ideal-gas-euler-models-on-ruth)).
