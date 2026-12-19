# Host against device

Every RUTH kernel is meant to run inside a caller's device loop, so the device must compute what the host computes.
`src/tests/ruth_test_device.F90` calls each kernel in an `!$acc parallel loop` and in a host loop on the same 100,000
random pairs (`nv` = 10, three directions) and compares the results (plan step 3.4). The instances of the system
layer that FLUME calls in its face kernels (szaghi/RUTH#2) are there at widths 10 and 5, width 5 on the Euler
components of the same states: 5 is the one width compiled with its advected loops removed, 10 the widest, and 6 and
9 compile the same source as 10 with another constant.

| Kernel | `tests-nvf-oac-lto --varset nofma` (FMA off) | `tests-nvf-oac-lto` (FMA on, ADAM's production flags) |
|---|---|---|
| conversions, physical flux, left eigenvectors, Einfeldt's speeds | bitwise | bitwise |
| LLF, HLL, HLLC, the dispatcher | bitwise | bitwise |
| the instances of widths 10 and 5: both conversions, flux, left eigenvectors, eigenvalues, Roe average | bitwise | bitwise |
| the instances' right eigenvectors, widths 10 and 5 | bitwise | 2.2e-16 (52,106 values differ at each width) |
| the exact solver's Godunov flux | 3.3e-14 of the flux (18,136 values differ) | 1.9e-14 of the flux |

RTX 4070 (device 1), nvfortran 26.9, 2026-11-30, the instances 2026-12-03; the instances also on an A30 with
`nofma` (`--varset iac,nofma`), bitwise. Gates: with `nofma` every kernel bitwise except the exact flux, which agrees
to 1e-13; without it every kernel to 1e-13. With FMA on, host and device contract differently, and the right
eigenvectors are where it shows (the run-time right eigenvectors were not in the test before the instances were).

**Why the exact flux cannot be bitwise.** Its star pressure comes from powers with real exponents, `(p/p_K)^{(γ-1)/(2γ)}`,
which the device's and the host's math libraries compute without correct rounding and differently in the last bits;
the Newton iteration, stopped at a relative change of 1e-12, ends on iterates a few ulps apart. Turning FMA off does
not change libraries. The approximate solvers use only `+ − × ÷` and `sqrt`, which are correctly rounded on both sides.

```bash
fobis build --mode tests-nvf-oac-lto --varset nofma && CUDA_VISIBLE_DEVICES=1 exe/ruth_test_device
```

`--varset nofma` adds `-gpu=…,nofma -Mnofma -DRUTH_NOFMA` to the OpenACC LTO mode (SETH's varset of the same name). In a
host build the "device" loop runs on the host, and the test is trivially bitwise.

**A device pitfall the test caught.** Passing a strided section, `dev(:,i,:)`, to an explicit-shape dummy inside the
device loop makes a copy-in/copy-out temporary, which device code takes from the device heap: 100,000 threads exhausted
it (`DEVICE FORTRAN ALLOCATION FAILED`). The test stores each pair's results contiguously, `dev(:,:,i)`. RUTH's kernels
pass only contiguous sections (`q(1:nv)`, `roe(1:nv+3)`) and size their local states by `RUTH_NV_MAX`.

## Phase 5: barotropic Euler and MHD (G5)

`ruth_test_device_phase5` applies the same method to the 25 kernels of phase 5: isothermal Euler LLF, HLL, HLLC; the
caller-EOS HLLC; the barotropic eigenvectors; the MHD conversion, flux, eigenvectors, fast speed, LLF, HLL, HLLD,
GLM- and EGLM-HLLD and the two Wu backbones; isothermal and caller-EOS MHD HLLD; isothermal GLM-HLLD and backbone; and
three dispatchers. Each solver writes HLLD's fallback flag as an output value (0 or 1), so a branch flipped by FMA
contraction fails the comparison. The pressures and sound speeds of the caller-EOS kernels (the polytrope
$P = \rho^{1.4}$) are computed on the host and passed in, so no math library's `pow` enters the comparison. The
inputs are 100,000 random pairs in the three directions.

| Device | Build | Result |
|---|---|---|
| RTX 4070 (cc89) | `tests-nvf-oac-lto --varset nofma` | **bitwise**, 25 of 25 kernels |
| RTX 4070 (cc89) | `tests-nvf-oac-lto` (FMA on) | every kernel within $10^{-13}$, no fallback flag flipped |
| host builds (gnu, gnu-r4, nvf, intel) | | bitwise (the loop runs on the host) |

## Phase 6 (G6)

`ruth_test_device_phase6` runs HLLEM, the two-shock solver, Roe with each fix (its fallback flag one of the outputs),
the two low-Mach HLLC variants and the tuned HLLC at widths 5 and 10 on 100,000 random pairs of width 10, three
directions.

| Device | Build | Result |
|---|---|---|
| RTX 4070 (cc89) | `tests-nvf-oac-lto --varset nofma` | **bitwise**: Roe (each fix), Thornber, APC, the tuned HLLC; within $10^{-13}$: HLLEM (3.4e-14), the two-shock solver (5.4e-15) |
| RTX 4070 (cc89) | `tests-nvf-oac-lto` (FMA on) | every kernel within $10^{-13}$, no fallback flag flipped |
| A30 (cc80, medooza job 1371480) | `tests-nvf-oac-lto --varset iac,nofma` | the same as the RTX 4070, to the count of differing values; the suite 27/27 |
| A30 | `--varset iac` (FMA on) | every kernel within $10^{-13}$, no fallback flag flipped; the suite 27/27 |

Two kernels are not bitwise under `nofma`. The two-shock solver's rarefaction branch calls the math library's `pow`,
which host and device libraries may round differently. HLLEM differs in 667,985 values by up to 3.4e-14, and the cause
is not identified: Roe's kernel shares the eigensystem and the strengths' dot products and is bitwise. The counts are
the same on the RTX 4070 and the A30, which points at the host side of the comparison rather than the device. Their envelope
($10^{-13}$) was set after the measurement.

**The defect this test found.** Its first run on the RTX 4070 stopped with `DEVICE FORTRAN ALLOCATION FAILED`. HLLEM
and Roe passed an $n_v \times n_v$ section of a larger local array (`el(1:nv,1:nv)`, sized by `RUTH_NV_MAX`) to the
eigenvectors' explicit-shape dummies: a non-contiguous actual, copied through the device heap, which overflowed. On an
A30 the same kernels did not stop but ran at 512 and 577 ns per face against 0.8 for HLLC. The kernels now pass the
first element of a contiguous work array (sequence association); on the A30 they cost 2.0 and 1.7 ns per face.

## Maxwell's equations

`ruth_test_device_maxwell` runs the flux, LLF, HLL, the HLL core on random outer speeds and the dispatcher (both ids,
and an unknown one whose NaN is compared as bits) on 100,000 random pairs, each with its own medium, three directions.

| Device | Build | Result |
|---|---|---|
| RTX 4070 (cc89, GPU 1) | `tests-nvf-oac-lto --varset nofma` | **bitwise**, 7 of 7 kernels; the suite 30/30 |
| RTX 4070 (cc89, GPU 1) | `tests-nvf-oac-lto` (FMA on) | **bitwise**, 7 of 7 kernels (the gate allows $10^{-13}$); the suite 30/30 |
| host builds (gnu, gnu-r4, nvf, intel) | | bitwise (the loop runs on the host) |

## Cross-library inlining with AMOS (`ruth_test_amos`)

`src/tests/ruth_test_amos.F90` calls [AMOS](https://github.com/szaghi/AMOS)'s `pure` `!$acc routine seq` reference kernels directly inside the same `!$acc parallel loop` as RUTH's Euler, 8-wave MHD, 9-wave GLM/EGLM, and Maxwell solvers (`R8P` and `R4P`, `fpm test` via `[dev-dependencies]`, and FoBiS OpenACC LTO modes while `libruth.{a,so}` remains pure `PENF`):

- **Algebraic Clenshaw + RUTH path (`1,024` pairs $\times$ `3` directions):** `amos_ode_bl_state` and `amos_ode_mhd_state` fused with `ruth_euler_hllc`, `ruth_euler_hllc_fast_nv5`, `ruth_euler_riemann`, `ruth_mhd_hlld`, `ruth_mhd_glm_hlld`, and `ruth_mhd_eglm_hlld` match **bitwise** (`0` differing bits, RTX 4070 `cc89`) under `tests-nvf-oac-lto --varset nofma`, and within `1.97e-15` (`2,593` values differing by FMA contraction) with FMA on.
- **Transcendental MMS/EM + RUTH path (`256` 3-D points $\times$ `3` directions):** `amos_mms_ns_periodic_state`, `amos_mms_mhd_state` (`AMOS_MHD_MMS_GLM_TELEGRAPH`), and `amos_em_pec_cavity_coil_state` fused with RUTH's solvers agree within `1.48e-15` (`--varset nofma`) and `1.31e-15` (FMA on) on the RTX 4070, well inside the $60\,\epsilon$ gate across `R8P` and `R4P` (reflecting 1–2 ULP differences between host `libm` and CUDA device `sin`/`cos`).

**An `nvfortran 26.9` defect this test caught (fixed upstream in AMOS `2c78dfe`).** On its first device LTO build, declaring local `type(amos_params_t)` variables (when that derived type still carried Fortran default component initializers) inside two distinct `!$acc routine seq` procedures of the same translation unit made `nvfortran -acc -gpu=cc89,lto` emit two global static-initializer definitions with the same LLVM symbol (`@_st_<hash>__amos_parameters_12`), failing `nvnvvmd` (`parse forward reference and definition of global have different types`). AMOS `2c78dfe` removed the default component initializers from `amos_params_t` (leaving `amos_default_params()` as the sole device-callable initializer), and `ruth_test_amos` now exercises both `copyin` host parameters and procedure-local `amos_params_t` variables inside both `!$acc routine seq` routines, bitwise under `--varset nofma`.
