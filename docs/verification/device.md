# Host against device

Every RUTH kernel is meant to run inside a caller's device loop, so the device must compute what the host computes.
`src/tests/ruth_test_device.F90` calls each kernel in an `!$acc parallel loop` and in a host loop on the same 100,000
random pairs (`nv` = 10, three directions) and compares the results (plan step 3.4).

| Kernel | `tests-nvf-oac-lto --varset nofma` (FMA off) | `tests-nvf-oac-lto` (FMA on, ADAM's production flags) |
|---|---|---|
| conversions, physical flux, eigenvectors, Einfeldt's speeds | bitwise | bitwise |
| LLF, HLL, HLLC, the dispatcher | bitwise | bitwise |
| the exact solver's Godunov flux | 3.3e-14 of the flux (18,136 values differ) | 1.9e-14 of the flux |

RTX 4070 (device 1), nvfortran 26.9, 2026-11-30. Gates: with `nofma` every kernel bitwise except the exact flux, which
agrees to 1e-13; without it every kernel to 1e-13.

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
