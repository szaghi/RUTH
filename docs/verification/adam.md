# ADAM's kernels, frozen

RUTH's first release must reproduce FLUME's Riemann solvers operation for operation (decision D2 of
[issue #1](https://github.com/szaghi/RUTH/issues/1)): the regression gate is bitwise. A bitwise gate needs a fixed
reference, and ADAM keeps moving, so the reference is a copy of FLUME's sources, frozen at one commit.

## What is frozen

The pointwise physics of FLUME at ADAM commit
[`e47afa81`](https://github.com/szaghi/adam/commit/e47afa81c94b94d9193adff3895b02fcbc6bc3b7), directory
`src/app/flume/common/`, 15 files, byte for byte. The first copies were taken at
[`3532240738`](https://github.com/szaghi/adam/commit/3532240738920c89ea27e9b6f1c77c3de38ae4e6); the refresh to
`e47afa81` brings ADAM's mirror-exact MHD arithmetic (`mhd_sum3`, the left eigenvectors of `mhd_eigenvectors_core`,
`frame_hlld` of the ideal and the barotropic libraries: ADAM #138, #166) and the characteristic face routines, which
RUTH does not port. `e47afa81` is the last ADAM commit that still holds FLUME's own ideal-gas Euler body (afterwards
FLUME takes it from RUTH, below); the routines RUTH ports from it are byte-identical to the first copies.

| File | What it holds |
|---|---|
| `adam_flume_euler_library_body.INC` | ideal-gas Euler: conversions, flux, eigensystem, Roe average, LLF, HLL, HLLC, Einfeldt speeds |
| `adam_flume_euler_iso_library_body.INC` | the same for a gas with `P = P(rho)`, the equation of state through four hooks |
| `adam_flume_mhd_library.F90` | ideal MHD: conversions, flux, fast speed, eigensystem, frame, `mhd_sum3` |
| `adam_flume_mhd_riemann_library.F90` | ideal MHD LLF, HLL, HLLD; the GLM and EGLM wrappers; the Wu positivity backbone |
| `adam_flume_mhd_iso_library_body.INC` | the isothermal and barotropic MHD twins |
| `adam_flume_euler_library.F90`, `_ps_`, `_de_`, `_de_ps_` | the Euler body instantiated for 5, 9, 6 and 10 components |
| `adam_flume_euler_iso_library.F90`, `_baro_` | the barotropic Euler body with the isothermal and the tabulated equation of state |
| `adam_flume_mhd_iso_library.F90`, `_baro_` | the barotropic MHD body with the same two equations of state |
| `adam_flume_parameters.F90` | state indices, widths, solver names |
| `adam_flume_eos_tables_library.F90` | the barotropic tables the `_baro_` modules read |

They live twice in the repository:

- `notes/adam-reference/`, the record: the files, their `SHA256SUMS` and `ADAM_COMMIT`;
- `src/tests/adam_reference/`, the same files compiled by the test modes of `fobos` (R8P only: the `-r4` modes
  exclude them, because ADAM's kernels are written in `R8P`).

### PRISM's Maxwell routines

A second set, for Maxwell's equations ([the reference page](../reference/maxwell)), is frozen at ADAM commit
[`e47afa81`](https://github.com/szaghi/adam/commit/e47afa81c94b94d9193adff3895b02fcbc6bc3b7), directory
`src/app/prism/common/`, with its own `ADAM_COMMIT` and `SHA256SUMS`:

| File | Where | What it holds |
|---|---|---|
| `adam_prism_riemann_library.F90` | `notes/adam-reference/prism/` | the physical fluxes, LLF and the (defective, uncalled) HLL |
| `adam_prism_physics_object.F90` | `notes/adam-reference/prism/` | the state layout, `VAR_DX` … `VAR_BZ` |
| `adam_prism_parameters.F90` | `notes/adam-reference/prism/` and `src/tests/adam_reference/prism/` | `EPS0`, `MU0` |

Only the parameters are compiled. The library does not compile under `-std=f2018` (eight lines add a term with a
leading unary minus, `a + -b * c`, an extension) and it uses the physics module, whose dependencies (ADAM's INI parser
and MPI handler, FiNeR) RUTH cannot build. Its flux, adimensional flux and LLF are therefore copied line for line into
`src/tests/adam_open/ruth_test_prism_open.F90`, with those eight terms parenthesised as the extension parses them
(`a + (-b * c)`), and the six indices copied from the physics module; a `diff` of the three routines against the record
shows those eight lines and nothing else. So `prism/` is not mirrored file for file: the record has three files, the
compiled copy one, each with its own `SHA256SUMS`.

Nothing in either directory is edited. The check that they are what they claim to be:

```bash
(cd notes/adam-reference && sha256sum -c SHA256SUMS)               # 15 x OK
(cd notes/adam-reference/prism && sha256sum -c SHA256SUMS)         # 3 x OK
(cd src/tests/adam_reference/prism && sha256sum -c SHA256SUMS)     # 1 x OK
diff -r -x prism notes/adam-reference src/tests/adam_reference     # empty
```

## What guards the copies

`src/tests/ruth_test_adam_reference.F90` uses every frozen module and checks the consistency of each solver,
`F(q, q) = f(q)` to 1e-12 of the flux and state magnitudes, on 1,000 random admissible states and in the three
directions: nine models (Euler with 5, 6, 9 and 10 components, isothermal and barotropic Euler, ideal, isothermal and
barotropic MHD) by three solvers, 81,000 comparisons. It tests nothing of RUTH. It fails first if a copy is damaged
or compiled with the wrong widths, before a bitwise comparison against it could mislead.

## Refreshing the copies

ADAM changes these files from time to time (`plan-issue stale` on the plan issue lists the commits). A refresh is a
commit of its own: copy the files from the new commit, regenerate `SHA256SUMS` and `ADAM_COMMIT`, mirror them into
`src/tests/adam_reference/`, and rerun every bitwise gate. A port is never compared against a reference that changed
in the same commit.

## The equivalence, kernel by kernel

What RUTH has ported so far, and how each port is held to its frozen original (gfortran, double precision; nvfortran
`-fast` and ifx give the same counts):

| RUTH | FLUME (frozen) | Program | Values compared | Differing bitwise |
|---|---|---|---|---|
| `ruth_euler_conservative_to_auxiliary`, `_primitive_to_conservative`, `_flux`, `_eigenvalues`, `_eigenvectors`, `_roe_average`, and their instances `_nv5`, `_nv6`, `_nv9`, `_nv10` | the same routines of the Euler body, widths 5, 6, 9, 10 | `ruth_test_adam_euler_system` | 63,760,000 | 0 |
| `ruth_euler_speeds_einfeldt` | `compute_einfeldt_speeds` (private: opened by a test wrapper around the unchanged body), widths 5 and 10 | `ruth_test_adam_speeds` | 12,000,000 | 0 |
| `ruth_euler_llf`, `_hll`, `_hllc`, their `_waves` twins and `_speeds` cores | `compute_riemann_llf`, `_hll`, `_hllc`, widths 5, 6, 9, 10 | `ruth_test_adam` | 822,000,000 | 0 |
| `ruth_euler_iso_*`, `ruth_euler_baro_*` (system layer, LLF, HLL, HLLC, cores, dispatchers) | `adam_flume_euler_iso_library`, `adam_flume_euler_baro_library` (a three-segment table) | `ruth_test_adam_baro` | 514,000,000 | 0 |
| `ruth_mhd_*` system layer (conversions, fluxes, fast speed, eigensystems, face average, frame) | `adam_flume_mhd_library` | `ruth_test_mhd_system` | 1,949,000,000 | 0 |
| `ruth_mhd_llf`, `_hll`, `_hlld`, `ruth_mhd_riemann` | `mhd_riemann_llf`, `_hll`, `_hlld` (fallback flags equal, every HLLD branch taken) | `ruth_test_adam_mhd` | 144,000,000 | 0 |
| `ruth_mhd_glm_*`, `ruth_mhd_eglm_*`, the two backbones, their dispatchers | `mhd_glm_riemann_*`, `mhd_eglm_riemann_*`, `mhd_backbone_flux`, `mhd_eglm_backbone_flux` | `ruth_test_adam_glm` | 375,000,000 | 0 |
| `ruth_mhd_iso_*`, `ruth_mhd_baro_*` (system layer, solvers, GLM, backbone, dispatchers) | `adam_flume_mhd_iso_library`, `adam_flume_mhd_baro_library` (a three-segment table) | `ruth_test_adam_mhd_baro` | 1,674,000,000 | 0 |
| `ruth_maxwell_flux` (with PRISM's `EPS0`, `MU0`, and with 1, 1), `ruth_maxwell_llf`, `ruth_maxwell_riemann` (LLF) | PRISM's `compute_convective_fluxes_maxwell`, `_adim`, `compute_riemann_maxwell_llf` (with `lmax`), transcribed | `ruth_test_adam_maxwell` | 72,000,000 | 0 |

## In ADAM: FLUME's ideal-gas Euler models on RUTH

The kernels above are equal to ADAM's in isolation. [szaghi/adam#167](https://github.com/szaghi/adam/issues/167)
(RUTH's plan step 4.2) put them inside FLUME: the four ideal-gas Euler libraries (`euler`, `euler-de`, with or without
passive scalars: widths 5, 6, 9, 10) import RUTH's instances of their width under ADAM's names, and ADAM's own copies
are deleted ([the cookbook page](/cookbook/adam)). Measured on medooza, ADAM `develop` e47afa81 (A) against the same tree
on RUTH (B, RUTH 0842b02), both built clean (`iac_gnu`, gfortran 16.2; `iac_nvf`, nvfortran 26.9 with device LTO,
A30):

| Check | CPU | FNL (A30) |
|---|---|---|
| A against B, bit for bit, every FLUME regression case | 69 of 69 | 69 of 69 |
| A against B, the Riemann matrix: 12 variants of `sod-hllc` (widths 5, 6, 9, 10 by LLF, HLL, HLLC) and the LLF backbone of the positivity limiter at each width (`sinks-shu`) | 16 of 16 | 16 of 16 |
| FLUME's regression suite with B against its goldens | 69 PASS | 69 PASS |
| a planted sign error in ADAM's former HLL, the same matrix | the 4 HLL variants fail, the other 12 bitwise | |

The cost, B over A (the FNL face kernel per launch, one A30, 4 rounds alternating, spreads at most 0.22 %; the CPU
forest loop, 16 ranks, 3 rounds):

| Kernel | A30 | CPU node |
|---|---|---|
| flux splitting, width 5 (the eigensystem and the Roe average of every face) | 0.9996 | 1.016 |
| HLLC (`weno-riemann`), width 5 | 1.0007 | 1.013 |
| HLLC, width 10 | 1.0003 | |
| flux splitting, width 10 | 0.9994 | |

On the A30 the device link inlines RUTH's routines into FLUME's fused face kernels as it inlined ADAM's (the HLLC
kernel keeps its 244 and 255 registers). ADAM's CPU build has no link-time optimisation, so gfortran no longer inlines
the flux and the eigenvalues into ADAM's split routine (they now live in another module): the 1-2 % of the CPU column.
RUTH's run-time dispatcher in place of the named instance in the fused HLLC kernel (the id a run-time value) runs at
0.980 (width 5) and 0.989 (width 10) of the named instance, bitwise: in FLUME's kernel the dispatcher costs nothing.
The jobs and the record are in ADAM's issue and in its
[performance page](https://szaghi.github.io/adam/applications/flume/performance).

### All of FLUME and PRISM (the remaining wiring)

The second night of [szaghi/adam#167](https://github.com/szaghi/adam/issues/167) moved the rest: FLUME's isothermal and
barotropic Euler, ideal MHD (no cleaning, GLM, EGLM, the positivity backbones) and isothermal and barotropic MHD, and
PRISM's two Maxwell solvers. The isothermal and barotropic libraries keep thin bindings that evaluate FLUME's equation of
state and call RUTH's barotropic kernels (RUTH holds no equation of state, D5): the bindings of `ruth_test_adam_baro` and
`ruth_test_adam_mhd_baro`. ADAM keeps no Riemann solver in FLUME or PRISM. Before it, RUTH's frozen ADAM copies were
refreshed to ADAM e47afa81 and RUTH's MHD took ADAM's later arithmetic (`mhd_sum3`, the eigenvector core, the
mirror-exact HLLD frame), every bitwise test back at 0 differing.

ADAM `develop` 634b1c39 (A) against the same tree on this RUTH (B), medooza, clean builds:

| Check | CPU | FNL (A30) |
|---|---|---|
| A against B, the Riemann matrix (44 variants: ideal Euler, barotropic and isothermal Euler, ideal/GLM/EGLM/isothermal/barotropic MHD) | 44 of 44 | 44 of 44 |
| A against B, every FLUME regression case | 69 of 69 | 69 of 69 |
| A against B, every PRISM regression case | 29 of 29 (the PIC cases at one rank) | 23 bitwise; the 5 PIC cases differ A against A too, `rmf-weno` refused on FNL by design |
| FLUME's regression suite with B | 69 PASS | 69 PASS |

Cost on the A30 (B over A, per launch): MHD-GLM splitting 1.0011, isothermal MHD splitting 1.000, barotropic HLLC
0.972, barotropic GLM HLLD 1.004, **ideal MHD HLLD 1.035**: the same floating-point operations in both executables,
another instruction schedule; left to ADAM's owner (gate 3 %).
