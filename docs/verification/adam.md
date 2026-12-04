# ADAM's kernels, frozen

RUTH's first release must reproduce FLUME's Riemann solvers operation for operation (decision D2 of
[issue #1](https://github.com/szaghi/RUTH/issues/1)): the regression gate is bitwise. A bitwise gate needs a fixed
reference, and ADAM keeps moving, so the reference is a copy of FLUME's sources, frozen at one commit.

## What is frozen

The pointwise physics of FLUME at ADAM commit
[`3532240738`](https://github.com/szaghi/adam/commit/3532240738920c89ea27e9b6f1c77c3de38ae4e6), directory
`src/app/flume/common/`, 15 files, byte for byte:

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

Nothing in either directory is edited. The check that they are what they claim to be:

```bash
cd notes/adam-reference && sha256sum -c SHA256SUMS   # 15 x OK
diff -r notes/adam-reference src/tests/adam_reference # empty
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
