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
