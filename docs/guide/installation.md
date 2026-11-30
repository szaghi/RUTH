# Installation

## FoBiS

```bash
git clone https://github.com/szaghi/RUTH && cd RUTH
fobis fetch                      # PENF, into src/third_party/
fobis build --mode static-gnu    # lib/gnu/static/libruth.a (shared-gnu: libruth.so)
```

`fobis build --lmodes` lists the modes: static and shared libraries and tests for gfortran (`-gnu`), nvfortran
(`-nvf`) and ifx (`-intel`); `tests-nvf-oac`, the OpenACC build (`--varset cc80|cc89|cc90|iac` picks the compute
capability; cc89 by default); `tests-nvf-oac-lto`, the same with `-fast` and device link-time optimisation; and the
single-precision twins (`-r4`, `R_P = R4P`).

## fpm

```toml
[dependencies]
RUTH = { git = "https://github.com/szaghi/RUTH", branch = "main" }
```
