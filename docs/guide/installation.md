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

## The one-line installer

```bash
curl -fsSL https://github.com/szaghi/RUTH/releases/latest/download/install.sh | bash
```

It downloads the latest release, builds it with FoBiS or fpm and installs it under `~/.local`, one directory per
compiler; `| bash -s -- --help` lists its options (`--build`, `--fc`, `--prefix`, `--tag`, `--uninstall`, ...).

## As a FoBiS dependency

In the `fobos` of your project, then `fobis fetch && fobis build`:

```ini
[dependencies]
deps_dir = src/third_party
PENF     = https://github.com/szaghi/PENF :: branch=master   # RUTH's own dependency: fobis fetch is not transitive
RUTH     = https://github.com/szaghi/RUTH :: branch=main
```

Exclude `RUTH/notes/`, `RUTH/src/tests/` and `RUTH/src/bench/` from your build: they hold frozen copies of ADAM's
modules under ADAM's names, the reference of RUTH's bitwise tests (see [ADAM's kernels, frozen](../verification/adam)).

## fpm

```toml
[dependencies]
RUTH = { git = "https://github.com/szaghi/RUTH", branch = "main" }
```
