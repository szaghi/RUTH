# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What RUTH is

Riemann solvers for ADAM (`~/fortran/adam`, app FLUME): two states at a face in, one flux out, with the exact
solver as the reference every approximate solver is tested against. Sibling of SETH, SELAH and GIDEON
(`~/fortran/{SETH,SELAH,GIDEON}`), whose conventions it follows; successor of FORESEER, which supplies no code.

v0.1.0 holds the Euler system layer, the exact solver, the wave speeds, LLF, HLL and HLLC (bitwise FLUME's) and the
run-time dispatcher; phase 4 wires them into ADAM (szaghi/adam#167).

## The plan lives in GitHub issue #1, not in the repository

`szaghi/RUTH#1` is the only copy of the roadmap: steps, decisions D1–D7, the standing gates, and the status
table. Update it with the `plan-issue` skill. `gh issue view 1` fails on this repo (Projects-classic GraphQL
error): read it with `gh api repos/szaghi/RUTH/issues/1 --jq .body`. Read the relevant step **and** §3 Decisions
before designing a kernel. The decisions that constrain every kernel:

- **D1:** RUTH owns the system layer (physical flux, conversions, eigenvalues and eigenvectors, Roe average,
  wave speeds), not just the two-state fluxes. Projecting a stencil onto the eigenvectors stays the caller's job.
- **D2:** the first release reproduces FLUME's arithmetic operation for operation. The regression gate is
  **bitwise** against frozen copies of FLUME's kernels. Do not "improve" the arithmetic before step 6.4.
- **D3:** the `nv`-dummy kernel failed step 3.6 (up to 1.35 of FLUME on a core, 1.17 on an A30), so the solvers
  are per-width instances generated from one body (steps 3.7, 3.8): see *Kernels* below.
- **D4:** one `pure`, device-callable run-time dispatcher **per system** (Euler, barotropic Euler, MHD), never
  one across systems.
- **D5:** three layers: core kernels on each side's `q`, its auxiliary state `qa` (velocities and pressure read, as
  FLUME's kernels read them: D3 amended, A+, step 3.7) and the outer speeds, with no equation of state inside; speed kernels per equation of state; ideal-gas entry points that call the core. The equation
  of state is never a procedure dummy (a procedure dummy is not device code).

## Commands

The toolchain paths and versions are in the global CLAUDE.md. Fetch PENF once before any build:

```bash
fobis fetch                                            # PENF into src/third_party/
fobis build --mode tests-gnu && bash scripts/run_tests.sh
fobis build --mode tests-gnu-r4 && bash scripts/run_tests.sh --exe-dir exe-r4   # single precision
fobis build --lmodes                                   # every mode
./exe/ruth_test_kinds                                  # one test: run its binary directly
fobis rule --ex makecoverage-analysis                  # what ci.yml runs
fobis rule --ex makedoc                                # docs: formal API generation + VitePress build
fobis scaffold status --strict                         # scaffold drift gate
```

Mode families: `static-*`/`shared-*` (library), `tests-*`, `tests-*-debug`, `-r4` twins, for `gnu`, `nvf`,
`intel`. GPU: `tests-nvf-oac` (OpenACC), and `tests-nvf-oac-lto` (`-fast` with device LTO, the flags ADAM's
production build uses). The compute capability defaults to cc89 (the local RTX 4070); select another with
`--varset cc80|cc89|cc90|iac`, and use `iac` on medooza's A30 nodes (cc80, CUDA 12.9).

**Done** for a step means the standing gates of issue #1 §4 hold. In short, all of these build with no new
warning and every test passes: `tests-gnu`, `tests-gnu-debug`, `tests-nvf`, `tests-intel`, `tests-gnu-r4`
and `tests-nvf-oac-lto`, plus the docs build, `scaffold status --strict` and
`python3 scripts/check_separation.py` (CI's Matrix runs it first: a harness or test line it flags fails every toolchain). From step 3.2 on, the bitwise
regression and the performance gate (3 % per kernel) also apply.

## Architecture and conventions

- **One precision per build.** Every kernel computes in PENF's `R_P`, selected at build time by `-D_R_P_IS_R4P`
  (or nothing, which means R8P). There are no generic interfaces over kinds. PENF is compiled from its
  sources by the same mode, so the macro reaches both. `ruth_kind_parameters.F90` holds a constant expression
  (`KIND_CHECK`) that divides by zero if RUTH and PENF disagree on `R_P`. R16P is rejected with `#error`.
  Kind-dependent literals belong in `ruth_kind_parameters`, one set per kind behind the same macros, never
  inside a kernel.
- **`ruth.F90` is the single entry point:** clients `use ruth` only, so each new public module is re-exported
  from there. The library modes build `target = src/lib/ruth.F90`, so a module that `ruth` does not reach
  (directly or transitively) is **not in the library**.
- **Kernels:** one `pure`, device-callable procedure per solver (`!$acc routine seq`, `!$omp declare target`,
  as in FLUME), and no dynamic dispatch where the faces are swept. One source serves the CPU and the GPU.
  Device code may not contain `error stop`: an invalid input (for example an unknown solver id) returns a NaN
  flux.
- **One body, several widths (step 3.8):** the solver chain lives in `src/lib/ruth_euler_{system,speeds,solvers}.INC`,
  written with `RK_*` macros (the width, the `nv` dummy, the routine names). `ruth_euler`, `ruth_euler_speeds` and
  `ruth_euler_solvers_any` include it with `nv` a dummy (`ruth_euler_any.INC`); `ruth_euler_solvers_nv{5,6,9,10}`
  include it with a constant width and their own copies of the system routines, so the whole face inlines and unrolls
  as FLUME's instances do; those system routines are public as `ruth_euler_<routine>_nv<w>` (szaghi/RUTH#2, for FLUME's
  face kernels), the speed routines and the HLLC star flux stay private. The public `ruth_euler_<solver>(nv, ...)`
  select the instance by `nv`. Edit the arithmetic
  in the `.INC` bodies only; a macro token (`RK_...`) in a comment there is expanded too, so keep them out of
  comments. The entry points compute the physical fluxes before the speeds (FLUME's order: the reverse costs 6 % on
  an A30), through private cores `RK_<SOLVER>_CORE`.
- **Tests** are standalone programs in `src/tests/`. `tests-*` modes build every program there into `exe/`
  (`exe-r4/` for the `-r4` modes). `scripts/run_tests.sh` sorts binaries by name: `*_xfail_*` must exit
  non-zero, `*mpi*` runs under `mpirun -np N`, and a `<name>.result` file anywhere in the tree turns the
  test into an exact output comparison. Each new test **also needs a `[[test]]` entry in `fpm.toml`**
  (`auto-tests = false`), except one that uses the frozen ADAM modules (fpm does not search
  `src/tests/adam_reference/` for a test's modules) and an expected failure, `*_xfail_*`: `fpm test` fails on any
  non-zero exit and has no expected-failure convention (CI's fpm job, run 47332795932). A test that draws random inputs calls
  `ruth_test_seed('<program>')` (`src/tests/ruth_test_random.F90`) before its first `random_number`: a fixed default
  seed, printed; `RUTH_TEST_SEED=<integer>` or `RUTH_TEST_SEED=random` draws other states, and a failure replays with
  the printed seed.
- **The frozen ADAM reference:** `notes/adam-reference/` and `src/tests/adam_reference/` hold FLUME's kernels byte for
  byte from one ADAM commit (`ADAM_COMMIT`, `SHA256SUMS`), the reference of the bitwise gates. Never edit them; a
  refresh is a commit of its own. They are R8P, so the `-r4` modes exclude them (and every test that uses them).
- **The integration harness (plan step 2.4):** `src/tests/harness/ruth_vv_harness.F90` and the programs `ruth_vv_euler1d`,
  `ruth_vv_euler2d` solve the Euler equations with SETH's WENO5 interpolation, GIDEON's face derivatives, SETH's
  positivity limiter and SELAH's SSP-RK3 around RUTH's face flux. SETH, SELAH, GIDEON and FUNDAL are **test-only**
  dependencies (`fobos` `$DEPS_TESTONLY`, which also holds `src/tests/harness/`): the library modes never use them; the R4P,
  OpenACC, coverage, LFortran and bench modes exclude them, and fpm does not search the harness's directory. Every new solver joins the harness's `FLUXES` and passes its gates. Phase 5's systems (isothermal Euler, MHD with or without
  GLM) have their own module, `ruth_vv_harness_sys.F90`, with the same scheme, and the programs `ruth_vv_baro1d`,
  `ruth_vv_mhd1d` and `ruth_vv_mhd2d`.
- **Files `fobis scaffold` manages:** `.github/workflows/ci.yml` and `matrix.yml`. Change them through the
  `fobos` `[scaffold]` section and then `fobis scaffold sync`, not by hand. `scripts/ci/matrix.sh` belongs to
  the project and may be edited; it builds `tests-$TOOLCHAIN_FAMILY` on gnu, nvf and intel, and evaluates LFortran
  (`tests-lfortran`, non-blocking: `scripts/ci/evaluate.sh` against `scripts/ci/lfortran-known-failures.txt`, exit 0).
- **Docs:** VitePress in `docs/`. `docs/ford.md` is only the project file for the `formal` API generator,
  which writes `docs/api/`; it is not a page of the site. Per the plan, a step updates its docs pages in the
  same commit.
- **Releases:** run `scripts/release.sh --patch|--minor|--major`. It regenerates `CHANGELOG.md` with
  git-cliff from Conventional Commits, bumps `VERSION` and the `version` in `fpm.toml`, then tags and pushes.
  Any other file that carries the version needs a `scripts/release_hook.sh`.
