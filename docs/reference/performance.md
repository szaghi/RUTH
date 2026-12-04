# Performance

What a Riemann kernel costs per face, measured the family's way. Phase 1 of the
[plan](https://github.com/szaghi/RUTH/issues/1) records ADAM's kernels before any RUTH kernel exists: the baseline
every RUTH kernel is held to (no kernel slower than its frozen twin by more than 3 % plus the baseline's spread).

## Method

`src/bench/ruth_bench_euler.F90` runs the [frozen FLUME kernels](../verification/adam) on random admissible pairs of
states (density and pressure in [0.1, 10], velocity components in [-2, 2], so that subsonic and supersonic faces and
every branch of HLL and HLLC occur), for each width FLUME instantiates (`nv` = 5, 6, 9, 10):

- one loop per kernel and direction, with no dispatch inside it: `!$acc parallel loop gang vector` in the OpenACC
  modes, a plain loop on one core otherwise;
- a pass sweeps the N faces in the three directions; its time is read between two `!$acc wait` (no-ops on the host);
- untimed warm-up passes, then timed ones: on the GPU 5 and 50, on a core 1 and 20; the kernel's figure is the
  **median** of the timed passes, in ns per face and direction;
- three whole-program runs per build; the baseline is the median of the three medians, and its **spread** (largest
  over smallest median, minus one) is the run-to-run noise the gate allows for.

A baseline is accepted only when every kernel's spread is at most 5 % on the GPU and 10 % on the core: a wider spread
cannot carry a 3 % gate, and the answer is to fix the method, not the number.

```bash
fobis build --mode bench-nvf-oac-lto            # ADAM's production flags: -fast, device LTO
CUDA_VISIBLE_DEVICES=1 exe-bench/ruth_bench_euler > run1.txt    # 2^24 faces by default
# the core: one core of a medooza node, built and run inside the job (bench-gnu and bench-nvf, 3 runs each)
sbatch notes/bench-runs/2026-11-30/medooza/bench-core.slurm      # copy it to a run directory on /ifs first
python3 scripts/bench_compare.py spread run1.txt run2.txt run3.txt
python3 scripts/bench_compare.py baseline run?.txt --machine rtx4070 > notes/bench-baseline-rtx4070.txt
python3 scripts/bench_compare.py compare --baseline notes/bench-baseline-rtx4070.txt new?.txt
```

The bench modes share `exe-bench/`: clean it (`rm -rf exe-bench`) when switching compiler.

## Baseline: ADAM's kernels on the RTX 4070

nvfortran 26.9, driver 610.88, 2^24 faces, the idle GPU of the machine (`CUDA_VISIBLE_DEVICES=1`: device 0 drives the
display, and there the first kernel of a width ran up to 80 times slower). ns per face and direction, the median of
three whole-program runs, 2026-11-30.

`bench-nvf-oac-lto` (`-fast`, `-gpu=cc89,lto`: ADAM's production build), largest spread 0.92 %:

| `nv` | LLF | HLL | HLLC |
|---|---|---|---|
| 5 | 0.670 | 1.109 | 1.291 |
| 6 | 0.768 | 1.240 | 1.480 |
| 9 | 1.042 | 1.668 | 2.026 |
| 10 | 1.141 | 1.812 | 2.209 |

`bench-nvf-oac` (`-fast`, `-gpu=cc89`, no device LTO), largest spread 0.46 %:

| `nv` | LLF | HLL | HLLC |
|---|---|---|---|
| 5 | 0.680 | 1.214 | 1.364 |
| 6 | 0.770 | 1.318 | 1.560 |
| 9 | 1.055 | 1.802 | 2.114 |
| 10 | 1.163 | 1.924 | 2.296 |

The files: `notes/bench-baseline-rtx4070-nvf-oac-lto.txt`, `notes/bench-baseline-rtx4070-nvf-oac.txt`, and the runs
they come from in `notes/bench-runs/2026-11-30/`. LLF costs 0.60-0.63 of HLL, HLLC 1.16-1.22 of HLL; from 5 to 10
components the cost grows by 1.6-1.7, not 2. Device LTO saves between 0.2 % and 8.7 % per kernel.

## What made the GPU figures stable

The first attempt took the median of 20 passes after one warm-up. Two effects moved single kernels by 5 to 6 % in
one run of three, and both were fixed in the method:

- a disturbance of about a second (the desktop, the driver) covers many GPU passes, each a few milliseconds: with 50
  timed passes it no longer reaches the median;
- each width is set up by seconds of host work (random states, a 2-4 GB copy), during which the GPU drops to its idle
  clock; one warm-up pass did not bring it back to boost, five do.

## Baseline: ADAM's kernels on one core of a medooza node

One core of a Xeon Gold 6338 (2.0 GHz; medooza, gnode25), allocated by Slurm (`sbatch -c 1`: one thread per core
on these nodes, bound by cgroup), 2^22 faces, 20 timed passes after one warm-up, both builds made inside the job.
ns per face and direction, the median of three whole-program runs, 2026-11-30 (job 1370996; the script is
`notes/bench-runs/2026-11-30/medooza/bench-core.slurm`).

`bench-gnu` (gfortran 16.2.0, `-O3 -funroll-loops`), largest spread 0.36 %:

| `nv` | LLF | HLL | HLLC |
|---|---|---|---|
| 5 | 25.80 | 38.98 | 63.97 |
| 6 | 25.00 | 46.56 | 66.56 |
| 9 | 32.94 | 59.23 | 79.71 |
| 10 | 30.52 | 58.00 | 77.57 |

`bench-nvf` (nvfortran 26.9, `-O4 -fast`), largest spread 1.06 %:

| `nv` | LLF | HLL | HLLC |
|---|---|---|---|
| 5 | 22.41 | 42.34 | 54.71 |
| 6 | 24.82 | 43.96 | 60.62 |
| 9 | 29.61 | 51.20 | 63.83 |
| 10 | 33.79 | 54.58 | 73.81 |

The files: `notes/bench-baseline-medooza-xeon6338-gnu.txt`, `notes/bench-baseline-medooza-xeon6338-nvf.txt`, and the
runs in `notes/bench-runs/2026-11-30/medooza/`. Within a run the passes of a kernel agree to about 0.3 %.

### Why not the workstation's core

The plan first asked for the core baseline on the workstation (`taskset -c 2`), an i9-13900KF under WSL 2. There
three runs of `bench-gnu` spread up to 52 % and of `bench-nvf` up to 37 %, and even the fastest pass of a kernel
differed by 25 % between runs: whole stretches of a run executed slower, which no statistic inside the program
removes. The likely cause is that `taskset` pins a virtual CPU, which Windows schedules over the processor's
performance and efficiency cores. The rejected runs are kept in `notes/bench-runs/2026-11-30/rejected-host/`. The
workstation's GPU is unaffected: its baselines above stand.

## RUTH against ADAM (plan step 3.6)

The bench also runs RUTH's kernels next to FLUME's (`ruth_llf`, `ruth_hll`, `ruth_hllc`) and the dispatcher with the
HLLC id read at run time (`ruth_dispatch`). FLUME's kernels are fixed-width instances of the same arithmetic, so a
RUTH kernel over its FLUME twin prices the `nv` dummy of decision D3, and the dispatcher over `ruth_hllc` prices
static binding against run-time selection, decision D4. `scripts/bench_compare.py ratios` takes the median over three
whole-program runs; the gate is 1.03.

**A30** (medooza gnode01, `bench-nvf-oac-lto --varset iac`, jobs 1371053 and 1371054, spread at most 3.5 %):

| ratio | nv = 5 | 6 | 9 | 10 |
|---|---|---|---|---|
| `ruth_llf / llf` | 0.94 | 1.04 | 0.98 | 1.00 |
| `ruth_hll / hll` | 1.01 | 1.00 | 1.01 | 1.00 |
| `ruth_hllc / hllc` (the star state in a local array, as FLUME) | 0.96 | 1.01 | **1.13** | **1.11** |
| `ruth_hllc / hllc`, the star flux formed component by component (not adopted) | 0.84 | 0.89 | **1.08** | **1.05** |
| `ruth_dispatch / ruth_hllc` | 1.00 | 1.00 | 0.99 | 1.00 |

HLLC's star flux holds the star state in an `RUTH_NV_MAX`-wide local array, as FLUME holds its `NV_K`-wide one. Forming
each flux component and using it at once took HLLC from 1.13 and 1.11 to 1.08 and 1.05 at the wide states, and made it
faster than FLUME at the narrow ones; it is not adopted. With the same expressions, it is bitwise FLUME only where the
compiler does not contract a product and a sum into an FMA: gfortran on x86-64 agrees on all 822,000,000 values of
`ruth_test_adam`, nvfortran `-fast` differs on 12,928,653 of them (2.0e-12), because `c * x - q` contracts once the
product is no longer stored. Decision D2 (bitwise FLUME until step 6.4) keeps the array.

**One core** (medooza gnode25, Xeon Gold 6338, `sbatch -c 1`, gfortran 16.2 `-O3 -funroll-loops`, job 1371052),
the median of three runs (spread at most 0.9 %):

| ratio | nv = 5 | 6 | 9 | 10 |
|---|---|---|---|---|
| `ruth_llf / llf` | 1.12 | 1.26 | 1.14 | 1.34 |
| `ruth_hll / hll` | 1.35 | 1.19 | 1.16 | 1.27 |
| `ruth_hllc / hllc` | 1.15 | 1.15 | 1.08 | 1.18 |
| `ruth_dispatch / ruth_hllc` | 1.02 | 1.02 | 1.01 | 1.01 |
| with `-flto` (`bench-gnu-lto`): `ruth_llf / llf` | 1.52 | 1.51 | 1.53 | 1.62 |
| with `-flto` (job 1371055, the star flux without the array): `ruth_hllc / hllc` | 1.14 | 1.09 | 0.98 | 0.99 |
| nvfortran 26.9 `-O4 -fast` (job 1371052): `ruth_hllc / hllc` | 1.38 | 1.30 | 1.29 | 1.24 |
| nvfortran: `ruth_llf / llf` | 1.24 | 1.21 | 1.17 | 1.13 |
| nvfortran: `ruth_hll / hll` | 1.37 | 1.39 | 1.30 | 1.30 |

**RTX 4070** (the local GPU, device 1, `bench-nvf-oac-lto`, cc89, three runs on a quiet host for each form of the
star flux, spread at most 0.9 %; a consumer GPU, whose FP64 throughput is 1/64 of its FP32):

| ratio | nv = 5 | 6 | 9 | 10 |
|---|---|---|---|---|
| `ruth_llf / llf` | **1.09** | **1.07** | **1.05** | **1.04** |
| `ruth_hll / hll` | **1.06** | **1.05** | 1.025 | 1.02 |
| `ruth_hllc / hllc` (the star state in a local array, as FLUME) | **1.05** | **1.05** | **1.032** | 1.029 |
| `ruth_hllc / hllc`, the star flux formed component by component (not adopted) | 1.02 | 1.02 | 1.01 | 1.01 |
| `ruth_dispatch / ruth_hllc` | 1.00 | 1.00 | 1.00 | 1.00 |

**What it says.** Run-time selection is free: the dispatcher costs at most 2 % on the core and nothing on either GPU, so
D4 stands. The `nv` dummy is not free on a core, and link-time optimisation does not close the gap (it speeds FLUME up
as much). Two differences from FLUME's kernels remain besides the run-time width: the loops over `nv` cannot be
unrolled at compile time, and the equation-of-state-free core layer of D5 recomputes each side's normal velocity,
`q(1+d)/q(1)`, a division FLUME reads from the auxiliary state it already has; a division costs far more on a core than
on a data-centre GPU. The RTX 4070 agrees: there FP64 is scarce, as on a core, and every kernel fails at the narrow
widths, the cheapest (LLF), where the extra divisions weigh most, by the most (step 3.7 removed the divisions and
measured no change: the hypothesis is refuted below). By the plan a failure here changes the design, not the gate: the choice between D3's fallback (per-width
instances) and a core layer that takes the auxiliary state was the owner's: the core layer first (step 3.7), then the
instances (step 3.8), below.

## The core on the auxiliary state (plan step 3.7)

The owner chose the core layer that takes the auxiliary state first, per-width instances only if it failed (decision
D3 amended, 2026-12-01). The core kernels now read each side's velocities and pressure from `qa`, as FLUME's do, and no
longer divide a momentum by the density; the arithmetic is FLUME's operation for operation (`ruth_test_adam`: 0 of
822,000,000 values differ under gfortran and nvfortran `-fast`). Re-measured with the bench of step 3.6, three
whole-program runs each (`notes/bench-runs/2026-12-01-aplus/`):

| ratio | machine | nv = 5 | 6 | 9 | 10 |
|---|---|---|---|---|---|
| `ruth_llf / llf` | A30 (job 1371071, spread 4.6 %) | 0.93 | 1.01 | 1.02 | 1.00 |
| `ruth_hll / hll` | A30 | 1.01 | 1.00 | 0.99 | 0.98 |
| `ruth_hllc / hllc` | A30 | 0.95 | 0.98 | **1.12** | **1.17** |
| `ruth_llf / llf` | one core, gfortran (job 1371070, spread 0.7 %) | **1.12** | **1.24** | **1.12** | **1.34** |
| `ruth_hll / hll` | one core, gfortran | **1.33** | **1.17** | **1.15** | **1.26** |
| `ruth_hllc / hllc` | one core, gfortran | **1.10** | **1.12** | **1.05** | **1.15** |
| `ruth_llf / llf` | one core, nvfortran (job 1371070, spread 0.7 %) | **1.21** | **1.20** | **1.13** | **1.09** |
| `ruth_hll / hll` | one core, nvfortran | **1.34** | **1.36** | **1.30** | **1.29** |
| `ruth_hllc / hllc` | one core, nvfortran | **1.37** | **1.27** | **1.27** | **1.18** |

**What it says.** Nothing material changed: on the core the ratios are those of step 3.6 within a few hundredths, and
the A30's HLLC still fails at the wide states. The recomputed divisions were not the cost; the hypothesis of step 3.6
is refuted. What remains is the run-time width itself: loops that cannot be unrolled, locals that a compiler cannot keep
in registers. By the amended plan the failure sends the work to step 3.8, the per-width instances.

## Per-width instances (plan step 3.8)

Decision D3's fallback C: the solver chain is one body per routine group (`src/lib/ruth_euler_{system,speeds,solvers}.INC`)
compiled once per width FLUME uses (`ruth_euler_solvers_nv5`, `_nv6`, `_nv9`, `_nv10`: constant loops and locals, the
system routines as private copies so the whole face inlines as FLUME's instances do) and once with `nv` a dummy
(`ruth_euler_solvers_any`). `ruth_euler_hllc(nv, ...)` selects the instance by `nv`; the instances can be called by
name. Every build of the body is FLUME's arithmetic, bitwise (`ruth_test_adam`: 1,092,000,000 values, instances and
run-time body, gfortran and nvfortran `-fast`). The bench gains `inst_llf`, `inst_hll`, `inst_hllc`, the instances
called by name. The runs are in `notes/bench-runs/2026-12-01-perwidth/`.

**The system layer made public (szaghi/RUTH#2, step 1.2).** Each width's module now exports its system routines as
`ruth_euler_<routine>_nv<w>`, for FLUME's face kernels; the solvers still call them inside their own module. On a CPU
the 36 solver entry points are instruction-identical to before (gfortran and nvfortran, `objdump -d`). Measured as an
A/B of the two trees built and run in one job, interleaved, the worst ratio of a RUTH kernel is 1.011 on an A30 (where
FLUME's own frozen kernels, the same source in both binaries, move by as much), 1.003 on a core with gfortran and 1.006
with nvfortran: no kernel slower beyond the 3 % gate. The runs are in `notes/bench-runs/2026-12-03-ruth2-instances/`.

**Three findings on the way**, each measured on an A30 (five runs per job):

1. The instances alone took HLLC at nv = 9, 10 from 1.17 to 1.07 of FLUME (jobs 1371078 and 1371079, reproduced).
2. The rest was the order of evaluation. RUTH's entry points computed Einfeldt's speeds before the physical fluxes
   (the core took the speeds as inputs); FLUME computes the fluxes first. FLUME's own HLLC, reordered in a scratch copy
   to compute the speeds first, slowed by 6.1 to 6.4 % at nv = 9, 10 and matched RUTH's (job 1371080). The entry points
   now compute the fluxes first and call private cores that take them (`RK_<SOLVER>_CORE`); the public `_speeds`
   cores compute the fluxes and call the same private core. The order does not change a bit.
3. The dispatcher selected the solver, then the entry point selected the width: 4.8 % over static binding at nv = 5.
   Selecting the width first, then the solver, and calling the instances, it costs nothing measurable.

With the three and the change of the next paragraph, on the A30 (job 1371088, five runs; the spread of 6.2 % is a drift
of the whole run, the first run 1.3 to 4.9 % faster on every kernel, which the ratios of kernels of the same run cancel):

| ratio | nv = 5 | 6 | 9 | 10 |
|---|---|---|---|---|
| `inst_llf / llf` | 1.012 | 1.000 | 1.000 | 1.000 |
| `inst_hll / hll` | 1.011 | 1.000 | 1.011 | 1.000 |
| `inst_hllc / hllc` | 1.000 | 1.000 | 1.000 | 1.011 |
| `ruth_llf / llf`, `ruth_hll / hll`, `ruth_hllc / hllc` (the entry points) | at most 1.012 | 1.001 | 1.003 | 1.000 |
| `ruth_hllc / inst_hllc` (the selection by `nv`) | 1.000 | 1.000 | 0.998 | 0.989 |
| `ruth_dispatch / ruth_hllc` | 1.010 | 1.012 | 0.991 | 1.000 |

On a CPU core one more difference showed: nvfortran (`-O4 -fast`) inlines to a fixed depth, and an entry point that
called its `_waves` twin put the Roe average one level too deep to be inlined (`-Minfo=inline`; `-Minline` changed
nothing, job 1371086). The plain entry points now write out the twin's call sequence.

On one core of a Xeon Gold 6338 (job 1371087, three runs; spread 3.3 % gfortran, 1.6 % nvfortran):

| ratio | compiler | nv = 5 | 6 | 9 | 10 |
|---|---|---|---|---|---|
| `inst_llf / llf` | gfortran 16.2 | 1.000 | 1.000 | 1.000 | 1.000 |
| `inst_hll / hll` | gfortran | 0.999 | 0.998 | 1.000 | 1.013 |
| `inst_hllc / hllc` | gfortran | 0.998 | 0.999 | 1.000 | 1.019 |
| entry points over FLUME, and `ruth_dispatch / ruth_hllc` | gfortran | at most 1.028 | | | |
| `inst_llf / llf` | nvfortran 26.9 | 1.017 | **1.281** | 0.998 | 1.000 |
| `inst_hll / hll` | nvfortran | 0.999 | 1.006 | 0.981 | 1.007 |
| `inst_hllc / hllc` | nvfortran | 1.001 | 1.000 | 0.999 | 1.010 |
| `ruth_dispatch / ruth_hllc` | nvfortran | 0.999 | 1.008 | 1.009 | 1.014 |

**The one cell that fails**, LLF at nv = 6 under nvfortran on a CPU: RUTH's instance takes 31.7 ns per face, more than
at nv = 9 (29.5 ns), where FLUME's takes 24.8 ns; gfortran's build of the same body is normal. nvfortran's reports
(`-Minfo=loop,vect,inline`) show the same decisions for the two kernels: every routine inlined, the loops fully
unrolled, the same SIMD loop. Padding the instance's local arrays from 6 to 8 doubles, which changes no bit, took it
to 26.3 ns, 1.06 (job 1371089), and in that build HLL at nv = 6 moved by 14 % between runs: at six doubles, 48 bytes,
the arrays straddle cache lines unevenly. That the time follows the memory layout is an inference from these
measurements, not a proof: no hardware counter was read. The padding
is not adopted (one width, and it does not reach 1.03). The owner accepted the cell (2026-12-01): with it, step 3.6's
gate is met and decision D3 is closed on its fallback C. The RTX 4070 was not measured for this step: the shared host
was loaded by other jobs all day, and the sets taken were invalid (17 to 21 % spread). The timed binaries precede the
`RK_SCALARS` guard, which compiles out loops that run zero times at width 5.

## Phase 5: barotropic Euler and MHD (G5)

`src/bench/ruth_bench_phase5.F90` uses the method of `ruth_bench_euler`. Each of RUTH's phase-5 kernels runs next to
FLUME's frozen one in the same program, and the figure is the ratio RUTH / FLUME within one run, which cancels the
drift between runs: the median over 5 runs on an A30 and over 3 runs on one Xeon 6338 core (medooza, 2026-12-03, jobs
1371462–1371464). The records and `ratio.py` are in `notes/bench-runs/2026-12-03-phase5/`.

| RUTH kernel | FLUME kernel | A30 | core gfortran | core nvfortran |
|---|---|---|---|---|
| `ruth_euler_iso_llf` | isothermal `compute_riemann_llf` | 1.000 | 0.998 | 0.964 |
| `ruth_euler_iso_hll` | isothermal `compute_riemann_hll` | 0.869 | 0.931 | 0.846 |
| `ruth_euler_iso_hllc` | isothermal `compute_riemann_hllc` | 0.889 | 0.941 | 0.829 |
| `ruth_mhd_llf` | `mhd_riemann_llf` | 1.000 | 0.998 | 1.000 |
| `ruth_mhd_hll` | `mhd_riemann_hll` | 1.000 | 1.000 | 1.001 |
| `ruth_mhd_hlld` | `mhd_riemann_hlld` | 1.000 | 1.001 | 1.001 |
| `ruth_mhd_riemann` (HLLD id at run time) | `mhd_riemann_hlld` | 1.001 | 1.006 | 1.008 |
| `ruth_mhd_glm_hlld` | `mhd_glm_riemann_hlld` | 1.001 | 1.001 | 1.013 |
| `ruth_mhd_eglm_hlld` | `mhd_eglm_riemann_hlld` | 1.000 | 1.006 | 0.994 |
| `ruth_mhd_backbone_flux` | `mhd_backbone_flux` | 1.000 | 1.000 | 1.004 |
| `ruth_mhd_iso_hlld` | isothermal `mhd_riemann_hlld` | 0.997 | 0.990 | 1.027 |
| `ruth_mhd_baro_hlld` (p, a loaded from arrays) | isothermal `mhd_riemann_hlld` | **1.333** | 1.001 | 0.948 |

Every port is within 3 % of FLUME's kernel on the three machines. The worst is 1.027, the isothermal MHD HLLD under
nvfortran on a core. RUTH's isothermal Euler HLL and HLLC are faster than FLUME's (0.83–0.94): they take $c_0$ once
per call, where FLUME's EOS hooks evaluate $\sqrt{c_0^2}$ in the Roe average as well. The last row is not like for
like. `ruth_mhd_baro_hlld` takes the caller's pressures and sound speeds, which the benchmark loads from four arrays:
32 more bytes per face on a memory-bound GPU sweep, where FLUME and `ruth_mhd_iso_hlld` compute $c_0^2\rho$ in
registers. On a core the loads are free (1.001, 0.948). A caller that computes $P$ and $a$ in the face kernel, as
decision D5 intends, does not pay them.

## Phase 6: the tuned HLLC (plan step 6.4)

`ruth_euler_hllc_fast` is HLLC with fewer operations: one division per side (the reciprocal of the density gives the
velocities, the sound speed and the enthalpy), one reciprocal for the Roe weights, one for the star state
($c\,p/(\rho(S - u_n)) = p/(S - S_M)$), and the physical flux of the upwind side only. It is compiled in every width's
module like the verbatim chain (`ruth_euler_hllc_fast.INC`), so the two are timed like for like, and it agrees with the
verbatim HLLC to roundoff (4.1e-15 of the flux and state sizes on $10^6$ pairs, `ruth_test_hllc_fast`), not bit for
bit: it is not FLUME's arithmetic. The step's gate: a variant ships only if it is at most 0.90 of the verbatim kernel on
the A30 or on a core, in three runs. `ruth_bench_phase6`, medooza, 2026-12-04 (`notes/bench-runs/2026-12-04-phase6/`),
`hllc_fast / hllc` per width, the median of three runs (every run within 0.02 of it):

| width | core, gfortran | core, nvfortran | A30 |
|---|---|---|---|
| 5  | 0.766 | 0.805 | 0.721 |
| 6  | 0.738 | 0.747 | 0.790 |
| 9  | 0.695 | 0.729 | 0.794 |
| 10 | 0.722 | 0.633 | 0.885 |

It ships: every run is at most 0.81 on a core and 0.886 on the A30 (job 1371474; width 10 is the closest to the gate).
A first A30 job (1371470) ran a tree that still had the device-heap defect of HLLEM and Roe (see
[Host against device](../verification/device)); its HLLC pairs agreed with these. The verbatim HLLC stays the default and the bitwise FLUME kernel; the twin
is a separate, named choice ([performance cookbook](../cookbook/performance)).

The other phase-6 kernels at width 5, relative to the verbatim HLLC of the same run (median of three, no gate):

| kernel | core, gfortran | core, nvfortran | A30 |
|---|---|---|---|
| HLLEM | 2.57 | 4.27 | 2.59 |
| two-shock | 3.19 | 3.67 | 0.78 |
| Roe, Harten-Hyman fix | 2.87 | 5.03 | 2.23 |
| HLLC, Thornber | 1.86 | 2.08 | 0.99 |
| HLLC, Chen (APC) | 1.38 | 1.67 | 1.22 |
| exact solver | 9.69 | 8.34 | 2.22 |

On the A30 the sweep is memory-bound, so arithmetic counts less: the two-shock solver, whose state at the face reads
the two sides only, is cheaper there than HLLC.
