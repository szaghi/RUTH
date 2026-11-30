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
