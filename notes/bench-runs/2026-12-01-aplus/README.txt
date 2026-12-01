Step 3.7 bench runs (plan szaghi/RUTH#1, D3 amended: A+, the core kernels on the auxiliary state), ruth_bench_euler.

medooza/a30-*     A30 gnode01, bench-nvf-oac-lto --varset iac, job 1371071, three runs (spread 4.61 %)
medooza/core-*    Xeon Gold 6338 one core (gnode25, sbatch -c 1), job 1371070: bench-gnu and bench-nvf, three runs
                  each (spread 0.69 % and 0.66 %)
medooza/*.slurm   the job scripts; *.out their logs

Ratios: python3 scripts/bench_compare.py ratios <three runs>
