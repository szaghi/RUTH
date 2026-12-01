Step 3.6 bench runs (plan szaghi/RUTH#1), ruth_bench_euler with RUTH's kernels next to FLUME's.

Two forms of HLLC's star flux were measured: the star state held in a local array (as FLUME holds it, the code
committed) and each flux component formed at once without the array (faster on the A30 at nv = 9, 10, but bitwise
FLUME only without FMA contraction: not adopted, decision D2). LLF, HLL and the dispatcher ratio do not depend on it.

medooza/a30-*        A30 gnode01, bench-nvf-oac-lto --varset iac, job 1371053: the array form
medooza/a30v2-*      A30, job 1371054: without the array (not adopted)
medooza/core-*       Xeon Gold 6338 one core (sbatch -c 1), job 1371052: the array form; gnu and nvf
medooza/corev2-*     the same core, job 1371055: without the array (not adopted); gnu, gnu-lto
rtx4070-bench-*      RTX 4070 device 1, without the array, taken while a mutation run loaded the host: spread 14 %
                     (run 1's first kernels), INVALID as a measurement, kept as taken
rtx4070-quiet-*      RTX 4070 device 1, without the array, quiet host, taskset -c 8: spread 0.87 %
rtx4070-array-*      RTX 4070 device 1, the array form, quiet host, taskset -c 8

Ratios: python3 scripts/bench_compare.py ratios <three runs>
