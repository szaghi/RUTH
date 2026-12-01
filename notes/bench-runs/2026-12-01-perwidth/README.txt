Step 3.8 bench runs (plan szaghi/RUTH#1, D3 fallback C: per-width instances from one body), ruth_bench_euler with the
instances by name (inst_*) next to the entry points and FLUME's kernels. medooza/, scripts and job logs beside them.

v1 = instances only; v2 = + fluxes before speeds, dispatcher width first; v3 = + entries without the waves call level
(the code committed).

a30-*    A30 job 1371078, v1, 3 runs                     a30b-*  A30 job 1371079, v1 again, 5 runs (reproducible)
a30x-*   A30 job 1371080, EXPERIMENT: FLUME's HLLC reordered (speeds before fluxes) in a scratch copy, 3 runs
a30c-*   A30 job 1371081, v2, 5 runs                     a303-*  A30 job 1371088, v3, 5 runs (final)
core-*   core job 1371077, v1, gnu and nvf               corec-* core job 1371082, v2
corei-*  core job 1371086, v2 with nvfortran -Minline (EXPERIMENT, no effect)
core3-*  core job 1371087, v3, gnu and nvf (final)
corek-*  core job 1371089, v3 with the nv = 6 instance's locals padded 6 -> 8 (EXPERIMENT)

Ratios: python3 scripts/bench_compare.py ratios <runs>
