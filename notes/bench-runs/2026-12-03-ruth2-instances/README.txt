szaghi/RUTH#2 step 1.2 (the system layer of each width public): the performance gate as an A/B of main (5878d97) and
the step, built and run in the same job, runs interleaved (main, step, main, ...), so a ratio cancels the drift between
whole runs. ruth_bench_euler unchanged.

a30-*      A30 job 1371387 (gnode19), bench-nvf-oac-lto --varset iac, 5 runs each; the same job ran the step's tests
           with --varset iac,nofma (14/14, ruth_test_device bitwise on the 14 new kernels)
coregnu-*  core job 1371388 (gnode22, Xeon Gold 6338, one core), bench-gnu, 3 runs each
corenvf-*  core job 1371389 (gnode22), bench-nvf, 3 runs each
ab-*.txt   python3 ab.py --a <main runs> --b <step runs>: per kernel the median of the runs' medians, B/A and A's spread
           over runs; gate B/A <= 1.03 + spread(A) for RUTH's kernels (FLUME's frozen kernels are the control)

Worst RUTH ratio: A30 1.0112 (ruth_hll nv 10; FLUME's hll moves 1.0117), core gfortran 1.0032, core nvfortran 1.0056.
