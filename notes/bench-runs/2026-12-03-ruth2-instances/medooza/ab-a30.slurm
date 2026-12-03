#!/bin/bash
# RUTH#2 step 1.2 on an A30: (1) the step's test suite built with tests-nvf-oac-lto --varset iac,nofma (ruth_test_device:
# the 14 new kernels bitwise host = device); (2) the performance A/B, bench-nvf-oac-lto --varset iac of main (5878d97)
# and of the step, built in the job, five runs each, interleaved (main, step, main, ...).
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth2-ab-a30
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --gres=gpu:1
#SBATCH --mem=48G
#SBATCH -t 01:30:00
#SBATCH --exclude=gnode02
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/ruth2-2026-12-03
cd "$RUN" || exit 1
set --
source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1 || { echo "toolchain failed"; touch FAILED-a30; exit 1; }
echo "job $SLURM_JOB_ID on $(hostname), $(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader | head -1)"
for t in main s12; do
  mkdir -p "$RUN/a30-src-$t" && rsync -a --delete "/home/szaghi/RUTH-$t/" "$RUN/a30-src-$t/" && cd "$RUN/a30-src-$t" \
    && rm -rf exe-bench && fobis build --mode bench-nvf-oac-lto --varset iac --verbose > "$RUN/a30-build-bench-$t.log" 2>&1 \
    && cp exe-bench/ruth_bench_euler "$RUN/a30-bench-$t" && echo "built bench $t" || { echo "BUILD FAILED bench $t"; touch "$RUN/FAILED-a30"; exit 2; }
done
cd "$RUN/a30-src-s12" && rm -rf exe obj mod && fobis build --mode tests-nvf-oac-lto --varset iac,nofma > "$RUN/a30-build-tests-nofma.log" 2>&1 \
  && echo "built tests nofma: $(grep -c NVFORTRAN-W "$RUN/a30-build-tests-nofma.log") warnings" || { echo "BUILD FAILED tests"; touch "$RUN/FAILED-a30"; exit 2; }
bash scripts/run_tests.sh > "$RUN/a30-tests-nofma.log" 2>&1; echo "tests nofma exit $? $(tail -1 "$RUN/a30-tests-nofma.log")"
./exe/ruth_test_device > "$RUN/a30-device-nofma.txt" 2>&1; echo "device nofma exit $?"
cd "$RUN"
for n in 1 2 3 4 5; do
  for t in main s12; do
    ./a30-bench-$t > a30-$t-$n.txt 2> a30-$t-$n.err; echo "a30 $t $n exit $? $(date +%T)"
  done
done
touch DONE-a30
