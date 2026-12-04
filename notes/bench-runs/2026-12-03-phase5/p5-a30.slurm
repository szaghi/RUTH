#!/bin/bash
# RUTH phase 5 (plan #1, G5) on an A30: the test suite built with tests-nvf-oac-lto --varset iac,nofma (the phase-5 device
# test bitwise) and --varset iac (FMA on: device test to 1e-13, golden), then bench-nvf-oac-lto --varset iac, five runs of
# ruth_bench_phase5 (FLUME's frozen kernel next to RUTH's in every run). Each build in a fresh copy of RUTH-p5.
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth-p5-a30
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --gres=gpu:1
#SBATCH --mem=48G
#SBATCH -t 01:30:00
#SBATCH --exclude=gnode02
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/phase5-2026-12-03b
cd "$RUN" || exit 1
set --
source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1 || { echo "toolchain failed"; touch FAILED-a30; exit 1; }
echo "job $SLURM_JOB_ID on $(hostname), $(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader | head -1)"
for v in nofma fma bench; do
  test -e "$RUN/a30-src-$v" && { echo "$RUN/a30-src-$v exists: not reusing a build tree"; touch "$RUN/FAILED-a30"; exit 2; }
  rsync -a /home/szaghi/RUTH-p5/ "$RUN/a30-src-$v/" || exit 2
done
for v in nofma fma; do
  vs=iac,nofma; [ $v = fma ] && vs=iac
  cd "$RUN/a30-src-$v" && fobis build --mode tests-nvf-oac-lto --varset $vs > "$RUN/a30-build-tests-$v.log" 2>&1 \
    && echo "built tests $v: $(grep -c NVFORTRAN-W "$RUN/a30-build-tests-$v.log") warnings" || { echo "BUILD FAILED tests $v"; touch "$RUN/FAILED-a30"; exit 2; }
  bash scripts/run_tests.sh > "$RUN/a30-tests-$v.log" 2>&1; echo "tests $v exit $? $(tail -1 "$RUN/a30-tests-$v.log")"
  ./exe/ruth_test_device_phase5 > "$RUN/a30-device5-$v.txt" 2>&1; echo "device5 $v exit $?"
  ./exe/ruth_test_device > "$RUN/a30-device-$v.txt" 2>&1; echo "device $v exit $?"
done
cd "$RUN/a30-src-bench" && fobis build --mode bench-nvf-oac-lto --varset iac > "$RUN/a30-build-bench.log" 2>&1 \
  && cp exe-bench/ruth_bench_phase5 "$RUN/a30-bench5" && echo "built bench" || { echo "BUILD FAILED bench"; touch "$RUN/FAILED-a30"; exit 2; }
cd "$RUN"
for n in 1 2 3 4 5; do
  ./a30-bench5 > a30-bench5-$n.txt 2> a30-bench5-$n.err; echo "a30 bench5 $n exit $? $(date +%T)"
done
touch DONE-a30
