#!/bin/bash
# RUTH phase 6 (plan #1, G6) on an A30: the test suite built with tests-nvf-oac-lto --varset iac,nofma (the phase-6
# device test bitwise but HLLEM and the two-shock solver) and --varset iac (FMA on, 1e-13). Fresh copies of RUTH-p6c.
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth-p6c-a30dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --gres=gpu:1
#SBATCH --mem=48G
#SBATCH -t 01:00:00
#SBATCH --exclude=gnode02
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/phase6-2026-12-04c
cd "$RUN" || exit 1
set --
source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1 || { echo "toolchain failed"; touch FAILED-a30dev; exit 1; }
echo "job $SLURM_JOB_ID on $(hostname), $(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader | head -1)"
for v in nofma fma; do
  test -e "$RUN/a30-src-$v" && { echo "a30-src-$v exists"; touch "$RUN/FAILED-a30dev"; exit 2; }
  rsync -a /home/szaghi/RUTH-p6c/ "$RUN/a30-src-$v/" || exit 2
  vs=iac,nofma; [ $v = fma ] && vs=iac
  cd "$RUN/a30-src-$v" && fobis build --mode tests-nvf-oac-lto --varset $vs > "$RUN/a30-build-$v.log" 2>&1 \
    && echo "built $v: $(grep -c NVFORTRAN-W "$RUN/a30-build-$v.log") warnings" || { echo "BUILD FAILED $v"; touch "$RUN/FAILED-a30dev"; exit 2; }
  bash scripts/run_tests.sh > "$RUN/a30-tests-$v.log" 2>&1; echo "tests $v exit $? $(tail -1 "$RUN/a30-tests-$v.log")"
  ./exe/ruth_test_device_phase6 > "$RUN/a30-device6-$v.txt" 2>&1; echo "device6 $v exit $?"
done
touch DONE-a30dev
