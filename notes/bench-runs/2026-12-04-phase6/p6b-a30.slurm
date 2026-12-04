#!/bin/bash
# RUTH phase 6 (plan #1, step 6.4) on an A30: bench-nvf-oac-lto --varset iac, three runs of ruth_bench_phase6 (the
# verbatim HLLC instance next to the tuned twin of the same width in every run). Built in a fresh copy of RUTH-p6.
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth-p6-a30b
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --gres=gpu:1
#SBATCH --mem=48G
#SBATCH -t 01:00:00
#SBATCH --exclude=gnode02
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/phase6-2026-12-04b
cd "$RUN" || exit 1
set --
source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1 || { echo "toolchain failed"; touch FAILED-a30; exit 1; }
echo "job $SLURM_JOB_ID on $(hostname), $(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader | head -1)"
test -e "$RUN/a30-src" && { echo "a30-src exists: not reusing a build tree"; touch "$RUN/FAILED-a30"; exit 2; }
rsync -a /home/szaghi/RUTH-p6b/ "$RUN/a30-src/" && cd "$RUN/a30-src" \
  && fobis build --mode bench-nvf-oac-lto --varset iac > "$RUN/a30-build-bench.log" 2>&1 \
  && cp exe-bench/ruth_bench_phase6 "$RUN/a30-bench6" && echo "built bench" || { echo "BUILD FAILED bench"; touch "$RUN/FAILED-a30"; exit 2; }
cd "$RUN"
for n in 1 2 3; do
  ./a30-bench6 > a30-bench6-$n.txt 2> a30-bench6-$n.err; echo "a30 bench6 $n exit $? $(date +%T)"
done
touch DONE-a30
