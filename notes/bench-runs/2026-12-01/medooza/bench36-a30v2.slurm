#!/bin/bash
# RUTH plan #1 step 3.6, the A30: FLUME's kernels against RUTH's and the dispatcher, bench-nvf-oac-lto (ADAM's FNL
# flags, cc80 with CUDA 12.9: --varset iac) built inside the job, three whole-program runs, on one A30 of dev-gn (gnode01:
# driver 575). v2: HLLC star flux without a local array (2026-12-01).
#SBATCH -A iacroma
#SBATCH -p dev-gn
#SBATCH -J ruth-bench36-a30v2
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --gres=gpu:1
#SBATCH --mem=48G
#SBATCH -t 00:59:00
#SBATCH --exclude=gnode02
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/bench-36-2026-12-01
SRC=/home/szaghi/RUTH
cd "$RUN" || exit 1
set --
source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1 || { echo "toolchain failed"; touch FAILED-a30v2; exit 1; }
echo "job $SLURM_JOB_ID on $(hostname), $(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader | head -1)"
mkdir -p "$RUN/src-a30v2" && rsync -a --delete --exclude /exe-bench "$SRC/" "$RUN/src-a30v2/" && cd "$RUN/src-a30v2" \
  && fobis build --mode bench-nvf-oac-lto --varset iac --verbose > "$RUN/build-a30v2.log" 2>&1 \
  && cp exe-bench/ruth_bench_euler "$RUN/bench-a30v2" && echo "built bench-nvf-oac-lto (iac)" || { echo "BUILD FAILED a30"; touch "$RUN/FAILED-a30v2"; exit 2; }
cd "$RUN"
for n in 1 2 3; do
  ./bench-a30v2 > a30v2-bench-nvf-oac-lto-$n.txt 2> a30v2-bench-nvf-oac-lto-$n.err; echo "a30v2 $n exit $? $(date +%T)"
done
touch DONE-a30v2
