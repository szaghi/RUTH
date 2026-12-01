#!/bin/bash
# RUTH plan #1 step 3.8 (D3 fallback C: per-width instances from one body): the re-measurement of step 3.6 on an
# A30, bench-nvf-oac-lto (ADAM's FNL flags, cc80 with CUDA 12.9: --varset iac) built inside the job, five runs (a reproducibility check of the first job, 1371078), dev-gn
# (gnode01: driver 575).
#SBATCH -A iacroma
#SBATCH -p dev-gn
#SBATCH -J ruth-bench38-a30b
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --gres=gpu:1
#SBATCH --mem=48G
#SBATCH -t 00:59:00
#SBATCH --exclude=gnode02
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/bench-38-2026-12-01
SRC=/home/szaghi/RUTH-c
cd "$RUN" || exit 1
set --
source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1 || { echo "toolchain failed"; touch FAILED-a30b; exit 1; }
echo "job $SLURM_JOB_ID on $(hostname), $(nvidia-smi --query-gpu=name,driver_version --format=csv,noheader | head -1)"
mkdir -p "$RUN/src-a30b" && rsync -a --delete --exclude /exe-bench "$SRC/" "$RUN/src-a30b/" && cd "$RUN/src-a30b" \
  && fobis build --mode bench-nvf-oac-lto --varset iac --verbose > "$RUN/build-a30b.log" 2>&1 \
  && cp exe-bench/ruth_bench_euler "$RUN/bench-a30b" && echo "built bench-nvf-oac-lto (iac)" || { echo "BUILD FAILED a30"; touch "$RUN/FAILED-a30b"; exit 2; }
cd "$RUN"
for n in 1 2 3 4 5; do
  ./bench-a30b > a30b-bench-nvf-oac-lto-$n.txt 2> a30b-bench-nvf-oac-lto-$n.err; echo "a30b $n exit $? $(date +%T)"
done
touch DONE-a30b
