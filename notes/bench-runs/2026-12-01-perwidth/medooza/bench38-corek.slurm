#!/bin/bash
# RUTH plan #1 step 3.8, EXPERIMENT: bench-nvf on one core with the nv = 6 instance's locals padded to 8 (and 12
# auxiliary): is the nvfortran LLF nv = 6 outlier (1.28 of FLUME, slower than nv = 9) a stack-layout effect?
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth-bench38-corek
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/bench-38-2026-12-01
SRC=/home/szaghi/RUTH-k
cd "$RUN" || exit 1
set --
source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1 || { touch FAILED-corek; exit 1; }
echo "job $SLURM_JOB_ID on $(hostname), cpus $(taskset -pc $$ | sed 's/.*: //')"
mkdir -p "$RUN/src-corek" && rsync -a --delete --exclude /exe-bench "$SRC/" "$RUN/src-corek/" && cd "$RUN/src-corek" \
  && fobis build --mode bench-nvf --verbose > "$RUN/build-corek.log" 2>&1 && cp exe-bench/ruth_bench_euler "$RUN/corek-bench-nvf" \
  && echo "built bench-nvf, nv6 padded" || { echo "BUILD FAILED"; touch "$RUN/FAILED-corek"; exit 2; }
cd "$RUN"
for n in 1 2 3; do ./corek-bench-nvf > corek-bench-nvf-$n.txt 2> corek-bench-nvf-$n.err; echo "corek $n exit $? $(date +%T)"; done
touch DONE-corek
