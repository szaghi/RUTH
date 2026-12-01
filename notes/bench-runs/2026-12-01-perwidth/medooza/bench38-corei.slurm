#!/bin/bash
# RUTH plan #1 step 3.8, EXPERIMENT: bench-nvf (nvfortran -O4 -fast) with -Minline on one core: is the remaining HLLC gap
# of the per-width instances under nvfortran the call depth (entry, waves, core, contact) that FLUME does not have?
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth-bench38-corei
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/bench-38-2026-12-01
SRC=/home/szaghi/RUTH-i
cd "$RUN" || exit 1
set --
source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1 || { touch FAILED-corei; exit 1; }
echo "job $SLURM_JOB_ID on $(hostname), cpus $(taskset -pc $$ | sed 's/.*: //')"
mkdir -p "$RUN/src-corei" && rsync -a --delete --exclude /exe-bench "$SRC/" "$RUN/src-corei/" && cd "$RUN/src-corei" \
  && fobis build --mode bench-nvf --verbose > "$RUN/build-corei.log" 2>&1 && cp exe-bench/ruth_bench_euler "$RUN/corei-bench-nvf" \
  && echo "built bench-nvf -Minline" || { echo "BUILD FAILED"; touch "$RUN/FAILED-corei"; exit 2; }
cd "$RUN"
for n in 1 2 3; do ./corei-bench-nvf > corei-bench-nvf-$n.txt 2> corei-bench-nvf-$n.err; echo "corei $n exit $? $(date +%T)"; done
touch DONE-corei
