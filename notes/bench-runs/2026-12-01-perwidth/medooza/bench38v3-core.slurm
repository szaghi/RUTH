#!/bin/bash
# RUTH plan #1 step 3.8 v3 (per-width instances; fluxes before speeds; dispatcher width first; entries without the waves call level): the re-measurement of step 3.6 on one
# core, bench-gnu and bench-nvf built in a copy inside the job, three whole-program runs each.
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth-bench38v3-core
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/bench-38-2026-12-01
SRC=/home/szaghi/RUTH
cd "$RUN" || exit 1
echo "job $SLURM_JOB_ID on $(hostname), cpus $(taskset -pc $$ | sed 's/.*: //')"
mkdir -p "$RUN/src-core3" && rsync -a --delete --exclude /exe-bench "$SRC/" "$RUN/src-core3/" || exit 2
for m in bench-gnu bench-nvf; do
  ( set --
    if [ $m = bench-gnu ]; then source /ifs/hpc/home/szaghi/gnu/gnu.sh > /dev/null 2>&1; else source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1; fi
    cd "$RUN/src-core3" && rm -rf exe-bench && fobis build --mode $m --verbose > "$RUN/build-core3-$m.log" 2>&1 \
      && cp exe-bench/ruth_bench_euler "$RUN/core3-$m" && echo "built $m" ) || { echo "BUILD FAILED $m"; touch "$RUN/FAILED-core3"; exit 2; }
done
cd "$RUN"
for n in 1 2 3; do
  for m in bench-gnu bench-nvf; do
    ( set --
      if [ $m = bench-gnu ]; then source /ifs/hpc/home/szaghi/gnu/gnu.sh > /dev/null 2>&1; else source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1; fi
      ./core3-$m > core3-$m-$n.txt 2> core3-$m-$n.err; echo "core3 $m $n exit $? $(date +%T)" )
  done
done
touch DONE-core3
