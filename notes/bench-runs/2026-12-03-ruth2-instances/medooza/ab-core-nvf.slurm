#!/bin/bash
# RUTH#2 step 1.2 on one core: the performance A/B, bench-nvf of main (5878d97) and of the step, built in the job, three
# runs each, interleaved (main, step, main, ...), on the job's single core.
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth2-ab-core-nvf
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/ruth2-2026-12-03
cd "$RUN" || exit 1
set --
if [ nvf = gnu ]; then source /ifs/hpc/home/szaghi/gnu/gnu.sh > /dev/null 2>&1; else source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1; fi
echo "job $SLURM_JOB_ID on $(hostname), cpus $(taskset -pc $$ | sed 's/.*: //'), $(lscpu | sed -n 's/^Model name: *//p')"
for t in main s12; do
  mkdir -p "$RUN/corenvf-src-$t" && rsync -a --delete "/home/szaghi/RUTH-$t/" "$RUN/corenvf-src-$t/" && cd "$RUN/corenvf-src-$t" \
    && rm -rf exe-bench && fobis build --mode bench-nvf --verbose > "$RUN/corenvf-build-$t.log" 2>&1 \
    && cp exe-bench/ruth_bench_euler "$RUN/corenvf-bench-$t" && echo "built $t" || { echo "BUILD FAILED $t"; touch "$RUN/FAILED-corenvf"; exit 2; }
done
cd "$RUN"
for n in 1 2 3; do
  for t in main s12; do
    ./corenvf-bench-$t > corenvf-$t-$n.txt 2> corenvf-$t-$n.err; echo "corenvf $t $n exit $? $(date +%T)"
  done
done
touch DONE-corenvf
