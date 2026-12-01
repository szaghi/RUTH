#!/bin/bash
# RUTH plan #1 step 3.6, the core, v2 (HLLC star flux without a local array): bench-gnu and bench-gnu-lto (link-time
# optimisation: does the nv dummy of D3 cost anything once inlined?), built in a copy inside the job, three runs each.
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth-bench36-corev2
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/bench-36-2026-12-01
SRC=/home/szaghi/RUTH
cd "$RUN" || exit 1
set --
source /ifs/hpc/home/szaghi/gnu/gnu.sh > /dev/null 2>&1 || { echo "toolchain failed"; touch FAILED-corev2; exit 1; }
echo "job $SLURM_JOB_ID on $(hostname), cpus $(taskset -pc $$ | sed 's/.*: //')"
mkdir -p "$RUN/src-corev2" && rsync -a --delete --exclude /exe-bench "$SRC/" "$RUN/src-corev2/" && cd "$RUN/src-corev2" || exit 2
for m in bench-gnu bench-gnu-lto; do
  rm -rf exe-bench && fobis build --mode $m --verbose > "$RUN/build-corev2-$m.log" 2>&1 && cp exe-bench/ruth_bench_euler "$RUN/corev2-$m" \
    && echo "built $m" || { echo "BUILD FAILED $m"; touch "$RUN/FAILED-corev2"; exit 2; }
done
cd "$RUN"
for n in 1 2 3; do
  for m in bench-gnu bench-gnu-lto; do
    ./corev2-$m > corev2-$m-$n.txt 2> corev2-$m-$n.err; echo "corev2 $m $n exit $? $(date +%T)"
  done
done
touch DONE-corev2
