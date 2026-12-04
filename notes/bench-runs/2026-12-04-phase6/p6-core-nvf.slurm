#!/bin/bash
# RUTH phase 6 (plan #1, step 6.4) on one core: bench-nvf, three runs of ruth_bench_phase6, built in a fresh copy of
# RUTH-p6.
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth-p6-core-nvf
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 01:30:00
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out
RUN=/ifs/hpc/home/szaghi/ruth-tests/phase6-2026-12-04
cd "$RUN" || exit 1
set --
if [ nvf = gnu ]; then source /ifs/hpc/home/szaghi/gnu/gnu.sh > /dev/null 2>&1; else source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1; fi
echo "job $SLURM_JOB_ID on $(hostname), cpus $(taskset -pc $$ | sed 's/.*: //'), $(lscpu | sed -n 's/^Model name: *//p')"
test -e "$RUN/corenvf-src" && { echo "corenvf-src exists: not reusing a build tree"; touch "$RUN/FAILED-corenvf"; exit 2; }
rsync -a /home/szaghi/RUTH-p6/ "$RUN/corenvf-src/" && cd "$RUN/corenvf-src" \
  && fobis build --mode bench-nvf > "$RUN/corenvf-build.log" 2>&1 \
  && cp exe-bench/ruth_bench_phase6 "$RUN/corenvf-bench6" && echo "built" || { echo "BUILD FAILED"; touch "$RUN/FAILED-corenvf"; exit 2; }
cd "$RUN"
for n in 1 2 3; do
  ./corenvf-bench6 > corenvf-bench6-$n.txt 2> corenvf-bench6-$n.err; echo "corenvf bench6 $n exit $? $(date +%T)"
done
touch DONE-corenvf
