#!/bin/bash
# RUTH plan #1 step 3.6, the core: FLUME's kernels against RUTH's and the dispatcher, one core of a medooza node,
# bench-gnu and bench-nvf built inside the job, three whole-program runs each, alternating.
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth-bench36-core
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
echo "job $SLURM_JOB_ID on $(hostname), cpus $(taskset -pc $$ | sed 's/.*: //'), $(lscpu | sed -n 's/^Model name: *//p')"
build() { # $1 toolchain script, $2 mode
  ( toolchain=$1 mode=$2; set --
    source "$toolchain" > /dev/null 2>&1 || exit 1
    set -- "$toolchain" "$mode"
    cd "$SRC" && rm -rf exe-bench && fobis build --mode "$2" --verbose > "$RUN/build-$2.log" 2>&1 \
      && cp exe-bench/ruth_bench_euler "$RUN/$2" && echo "built $2" )
}
build /ifs/hpc/home/szaghi/gnu/gnu.sh bench-gnu || { echo "BUILD FAILED bench-gnu"; touch FAILED; exit 2; }
build /ifs/hpc/home/szaghi/nvidia/nvhpc.sh bench-nvf || { echo "BUILD FAILED bench-nvf"; touch FAILED; exit 2; }
rm -rf "$SRC/exe-bench"
for n in 1 2 3; do
  ( set --; source /ifs/hpc/home/szaghi/gnu/gnu.sh > /dev/null 2>&1; ./bench-gnu > core-bench-gnu-$n.txt 2> core-bench-gnu-$n.err; echo "bench-gnu $n exit $? $(date +%T)" )
  ( set --; source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1; ./bench-nvf > core-bench-nvf-$n.txt 2> core-bench-nvf-$n.err; echo "bench-nvf $n exit $? $(date +%T)" )
done
touch DONE-core
