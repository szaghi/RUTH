#!/bin/bash
# RUTH plan #1 step 1.3: the core baseline of ADAM's frozen Euler kernels, on one core of a medooza node.
# Builds bench-gnu (gfortran 16.2) and bench-nvf (nvfortran 26.9) inside the job, then 3 whole-program runs of each,
# alternating, on the job's single core (ThreadsPerCore=1, cgroup-bound: one physical core). Bench defaults: 2^22 faces,
# 20 timed passes after 1 warm-up.
#SBATCH -A iacroma
#SBATCH -p prod-gn
#SBATCH -J ruth-bench-core
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 01:30:00
#SBATCH -o %x.%j.out
#SBATCH -e %x.%j.out

RUN=/ifs/hpc/home/szaghi/ruth-tests/bench-core-2026-11-30
SRC=/home/szaghi/RUTH
cd "$RUN" || exit 1
echo "job $SLURM_JOB_ID on $(hostname), cpus $(taskset -pc $$ | sed 's/.*: //'), $(lscpu | sed -n 's/^Model name: *//p')"
date

build() { # $1 toolchain script, $2 mode; the script is sourced with no arguments (nvhpc.sh reads $1 as its MPI flavour)
  ( toolchain=$1 mode=$2; set --
    source "$toolchain" > /dev/null 2>&1 || exit 1
    set -- "$toolchain" "$mode"
    cd "$SRC" && rm -rf exe-bench && fobis build --mode "$2" --verbose > "$RUN/build-$2.log" 2>&1 \
      && cp exe-bench/ruth_bench_euler "$RUN/$2" && echo "built $2: $(grep -m1 -oE '(gfortran|nvfortran) -O[^ ]*( -[a-z][^ ]*)*' "$RUN/build-$2.log")" )
}
build /ifs/hpc/home/szaghi/gnu/gnu.sh bench-gnu || { echo "BUILD FAILED bench-gnu"; touch FAILED; exit 2; }
build /ifs/hpc/home/szaghi/nvidia/nvhpc.sh bench-nvf || { echo "BUILD FAILED bench-nvf"; touch FAILED; exit 2; }
rm -rf "$SRC/exe-bench"

for n in 1 2 3; do
  ( source /ifs/hpc/home/szaghi/gnu/gnu.sh > /dev/null 2>&1; ./bench-gnu > run-bench-gnu-$n.txt 2> run-bench-gnu-$n.err; echo "bench-gnu $n exit $? $(date +%T)" )
  ( source /ifs/hpc/home/szaghi/nvidia/nvhpc.sh > /dev/null 2>&1; ./bench-nvf > run-bench-nvf-$n.txt 2> run-bench-nvf-$n.err; echo "bench-nvf $n exit $? $(date +%T)" )
done
date
touch DONE
