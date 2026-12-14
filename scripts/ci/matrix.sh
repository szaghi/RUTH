#!/usr/bin/env bash
# The project's pipeline on one toolchain, run by .github/workflows/matrix.yml on each toolchain of the fobos
# [scaffold] matrix, with the fortran-toolchains environment contract: FC, CC, CXX, TOOLCHAIN, TOOLCHAIN_OS and
# TOOLCHAIN_FAMILY (gnu, nvf, intel, lfortran). Created once by fobis scaffold, then the project's: edit it freely. The same
# script runs locally, in `docker run <image>` and in CI.
#
# The families in NONBLOCKING_FAMILIES are evaluated, not enforced, by scripts/ci/evaluate.sh: FoBiS tests-<family>
# only, judged against scripts/ci/<family>-known-failures.txt, always exit 0. LFortran is one until it builds every test
# and that list is empty (its header names the LFortran gap in the way).
set -euo pipefail
NONBLOCKING_FAMILIES="lfortran"
case " $NONBLOCKING_FAMILIES " in *" $TOOLCHAIN_FAMILY "*) exec bash scripts/ci/evaluate.sh ;; esac
echo "toolchain: $TOOLCHAIN ($TOOLCHAIN_OS, $TOOLCHAIN_FAMILY), FC=$FC"
# one source per operator in the family (plan #1 step 4.1): no time step and no stencil written in RUTH's tests
python3 scripts/check_separation.py --self-test
python3 scripts/check_separation.py
# PENF, into src/third_party: the reusable workflow of ci.yml fetches by itself, this script is the project's
fobis fetch
fobis build --mode "tests-$TOOLCHAIN_FAMILY"
bash scripts/run_tests.sh
