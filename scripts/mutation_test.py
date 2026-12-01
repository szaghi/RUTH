#!/usr/bin/env python3
"""Mutation testing of RUTH's test suite: does every test-worthy defect make some test fail?

SETH's script (szaghi/SETH, scripts/mutation_test.py), adapted (plan #1, G2 and 3.5). Each mutant changes one thing in
a scratch copy of the tree (a coefficient, a sign, an index, a side, a branch condition of a kernel), the tests are
rebuilt (--force-compile) and run with scripts/run_tests.sh, and the mutant is *killed* when at least one test fails,
the integration harness of step 2.4 included. A surviving mutant is a defect the suite cannot see: the report lists
them. A mutant that does not build, or whose text is not found, counts as a survivor: it proves nothing.

Mutants are grouped by the module they plant a defect in (`euler`: ruth_euler; `exact`: ruth_euler_exact; `speeds`:
ruth_euler_speeds; `solvers`: ruth_euler_solvers and the EOS-free flux; `dispatch`: ruth_euler_dispatch); `--only`
takes group names, `--names` mutant names.

Usage (from the repository root, with fobis and the compilers of the mode on PATH, the dependencies fetched):

    python3 scripts/mutation_test.py [--mode tests-gnu] [--workdir DIR] [--only GROUP[,GROUP...]] [--names NAME[,...]]

The working tree is never modified: the copy goes to --workdir (default: a new temporary directory). Exit status 0
when every mutant is killed, 1 otherwise.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

EULER = 'src/lib/ruth_euler.F90'
EXACT = 'src/lib/ruth_euler_exact.F90'
SPEEDS = 'src/lib/ruth_euler_speeds.F90'
# the bodies compiled with a run-time width and once per fixed width (step 3.8): a mutant there reaches every build
SYSTEM = 'src/lib/ruth_euler_system.INC'
SPEEDS_BODY = 'src/lib/ruth_euler_speeds.INC'
SOLVERS = 'src/lib/ruth_euler_solvers.INC'
DISPATCH = 'src/lib/ruth_euler_dispatch.F90'

# (group, name, file, anchor, old, new): replace the first `old` at or after `anchor`. Anchors in code, never in a
# comment: a mutated comment is an equivalent mutant. No mutant only slows a convergence (a wrong Newton derivative, a
# different initial guess): Newton reaches the same root, and such a mutant is equivalent.
MUTANTS = [
    # the system layer
    ('euler', 'c2a-pressure-half', SYSTEM, 'qa(RUTH_IA_P) = (gamma - 1._R_P)', '0.5_R_P * q(RUTH_IQ_R)', '0.49_R_P * q(RUTH_IQ_R)'),
    ('euler', 'c2a-enthalpy-sign', SYSTEM, 'qa(RUTH_IA_H) = ', '(q(RUTH_IQ_RE) + qa(RUTH_IA_P))', '(q(RUTH_IQ_RE) - qa(RUTH_IA_P))'),
    ('euler', 'c2a-sound-speed', SYSTEM, 'qa(RUTH_IA_A) = sqrt(', 'sqrt(gamma *', 'sqrt(1.3_R_P *'),
    ('euler', 'c2a-scalar-divisor', SYSTEM, 'qa(RUTH_IA_S+v-RUTH_NV_EULER-1) = ', 'q(v) / q(RUTH_IQ_R)', 'q(v) / q(RUTH_IQ_RE)'),
    ('euler', 'eigenvalue-acoustic', EULER, 'lambda(1) = un - qa(RUTH_IA_A)', 'un - qa(RUTH_IA_A)', 'un - 0.9_R_P * qa(RUTH_IA_A)'),
    ('euler', 'eigenvalue-scalar', EULER, 'lambda(v) = un', 'lambda(v) = un', 'lambda(v) = un + qa(RUTH_IA_A)'),
    ('euler', 'tangent-collapsed', EULER, 'd2 = mod(d + 1, 3) + 1', 'd2 = mod(d + 1, 3) + 1', 'd2 = mod(d, 3) + 1'),
    ('euler', 'right-vector-energy', EULER, 'er(5,1)    = H - a * u(d)', 'H - a * u(d)', 'H + a * u(d)'),
    ('euler', 'left-vector-b1', EULER, 'el(2,1) = 1._R_P - b1', '1._R_P - b1', '1._R_P + b1'),
    ('euler', 'left-vector-acoustic', EULER, 'el(1,1+d)  = el(1,1+d) - 0.5_R_P / a', '- 0.5_R_P / a', '+ 0.5_R_P / a'),
    ('euler', 'left-vector-scalar', EULER, 'el(v,1) = -sc', 'el(v,1) = -sc', 'el(v,1) = sc'),
    ('euler', 'flux-pressure', SYSTEM, 'f(RUTH_IQ_RU+d-1) = f(RUTH_IQ_RU+d-1) + qa(RUTH_IA_P)', '+ qa(RUTH_IA_P)', '+ 0.5_R_P * qa(RUTH_IA_P)'),
    ('euler', 'flux-energy', SYSTEM, 'f(RUTH_IQ_RE) = (q(RUTH_IQ_RE) + qa(RUTH_IA_P)) * un', '(q(RUTH_IQ_RE) + qa(RUTH_IA_P)) * un', 'q(RUTH_IQ_RE) * un'),
    ('euler', 'roe-weight', SYSTEM, 'cL = wL / (wL + wR)', 'cL = wL / (wL + wR)', 'cL = 0.5_R_P'),
    ('euler', 'roe-sound-speed', SYSTEM, 'roe(RUTH_IA_A) = sqrt(', '(gamma - 1._R_P)', '(gamma - 0.9_R_P)'),
    ('euler', 'p2c-kinetic-energy', EULER, 'q(RUTH_IQ_RE) = p / (gamma - 1._R_P)', '+ 0.5_R_P * r', '+ 0.25_R_P * r'),
    # the exact solver
    ('exact', 'vacuum-condition', EXACT, 'return ! a vacuum side', '(cL + cR) <= uR - uL', 'cL <= uR - uL'),
    ('exact', 'star-velocity-sign', EXACT, 'u_star = 0.5_R_P * (uL + uR)', '(fR - fL)', '(fL - fR)'),
    ('exact', 'shock-coefficient', EXACT, 'aK = 2._R_P / ((gamma + 1._R_P) * rK)', 'aK = 2._R_P /', 'aK = 2.1_R_P /'),
    ('exact', 'rarefaction-exponent', EXACT, 'if (p <= pK) then ! rarefaction', '(2._R_P * gamma)) - 1._R_P)', '(2.2_R_P * gamma)) - 1._R_P)'),
    ('exact', 'left-shock-density', EXACT, 'if (p_star > pL) then ! left shock', '(ratio * g6 + 1._R_P)', '(ratio * g6 + 1.1_R_P)'),
    ('exact', 'right-shock-speed', EXACT, 'speed = uR + cR * sqrt(', 'sqrt(g2 * ratio + g1)', 'sqrt(g2 * ratio)'),
    ('exact', 'left-fan-velocity', EXACT, 'pure subroutine left_rarefaction(', '* uL + s)', '* uL - s)'),
    ('exact', 'right-fan-sound', EXACT, 'pure subroutine right_rarefaction(', '(cR - 0.5_R_P * (gamma - 1._R_P) * (uR - s))', '(cR + 0.5_R_P * (gamma - 1._R_P) * (uR - s))'),
    ('exact', 'star-isentrope', EXACT, 'else ! left rarefaction', '(1._R_P / gamma)', '(1._R_P / (gamma + 0.1_R_P))'),
    ('exact', 'flux-tangential-side', EXACT, 'if (side < 0_I4P) then\n      ut1 = qL', 'ut1 = qL(RUTH_IQ_RU+d1-1) / qL(RUTH_IQ_R)', 'ut1 = qR(RUTH_IQ_RU+d1-1) / qR(RUTH_IQ_R)'),
    ('exact', 'flux-energy-transverse', EXACT, 'e = p / (gamma - 1._R_P)', '(un**2 + ut1**2 + ut2**2)', '(un**2)'),
    ('exact', 'flux-scalar-side', EXACT, 'f(v) = r * un * qL(v)', 'qL(v) / qL(RUTH_IQ_R)', 'qR(v) / qR(RUTH_IQ_R)'),
    ('exact', 'flux-vacuum', EXACT, 'if (side == 0_I4P) return ! vacuum', 'if (side == 0_I4P) return ! vacuum', 'if (.false.) return ! vacuum'),
    # the wave speeds (step 3.5)
    ('speeds', 'einfeldt-left-max', SPEEDS_BODY, 'sL = min(qaL(', 'sL = min(', 'sL = max('),
    ('speeds', 'einfeldt-right-roe-sign', SPEEDS_BODY, 'sR = max(qaR(', 'roe(RUTH_IA_U+d-1) + roe(RUTH_IA_A))', 'roe(RUTH_IA_U+d-1) - roe(RUTH_IA_A))'),
    ('speeds', 'einfeldt-left-side', SPEEDS_BODY, 'sL = min(qaL(', 'qaL(RUTH_IA_U+d-1) - qaL(RUTH_IA_A)', 'qaR(RUTH_IA_U+d-1) - qaR(RUTH_IA_A)'),
    ('speeds', 'einfeldt-roe-direction', SPEEDS_BODY, 'sL = min(qaL(', 'roe(RUTH_IA_U+d-1) - roe(RUTH_IA_A))', 'roe(RUTH_IA_U) - roe(RUTH_IA_A))'),
    ('speeds', 'davis-left', SPEEDS, 'sL = min(unL - aL, unR - aR)', 'unR - aR)', 'unR + aR)'),
    ('speeds', 'davis-right', SPEEDS, 'sR = max(unL + aL, unR + aR)', 'unR + aR)', 'unR)'),
    ('speeds', 'contact-pressure-sign', SPEEDS_BODY, 'sM = (pR - pL +', 'sM = (pR - pL +', 'sM = (pL - pR +'),
    ('speeds', 'contact-denominator', SPEEDS_BODY, 'sM = (pR - pL +', '(rL * (sL - unL) - rR * (sR - unR))', '(rL * (sL - unL) + rR * (sR - unR))'),
    ('speeds', 'contact-momentum-speed', SPEEDS_BODY, 'sM = (pR - pL +', 'rL * unL * (sL - unL)', 'rL * unL * (sR - unL)'),
    # LLF, HLL, HLLC (step 3.5)
    ('solvers', 'llf-dissipation-factor', SOLVERS, 'pure subroutine RK_LLF_CORE(', '0.5_R_P * s * (qR(v) - qL(v))', 's * (qR(v) - qL(v))'),
    ('solvers', 'llf-average', SOLVERS, 'pure subroutine RK_LLF_CORE(', '(fL(v) + fR(v))', '(fL(v) + fL(v))'),
    ('solvers', 'llf-speed-one-side', SOLVERS, 'pure subroutine RK_LLF_WAVES(', ', abs(qaR(RUTH_IA_U+d-1)) + qaR(RUTH_IA_A))', ', 0._R_P)'),
    ('solvers', 'llf-speed-no-abs', SOLVERS, 'pure subroutine RK_LLF_WAVES(', 's = max(abs(qaL(RUTH_IA_U+d-1))', 's = max((qaL(RUTH_IA_U+d-1))'),
    ('solvers', 'llf-left-pressure', SOLVERS, 'pure subroutine RK_LLF_SPEEDS(', 'q=qL, qa=qaL, f=fL(1:RK_NV)', 'q=qL, qa=qaR, f=fL(1:RK_NV)'),
    ('solvers', 'hll-left-branch', SOLVERS, 'pure subroutine RK_HLL_CORE(', 'if (sL >= 0._R_P) then', 'if (sL >= 1._R_P) then'),
    ('solvers', 'hll-right-branch', SOLVERS, 'pure subroutine RK_HLL_CORE(', 'elseif (sR <= 0._R_P) then', 'elseif (sR <= -1._R_P) then'),
    ('solvers', 'hll-jump-sign', SOLVERS, 'pure subroutine RK_HLL_CORE(', '+ sL * sR * (qR(v) - qL(v))', '- sL * sR * (qR(v) - qL(v))'),
    ('solvers', 'hll-fluxes-swapped', SOLVERS, 'pure subroutine RK_HLL_CORE(', 'sR * fL(v) - sL * fR(v)', 'sR * fR(v) - sL * fL(v)'),
    ('solvers', 'hll-right-pressure', SOLVERS, 'pure subroutine RK_HLL_SPEEDS(', 'q=qR, qa=qaR, f=fR(1:RK_NV)', 'q=qR, qa=qaL, f=fR(1:RK_NV)'),
    ('solvers', 'hll-speeds-sides', SOLVERS, 'pure subroutine RK_HLL_WAVES(', 'qaL=qaL(1:RK_NA), qaR=qaR(1:RK_NA)', 'qaL=qaR(1:RK_NA), qaR=qaL(1:RK_NA)'),
    ('solvers', 'hllc-contact-branch', SOLVERS, 'pure subroutine RK_HLLC_CORE(', 'elseif (sM >= 0._R_P) then', 'elseif (sM >= 0.1_R_P) then'),
    ('solvers', 'hllc-right-branch', SOLVERS, 'pure subroutine RK_HLLC_CORE(', 'elseif (sR > 0._R_P) then', 'elseif (sR > 0.1_R_P) then'),
    ('solvers', 'hllc-left-star-speed', SOLVERS, 'pure subroutine RK_HLLC_CORE(', 's=sL, sM=sM, q=qL', 's=sR, sM=sM, q=qL'),
    ('solvers', 'hllc-right-star-pressure', SOLVERS, 'pure subroutine RK_HLLC_CORE(', 'q=qR, qa=qaR, fK=fR,', 'q=qR, qa=qaL, fK=fR,'),
    ('solvers', 'hllc-contact-pressures', SOLVERS, 'call RK_CONTACT(', 'pL=qaL(RUTH_IA_P)', 'pL=qaR(RUTH_IA_P)'),
    ('solvers', 'hllc-entry-auxiliary', SOLVERS, 'pure subroutine RK_HLLC_WAVES(', 'qR=qR, qaR=qaR(1:RK_NA)', 'qR=qR, qaR=qaL(1:RK_NA)'),
    ('solvers', 'hllc-core-normal-velocity', SOLVERS, 'pure subroutine RK_HLLC_CORE(', 'unL = qaL(RUTH_IA_U+d-1)', 'unL = qaL(RUTH_IA_U)'),
    ('solvers', 'star-density', SOLVERS, 'pure subroutine RK_STAR(', '/ (s - sM)', '/ (s + sM)'),
    ('solvers', 'star-normal-momentum', SOLVERS, 'pure subroutine RK_STAR(', 'qs(RUTH_IQ_RU+d-1) = c * sM', 'qs(RUTH_IQ_RU+d-1) = c * un'),
    ('solvers', 'star-energy-sign', SOLVERS, 'pure subroutine RK_STAR(', '(sM + qa(RUTH_IA_P) / (q(RUTH_IQ_R) * (s - un)))', '(sM - qa(RUTH_IA_P) / (q(RUTH_IQ_R) * (s - un)))'),
    ('solvers', 'star-tangential', SOLVERS, 'pure subroutine RK_STAR(', 'qs(RUTH_IQ_RV) = c * qa(RUTH_IA_V)', 'qs(RUTH_IQ_RV) = c * qa(RUTH_IA_W)'),
    ('solvers', 'star-scalar', SOLVERS, 'pure subroutine RK_STAR(', 'qs(v) = c * q(v) / q(RUTH_IQ_R)', 'qs(v) = q(v)'),
    ('solvers', 'star-flux-sign', SOLVERS, 'pure subroutine RK_STAR(', 'qs(v) = c * q(v) / q(RUTH_IQ_R)', 'qs(v) = 2._R_P * q(v) - c * q(v) / q(RUTH_IQ_R)'),
    ('solvers', 'star-normal-velocity', SOLVERS, 'pure subroutine RK_STAR(', 'un = qa(RUTH_IA_U+d-1)', 'un = qa(RUTH_IA_V)'),
    ('solvers', 'llf-entry-gamma', SOLVERS, 'pure subroutine RK_LLF_WAVES(', 'gamma=gamma, R=1._R_P, q=qL', 'gamma=1.3_R_P, R=1._R_P, q=qL'),
    ('solvers', 'llf-plain-speed-one-side', SOLVERS, 'pure subroutine RK_LLF(', ', abs(qaR(RUTH_IA_U+d-1)) + qaR(RUTH_IA_A))', ', 0._R_P)'),
    ('solvers', 'hll-plain-speeds-sides', SOLVERS, 'pure subroutine RK_HLL(', 'qaL=qaL(1:RK_NA), qaR=qaR(1:RK_NA), sL=sL', 'qaL=qaR(1:RK_NA), qaR=qaL(1:RK_NA), sL=sL'),
    ('solvers', 'hllc-plain-flux-side', SOLVERS, 'pure subroutine RK_HLLC(', 'q=qR, qa=qaR(1:RK_NA), f=fR(1:RK_NV)', 'q=qR, qa=qaL(1:RK_NA), f=fR(1:RK_NV)'),
    ('solvers', 'llf-entry-flux-side', SOLVERS, 'pure subroutine RK_LLF_WAVES(', 'q=qL, qa=qaL(1:RK_NA), f=fL(1:RK_NV)', 'q=qL, qa=qaR(1:RK_NA), f=fL(1:RK_NV)'),
    ('solvers', 'hll-entry-flux-side', SOLVERS, 'pure subroutine RK_HLL_WAVES(', 'q=qR, qa=qaR(1:RK_NA), f=fR(1:RK_NV)', 'q=qR, qa=qaL(1:RK_NA), f=fR(1:RK_NV)'),
    ('solvers', 'hllc-entry-flux-side', SOLVERS, 'pure subroutine RK_HLLC_WAVES(', 'q=qR, qa=qaR(1:RK_NA), f=fR(1:RK_NV)', 'q=qR, qa=qaL(1:RK_NA), f=fR(1:RK_NV)'),
    # the dispatcher (step 3.5)
    ('dispatch', 'dispatch-llf-is-hll', DISPATCH, 'case(RUTH_EULER_SOLVER_LLF)', 'call ruth_euler_llf_nv5(', 'call ruth_euler_hll_nv5('),
    ('dispatch', 'dispatch-hllc-is-hll', DISPATCH, 'case(RUTH_EULER_SOLVER_HLLC)', 'call ruth_euler_hllc_nv5(', 'call ruth_euler_hll_nv5('),
    ('dispatch', 'dispatch-hll-direction', DISPATCH, 'case(RUTH_EULER_SOLVER_HLL)', 'd=d,', 'd=1_I4P,'),
    ('dispatch', 'dispatch-unknown-zero', DISPATCH, 'case default', 'f = RUTH_NAN', 'f = 0._R_P'),
    ('dispatch', 'dispatch-hllc-gamma', DISPATCH, 'case(RUTH_EULER_SOLVER_HLLC)', 'gamma=gamma', 'gamma=1.3_R_P'),
    ('dispatch', 'dispatch-llf-states', DISPATCH, 'case(RUTH_EULER_SOLVER_LLF)', 'qL=qL, qR=qR', 'qL=qR, qR=qL'),
]
DEPENDENCIES = ('PENF', 'FUNDAL', 'SELAH', 'GIDEON', 'SETH')


def run(cmd: list[str], cwd: Path, timeout: int = 3600) -> subprocess.CompletedProcess:
    """Run a command in `cwd`, capturing its output."""
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout, check=False)


def failing_tests(work: Path, mode: str) -> tuple[bool, list[str]]:
    """Build the tests; return (built, names of the failing test programs)."""
    # --force-compile: FoBiS does not rebuild the dependents of a changed file reliably across include bodies, so an
    # incremental build could keep a stale mutant compiled in, or miss a new one
    b = run(['fobis', 'build', '--mode', mode, '--force-compile'], work)
    if b.returncode != 0 or not (work / 'exe').exists():
        return False, []
    t = run(['bash', 'scripts/run_tests.sh'], work)
    # the report lines of run_tests.sh: '  FAIL  <name> (<reason>)' (a test's own 'FAILED: ...' messages are not)
    failed = [line.split()[1].split('/')[-1] for line in t.stdout.splitlines() if line.split()[:1] in (['FAIL'], ['XPASS'])]
    if t.returncode != 0 and not failed:
        failed = ['(run_tests.sh failed)']
    return True, failed


def main() -> int:
    """Run the baseline, then every selected mutant, and report the survivors."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--mode', default='tests-gnu')
    ap.add_argument('--workdir', type=Path)
    ap.add_argument('--only', help='comma-separated groups (default: all)')
    ap.add_argument('--names', help='comma-separated mutant names (default: all of the groups)')
    args = ap.parse_args()
    groups = set(args.only.split(',')) if args.only else None
    names = set(args.names.split(',')) if args.names else None
    selected = [m for m in MUTANTS if (groups is None or m[0] in groups) and (names is None or m[1] in names)]
    repo = Path.cwd()
    work = args.workdir or Path(tempfile.mkdtemp(prefix='ruth-mutants-'))
    if work.exists():
        shutil.rmtree(work)
    files = run(['git', 'ls-files'], repo).stdout.split() + run(
        ['git', 'ls-files', '--others', '--exclude-standard'], repo
    ).stdout.split()
    for f in files:
        if not (repo / f).is_file():
            continue
        dst = work / f
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(repo / f, dst)
    for dep in DEPENDENCIES:
        shutil.copytree(repo / 'src/third_party' / dep, work / 'src/third_party' / dep)
    built, failed = failing_tests(work, args.mode)
    if not built or failed:
        print(f'baseline is not green ({failed}): fix the suite first')
        return 1
    print(f'baseline green in {work}; {len(selected)} mutants')
    sys.stdout.flush()
    survivors = []
    for _group, name, rel, anchor, old, new in selected:
        path = work / rel
        original = path.read_text()
        i = original.find(anchor)
        j = original.find(old, i) if i >= 0 else -1
        if i < 0 or j < 0:
            print(f'{name:28s} NOT APPLIED (anchor or text not found)')
            survivors.append(name)
            continue
        path.write_text(original[:j] + new + original[j + len(old) :])
        built, failed = failing_tests(work, args.mode)
        path.write_text(original)
        if not built:
            print(f'{name:28s} does not build (invalid mutant)')
            survivors.append(name)
        elif failed:
            print(f'{name:28s} killed by {", ".join(sorted(set(failed)))}')
        else:
            print(f'{name:28s} SURVIVED')
            survivors.append(name)
        sys.stdout.flush()
    print(f'{len(selected) - len(survivors)} of {len(selected)} mutants killed')
    if survivors:
        print('survivors: ' + ', '.join(survivors))
    return 0 if not survivors else 1


if __name__ == '__main__':
    sys.exit(main())
