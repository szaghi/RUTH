#!/usr/bin/env python3
"""Check that a library's tests do not re-implement another library's operators (SELAH issue #2, RUTH #1 step 4.1).

Why this script exists: the time operators live in SELAH only, the space operators in GIDEON and SETH only, the Riemann
solvers in RUTH only. A test that writes its own Runge-Kutta step (in GIDEON, SETH or RUTH), its own stencil (in SELAH
or RUTH) or its own Riemann solver (in SELAH, GIDEON or SETH) is a second source of truth that drifts from the first:
SELAH's issue #2 removed eleven such copies. This check, the same file in the four repositories, stops one from coming
back unnoticed. It reads the fobos [project] name to know which rule applies:

- SELAH (time operators): no stencil in src/tests/ and docs/examples/src/, i.e. no assignment to an array element
  that combines neighbour values a(i+-m), a(j+-m), a(k+-m) with an arithmetic operator, outside the procedures named
  fill_ghosts (a ghost fill copies values, it is the test problem's boundary condition) and outside calls (a call
  gathers a window for GIDEON); a scalar on the left (a norm, a total variation) is a diagnostic, not a residual;
- GIDEON and SETH (space operators): no Runge-Kutta combination in src/tests/ and docs/examples/src/: the SSP-RK3
  stages (0.75 u + 0.25 ..., u/3 + 2/3 ...) or the classic RK4 sum (k1 + 2 k2 + 2 k3 + k4);
- RUTH (Riemann solvers): neither, in src/tests/ and src/tests/harness/ (the frozen ADAM copies of
  src/tests/adam_reference/ are ADAM's code, the reference of the bitwise tests, and are not read): its integration
  harness takes the reconstruction from SETH, the face derivatives from GIDEON and the step from SELAH;
- SELAH, GIDEON and SETH, besides their own rule: no Riemann solver, i.e. no Rusanov average
  (0.5 (f_L + f_R) - 0.5 a (q_R - q_L)), no HLL combination (S_R f_L - S_L f_R ...), and no procedure named after a
  solver or the exact solution's parts (hll, hllc, llf, rusanov, roe, star, star_state, pfun,
  pressure_function, riemann_sample ...): the fluxes come from RUTH.

The patterns are regular expressions, not a Fortran parser: a false positive is waived by name in WAIVERS below, with
the reason. `--self-test` plants a copy of each kind in a scratch file and checks that the rule catches it.

Usage: python3 scripts/check_separation.py [--root DIR] [--self-test]     (exit status 1 on a finding)
"""

from __future__ import annotations

import argparse
import re
import sys
import tempfile
from pathlib import Path

# a neighbour index i+1, j-2, k+m ... inside an array reference (an integer or a named offset: i - 0.5_R_P, a cell
# centre, is not one)
NEIGHBOUR = re.compile(r'\(\s*[^()]*\b[ijk]\s*[-+]\s*(?:\d+(?![.\d_])|[A-Za-z]\w*)[^()]*\)')
# an arithmetic operator applied to an array element: a(...) op  or  op a(...)
ARITH = re.compile(r'\)\s*[-+*/]\s*[\w.(]|[-+*/]\s*\w+\s*\(')
RK3 = re.compile(r'0\.75_R_P\s*\*.*0\.25_R_P|/\s*3\._R_P\s*\+\s*2\._R_P\s*/\s*3\._R_P|\(2\._R_P\s*/\s*3\._R_P\)\s*\*')
RK4 = re.compile(r'\bk1\b\s*\+\s*2\w*\s*\*\s*k2\b')
# a Riemann solver: Rusanov's average, the HLL combination, or a procedure named after a solver
RUSANOV = re.compile(r'0\.5_R_P\s*\*\s*\(.*\+.*\)\s*-\s*0\.5_R_P\s*\*\s*\w+\s*\*\s*\(')
HLL = re.compile(r'\bs[rR]\s*\*\s*f[lL]\w*\b.*\bs[lL]\s*\*\s*f[rR]')
SOLVER = re.compile(r'(?i)^(?:\w+\s+)*(?:subroutine|function)\s+(hllc?|hlld|llf|rusanov|roe|star_state|pfun|'
                    r'exact_riemann\w*|riemann_flux|riemann_sample|pressure_function|star)\b')

# file name -> (pattern that a waived line matches, reason)
WAIVERS: dict[str, list[tuple[str, str]]] = {
    'selah_adam_reference.F90': [(r'bk\(i,k\+1\)', "ADAM's tableau conversion, copied verbatim: k is a stage "
                                                    'index, not a neighbour')],
    't03_advection.F90': [('.', "SETH tutorial chapter 3 writes its SSP-RK3 by hand to show what a time step is (the "
                                 'later chapters take it from SELAH)')],
    't08_positivity.F90': [(r'\bflow\s*=', 'SETH tutorial chapter 8 shows the first-order Lax-Friedrichs flux the '
                                            'positivity limiter blends with, beside its condition 2 dt/h a <= 1: the '
                                            'flux is the lesson (SETH issue #12, D4 C; chapter 7 takes RUTH\'s exact '
                                            'solution)')],
    'check_install.F90': [(r'bt%a\(i,1:i-1\)', 'the Installation page writes one explicit Runge-Kutta step by hand from '
                                                 'the tableau, to check the install: i is a stage index, not a neighbour')],
    'ruth_vv_harness.F90': [(r'sum\(el\(k,:\)', 'the characteristic projection of the stencil window, the caller\'s '
                                                  'job by RUTH\'s decision D1: a gather for SETH\'s interpolation'),
                            (r'fhat\(:,i-1\)|fx\(:,i-1,j(?:,k)?\)', 'the conservative difference of the face fluxes, the '
                                                            'residual every finite-difference scheme assembles; no '
                                                            'library of the family has a kernel for it')],
    'ruth_vv_harness_sys.F90': [(r'sum\(el\(k,1:nv\)', 'the characteristic projection of the stencil window, as in '
                                                           'ruth_vv_harness.F90 (D1): a gather for SETH\'s interpolation'),
                                (r'fhat\(1:nv,i-1\)|fx\(:,i-1,j(?:,k)?\)', 'the conservative difference of the face fluxes, as '
                                                                    'in ruth_vv_harness.F90: no library of the family '
                                                                    'has a kernel for it')],
    'ruth_vv_baro1d.F90': [(r'ref\(\(i-1\)\*r\+1:i\*r\)', 'the reference density averaged onto the coarse cell i '
                                                           '(a diagnostic): (i-1)*r is a block offset, not a neighbour')],
    'ruth_vv_mhd1d.F90': [(r'ref\(\(i-1\)\*r\+1:i\*r\)', 'the reference density averaged onto the coarse cell i '
                                                          '(a diagnostic): (i-1)*r is a block offset, not a neighbour')],
    'seth_test_tables.F90': [(r'NP_RBF_P|pair\s*=', 'a row of the non-polynomial tables is a 3/4, 1/4 average of '
                                                       'two stencils: a space-operator coefficient, not a time step')],
}


def project(root: Path) -> str:
    m = re.search(r'(?m)^\s*name\s*=\s*(\S+)', (root / 'fobos').read_text())
    if not m:
        sys.exit('check_separation: no [project] name in fobos')
    return m.group(1)


def statements(path: Path):
    """(line number, statement, enclosing procedure) of a Fortran source, continuation lines joined, comments cut."""
    proc = ''
    buf, start = '', 0
    for n, raw in enumerate(path.read_text(errors='replace').splitlines(), 1):
        code = raw.split('!')[0].rstrip()
        if not buf:
            start = n
        if code.endswith('&'):
            buf += code[:-1] + ' '
            continue
        stmt = (buf + code).strip()
        buf = ''
        m = re.match(r'(?i)(?:\w+\s+)*(subroutine|function)\s+(\w+)', stmt)
        if m and not stmt.lower().startswith('end'):
            proc = m.group(2).lower()
        for part in stmt.split(';'):
            if part.strip():
                yield start, part.strip(), proc


def waived(path: Path, stmt: str) -> bool:
    return any(re.search(p, stmt) for p, _ in WAIVERS.get(path.name, []))


def stencils(path: Path) -> list[str]:
    out = []
    for n, s, proc in statements(path):
        if proc == 'fill_ghosts' or re.match(r'(?i)call\b', s) or '=' not in s or s.lower().startswith('do '):
            continue
        lhs, rhs = s.split('=', 1)
        if '(' not in lhs:  # a scalar (a norm, a sum, a coordinate): a diagnostic, not a residual array
            continue
        if NEIGHBOUR.search(rhs) and ARITH.search(rhs) and not waived(path, s):
            out.append(f'{path}:{n}: stencil: {s[:110]}')
    return out


def rk_steps(path: Path) -> list[str]:
    return [f'{path}:{n}: Runge-Kutta step: {s[:110]}' for n, s, _ in statements(path)
            if (RK3.search(s) or RK4.search(s)) and not waived(path, s)]


def riemann(path: Path) -> list[str]:
    out = []
    for n, s, _ in statements(path):
        if (RUSANOV.search(s) or HLL.search(s) or SOLVER.search(s)) and not waived(path, s):
            out.append(f'{path}:{n}: Riemann solver: {s[:110]}')
    return out


def check(root: Path) -> list[str]:
    name = project(root)
    files = sorted((root / 'src/tests').glob('*.[fF]90')) + sorted((root / 'docs/examples/src').glob('*.[fF]90'))
    if name == 'SELAH':
        return [f for p in files for f in stencils(p) + riemann(p)]
    if name in ('GIDEON', 'SETH'):
        return [f for p in files for f in rk_steps(p) + riemann(p)]
    if name == 'RUTH':
        files += sorted((root / 'src/tests/harness').glob('*.[fF]90'))
        return [f for p in files for f in rk_steps(p) + stencils(p)]
    sys.exit(f'check_separation: project {name} has no rule (SELAH, GIDEON, SETH, RUTH)')


def self_test() -> int:
    """Plant a stencil and a Runge-Kutta step in scratch files: each rule must catch its copy."""
    planted = {
        'stencil.F90': ('      r(1,i,1,1,b) = -(u(1,i+1,1,1,b) - u(1,i-1,1,1,b)) / (2._R_P*dx)\n', stencils),
        'gather.F90': ('      w = [u(1,i-1,1,1,b), u(1,i,1,1,b)]\n      call gideon_fv_face_c2(w, fr)\n', stencils),
        'centres.F90': ('      q(1,i,1,1,1) = sin(6.28_R_P * (i - 0.5_R_P) * dx)\n', stencils),
        'tv.F90': ('      v = v + abs(q(1,i+1,1,1,1) - q(1,i,1,1,1))\n', stencils),
        'rk3.F90': ('      u2 = 0.75_R_P*u + 0.25_R_P*(u1 + dt*r)\n', rk_steps),
        'rk4.F90': ('      u = u + DT*(k1 + 2*k2 + 2*k3 + k4)/6\n', rk_steps),
        'llf.F90': ('      f = 0.5_R_P*(flux(ql) + flux(qr)) - 0.5_R_P*a*(qr - ql)\n', riemann),
        'hll.F90': ('      f = (sr*fl - sl*fr + sl*sr*(qr - ql))/(sr - sl)\n', riemann),
        'hllc.F90': ('   contains\n   pure function hllc(ql, qr) result(f)\n   real :: ql, qr, f\n   f = ql\n   endfunction hllc\n',
                     riemann),
        'flux.F90': ('      f = 0.5_R_P*(fl + fr)\n', riemann),
    }
    expect = {'stencil.F90': 1, 'gather.F90': 0, 'centres.F90': 0, 'tv.F90': 0, 'rk3.F90': 1, 'rk4.F90': 1,
              'llf.F90': 1, 'hll.F90': 1, 'hllc.F90': 1, 'flux.F90': 0}
    bad = 0
    with tempfile.TemporaryDirectory() as d:
        for name, (src, rule) in planted.items():
            p = Path(d) / name
            p.write_text('program p\n' + src + 'endprogram p\n')
            got = len(rule(p))
            ok = got == expect[name]
            bad += not ok
            print(f'self-test {name:12s} findings {got} (expected {expect[name]}): {"ok" if ok else "FAIL"}')
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--root', default=str(Path(__file__).resolve().parent.parent))
    ap.add_argument('--self-test', action='store_true')
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    root = Path(args.root)
    findings = check(root)
    for f in findings:
        print(f)
    print(f'check_separation ({project(root)}): {len(findings)} finding(s)')
    return 1 if findings else 0


if __name__ == '__main__':
    sys.exit(main())
