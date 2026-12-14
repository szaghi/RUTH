#!/usr/bin/env python3
"""Mutation testing of RUTH's test suite: does every test-worthy defect make some test fail?

SETH's script (szaghi/SETH, scripts/mutation_test.py), adapted (plan #1, G2 and 3.5). Each mutant changes one thing in
a scratch copy of the tree (a coefficient, a sign, an index, a side, a branch condition of a kernel), the tests are
rebuilt (--force-compile) and run with scripts/run_tests.sh, and the mutant is *killed* when at least one test fails,
the integration harness of step 2.4 included. A surviving mutant is a defect the suite cannot see: the report lists
them. A mutant that does not build, or whose text is not found, counts as a survivor: it proves nothing.

Mutants are grouped by the module they plant a defect in (`euler`: ruth_euler; `exact`: ruth_euler_exact; `speeds`:
ruth_euler_speeds; `solvers`: ruth_euler_solvers and the EOS-free flux; `dispatch`: ruth_euler_dispatch; phase 5, G5:
`baro`: ruth_euler_baro; `barodispatch`: ruth_euler_baro_dispatch; `mhd`: ruth_mhd; `mhdsolvers`: ruth_mhd_solvers;
`mhddispatch`: ruth_mhd_dispatch; `mhdbaro`: ruth_mhd_baro; phase 6, G6: `hllem`, `twoshock`, `roe`, `lowmach`,
`hllcfast`: their modules; Maxwell: `maxwell`: ruth_maxwell; `maxwelldispatch`: ruth_maxwell_dispatch); `--only` takes
group names, `--names` mutant names.
`--programs` runs only the named test programs instead of the whole suite (a mutant they kill, the suite kills): the
phase-5 groups are run with the programs that test those modules, so that a run of 80 mutants takes an hour, not ten.

Usage (from the repository root, with fobis and the compilers of the mode on PATH, the dependencies fetched):

    python3 scripts/mutation_test.py [--mode tests-gnu] [--workdir DIR] [--only GROUP[,GROUP...]] [--names NAME[,...]]
                                     [--programs PROGRAM[,PROGRAM...]]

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

EXACT = 'src/lib/ruth_euler_exact.F90'
SPEEDS = 'src/lib/ruth_euler_speeds.F90'
# the bodies compiled with a run-time width and once per fixed width (step 3.8): a mutant there reaches every build
SYSTEM = 'src/lib/ruth_euler_system.INC'  # the eigensystem and the conversions too, since szaghi/RUTH#2 (017d08d)
SPEEDS_BODY = 'src/lib/ruth_euler_speeds.INC'
SOLVERS = 'src/lib/ruth_euler_solvers.INC'
DISPATCH = 'src/lib/ruth_euler_dispatch.F90'
BARO = 'src/lib/ruth_euler_baro.F90'
BARO_DISPATCH = 'src/lib/ruth_euler_baro_dispatch.F90'
MHD = 'src/lib/ruth_mhd.F90'
MHD_SOLVERS = 'src/lib/ruth_mhd_solvers.F90'
MHD_DISPATCH = 'src/lib/ruth_mhd_dispatch.F90'
MHD_BARO = 'src/lib/ruth_mhd_baro.F90'
HLLEM = 'src/lib/ruth_euler_solver_hllem.F90'
TWO_SHOCK = 'src/lib/ruth_euler_solver_two_shock.F90'
ROE = 'src/lib/ruth_euler_solver_roe.F90'
LOWMACH = 'src/lib/ruth_euler_hllc_lowmach.F90'
HLLC_FAST = 'src/lib/ruth_euler_hllc_fast.INC'
MAXWELL = 'src/lib/ruth_maxwell.F90'
MAXWELL_DISPATCH = 'src/lib/ruth_maxwell_dispatch.F90'

# (group, name, file, anchor, old, new): replace the first `old` at or after `anchor`. Anchors in code, never in a
# comment: a mutated comment is an equivalent mutant. No mutant only slows a convergence (a wrong Newton derivative, a
# different initial guess): Newton reaches the same root, and such a mutant is equivalent.
MUTANTS = [
    # the system layer
    ('euler', 'c2a-pressure-half', SYSTEM, 'qa(RUTH_IA_P) = (gamma - 1._R_P)', '0.5_R_P * q(RUTH_IQ_R)', '0.49_R_P * q(RUTH_IQ_R)'),
    ('euler', 'c2a-enthalpy-sign', SYSTEM, 'qa(RUTH_IA_H) = ', '(q(RUTH_IQ_RE) + qa(RUTH_IA_P))', '(q(RUTH_IQ_RE) - qa(RUTH_IA_P))'),
    ('euler', 'c2a-sound-speed', SYSTEM, 'qa(RUTH_IA_A) = sqrt(', 'sqrt(gamma *', 'sqrt(1.3_R_P *'),
    ('euler', 'c2a-scalar-divisor', SYSTEM, 'qa(RUTH_IA_S+v-RUTH_NV_EULER-1) = ', 'q(v) / q(RUTH_IQ_R)', 'q(v) / q(RUTH_IQ_RE)'),
    ('euler', 'eigenvalue-acoustic', SYSTEM, 'lambda(1) = un - qa(RUTH_IA_A)', 'un - qa(RUTH_IA_A)', 'un - 0.9_R_P * qa(RUTH_IA_A)'),
    ('euler', 'eigenvalue-scalar', SYSTEM, 'lambda(v) = un', 'lambda(v) = un', 'lambda(v) = un + qa(RUTH_IA_A)'),
    ('euler', 'tangent-collapsed', SYSTEM, 'd2 = mod(d + 1, 3) + 1', 'd2 = mod(d + 1, 3) + 1', 'd2 = mod(d, 3) + 1'),
    ('euler', 'right-vector-energy', SYSTEM, 'er(5,1)    = H - a * u(d)', 'H - a * u(d)', 'H + a * u(d)'),
    ('euler', 'left-vector-b1', SYSTEM, 'el(2,1) = 1._R_P - b1', '1._R_P - b1', '1._R_P + b1'),
    ('euler', 'left-vector-acoustic', SYSTEM, 'el(1,1+d)  = el(1,1+d) - 0.5_R_P / a', '- 0.5_R_P / a', '+ 0.5_R_P / a'),
    ('euler', 'left-vector-scalar', SYSTEM, 'el(v,1) = -sc', 'el(v,1) = -sc', 'el(v,1) = sc'),
    ('euler', 'flux-pressure', SYSTEM, 'f(RUTH_IQ_RU+d-1) = f(RUTH_IQ_RU+d-1) + qa(RUTH_IA_P)', '+ qa(RUTH_IA_P)', '+ 0.5_R_P * qa(RUTH_IA_P)'),
    ('euler', 'flux-energy', SYSTEM, 'f(RUTH_IQ_RE) = (q(RUTH_IQ_RE) + qa(RUTH_IA_P)) * un', '(q(RUTH_IQ_RE) + qa(RUTH_IA_P)) * un', 'q(RUTH_IQ_RE) * un'),
    ('euler', 'roe-weight', SYSTEM, 'cL = wL / (wL + wR)', 'cL = wL / (wL + wR)', 'cL = 0.5_R_P'),
    ('euler', 'roe-sound-speed', SYSTEM, 'roe(RUTH_IA_A) = sqrt(', '(gamma - 1._R_P)', '(gamma - 0.9_R_P)'),
    ('euler', 'p2c-kinetic-energy', SYSTEM, 'q(RUTH_IQ_RE) = p / (gamma - 1._R_P)', '+ 0.5_R_P * r', '+ 0.25_R_P * r'),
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
    # the barotropic Euler system (G5, step 5.1)
    ('baro', 'euler-iso-c2a-pressure', BARO, 'qa(RUTH_IA_P) = c02 * q(RUTH_IQ_R)', 'c02 * q(RUTH_IQ_R)', '1.01_R_P * c02 * q(RUTH_IQ_R)'),
    ('baro', 'iso-c2a-sound', BARO, 'qa(RUTH_IA_A) = sqrt(c02)', 'sqrt(c02)', 'sqrt(1.01_R_P * c02)'),
    ('baro', 'baro-flux-pressure', BARO, 'f(RUTH_IQ_RU+d-1) = f(RUTH_IQ_RU+d-1) + qa(RUTH_IA_P)', '+ qa(RUTH_IA_P)', '+ 0.5_R_P * qa(RUTH_IA_P)'),
    ('baro', 'baro-flux-slot', BARO, 'pure subroutine ruth_euler_baro_flux(', 'f(RUTH_IQ_RE) = 0._R_P', 'f(RUTH_IQ_RE) = q(RUTH_IQ_RE) * un'),
    ('baro', 'baro-eigval-acoustic', BARO, 'lambda(1) = un - qa(RUTH_IA_A)', 'un - qa(RUTH_IA_A)', 'un - 0.9_R_P * qa(RUTH_IA_A)'),
    ('baro', 'baro-eigvec-right', BARO, 'er(1+d,5)  = u(d) + a', 'u(d) + a', 'u(d) - a'),
    ('baro', 'baro-eigvec-left', BARO, 'el(1,1)    = 0.5_R_P * (u(d) + a) / a', '(u(d) + a)', '(u(d) - a)'),
    ('baro', 'baro-roe-weight', BARO, 'pure subroutine ruth_euler_baro_roe_average(', 'cL = wL / (wL + wR)', 'cL = 0.5_R_P'),
    ('baro', 'iso-roe-pressure', BARO, 'roe(RUTH_IA_P) = c02 * roe(RUTH_IA_R)', 'c02 * roe(RUTH_IA_R)', 'c02 * roe(RUTH_IA_U)'),
    ('baro', 'rusanov-no-abs', BARO, 'pure function ruth_euler_baro_speed_rusanov(', 'abs(qaL(RUTH_IA_U+d-1))', 'qaL(RUTH_IA_U+d-1)'),
    ('baro', 'baro-einfeldt-left-max', BARO, 'sL = min(qaL(RUTH_IA_U+d-1) - qaL(RUTH_IA_A), un - aRoe)', 'sL = min(', 'sL = max('),
    ('baro', 'baro-einfeldt-right-roe', BARO, 'sR = max(qaR(', 'un + aRoe)', 'un - aRoe)'),
    ('baro', 'einfeldt-weight', BARO, 'pure subroutine ruth_euler_baro_speeds_einfeldt(', 'cL = wL / (wL + wR)', 'cL = wR / (wL + wR)'),
    ('baro', 'secant-ok-threshold', BARO, 'ok = abs(rhoR - rhoL)', '> RUTH_BARO_SECANT_MIN', '> 10._R_P * RUTH_BARO_SECANT_MIN'),
    ('baro', 'secant-formula', BARO, 'pure function ruth_euler_baro_secant(', '(pR - pL)', '(pR + pL)'),
    ('baro', 'roe-sound-fallback', BARO, 'if (abs(rhoR - rhoL) > RUTH_BARO_SECANT_MIN', 'a = aMean', 'a = sqrt((pR - pL) / (rhoR - rhoL))'),
    ('baro', 'llf-core-factor', BARO, 'pure subroutine llf_core(', '- 0.5_R_P * s', '- 0.45_R_P * s'),
    ('baro', 'llf-core-slot', BARO, 'pure subroutine llf_core(', 'f(RUTH_IQ_RE) = 0._R_P', 'f(RUTH_IQ_RE) = f(RUTH_IQ_RE)'),
    ('baro', 'hll-core-jump', BARO, 'pure subroutine hll_core(', '(qR(v) - qL(v))', '(qL(v) - qR(v))'),
    ('baro', 'hll-core-branch', BARO, 'pure subroutine hll_core(', 'if (sL >= 0._R_P)', 'if (sL > 0.1_R_P)'),
    ('baro', 'hllc-contact-sign', BARO, 'pure subroutine hllc_contact(', 'if (f(RUTH_IQ_R) >= 0._R_P)', 'if (f(RUTH_IQ_R) <= 0._R_P)'),
    ('baro', 'hllc-contact-side', BARO, 'f(RUTH_IQ_RU+d2-1) = f(RUTH_IQ_R) * qaR(', 'qaR(RUTH_IA_U+d2-1)', 'qaL(RUTH_IA_U+d2-1)'),
    ('baro', 'baro-c2a-velocity', BARO, 'pure subroutine ruth_euler_baro_conservative_to_auxiliary(', 'qa(RUTH_IA_V) = q(RUTH_IQ_RV)', 'qa(RUTH_IA_V) = q(RUTH_IQ_RW)'),
    ('baro', 'iso-entry-roe', BARO, 'pure subroutine ruth_euler_iso_hllc(', 'aRoe=sqrt(c02)', 'aRoe=c02'),
    ('baro', 'baro-hllc-no-contact', BARO, 'pure subroutine ruth_euler_baro_hllc(', 'call hllc_contact(d=d, qaL=qaL, qaR=qaR, f=f)', 'continue'),
    ('barodispatch', 'iso-dispatch-llf-is-hll', BARO_DISPATCH, 'case(RUTH_EULER_SOLVER_LLF)  ; call ruth_euler_iso_llf', 'call ruth_euler_iso_llf', 'call ruth_euler_iso_hll'),
    ('barodispatch', 'baro-dispatch-hllc-is-hll', BARO_DISPATCH, 'case(RUTH_EULER_SOLVER_HLLC)\n      call ruth_euler_baro_hllc', 'call ruth_euler_baro_hllc', 'call ruth_euler_baro_hll'),
    ('barodispatch', 'iso-dispatch-unknown-zero', BARO_DISPATCH, 'pure subroutine ruth_euler_iso_riemann(', 'f = RUTH_NAN', 'f = 0._R_P'),
    # the MHD system layer (G5, step 5.2)
    ('mhd', 'c2a-magnetic-pressure', MHD, 'pb = 0.5_R_P * ruth_mhd_sum3(q(RUTH_IQ_BX)**2', 'pb = 0.5_R_P', 'pb = 0.49_R_P'),
    ('mhd', 'c2a-enthalpy', MHD, 'qa(RUTH_IA_H)  = (q(RUTH_IQ_RE) + qa(RUTH_IA_P) + pb)', '+ pb)', '- pb)'),
    ('mhd', 'flux-induction', MHD, 'f(RUTH_IQ_BX+c-1) = qa(RUTH_IA_BX+c-1) * un', '- qa(RUTH_IA_U+c-1) * bn', '+ qa(RUTH_IA_U+c-1) * bn'),
    ('mhd', 'flux-bn-zero', MHD, 'f(RUTH_IQ_BX+d-1) = 0._R_P', '= 0._R_P', '= qa(RUTH_IA_BX+d-1)'),
    ('mhd', 'fast-speed', MHD, 'cf  = sqrt(0.5_R_P * (a2 + b2 + sqrt(', '4._R_P * a2 * bt2', '3._R_P * a2 * bt2'),
    ('mhd', 'avg-enthalpy', MHD, 'avg(RUTH_IA_H)  = gamma / (gamma - 1._R_P)', 'gamma / (gamma - 1._R_P)', '1._R_P / (gamma - 1._R_P)'),
    ('mhd', 'frame-tangent', MHD, 'pv(3) = RUTH_IQ_RU + d1 - 1', 'd1 - 1', 'd2 - 1'),
    ('mhd', 'frame-field-tangent', MHD, 'pv(7) = RUTH_IQ_BX + d1 - 1', 'd1 - 1', 'd - 1'),
    ('mhd', 'sum3-order', MHD, 's = (min(a, b, c) + max(', 's = (min(a, b, c) + max(a, b, c)) + max(min(a, b), min(max(a, b), c))', 's = (a + b) + c'),
    ('mhd', 'glm-flux-psi', MHD, 'f(RUTH_IQ_PSI)    = ch * ch * q(RUTH_IQ_BX+d-1)', 'ch * ch *', 'ch *'),
    ('mhd', 'glm-eigval', MHD, 'lambda(8) = -ch', '-ch', '-0.9_R_P * ch'),
    ('mhd', 'eglm-flux-energy', MHD, 'f(RUTH_IQ_RE)     = f(RUTH_IQ_RE) + ch * q(RUTH_IQ_PSI)', '+ ch *', '- ch *'),
    ('mhd', 'eglm-eigvec-psi', MHD, 'er(RUTH_IQ_RE,8)     = -psi', '-psi', 'psi'),
    ('mhd', 'eigvec-hp', MHD, 'hp    = qa(RUTH_IA_H) - (vaxsq + btsq * di)', '(vaxsq + btsq * di)', '(vaxsq - btsq * di)'),
    ('mhd', 'eigvec-bt-threshold', MHD, 'if (bt <= RUTH_MHD_EPS_BT', 'if (bt <= RUTH_MHD_EPS_BT', 'if (bt < 0._R_P * RUTH_MHD_EPS_BT'),
    ('mhd', 'eigvec-fs-threshold', MHD, 'if (cf2_cs2 <= RUTH_MHD_EPS_FS * cfsq)', 'RUTH_MHD_EPS_FS * cfsq', '-1._R_P'),
    ('mhd', 'eigval-slow', MHD, 'lambda(3) = un - cs', 'un - cs', 'un - ca'),
    ('mhd', 'eigval-cs', MHD, 'cs = sqrt(qa(RUTH_IA_A)**2 * ca**2', 'ca**2', 'ca'),
    # the MHD solvers, GLM and EGLM, the backbone (G5, steps 5.3, 5.4)
    ('mhdsolvers', 'hlld-bn-average', MHD_SOLVERS, 'bn = 0.5_R_P * (qL(pv(6)) + qR(pv(6)))', 'qR(pv(6))', 'qL(pv(6))'),
    ('mhdsolvers', 'frame-pressure', MHD_SOLVERS, 'w(5) = (gamma - 1._R_P) * (q(RUTH_IQ_RE)', '(gamma - 1._R_P)', '(gamma - 0.9_R_P)'),
    ('mhdsolvers', 'frame-energy', MHD_SOLVERS, 'u(5) = w(5) / (gamma - 1._R_P)', '0.5_R_P * q(RUTH_IQ_R) * ek', '0.4_R_P * q(RUTH_IQ_R) * ek'),
    ('mhdsolvers', 'speeds-left', MHD_SOLVERS, 'sL = min(wL(2), wR(2)) - cf', 'min(wL(2), wR(2))', 'max(wL(2), wR(2))'),
    ('mhdsolvers', 'speeds-cf', MHD_SOLVERS, 'cf = max(frame_fast_speed(gamma=gamma, w=wL)', 'cf = max(', 'cf = min('),
    ('mhdsolvers', 'llf-alpha', MHD_SOLVERS, 'alpha = max(abs(wL(2))', 'abs(wR(2))', 'wR(2)'),
    ('mhdsolvers', 'hlld-sM', MHD_SOLVERS, 'sM  = (dR * wR(1) * wR(2)', '+ (ptL - ptR)', '+ (ptR - ptL)'),
    ('mhdsolvers', 'hlld-pts', MHD_SOLVERS, 'pts = (dR * wR(1) * ptL', '(wR(2) - wL(2))', '(wL(2) - wR(2))'),
    ('mhdsolvers', 'hlld-ssL', MHD_SOLVERS, 'ssL = sM - abs(wL(6)) / sqrt(usL(1))', 'sqrt(usL(1))', 'sqrt(usR(1))'),
    ('mhdsolvers', 'hlld-order', MHD_SOLVERS, 'if (.not.(sL < ssL .and.', 'ssR < sR', 'ssR < 2._R_P * sR'),
    ('mhdsolvers', 'hlld-star-branch', MHD_SOLVERS, 'if (ssL >= 0._R_P) then', 'if (ssL >= 0._R_P)', 'if (ssL > 0.01_R_P)'),
    ('mhdsolvers', 'hlld-double-sign', MHD_SOLVERS, 'sg  = sign(1._R_P, wL(6))', 'sign(1._R_P, wL(6))', '1._R_P'),
    ('mhdsolvers', 'hlld-vss', MHD_SOLVERS, 'vss(k) = (sqL * usL(2+k)', '(usR(6+k) - usL(6+k)) * sg', '(usL(6+k) - usR(6+k)) * sg'),
    ('mhdsolvers', 'hlld-bss', MHD_SOLVERS, 'bss(k) = (sqL * usR(6+k)', 'sqL * usR(6+k) + sqR * usL(6+k)', 'sqL * usL(6+k) + sqR * usR(6+k)'),
    ('mhdsolvers', 'hlld-e-left', MHD_SOLVERS, 'e=usL(5) - sqL', 'e=usL(5) - sqL', 'e=usL(5) + sqL'),
    ('mhdsolvers', 'hlld-flux-double', MHD_SOLVERS, 'f(k) = fL(k) + sL * (usL(k) - uL(k)) + ssL', '+ ssL * (uss(k) - usL(k))', '+ ssR * (uss(k) - usL(k))'),
    ('mhdsolvers', 'hlld-star-density', MHD_SOLVERS, 'rs  = w(1) * d / (s - sM)', '(s - sM)', '(s + sM)'),
    ('mhdsolvers', 'star-vs', MHD_SOLVERS, 'vs(k) = w(2+k) - w(6) * w(6+k) * (sM - w(2)) / e', '(sM - w(2))', '(sM + w(2))'),
    ('mhdsolvers', 'star-bs', MHD_SOLVERS, 'bs(k) = w(6+k) * (w(1) * d**2 - w(6)**2) / e', '- w(6)**2) / e', '+ w(6)**2) / e'),
    ('mhdsolvers', 'star-degenerate-eps', MHD_SOLVERS, 'pure subroutine hlld_star(', 'if (abs(e) <= RUTH_MHD_EPS_HLLD', 'if (abs(e) < 0._R_P * RUTH_MHD_EPS_HLLD'),
    # (`ok = rs > 0` -> `.true.` is equivalent: with rho* <= 0, sqrt(rho*) makes S*_L NaN or infinite, the order test
    # fails and HLLD falls back to HLL anyway, with the same flux and flag)
    ('mhdsolvers', 'star-admissible-pressure', MHD_SOLVERS, 'if (ok) ok = us(5) - 0.5_R_P * rs', '0.5_R_P * ruth_mhd_sum3(w(6)**2, bs(1)**2, bs(2)**2) > 0._R_P', '0.5_R_P * ruth_mhd_sum3(w(6)**2, bs(1)**2, bs(2)**2) > 0.01_R_P'),
    ('mhdsolvers', 'double-star-energy', MHD_SOLVERS, 'uss(5) = e', 'uss(5) = e', 'uss(5) = us(5)'),
    ('mhdsolvers', 'backbone-sigma', MHD_SOLVERS, 'sigma = ruth_mhd_speed_wu(d=d, qaL=qaL, qaR=qaR)\n', '- 0.5_R_P * sigma', '- 0.4_R_P * sigma'),
    ('mhdsolvers', 'eglm-backbone-ch', MHD_SOLVERS, 'sigma = max(ruth_mhd_speed_wu(d=d, qaL=qaL, qaR=qaR), ch)', ', ch)', ', 0.5_R_P * ch)'),
    ('mhdsolvers', 'glm-subsystem-bn', MHD_SOLVERS, 'bn  = 0.5_R_P * (bnL + bnR) - 0.5_R_P * (psiR - psiL) / ch', '/ ch', '* ch'),
    ('mhdsolvers', 'glm-subsystem-psi', MHD_SOLVERS, 'psi = 0.5_R_P * (psiL + psiR) - 0.5_R_P * ch * (bnR - bnL)', '(bnR - bnL)', '(bnL - bnR)'),
    ('mhdsolvers', 'eglm-subsystem-bn', MHD_SOLVERS, 'bn  = 0.5_R_P * (bnL + bnR) - 0.5_R_P * (psiR - psiL)\n', '- 0.5_R_P * (psiR - psiL)', '+ 0.5_R_P * (psiR - psiL)'),
    ('mhdsolvers', 'glm-scatter-psi', MHD_SOLVERS, 'f(RUTH_IQ_PSI) = ch * ch * bn', 'ch * ch * bn', 'ch * bn'),
    ('mhdsolvers', 'eglm-upwind', MHD_SOLVERS, 'rho_up = merge(rhoL, rhoR, fr(1) >= 0._R_P)', 'merge(rhoL, rhoR,', 'merge(rhoR, rhoL,'),
    ('mhdsolvers', 'eglm-cleaning-energy', MHD_SOLVERS, 'f(RUTH_IQ_RE)  = f(RUTH_IQ_RE) + ch * psi * bn', '0.5_R_P * psi**2', 'psi**2'),
    ('mhdsolvers', 'wu-speed', MHD_SOLVERS, 'sigma = max(abs(qaL(RUTH_IA_U+d-1)) + cfL', 'abs(un) + max(cfL, cfR)', 'abs(un) + min(cfL, cfR)'),
    ('mhddispatch', 'mhd-dispatch-hlld-is-hll', MHD_DISPATCH, 'case(RUTH_MHD_SOLVER_HLLD) ; call ruth_mhd_hlld(', 'call ruth_mhd_hlld(gamma=gamma, d=d, qL=qL, qR=qR, f=f, fallback=fallback)', 'call ruth_mhd_hll(gamma=gamma, d=d, qL=qL, qR=qR, f=f)'),
    ('mhddispatch', 'glm-dispatch-llf-is-hll', MHD_DISPATCH, 'pure subroutine ruth_mhd_glm_riemann(', 'call ruth_mhd_glm_llf(', 'call ruth_mhd_glm_hll('),
    ('mhddispatch', 'eglm-dispatch-fallback', MHD_DISPATCH, 'pure subroutine ruth_mhd_eglm_riemann(', 'fallback = .false.', 'fallback = .true.'),
    ('mhddispatch', 'mhd-dispatch-unknown-zero', MHD_DISPATCH, 'pure subroutine ruth_mhd_riemann(', 'f = RUTH_NAN', 'f = 0._R_P'),
    # barotropic MHD (G5, step 5.5)
    ('mhdbaro', 'mhd-iso-c2a-pressure', MHD_BARO, 'pure subroutine ruth_mhd_iso_conservative_to_auxiliary(', 'c02 * q(RUTH_IQ_R)', 'c02 * q(RUTH_IQ_RU)'),
    ('mhdbaro', 'baro-frame-sound', MHD_BARO, 'w(9) = a', 'w(9) = a', 'w(9) = 1.01_R_P * a'),
    ('mhdbaro', 'baro-fast-a2', MHD_BARO, 'a2  = w(9)**2', 'w(9)**2', 'w(9)'),
    ('mhdbaro', 'iso-frame-pressure', MHD_BARO, 'pure subroutine ruth_mhd_iso_hlld(', 'p=c02 * qL(RUTH_IQ_R)', 'p=c02 * qR(RUTH_IQ_R)'),
    ('mhdbaro', 'baro-entry-sides', MHD_BARO, 'pure subroutine ruth_mhd_baro_hll(', 'a=aR, pv=pv, q=qR', 'a=aL, pv=pv, q=qR'),
    ('mhdbaro', 'iso-hlld-density', MHD_BARO, 'rs  = (sR * uR(1) - sL * uL(1) + (fL(1) - fR(1))) / (sR - sL)', '+ (fL(1) - fR(1))', '- (fL(1) + fR(1))'),
    ('mhdbaro', 'iso-hlld-velocity', MHD_BARO, 'us  = frs / rs', 'frs / rs', 'fms / rs'),
    ('mhdbaro', 'iso-hlld-centre-velocity', MHD_BARO, 'ct(k) = 0.5_R_P * (usL(2+k) + usR(2+k))', '+ 0.5_R_P * x * (usR(6+k) - usL(6+k))', '- 0.5_R_P * x * (usR(6+k) - usL(6+k))'),
    ('mhdbaro', 'iso-hlld-centre-flux', MHD_BARO, 'f(7) = cb(1) * us - wL(6) * ct(1) / rs', '/ rs', '* rs'),
    ('mhdbaro', 'iso-star-den', MHD_BARO, 'den = (s - ssL) * (s - ssR)', '(s - ssR)', '(s + ssR)'),
    ('mhdbaro', 'iso-star-degenerate', MHD_BARO, 'if (abs(den) * rs <= RUTH_MHD_EPS_HLLD', 'if (abs(den) * rs <=', 'if (abs(den) * rs < 0._R_P *'),
    ('mhdbaro', 'baro-face-average-sound', MHD_BARO, 'avg(RUTH_IA_A)  = a', 'avg(RUTH_IA_A)  = a', 'avg(RUTH_IA_A)  = 0.99_R_P * a'),
    ('mhdbaro', 'iso-backbone-side', MHD_BARO, 'pure subroutine ruth_mhd_iso_backbone_flux(', 'q=qR, qa=qaR', 'q=qL, qa=qaR'),
    # szaghi/adam#176 step 4.1: the properties FLUME's unit tests checked of RUTH's MHD kernels, now RUTH's
    # (ruth_test_mhd_properties, ruth_test_mhd_solver_properties, ruth_test_mhd_mirror): one family each at least
    ('mhd', 'eigvec-alfven-left-sign', MHD, 'l7(2,6) = -0.5_R_P * sqrtd', '-0.5_R_P * sqrtd', '0.5_R_P * sqrtd'),
    ('mhd', 'eigvec-alpha-branch', MHD, 'if (tdif >= 0._R_P) then', 'tdif >= 0._R_P', 'tdif < 0._R_P'),
    ('mhd', 'eigvec-bt-direction', MHD, 'if (bt <= RUTH_MHD_EPS_BT', 'bet2 = 1._R_P', 'bet2 = 0._R_P'),
    ('mhd', 'glm-eigvec-left-psi', MHD, 'el(8,RUTH_IQ_PSI)    = -0.5_R_P / ch', '/ ch', '* ch'),
    ('mhd', 'glm-eigvec-normal-index', MHD, 'pure subroutine ruth_mhd_glm_eigenvectors(', 'er(RUTH_IQ_BX+d-1,8) = 1._R_P', 'er(RUTH_IQ_BX,8) = 1._R_P'),
    ('mhd', 'eglm-eigvec-coupling', MHD, 'el(k,RUTH_IQ_PSI) = -psi * el(k,RUTH_IQ_RE)', '= -psi *', '= psi *'),
    ('mhd', 'sum3-increasing', MHD, 's = (min(a, b, c) + max(', 's = (min(a, b, c) + max(a, b, c)) + max(min(a, b), min(max(a, b), c))', 's = (min(a, b, c) + max(min(a, b), min(max(a, b), c))) + max(a, b, c)'),
    ('mhdsolvers', 'star-energy-bn-term', MHD_SOLVERS, 'us(5) = (d * u(5) - pt * w(2) + pts * sM', ' + w(6) * (ub - ubs)', ''),
    ('mhdsolvers', 'star-energy-pressure-work', MHD_SOLVERS, 'us(5) = (d * u(5) - pt * w(2) + pts * sM', '- pt * w(2)', '+ pt * w(2)'),
    ('mhdsolvers', 'hlld-sM-grouping', MHD_SOLVERS, 'sM  = (dR * wR(1) * wR(2)', '+ (ptL - ptR)) / den', '+ ptL - ptR) / den'),
    ('mhdsolvers', 'llf-dissipation-half', MHD_SOLVERS, 'f(k) = 0.5_R_P * (fL(k) + fR(k)) - 0.5_R_P * alpha', '- 0.5_R_P * alpha', '- 0.25_R_P * alpha'),
    ('mhdsolvers', 'eglm-scatter-psi', MHD_SOLVERS, 'f(RUTH_IQ_PSI) = ch * bn', 'ch * bn', 'bn'),
    ('mhdsolvers', 'glm-scatter-normal', MHD_SOLVERS, 'f(pv(6))  = psi', 'f(pv(6))  = psi', 'f(6)  = psi'),
    # phase 6 (G6): HLLEM and the two-shock solver (6.1), Roe (6.2), low-Mach HLLC (6.3), the tuned HLLC (6.4)
    ('hllem', 'hllem-clip-left', HLLEM, 'bL = min(sL, 0._R_P)', 'bL = min(sL, 0._R_P)', 'bL = sL'),
    ('hllem', 'hllem-hll-dissipation', HLLEM, 'f(v) = (bR * fL(v) - bL * fR(v)) / (bR - bL)', '+ c * dq(v)', '- c * dq(v)'),
    ('hllem', 'hllem-delta-left', HLLEM, 'if (lambda(p) < 0._R_P) delta = ', 'delta - lambda(p) / bL', 'delta + lambda(p) / bL'),
    ('hllem', 'hllem-delta-right', HLLEM, 'if (lambda(p) > 0._R_P) delta = ', 'delta - lambda(p) / bR', 'delta - 0.5_R_P * lambda(p) / bR'),
    ('hllem', 'hllem-skip-contact', HLLEM, 'do p=2, nv ! the intermediate fields', 'do p=2, nv', 'do p=3, nv'),
    ('hllem', 'hllem-acoustic-included', HLLEM, 'if (p == RUTH_NV_EULER) cycle', 'if (p == RUTH_NV_EULER) cycle', 'if (p == 1) cycle'),
    ('hllem', 'hllem-strength-transposed', HLLEM, 'alpha = alpha + el(p+(v-1)*nv) * dq(v)', 'el(p+(v-1)*nv)', 'el(v+(p-1)*nv)'),
    ('hllem', 'hllem-antidiffusion-sign', HLLEM, 'f(v) = f(v) - c * delta * alpha * er(v+(p-1)*nv)', 'f(v) - c *', 'f(v) + c *'),
    ('twoshock', 'ts-pvrs-sign', TWO_SHOCK, 'p0 = max(0._R_P, ', '0.125_R_P * (uL - uR)', '0.125_R_P * (uR - uL)'),
    ('twoshock', 'ts-shock-function', TWO_SHOCK, 'gL = sqrt((2._R_P / ((gamma + 1._R_P) * rL))', 'gL = sqrt((2._R_P /', 'gL = sqrt((2.2_R_P /'),
    ('twoshock', 'ts-pstar-sign', TWO_SHOCK, 'p_star = (gL * pL + gR * pR', '- (uR - uL)) / (gL + gR)', '+ (uR - uL)) / (gL + gR)'),
    ('twoshock', 'ts-ustar-sign', TWO_SHOCK, 'u_star = 0.5_R_P * (uL + uR) + 0.5_R_P * (wave_function(', 'wave_function(gamma, p_star, rR, pR, cR) -', 'wave_function(gamma, p_star, rR, pR, cR) +'),
    ('twoshock', 'ts-rarefaction-exponent', TWO_SHOCK, 'pure function wave_function(', '(2._R_P * gamma)) - 1._R_P)', '(2.2_R_P * gamma)) - 1._R_P)'),
    ('twoshock', 'ts-tangential-side', TWO_SHOCK, 'if (side < 0_I4P) then\n      ut1 = qL', 'ut1 = qL(RUTH_IQ_RU+d1-1) / qL(RUTH_IQ_R)', 'ut1 = qR(RUTH_IQ_RU+d1-1) / qR(RUTH_IQ_R)'),
    ('twoshock', 'ts-scalar-side', TWO_SHOCK, 'f(v) = r * un * qL(v) / qL(RUTH_IQ_R)', 'qL(v) / qL(RUTH_IQ_R)', 'qR(v) / qR(RUTH_IQ_R)'),
    ('roe', 'roe-centred-average', ROE, 'f(v) = 0.5_R_P * (fL(v) + fR(v))', '(fL(v) + fR(v))', '(fL(v) + fL(v))'),
    ('roe', 'roe-dissipation-half', ROE, 'f(v) = f(v) - 0.5_R_P * q(k) * alpha(k)', '0.5_R_P * q(k)', '0.25_R_P * q(k)'),
    ('roe', 'roe-harten-width', ROE, 'if (abs(lambda(1)) < 2._R_P * delta) q(1) =', '/ (4._R_P * delta) + delta', '/ (4._R_P * delta) + 0.5_R_P * delta'),
    ('roe', 'roe-hh-left-sign', ROE, 'if (sl < 0._R_P .and. sr > 0._R_P) q(1) =', 'lambda(1) - 2._R_P * sl', 'lambda(1) + 2._R_P * sl'),
    ('roe', 'roe-hh-left-detect', ROE, 'sr = us - as', 'sr = us - as', 'sr = us + as'),
    ('roe', 'roe-hh-right-sign', ROE, 'if (sl < 0._R_P .and. sr > 0._R_P) q(5) =', '2._R_P * sr * (lambda(5) - sl)', '-2._R_P * sr * (lambda(5) - sl)'),
    ('roe', 'roe-star-left', ROE, 'qsL(v) = qL(v) + alpha(1) * er(v)', '+ alpha(1)', '- alpha(1)'),
    ('roe', 'roe-fallback-off', ROE, 'if (.not.(ok_L .and. ok_R)) then', 'if (.not.(ok_L .and. ok_R)) then', 'if (.false.) then'),
    ('roe', 'roe-unknown-fix', ROE, 'f = RUTH_NAN', 'f = RUTH_NAN', 'f = 0._R_P'),
    ('lowmach', 'thornber-jump-sign', LOWMACH, 'vd = 0.5_R_P * z * (vL - vR)', '(vL - vR)', '(vR - vL)'),
    ('lowmach', 'thornber-mean', LOWMACH, 'vm = 0.5_R_P * (vL + vR)', 'vm = 0.5_R_P * (vL + vR)', 'vm = vL'),
    ('lowmach', 'thornber-energy', LOWMACH, 'mL(RUTH_IQ_RE) = qaL(RUTH_IA_P) / (gamma - 1._R_P)', 'qaL(RUTH_IA_P) / (gamma - 1._R_P)', 'qaL(RUTH_IA_P) / gamma'),
    ('lowmach', 'apc-momentum-sign', LOWMACH, 'f(RUTH_IQ_RU+d-1) = f(RUTH_IQ_RU+d-1) + (z - 1._R_P) * pd', '(z - 1._R_P) * pd', '(1._R_P - z) * pd'),
    ('lowmach', 'apc-energy-speed', LOWMACH, 'f(RUTH_IQ_RE)     = f(RUTH_IQ_RE) + (z - 1._R_P) * pd * sM', 'pd * sM', 'pd * sL'),
    ('lowmach', 'apc-pd-denominator', LOWMACH, 'pd = qL(RUTH_IQ_R) * qR(RUTH_IQ_R)', '(qR(RUTH_IQ_R) * (sR - uR) - qL(RUTH_IQ_R) * (sL - uL))', '(qR(RUTH_IQ_R) * (sR - uR) + qL(RUTH_IQ_R) * (sL - uL))'),
    ('hllcfast', 'fast-roe-weight', HLLC_FAST, 'ua(1) = (wL * uL(1) + wR * uR(1)) * w', 'wR * uR(1)', 'wL * uR(1)'),
    ('hllcfast', 'fast-sound-speed', HLLC_FAST, 'aL = sqrt(gamma * pL * riL)', 'sqrt(gamma * pL * riL)', 'sqrt(gamma * pL)'),
    ('hllcfast', 'fast-upwind-side', HLLC_FAST, 'if (sL >= 0._R_P .or. sM >= 0._R_P) then', 'sM >= 0._R_P) then', 'sM > 0.1_R_P) then'),
    ('hllcfast', 'fast-star-energy', HLLC_FAST, 'qs(RUTH_IQ_RE) = c * qk(RUTH_IQ_RE) * ri', '(c * sM + p * rs)', '(c * sM + p)'),
    ('hllcfast', 'fast-star-scalar', HLLC_FAST, 'qs(v) = c * qk(v) * ri', 'qs(v) = c * qk(v) * ri', 'qs(v) = c * qk(v)'),
    # Maxwell's equations: the system layer, LLF, HLL and the dispatcher
    ('maxwell', 'mx-light-speed', MAXWELL, 'c = sqrt(1._R_P / (eps * mu))', '(eps * mu)', '(eps + mu)'),
    ('maxwell', 'mx-flux-mu-eps', MAXWELL, 'f(RUTH_IM_DX+d1-1) =  q(RUTH_IM_BX+d2-1) / mu', '/ mu', '/ eps'),
    ('maxwell', 'mx-flux-sign', MAXWELL, 'f(RUTH_IM_BX+d1-1) = -q(RUTH_IM_DX+d2-1) / eps', '= -q(RUTH_IM_DX+d2-1)', '=  q(RUTH_IM_DX+d2-1)'),
    ('maxwell', 'mx-flux-tangent', MAXWELL, 'pure subroutine ruth_maxwell_flux(', 'd2 = mod(d + 1, 3) + 1', 'd2 = mod(d, 3) + 1'),
    ('maxwell', 'mx-flux-normal', MAXWELL, 'f(RUTH_IM_BX+d-1)  = 0._R_P', '= 0._R_P', '= q(RUTH_IM_BX+d-1) / mu'),
    ('maxwell', 'mx-eigval-sign', MAXWELL, 'lambda(2) = -c', 'lambda(2) = -c', 'lambda(2) = c'),
    ('maxwell', 'mx-eigvec-impedance', MAXWELL, 'z  = sqrt(mu / eps)', 'sqrt(mu / eps)', 'sqrt(eps / mu)'),
    ('maxwell', 'mx-eigvec-left-sign', MAXWELL, 'el(6,dt2) = 0.5_R_P ; el(6,bt1) = -0.5_R_P * zi', '-0.5_R_P * zi', '0.5_R_P * zi'),
    ('maxwell', 'mx-llf-dissipation-sign', MAXWELL, 'f(v) = 0.5_R_P * (fL(v) + fR(v) - c *', '- c *', '+ c *'),
    ('maxwell', 'mx-llf-side', MAXWELL, 'f(v) = 0.5_R_P * (fL(v) + fR(v) - c *', 'fL(v) + fR(v)', 'fL(v) + fL(v)'),
    ('maxwell', 'mx-hll-flux-jump', MAXWELL, 'f(v) = (sR * fL(v) - sL * fR(v)', '(qR(v) - qL(v))', '(fR(v) - fL(v))'),
    ('maxwell', 'mx-hll-branch', MAXWELL, 'pure subroutine ruth_maxwell_hll_speeds(', 'if (sL >= 0._R_P)', 'if (sL > 0._R_P)'),
    ('maxwell', 'mx-hll-entry-speeds', MAXWELL, 'pure subroutine ruth_maxwell_hll(', 'sL=-c, sR=c', 'sL=-c, sR=2._R_P * c'),
    ('maxwelldispatch', 'mx-dispatch-llf-is-hll', MAXWELL_DISPATCH, 'case(RUTH_MAXWELL_SOLVER_LLF) ;', 'call ruth_maxwell_llf', 'call ruth_maxwell_hll'),
    ('maxwelldispatch', 'mx-dispatch-unknown-zero', MAXWELL_DISPATCH, 'case default ; f = RUTH_NAN', 'f = RUTH_NAN', 'f = 0._R_P'),
]
DEPENDENCIES = ('PENF', 'FUNDAL', 'SELAH', 'GIDEON', 'SETH')


def run(cmd: list[str], cwd: Path, timeout: int = 3600) -> subprocess.CompletedProcess:
    """Run a command in `cwd`, capturing its output."""
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout, check=False)


def failing_tests(work: Path, mode: str, programs: list[str] | None = None) -> tuple[bool, list[str]]:
    """Build the tests; return (built, names of the failing test programs): all of them, or only `programs`."""
    # --force-compile: FoBiS does not rebuild the dependents of a changed file reliably across include bodies, so an
    # incremental build could keep a stale mutant compiled in, or miss a new one
    b = run(['fobis', 'build', '--mode', mode, '--force-compile'], work)
    if b.returncode != 0 or not (work / 'exe').exists():
        return False, []
    if programs:
        return True, [p for p in programs if run([str(work / 'exe' / p)], work).returncode != 0]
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
    ap.add_argument('--programs', help='comma-separated test programs to run (default: the whole suite)')
    args = ap.parse_args()
    groups = set(args.only.split(',')) if args.only else None
    names = set(args.names.split(',')) if args.names else None
    programs = args.programs.split(',') if args.programs else None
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
    built, failed = failing_tests(work, args.mode, programs)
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
        built, failed = failing_tests(work, args.mode, programs)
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
