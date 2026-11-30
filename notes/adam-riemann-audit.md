# ADAM's Riemann code: audit

ADAM commit: `3532240738` (`szaghi/adam`, branch `develop`, 2026-11-30). ADAM's HEAD on that day, `45646cc6`, differs
from it in no audited file. Plan: [szaghi/RUTH#1](https://github.com/szaghi/RUTH/issues/1), step 1.1.

**Scope.** The files of the plan's §2, plus two copies the audit found outside that list (marked †):

| File (under `src/`) | Lines | State |
|---|---|---|
| `app/flume/common/adam_flume_euler_library_body.INC` | 607 | live (FLUME, 4 widths) |
| `app/flume/common/adam_flume_euler_iso_library_body.INC` | 547 | live (FLUME, isothermal and barotropic) |
| `app/flume/common/adam_flume_mhd_riemann_library.F90` | 1129 | live (FLUME) |
| `app/flume/common/adam_flume_mhd_library.F90` | 994 | live; no Riemann routine of its own (system layer, `mhd_sum3`) |
| `app/flume/common/adam_flume_mhd_iso_library_body.INC` | 1397 | live (FLUME, isothermal and barotropic) |
| `lib/common/adam_riemann_euler_library.F90` | 717 | no caller |
| `app/prism/common/adam_prism_riemann_library.F90` | 426 | no caller |
| † `app/nasto/cpu/adam_nasto_cpu_cns.F90` (Riemann part) | 1288 | no caller |
| † `app/chase/common/adam_chase_riemann_library.F90` | 230 | no caller; does not compile |

**Method and evidence tiers.** Every file was read in full; callers come from `grep -rlw` over `src/` at the pinned
commit. Each defect states its evidence: *measured* (a program run, the command given), *read* (the lines
quoted were read in the source; the defect lines of A, B, E, F, G, K and L were re-read by a second reader), or *derived* (algebra, or a replica outside Fortran; T1). `python3
scripts/check_audit.py --adam ~/fortran/adam` checks that every public routine whose name matches
`riemann|hll|llf|backbone_flux` is a row of the table below and that every row names a routine that exists.

The probe of the *measured* rows: `adam_riemann_euler_library.F90` compiled alone with PENF (gfortran 16.2, `-O0
-fcheck=all -finit-real=snan -ffpe-trap=invalid`), every solver called on two equal states
`rho = 1, u = (0.3, 0.7, -0.4), p = 1, gamma = 1.4`, direction x, and compared with the physical flux.

## Defects

The four that the plan named first, then the rest by severity. *Live* means FLUME runs the code today.

**A. PRISM's HLL takes the flux jump where the state jump belongs** (read). `adam_prism_riemann_library.F90:77-82`:
`f(1) = (lmax*F1(1)-lmin*F4(1)+lmax*lmin*(F4(1)-F1(1)))/(lmax-lmin)`; HLL (Toro 2009, eq. 10.21) needs `q4 - q1`
in the last term. The units are wrong by a speed, and with `lmax = -lmin = c` the error scales with `c^2`. The routine
is private and never called; CHASE's copy has the same lines (`adam_chase_riemann_library.F90:58-63`). With the
formula corrected, HLL with the speeds `±c` is the LLF flux of the same file: the routine adds nothing.

**B. An `optional` dummy written without `present()`** (read). PRISM `compute_riemann_maxwell_llf`, line 49
`lmax = sqrt(1._R8P/(EPS0*MU0))`, then read at 52-57; `compute_riemann_maxwell_hll` writes `lmax`, `lmin` at 73-74.
Non-conforming whenever the caller omits them. CHASE: lines 31, 54-55. (The six routines of
`adam_riemann_euler_library.F90` guard every `lmax` write: lines 92, 309, 400, 485, 551, 620.)

**C. One real carries three meanings: `eos_arg`** (read; live). `adam_flume_physics_object.F90:60`: the kernels'
argument named `gamma` is the ratio of specific heats (ideal gas), `c0^2` (isothermal; line 310), or the id of a
barotropic table, recovered through `nint` (lines 139, 158; in the kernels `adam_flume_euler_baro_library.F90:48, 60,
71, 89` and `adam_flume_mhd_baro_library.F90:67, 79, 90`). Nothing in the type system tells the three apart; an
isothermal run handed a table id, or the reverse, computes silently. RUTH's answer is decision D5 (the equation of
state outside the core kernels).

**D. The Euler kernels sum in x, y, z order; the MHD kernels do not** (read; live). The Euler body writes
`u(1)**2 + u(2)**2 + u(3)**2` and its variants in `conservative_to_auxiliary` (line 499), `primitive_to_conservative`
(523), `compute_roe_average` (371), `compute_eigenvectors` (53, 70) and `compute_face_states` (311, 317). Every
three-term sum on an MHD solver path goes through `mhd_sum3` (`adam_flume_mhd_riemann_library.F90:750, 766-767,
838-839, 875, 877, 883, 1034-1036, 1048-1049, 947-956, 1061-1062, 1102`), so only MHD is bitwise invariant under a
permutation of the axes. Not a bug; the reason for D6 and step 6.5.

**E. The tangential kinetic energy is added twice, and doubled** (measured). `adam_riemann_euler_library.F90:328, 332,
346, 350` (HLLC) and `507, 511` (HLLEM): `f(5) = f(5) + f(1) * (v1*v1 + w1*w1)/0.5_R8P`, where `f(5) = rho u_n H`
already holds it (line 671) and `/0.5` doubles what `*0.5` meant. Probe: HLLC's `F(q, q) - f(q)` in the energy is
`0.390 = 2 rho u (v^2 + w^2)`, the other components below `2.3e-16`. ADAM's issue #36 (S-1) fixed the same lines in
`hllc_lm` and `llf` only (comments at 426-427, 559-560). NASTO's own HLLC and LLF carry it too
(`adam_nasto_cpu_cns.F90:849, 853, 867, 871, 915, 919`; read).

**F. The two-shock solver never assigns its contact speed** (measured). `compute_riemann_euler_ts`: `S` (declared at
583) is read at 621, 626, 630, 634, 638 and never set; `u23`, computed at 605 for that purpose, is dead. Probe: SIGFPE
on the first read of `S` (signalling-NaN initialisation). NASTO's version passes `u23=S` (cns line 954) and is right.

**G. HLLEM assigns arrays of different shapes** (measured). `AD(nv)` (line 464) receives a 3-element `matmul` (498),
and `FN = FN - AD` (500) mixes `FN(3)` with `AD(nv)`: non-conforming for `nv = 5`. Probe: `Array bound mismatch for
dimension 1 of array 'ad' (5/3)` at line 500.

**H. HLLEM's left eigenvectors are wrong** (read; derived). `compute_eigeinvectors_left`, lines 689 and 691:
`el(1,2) = -gm1_a2*u/a - 0.5_R8P/a` and `el(3,2) = -gm1_a2*u/a + 0.5_R8P/a` should be `-0.5*gm1_a2*u ∓ 0.5/a`, and
`el(3,1)` carries `+0.5*u/a` where `-` belongs; `el er` is not the identity in rows 1 and 3. The sound speed is also
inconsistent: `el` is built with `a_roe` (line 478), which is Einfeldt's `d~` (Toro eq. 10.53), not the Roe-average
sound speed. Only row 2 (the contact) is used, so the damage is limited to the wrong `a`.

**I. The exact solver's iteration is unbounded and lets NaN through** (read). `compute_riemann_euler_exact`: `Newton:
do` (line 57) has no cap; the test at 60, `if (0.5_R8P*abs(p23-p23_0)/(p23+p23_0)>=1.e-12_R8P)`, is false for NaN,
so a NaN pressure leaves the loop as converged. The PVRS start (54) and the Newton update (59) are not clamped to a
positive pressure (Toro uses `max(TOL, p_PV)`), and there is no vacuum check (the pressure-positivity condition, Toro
eq. 4.40). The same lack of a clamp is in the two-shock estimates (`adam_riemann_euler_library.F90:599`, NASTO cns
1034-1036). RUTH's step 2.3 has an iteration cap and the vacuum cases in its gate.

**J. The uncalled LLF does not use Rusanov's speed** (read). `compute_riemann_euler_llf`, lines 548-550: `lambda =
max(|min(0, u1-a1, u~-d~)|, |max(0, u4+a4, u~+d~)|)`, the Einfeldt/Davis bounds, not Toro's eq. 10.56
`max(|u_L| + a_L, |u_R| + a_R)`; for `u1 = 10, a1 = 1, u4 = 0, a4 = 1` the two give about 8.7 and 11. NASTO's LLF
does the same with PVRS speeds (cns 903). FLUME's LLF uses Rusanov's speed.

**K. CHASE's Riemann module cannot compile** (read). `adam_chase_riemann_library.F90:81-86` use `VAR_DX` ... `VAR_BZ`,
declared only in `app/prism/common/adam_prism_physics_object.F90:55` and following; CHASE's `use` statements (lines
7-8) do not reach them. The file is a copy of PRISM's (A, B) that no build compiles.

**L. The isothermal and barotropic MHD backbone leaks the inert energy slot** (read; live, latent).
`adam_flume_mhd_iso_library_body.INC:535-537` sums the Lax-Friedrichs flux over all `NV_MHD` components, so the
energy-slot flux is `-sigma/2 (E_R - E_L)`, against the body's contract (line 8: "zero flux") and against every other
flux of the body (`frame_state` 1271, `frame_flux` 1100, `hlld_star` 1333; the Euler isothermal body zeroes it at 439,
520). Harmless while the slot is zero in every cell, which `mhd_primitive_to_conservative` (474) ensures; one line
fixes it, `f(IQ_RE) = 0._R8P` after the loop.

**M. Three generations of the same solvers, two of them stranded** (read). Exact, HLLC, LLF and two-shock Euler
solvers exist in `lib/common` (6 routines), in NASTO (6: `compute_riemann_exact`, `_exact_2`, `_exact_3`, `_hllc`,
`_llf`, `_ts`) and, for LLF, HLL and HLLC, in FLUME. None of the first two has a caller: NASTO imports
`compute_riemann_euler_llf` as `compute_fluxes_convective_interface` (`adam_nasto_cpu_object.F90:6`) and its only
call is commented out (line 824). Neither `lib/common` nor NASTO is `pure`, device-callable or free of automatic
arrays, so none of them is a port source: step 6.1 rewrites HLLEM, HLLC-LM and the two-shock solver from their papers.

**N. The cost is the instantiation, not the mathematics** (read; live). 13 models by 3 solvers give 39 adapter
modules per backend (`app/flume/cpu/*_{llf,hll,hllc,hlld}_kernels.F90`: 39; `app/flume/fnl/`: 39), the solver
chosen by `case(RIEMANN_SOLVER_*)` arms in each backend object. A new Euler solver means 12 new modules. RUTH's
answer is D3 and D4.

**O. Minor** (read). The isothermal Euler body describes its speeds with `c0` (lines 357-358, 415) although the same
body serves the barotropic gas, whose speeds are `a_L`, `a_R` and the secant `a~`. `EPS_HLLD = 1e-12` is defined three
times with one meaning (`adam_flume_mhd_riemann_library.F90:81`, `adam_flume_mhd_iso_library.F90:52`,
`adam_flume_mhd_baro_library.F90:53`). The uncalled HLLC-LM upwinds the tangential momentum (428-434) where
Fleischmann et al. (2020) apply the central low-Mach formula to every component.

**Checked and found right** (live code). FLUME's ideal-gas HLLD against Miyoshi & Kusano (2005): `S_M` (eq. 38),
`p*_T` (41), `rho*`, `v*`, `B*`, `e*` (43-48), `S*_L`, `S*_R` (51), `v**`, `B**`, `e**` (59-63) and the sampled flux
(66), term by term; the fallback flag set on every path; `S_L < S_M < S_R` strict for admissible states with a shared
`B_n` (derived), so `s - sM` never vanishes. The GLM subsystem against Dedner et al. (2002, eq. 42). The EGLM face
flux reduces to `mhd_eglm_flux` for two equal states (derived). The isothermal HLLD of the MHD body re-derived from
the Rankine-Hugoniot conditions (derived; Mignone (2007) itself is not in the literature wiki, risk of §6). The
isothermal HLLC equals Toro's HLLC with `p*_L = p*_R` and `p = c^2 rho`. Every FLUME Euler solver (the 4 ideal-gas
widths, isothermal, barotropic) and the plain LLF, HLL and HLLD of the three MHD gases pass `F(q, q) = f(q)` to
1e-12 on 1,000 random states in each direction (`src/tests/ruth_test_adam_reference.F90`, measured on the frozen
copies of step 1.2).

## Routines

Callers are files under `src/`, at the pinned commit. "FLUME kernels" means the adapter modules
`app/flume/{cpu,fnl}/adam_flume_{cpu,fnl}_<model>_<solver>_kernels.F90`.

### FLUME, ideal-gas Euler (body included by `adam_flume_euler{,_de,_ps,_de_ps}_library.F90`, `nv` = 5, 6, 9, 10)

Common signature: `pure subroutine (gamma, d, qL, qR, f)`, `real(R8P) gamma`, `integer(I4P) d`, explicit-size
`qL(NV_K)`, `qR(NV_K)` in, `f(NV_K)` out; `!$acc routine seq`, `!$omp declare target`.

| Routine | File | Callers | Source, speeds | Defects |
|---|---|---|---|---|
| `compute_riemann_llf` | `app/flume/common/adam_flume_euler_library_body.INC` | FLUME LLF kernels of the 4 widths; the positivity backbone of `adam_flume_{cpu,fnl}_euler*_kernels.F90`; tests `test_flume_euler_library{,_fnl}`, `test_flume_positivity` | Rusanov; `max(abs(u_n) + a)` of the two states | D |
| `compute_riemann_hll` | `app/flume/common/adam_flume_euler_library_body.INC` | FLUME HLL kernels of the 4 widths; tests | Harten, Lax & van Leer 1983; Einfeldt et al. 1991 speeds on the Roe average | D |
| `compute_riemann_hllc` | `app/flume/common/adam_flume_euler_library_body.INC` | FLUME HLLC kernels of the 4 widths; tests | Toro, Spruce & Speares 1994; Einfeldt outer speeds, Batten et al. 1997 contact speed | D |

### FLUME, barotropic Euler (body included by `adam_flume_euler_{iso,baro}_library.F90`, `nv` = 5, energy slot inert)

Same signature; `gamma` is `c0^2` or the table id (C).

| Routine | File | Callers | Source, speeds | Defects |
|---|---|---|---|---|
| `compute_riemann_llf` | `app/flume/common/adam_flume_euler_iso_library_body.INC` | FLUME LLF kernels and backbone of `euler_iso`, `euler_baro`; tests | none cited; Rusanov | C, O |
| `compute_riemann_hll` | `app/flume/common/adam_flume_euler_iso_library_body.INC` | FLUME HLL kernels of `euler_iso`, `euler_baro` | "Einfeldt speeds"; Roe speed `c0` or the secant `sqrt([P]/[rho])` | C, O |
| `compute_riemann_hllc` | `app/flume/common/adam_flume_euler_iso_library_body.INC` | FLUME HLLC kernels of `euler_iso`, `euler_baro` | none cited (`eos_oracle.py`); HLL mass flux, contact upwinded by its sign | C |
| `hll_flux` | `app/flume/common/adam_flume_euler_iso_library_body.INC` | the three above (private) | as HLL | none |

### FLUME, ideal MHD (`adam_flume_mhd_riemann_library.F90`)

Plain: `(gamma, d, qL, qR, f[, fallback])`, `NV_MHD` = 8; GLM: `(ch, gamma, ...)`, `NV_MHD_GLM` = 9; EGLM:
`(ch, gamma, ...)`, `NV_MHD_EGLM` = 9. All `pure`, explicit-size, device routines; `fallback` is `logical, intent(out)`.

| Routine | File | Callers | Source, speeds | Defects |
|---|---|---|---|---|
| `mhd_riemann_llf` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | FLUME MHD LLF kernels; tests `test_flume_mhd_riemann{,_fnl}` | Rusanov; `max(abs(u_n) + c_f)` | none |
| `mhd_riemann_hll` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | FLUME MHD HLL kernels; tests | HLL 1983; Miyoshi & Kusano 2005 eq. 67 speeds | none |
| `mhd_riemann_hlld` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | FLUME MHD HLLD kernels; tests | Miyoshi & Kusano 2005; HLL fallback flagged | none |
| `mhd_glm_riemann_llf` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | FLUME MHD-GLM LLF kernels; tests | + Dedner et al. 2002 eq. 42 | none |
| `mhd_glm_riemann_hll` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | FLUME MHD-GLM HLL kernels; tests | + Dedner eq. 42 | none |
| `mhd_glm_riemann_hlld` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | FLUME MHD-GLM HLLD kernels; tests | + Dedner eq. 42 | none |
| `mhd_eglm_riemann_llf` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | FLUME MHD-EGLM LLF kernels; tests | ADAM #47 §3.2; Larrouturou 1991 for the advected cleaning energy | none |
| `mhd_eglm_riemann_hll` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | FLUME MHD-EGLM HLL kernels; tests | as above | none |
| `mhd_eglm_riemann_hlld` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | FLUME MHD-EGLM HLLD kernels; tests | as above | none |
| `mhd_backbone_flux` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | `adam_flume_{cpu,fnl}_mhd_kernels.F90`; `test_flume_positivity` | Wu 2018 speed (doi:10.1137/18M1168017) | none |
| `mhd_eglm_backbone_flux` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | `adam_flume_{cpu,fnl}_mhd_eglm_kernels.F90`; `test_flume_positivity` | Wu 2018, at least `c_h`; Wu & Shu 2018 | none |
| `frame_hll` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | the HLL wrappers (private) | MK eq. 67 | none |
| `frame_hlld` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | the HLLD wrappers (private) | MK eqs. 38-66 | none |
| `frame_llf` | `app/flume/common/adam_flume_mhd_riemann_library.F90` | the LLF wrappers (private) | Rusanov | none |

### FLUME, isothermal and barotropic MHD (body included by `adam_flume_mhd_{iso,baro}_library.F90`)

Signatures as for ideal MHD; no EGLM. `gamma` is `c0^2` or the table id (C).

| Routine | File | Callers | Source, speeds | Defects |
|---|---|---|---|---|
| `mhd_riemann_llf` | `app/flume/common/adam_flume_mhd_iso_library_body.INC` | FLUME `mhd_iso`, `mhd_baro` LLF kernels; tests | Rusanov | C |
| `mhd_riemann_hll` | `app/flume/common/adam_flume_mhd_iso_library_body.INC` | FLUME `mhd_iso`, `mhd_baro` HLL kernels; tests | MK eq. 67 speeds | C |
| `mhd_riemann_hlld` | `app/flume/common/adam_flume_mhd_iso_library_body.INC` | FLUME `mhd_iso`, `mhd_baro` HLLD kernels; tests | Mignone 2007 (JCP 225, 1427), §3 | C |
| `mhd_glm_riemann_llf` | `app/flume/common/adam_flume_mhd_iso_library_body.INC` | FLUME `mhd_glm_iso`, `mhd_glm_baro` LLF kernels; tests | + Dedner eq. 42 | C |
| `mhd_glm_riemann_hll` | `app/flume/common/adam_flume_mhd_iso_library_body.INC` | FLUME `mhd_glm_iso`, `mhd_glm_baro` HLL kernels; tests | + Dedner eq. 42 | C |
| `mhd_glm_riemann_hlld` | `app/flume/common/adam_flume_mhd_iso_library_body.INC` | FLUME `mhd_glm_iso`, `mhd_glm_baro` HLLD kernels; tests | Mignone 2007 + Dedner eq. 42 | C |
| `mhd_backbone_flux` | `app/flume/common/adam_flume_mhd_iso_library_body.INC` | `adam_flume_{cpu,fnl}_mhd_{iso,baro}_kernels.F90` | Wu 2018 speed | C, L |

### `lib/common`: the uncalled Euler library

Common signature: `subroutine (si, sir, uni, ut1, ut2, nv, q_aux1, q_aux4, f, lmax)`, `integer si(3)` (unused),
`real sir(3)`, `integer uni, ut1, ut2, nv`, assumed-shape `q_aux1(1:)`, `q_aux4(1:)` in, `f(1:)` inout, `real lmax`
out and `optional`; not `pure`, no device directive, automatic arrays of size `nv`; `gamma` read from `q_aux(5)`.

| Routine | File | Callers | Source, speeds | Defects |
|---|---|---|---|---|
| `compute_riemann_euler_exact` | `lib/common/adam_riemann_euler_library.F90` | none | none cited (Toro ch. 4 algebra); PVRS start, Newton on `p*` | I, M |
| `compute_riemann_euler_hllc` | `lib/common/adam_riemann_euler_library.F90` | none | none cited; Einfeldt/Davis bounds with `d~`, Batten contact | E, M |
| `compute_riemann_euler_hllc_lm` | `lib/common/adam_riemann_euler_library.F90` | none | Fleischmann, Adami & Adams 2020 | M, O |
| `compute_riemann_euler_hllem` | `lib/common/adam_riemann_euler_library.F90` | none | Dumbser & Balsara 2016 | E, G, H, M |
| `compute_riemann_euler_llf` | `lib/common/adam_riemann_euler_library.F90` | imported by `app/nasto/cpu/adam_nasto_cpu_object.F90:6`, call commented out (824) | "Rusanov", Einfeldt/Davis bounds | J, M |
| `compute_riemann_euler_ts` | `lib/common/adam_riemann_euler_library.F90` | none | none cited ("PVL"; PVRS then two TSRS steps, Toro eqs. 9.42-9.43) | F, I, M |

### PRISM and CHASE: Maxwell

`(sir, nv, q1, q4, chi, f, lmax[, lmin])`, assumed-shape, `lmax`/`lmin` optional; not `pure`. CHASE has no `chi`.

| Routine | File | Callers | Source, speeds | Defects |
|---|---|---|---|---|
| `compute_riemann_maxwell_llf` | `app/prism/common/adam_prism_riemann_library.F90` | none | none cited; `c = 1/sqrt(eps0 mu0)` | B |
| `compute_riemann_maxwell_hll` | `app/prism/common/adam_prism_riemann_library.F90` | none (private) | none cited; `±c` | A, B |
| `compute_riemann_maxwell_llf` | `app/chase/common/adam_chase_riemann_library.F90` | none | copy of PRISM's | B, K |
| `compute_riemann_maxwell_hll` | `app/chase/common/adam_chase_riemann_library.F90` | none (private) | copy of PRISM's | A, B, K |

### NASTO: the solvers of the CPU application

`(si, sir, nv, q_aux1, q_aux4, g1, g4, F, lmax[, ws])`, assumed-shape, `lmax` optional; not `pure`. Read for E, F, I
and J only: none of them is a port source (M).

| Routine | File | Callers | Source, speeds | Defects |
|---|---|---|---|---|
| `compute_riemann_exact` | `app/nasto/cpu/adam_nasto_cpu_cns.F90` | none | none cited | M |
| `compute_riemann_exact_2` | `app/nasto/cpu/adam_nasto_cpu_cns.F90` | none | none cited | M |
| `compute_riemann_exact_3` | `app/nasto/cpu/adam_nasto_cpu_cns.F90` | none | none cited | M |
| `compute_riemann_hllc` | `app/nasto/cpu/adam_nasto_cpu_cns.F90` | none | none cited; PVRS speeds overwritten by Batten's contact | E, M |
| `compute_riemann_llf` | `app/nasto/cpu/adam_nasto_cpu_cns.F90` | none | none cited; PVRS-based speed | E, J, M |
| `compute_riemann_ts` | `app/nasto/cpu/adam_nasto_cpu_cns.F90` | none | none cited; two-shock | I, M |
