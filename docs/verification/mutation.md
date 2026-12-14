# Mutation testing

A test suite is only as good as the defects it catches. `scripts/mutation_test.py` (SETH's script, adapted) plants one
defect at a time in a scratch copy of the tree (a coefficient, a sign, an index, a side, a branch), rebuilds the tests
with `--force-compile` and runs them; the mutant is **killed** when at least one test fails, the integration harness
included. A mutant that survives is a defect the suite cannot see.

```bash
python3 scripts/mutation_test.py --only exact,euler          # G2: the reference and the system layer
python3 scripts/mutation_test.py --only speeds,solvers,dispatch   # step 3.5
python3 scripts/mutation_test.py --names right-shock-speed   # one mutant
```

No mutant only slows a convergence (a wrong Newton derivative, a different initial guess): Newton reaches the same
root, and such a mutant is equivalent, not a gap.

## G2: the exact solver and the system layer

29 mutants (16 in `ruth_euler`, 13 in `ruth_euler_exact`), gfortran 16.2, 2026-11-30; the record is
`notes/mutation-run-2026-11-30.txt`.

The first run killed **27 of 29**. The two survivors were gaps of the suite, and each became a check of
`ruth_test_exact`:

| Survivor | The defect | Why it survived | The check added |
|---|---|---|---|
| `right-shock-speed` | the right shock's speed loses its `(γ−1)/(2γ)` term in the sampling | (a) to (e) check the star values, the fans and the flux at $x/t = 0$, not where a shock sits | (f): every wave of Toro's five tests where it belongs, each shock at the speed rebuilt from the star values by conservation of mass, each rarefaction between its head and tail |
| `flux-vacuum` | Godunov's flux no longer returns early in a vacuum | through a *generated* vacuum the rest of the routine also gives zero ($\rho = u = p = 0$) | (e): a vacuum data state with $x/t = 0$ inside the vacuum, where the mutant divides by the vacuum's zero density |

On the strengthened suite both are killed, by `ruth_test_exact`: **29 of 29**. `flux-vacuum` needed a second fix of
its own check: the first version measured the flux with `maxval(abs(f))`, which skips a NaN element when another is not
NaN, and the mutant's flux is NaN in only some components; the checks now use `all(abs(f) <= …)` and `ieee_is_nan`.
Which tests kill what, in the first run:
`ruth_test_adam_euler_system` (the bitwise comparison with FLUME) kills every mutant of the system layer, often with
`ruth_test_euler_system` and the harness; the exact solver's are killed by `ruth_test_exact`, many also by the harness.

## Step 3.5: the speeds, the approximate solvers and the dispatcher

42 mutants (9 in `ruth_euler_speeds`, 27 in `ruth_euler_solvers` and `ruth_euler_flux_p`, 6 in the dispatcher),
gfortran 16.2, 2026-11-30 and 2026-12-01; the record is `notes/mutation-run-2026-12-01.txt`. Every mutant is killed
(**42 of 42**), after two checks were added:

| Mutant | The defect | Why it survived, or what killed it | The check added |
|---|---|---|---|
| `davis-left`, `davis-right` | Davis's left speed becomes $\min(u_L - a_L, u_R + a_R)$; the right one drops $a_R$, $\max(u_L + a_L, u_R)$ | survived: Davis's speeds were checked only on equal states, where each mutant gives the right value | `ruth_test_speeds`: Davis's speeds on 10,000 random pairs, **exactly** $\min(u_L - a_L, u_R - a_R)$ and $\max(u_L + a_L, u_R + a_R)$ |
| `star-scalar`, `star-flux-sign` | HLLC's star flux of an advected component drops its star term, or reverses its sign | killed only by `ruth_test_adam` (bitwise FLUME) and `ruth_test_golden`: neither is a property, the first goes when step 6.4 changes the arithmetic, the second is regenerated with it. Checks 1 to 5 see the advected components only where the star state equals the data state | `ruth_test_euler_fluxes` (6): HLLC's flux of $\rho\phi$ is $\phi_K$ times the mass flux, $K$ upwind of the contact, on 10,000 random pairs and three directions: 1.5e-16 (R4P 7.9e-8; gate 1e-12, R4P 5e-4) |

The rest are killed by the bitwise comparison with FLUME together with the properties: consistency, the Toro
budgets and positivity (`ruth_test_euler_fluxes`), the speeds' bounds and Roe's property (`ruth_test_speeds`), and in
most cases the harness. The dispatcher's mutants (a solver swapped for another; the direction, the states or γ passed
wrongly; an unknown id returning zero instead of NaN) are killed by `ruth_test_dispatch`, which compares every id bitwise with the
static call.

The run first planted the six star-flux mutants in a form of the star flux without the star-state array, an experiment
of step 3.6 that was not adopted ([performance](../reference/performance)); they were rewritten for the array form the
code keeps and rerun: **6 of 6** killed, check 6 among the killers of the two on the advected components.

## Step 3.7: the core kernels on the auxiliary state

The mutants follow the code: the three of `ruth_euler_flux_p` went with it, two are new (the core's and the star flux's
normal velocity read from the wrong component of `qa`), five were rewritten for the auxiliary state. 26 mutants in the
solvers, gfortran 16.2, 2026-12-01: **26 of 26** killed (`notes/mutation-run-2026-12-01-aplus.txt`); with the speeds
and the dispatcher, 41 mutants in the groups of step 3.5.

## Step 3.8: per-width instances from one body

The solver chain moved into bodies compiled once per width and once with `nv` a dummy
(`src/lib/ruth_euler_{system,speeds,solvers}.INC`), so a mutant planted there reaches every build at once. The
mutants were re-anchored (the solver arithmetic to the private cores that take the physical fluxes), six were added
(the flux side and the speeds of the entry points' own call sequences), and `ruth_test_dispatch` now covers every
instance width and one other (5, 6, 7, 9, 10). 55 mutants in speeds, solvers, dispatcher and the system routines the
solvers call, gfortran 16.2, 2026-12-01: **55 of 55** killed (`notes/mutation-run-2026-12-01-perwidth.txt`).

## G5: phase 5, barotropic Euler and MHD

85 mutants were planted in the modules of phase 5: 25 in `ruth_euler_baro`, 3 in its dispatcher, 18 in `ruth_mhd`,
31 in `ruth_mhd_solvers`, 4 in `ruth_mhd_dispatch` and 13 in `ruth_mhd_baro` (gfortran 16.2, 2026-12-03). The record
is `notes/mutation-run-2026-12-03-phase5.txt`. Each mutant is run with the programs that test those modules
(`--programs`, new in this run: a mutant they kill, the whole suite kills), so 85 rebuilds took under an hour instead
of ten.

The first run killed **82 of 85**. The three survivors:

| Survivor | Why it survived | What changed |
|---|---|---|
| `iso-star-degenerate` (the isothermal HLLD's degenerate star removed) | random pairs never reach the branch; then, with designed pairs at $\mathbf B_t = 0$, the general formulas give the same values, since their transverse terms carry $\mathbf B_t$ | `ruth_test_adam_mhd_baro`: one pair in ten has two equal states with $B_x^2 > \rho c_0^2$ and $B_t \sim 10^{-7}$, where the star is degenerate and the branches differ; killed. `ruth_test_adam_mhd`'s designed pairs got the same $B_t$ for the ideal gas |
| `eigvec-fs-threshold` (the triple-umbilic branch of the eigenvectors removed) | the degenerate states are cell states, but the eigenvectors were compared with FLUME only at their face average, which is not degenerate | `ruth_test_mhd_system` also compares the eigenvectors at the cell state; killed |
| `star-admissible-density` (HLLD's `rho* > 0` test made `.true.`) | **equivalent**: with $\rho^* \le 0$, $\sqrt{\rho^*}$ makes $S^*_L$ NaN or infinite, the order test fails, and HLLD falls back to HLL anyway, with the same flux and flag | replaced by `star-admissible-pressure` (the pressure threshold of the same test); killed |

On the strengthened suite all 85 are killed. The run also found a defect of the script itself. Eight Euler mutants
(`eigenvalue-*`, `tangent-collapsed`, the eigenvector ones and `p2c-kinetic-energy`) still targeted
`ruth_euler.F90`, whose code szaghi/RUTH#2 moved into `ruth_euler_system.INC` (017d08d). From then on they reported
"NOT APPLIED", which the script counts as a survivor. Repointed, all eight are killed by the whole suite.

## G6: phase 6, beyond ADAM's set

35 mutants in the phase-6 kernels (`scripts/mutation_test.py --only hllem,twoshock,roe,lowmach,hllcfast`): eight in
HLLEM (the clipped speeds, the anti-diffusion coefficient and sign, the fields it acts on, the strengths), seven in the
two-shock solver (the PVRS estimate, the shock function, $p^*$ and $u^*$, the rarefaction exponent, the upwind side of
the tangential velocity and of the scalars), nine in Roe (the central average, the dissipation, Harten's width, Harten
and Hyman's detection and both acoustic fields, the star state, the fallback, an unknown fix), six in the low-Mach
variants and five in the tuned HLLC. Run with the programs that test those modules (`ruth_test_euler_fluxes`,
`ruth_test_roe`, `ruth_test_lowmach`, `ruth_test_hllc_fast`); `notes/mutation-run-2026-12-04-phase6.txt` holds both
runs.

The first run killed 32. The three survivors were real gaps, each closed by a check that follows from the solver's
theory rather than from the mutant:

| Survivor | Why the suite could not see it | Check added |
|---|---|---|
| `ts-pvrs-sign` (the PVRS estimate's velocity term reversed) | the estimate only freezes the shock functions; Toro's five tests stayed within the budget | in weak waves the two-shock flux misses the exact one by $O(\varepsilon^3)$ (shock and rarefaction relations agree to second order): order at least 2.5 between jumps of $10^{-2}$ and $10^{-3}$; measured 3.02 |
| `ts-rarefaction-exponent` (the rarefaction branch's exponent) | the same | the same |
| `roe-hh-right-sign` (Harten and Hyman's 5-wave speed reversed) | every sonic pair was a left rarefaction | the pairs' mirrors (right rarefactions), the entropy property along $\mathbf l_5$ |

A fourth check followed from choosing the mutants: no test read the energy term of Chen's correction. It is now checked
as what it is, a pressure term: the energy correction is $S_M$ times the momentum one and nothing else changes
(1.1e-16). On the strengthened suite all 35 are killed.

## Maxwell's equations

15 mutants (13 in `ruth_maxwell`, 2 in `ruth_maxwell_dispatch`), gfortran 16.2, 2026-12-04, run with the three Maxwell
programs (`--programs ruth_test_maxwell,ruth_test_adam_maxwell,ruth_test_device_maxwell`); the record is
`notes/mutation-run-2026-12-04-maxwell.txt`. Every mutant is killed on the first run (**15 of 15**):

```bash
python3 scripts/mutation_test.py --only maxwell,maxwelldispatch \
    --programs ruth_test_maxwell,ruth_test_adam_maxwell,ruth_test_device_maxwell
```

The mutants plant a wrong light speed, `mu` and `eps` swapped, a sign of the curl, a collapsed tangent, a nonzero normal
flux, a wrong eigenvalue sign, the impedance inverted, a left eigenvector's sign, LLF's dissipation sign and side, HLL's
flux jump in place of the state jump (ADAM's HLL defect), the upwind branch and the entry's outer speed, and two
dispatcher defects. The property test `ruth_test_maxwell` kills all 15 on its own: the eigensystem and Godunov's flux
catch the system layer, consistency and HLL against LLF catch the solvers, the bitwise branch and dispatcher checks the
rest. The bitwise comparison with ADAM (`ruth_test_adam_maxwell`) kills the 8 that change the flux or LLF.

## szaghi/adam#176: the MHD properties FLUME's unit tests checked

FLUME's MHD unit tests checked properties of RUTH's kernels (`test_flume_mhd_library`, `test_flume_mhd_riemann`,
`test_flume_mirror_riemann`); szaghi/adam#176 step 4.1 moved them here as `ruth_test_mhd_properties`,
`ruth_test_mhd_solver_properties` and `ruth_test_mhd_mirror`. 13 mutants, one property family each at least, gfortran
16.2, 2026-12-14, run with the three programs (`--programs`); the record is `notes/mutation-run-2026-12-14-adam176.txt`.
**12 of 13** were killed by the new programs; the HLLD wave fan (below) killed the thirteenth:

| Mutant | The defect | Killed by (the checks that fail) |
|---|---|---|
| `eigvec-alfven-left-sign` | a sign of the Alfvén left eigenvector's field entry | `L R = I`, the finite-difference Jacobian, the degenerate states, EGLM |
| `eigvec-alpha-branch` | the cancellation-prone form of $\alpha_f$, $\alpha_s$ (szaghi/adam#79) | the quadruple-precision accuracy of $\alpha$ (relative error 1.3e9); `L R = I` moves only to 1.5e-6 |
| `eigvec-bt-direction` | the transverse direction of a field along the normal, $(0, 0)$ instead of $(1, 0)$ | the degenerate states only |
| `glm-eigvec-left-psi` | GLM's left $\psi$ entry $-1/(2c_h)$ becomes $-c_h/2$ | `L R = I`, the GLM block |
| `glm-eigvec-normal-index` | GLM's $B_n$ eigenvector always on $B_x$ | `L R = I`, the GLM block, cyclic invariance |
| `eglm-eigvec-coupling` | the sign of EGLM's energy coupling $l_k(\psi) = -\psi\, l_k(E)$ | EGLM |
| `sum3-increasing` | `ruth_mhd_sum3` in increasing order, (smallest + median) + largest: not odd | the mirror test, 3-D states only (2-D sums have a zero term) |
| `hlld-sM-grouping` | HLLD's contact speed without the pressure jump grouped (szaghi/adam#138) | the mirror test, HLLD of the three ideal models |
| `star-energy-pressure-work` | the sign of the pressure work in HLLD's star energy | consistency, HLLD exact on contact, tangential and rotational discontinuities |
| `llf-dissipation-half` | LLF's dissipation halved | the first-order positivity of LLF and HLL only |
| `eglm-scatter-psi` | EGLM's $\psi$ flux $c_h B_n$ becomes $B_n$ | consistency, EGLM = GLM |
| `glm-scatter-normal` | GLM's $B_n$ flux always written to $B_x$ | consistency, HLLD exactness, cyclic invariance, EGLM = GLM, the mirror test |
| `star-energy-bn-term` | HLLD's star energy loses $B_n(\mathbf u \cdot \mathbf B - \mathbf u^* \cdot \mathbf B^*)$ | first **survived** the three programs: on every state they built (equal states, isolated contact, tangential and rotational discontinuities) the star velocity and field equal the outer ones, so the term is zero, and FLUME's checks had the same gap (the bitwise comparison with FLUME and the golden values killed it). Now killed by the HLLD fan's integral (`ruth_test_mhd_solver_properties`, check 11): off by 0.32 against 1e-12, while the fan still rebuilds the mutated flux (check 10) |

The HLLD wave fan (`ruth_mhd_hlld_fan`, szaghi/RUTH#5) returns the speeds and intermediate states of `ruth_mhd_hlld`;
on random pairs the star states differ from the outer ones, and the fan's integral must equal HLL's,
$\sum_k (s_{k+1} - s_k) U_k = S_R U_R - S_L U_L - (F_R - F_L)$: the jump conditions of every wave together. The second
run (record, run 3) kills **13 of 13** with the three programs.
