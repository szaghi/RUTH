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
