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
