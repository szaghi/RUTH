# Golden values

`src/tests/ruth_test_golden.F90` recomputes 300 fluxes (Toro's five tests and 20 pairs from Park & Miller's generator,
`nv` = 10, three directions; LLF, HLL, HLLC and the exact solver's) and compares them with
`src/tests/golden/ruth_golden_v1.txt`, written once with gfortran 16.2 in double precision (plan step 3.4). The inputs
are deterministic on every compiler: no `random_number`.

| Build | Largest difference, relative to the flux | Gate |
|---|---|---|
| gfortran 16.2 (the writer) | 0 | 1e-13 |
| nvfortran 26.9 `-fast` | 3.0e-15 | 1e-13 |
| ifx 2026.2 | 2.6e-15 | 1e-13 |
| gfortran, single precision | 3.1e-6 | 1e-4 |

**A golden file is never edited.** `ruth_test_golden --write` refuses to overwrite an existing file; a change of the
arithmetic that moves the values (the order-independent sums of step 6.5, say) writes `ruth_golden_v2.txt` in a commit
that says why, and the test moves to it.
