# Choosing a solver

Which of RUTH's Euler solvers to call for which flow, from the measured tables of the reference pages (plan G6). Every
claim links to the measurement it rests on; a solver's own caveats are on its page.

| Flow | First choice | Why | Instead, when |
|---|---|---|---|
| ADAM's runs that must stay bitwise | `ruth_euler_hllc` (or `_llf`, `_hll`) | FLUME's arithmetic, operation for operation ([ADAM's kernels](../verification/adam)) | never: this is the regression path |
| compressible flow, shocks and contacts | `ruth_euler_hllc_fast` | the same flux as HLLC to roundoff, 0.63–0.89 of its time ([Performance](../reference/performance)) | bitwise FLUME is needed: `ruth_euler_hllc` |
| strong grid-aligned shocks (carbuncle, odd–even decoupling) | `ruth_euler_hll` | it resolves neither the contact nor the shear wave, whose resolution makes HLLC and HLLEM unstable at such shocks (wiki [hllem-riemann-solver](https://szaghi.github.io/llm-wiki/bundles/high-order-capturing-schemes/methods/hllem-riemann-solver), its shock-instability section; not tested in RUTH) | contact resolution matters more than robustness: HLLC or HLLEM, with a cure (not in RUTH) |
| contacts and shear layers, a linearised solver wanted | `ruth_euler_hllem` | exact on isolated contacts and shear waves, Roe's flux at Roe's speeds, no entropy fix needed ([HLLEM](../reference/hll#hllem-and-the-two-shock-solver-step-6-1)) | cost matters on a core (2.6–4.3 of HLLC; 2.6 on an A30) |
| Roe's flux | `ruth_euler_roe` with `RUTH_ROE_FIX_HARTEN_HYMAN` | an entropy flux at sonic points on both acoustic fields; falls back to HLL where the linearisation loses positivity ([Roe](../reference/roe)) | Harten's fix: only for sonic straddles inside its band; no fix: never near sonic points |
| strong waves, near-exact flux at a modest cost | `ruth_euler_two_shock` | within 0.045 of the exact flux on Toro's five tests, third order in weak waves; 0.78 of HLLC on an A30 | on a core it costs 3.2–3.7 of HLLC |
| low Mach number (below about 0.1) | `ruth_euler_hllc_thornber` or `ruth_euler_hllc_apc` | momentum dissipation linear in the Mach number, HLLC's constant ([Low-Mach HLLC](../reference/low-mach)) | shocks in the flow: neither is tested there |
| the reference | `ruth_euler_exact_flux` | Godunov's flux, the solver every other is tested against ([The exact solver](../verification/exact)) | production sweeps: 8–10 times HLLC on a core |

**Maxwell's equations.** `ruth_maxwell_llf` and `ruth_maxwell_hll` on PRISM's state $(\mathbf D, \mathbf B)$, the
medium's `eps` and `mu` and the caller's speed: with the light speed both are Godunov's flux on the transverse
components, and they agree with each other to roundoff, so the choice does not matter; HLL with other outer speeds is
`ruth_maxwell_hll_speeds`. Both dissipate the normal components' jump at the light speed, where Godunov's flux is 0
([Maxwell's equations](../reference/maxwell)).

**Selecting at run time.** `ruth_euler_riemann(id, ...)` selects among LLF, HLL and HLLC; the phase-6 solvers are named
kernels only (decision D4: the dispatcher's register budget is that of its largest branch). See
[Choosing the solver at run time](../cookbook/run-time-solver).

**Widths.** The FLUME solvers and the tuned HLLC come as instances of widths 5, 6, 9 and 10 (call them by name when the
width is a compile-time constant); HLLEM, the two-shock solver, Roe and the low-Mach variants take a run-time width
([Which kernel to call](../cookbook/performance)).

**Not in RUTH.** HLLC-LM (Fleischmann et al. 2020: its source is not yet compiled in the wiki), AUSM-family fluxes,
shock-instability cures (planned with SETH) and entropy-conservative fluxes ([plan §7](https://github.com/szaghi/RUTH/issues/1)).
