# Sources

The papers ADAM's Riemann routines cite, as found by the audit of plan step 1.1
([`notes/adam-riemann-audit.md`](https://github.com/szaghi/RUTH/blob/main/notes/adam-riemann-audit.md), ADAM commit
`3532240738`), and whether each is compiled in the
[literature wiki](https://szaghi.github.io/llm-wiki/) RUTH's pages cite. A source not compiled there is compiled before
the step that ports the routine resting on it: that is part of the step's gate.

| Source | What ADAM takes from it | Routines | Wiki |
|---|---|---|---|
| Harten, Lax & van Leer (1983) | the HLL flux | FLUME `compute_riemann_hll`, `mhd_*riemann_hll`; PRISM's HLL (not HLL's formula: [Maxwell](../reference/maxwell)) | `div-free-amr/sources/harten-lax-vanleer-1983` |
| Einfeldt (1988); Einfeldt et al. (1991) | the outer speeds on the Roe average | FLUME Euler HLL and HLLC | `high-order-capturing-schemes/sources/einfeldt-1988`, `einfeldt-1991` |
| Roe (1981) | the Roe average | FLUME `compute_roe_average` | `high-order-capturing-schemes/sources/roe-1981` |
| Toro, Spruce & Speares (1994) | the HLLC flux | FLUME Euler HLLC | `high-order-capturing-schemes/sources/toro-1994` |
| Toro (1997, 2009) | the exact solver, PVRS and two-shock estimates, Rusanov's speed; Godunov's flux of a linear system by its characteristic decomposition (the reference of RUTH's Maxwell tests) | `lib/common` exact and two-shock; the textbook forms the audit compares with | `high-order-capturing-schemes/sources/toro-1997`, `toro-2009` |
| Batten et al. (1997) | the HLLC contact speed `S_M` | FLUME Euler HLLC; `lib/common` HLLC, HLLEM | **not compiled** |
| Rusanov (1961) | the local Lax-Friedrichs flux | every LLF | not compiled (through Toro 2009) |
| Miyoshi & Kusano (2005) | HLLD, its speeds (eq. 67) | FLUME `mhd_*riemann_hlld`, `mhd_*riemann_hll` | `div-free-amr/sources/miyoshi-kusano-2005` |
| Mignone (2007) | the isothermal HLLD | FLUME isothermal and barotropic `mhd_*riemann_hlld` | `div-free-amr/sources/mignone-2007-b` |
| Dedner et al. (2002) | the GLM subsystem at the face, eq. 42 | FLUME `mhd_glm_riemann_*` | `div-free-amr/sources/dedner-2002` |
| Larrouturou (1991) | the advected cleaning energy, upwinded by the mass flux | FLUME `mhd_eglm_riemann_*` | not compiled |
| Wu (2018) | the positivity speed of the Lax-Friedrichs backbone | FLUME `mhd_backbone_flux`, `mhd_eglm_backbone_flux` | `div-free-amr/sources/wu-2018` |
| Wu & Shu (2018) | positivity of the first-order update with the Godunov-Powell sources | FLUME `mhd_eglm_backbone_flux` | `div-free-amr/sources/wu-shu-2018` |
| Dumbser & Balsara (2016) | HLLEM | `lib/common` HLLEM | `high-order-capturing-schemes/sources/dumbser-2016` |
| Fleischmann, Adami & Adams (2020) | the low-Mach HLLC-LM | `lib/common` HLLC-LM | **not compiled** |

Two sources a RUTH step depends on are not compiled yet: Batten et al. (1997) before step 3.1 (the contact speed)
and Fleischmann et al. (2020) before step 6.1 (HLLC-LM). Mignone (2007) was compiled for step 5.5 (2026-12-04). Rusanov
(1961) and Larrouturou (1991) are cited through the textbook and ADAM's own derivation; neither formula is in doubt.
The methods pages that collect these solvers are in the wiki's
[high-order-capturing-schemes](https://szaghi.github.io/llm-wiki/bundles/high-order-capturing-schemes/) bundle:
`exact-riemann-solver`, `hll-riemann-solver`, `hllc-riemann-solver`, `hllem-riemann-solver`,
`approximate-riemann-solvers`; HLLD is in `div-free-amr/methods/hlld-solver`, its isothermal variant in
`div-free-amr/methods/isothermal-hlld-solver`.
