# Low-Mach HLLC

Two corrections of the ideal-gas HLLC flux for flows at low Mach number (plan step 6.3), in
`src/lib/ruth_euler_hllc_lowmach.F90`:

```fortran
call ruth_euler_hllc_thornber(nv, gamma, d, qL, qR, f)   ! Thornber et al. (2008)
call ruth_euler_hllc_apc(nv, gamma, d, qL, qR, f)        ! Chen et al. (2022)
```

**Why.** A Godunov-type flux dissipates normal momentum like $\rho a\,|\Delta u|$, where the physical flux varies like
$\rho u\,|\Delta u|$: as the Mach number goes to zero the dissipation swamps the flow (wiki
[low-mach-number-fluxes](https://szaghi.github.io/llm-wiki/bundles/high-order-capturing-schemes/methods/low-mach-number-fluxes)).
Both corrections scale it by the local Mach number $z = \min(1, \max(|\mathbf v_L|/a_L, |\mathbf v_R|/a_R))$ and
leave HLLC unchanged when $z = 1$.

**Sources.** The formulas are taken from Wilfong et al. (2026, Comput. Phys. Commun.; §4.2.4, MFC 5.0's
implementation), as compiled in the wiki page `weno-teno/definitions/numerical-dissipation`. The primary papers,
Thornber, Mosedale, Drikakis, Youngs & Williams (2008, J. Comput. Phys. 227, 4873) and Chen, Li, Li, Yuan & Gao (2022,
J. Comput. Phys. 456, 111027), are not compiled in the wiki.

* **Thornber et al.** The two velocities are replaced before the solver by
  $\mathbf v^*_L = \tfrac12(\mathbf v_L + \mathbf v_R) + \tfrac z2(\mathbf v_L - \mathbf v_R)$ and
  $\mathbf v^*_R = \tfrac12(\mathbf v_L + \mathbf v_R) + \tfrac z2(\mathbf v_R - \mathbf v_L)$, density and pressure
  kept, the total energy recomputed; then RUTH's HLLC. All three components are corrected and $|\mathbf v|$ is the
  velocity magnitude, the original's choice as Kokkinakis & Drikakis (2025) describe it; Wilfong et al. write the
  normal component (`turbulence-modelling/software/cns3d` lists the variants).
* **Chen et al.'s anti-dissipation pressure correction.** With the normal velocities,
  $$p_d = \frac{\rho_L\rho_R(S_L - u_L)(S_R - u_R)(u_R - u_L)}{\rho_R(S_R - u_R) - \rho_L(S_L - u_L)},$$
  the star fluxes gain $(z - 1)\,p_d$ in the normal momentum and $(z - 1)\,p_d\,S_M$ in the energy; the outer fluxes
  are HLLC's.

::: warning Not tested on shocks
Neither correction is tested on shocks, in its sources or here: both switch themselves off only where $z = 1$, and a
shock in a low-Mach flow is outside what was checked. The wiki's low-Mach page records a long-run instability of
low-Mach fluxes in stratified flows (Edelmann et al. 2021), not tested here either.
:::

## Verification

`ruth_test_lowmach`: two states of unit density and sound speed at $u = M(1 \mp 0.01)$, a fixed relative velocity
jump; the normal-momentum dissipation $|F_m - (f_{mL} + f_{mR})/2|$ relative to $\rho a |\Delta u|$, at nine Mach
numbers from $10^{-1}$ to $10^{-3}$, fitted in log-log.

| Check | Result |
|---|---|
| plain HLLC: slope 0 (within 0.1) | 0.002 |
| Thornber: slope 1 (within 0.1) | 1.002 |
| Chen (APC): slope 1 (within 0.1) | 1.017 |
| dissipation at $M = 10^{-3}$, relative to $\rho a \lvert\Delta u\rvert$ | HLLC 0.50, both corrections 5.1e-4 |
| above Mach 1 (1.2–3, tangential velocity, three directions): equal to HLLC (gate 1e-12) | Thornber 3.9e-16, APC 0 |

The slope checks run in double precision only: at $M = 10^{-3}$ the corrected dissipation is about $5\times10^{-9}$ of a
flux of size 0.7, below single-precision roundoff.
