# GLM and EGLM, the positivity backbone

## Divergence cleaning at the face

Around any frame solver (LLF, HLL, HLLD), the linear $(B_n, \psi)$ subsystem is solved exactly at the face.

**Mixed GLM** (Dedner et al. 2002, eq. 42; `ruth_mhd_glm_*`, width 9, $\psi$ not part of the energy):

$$
\tilde B_n = \frac{B_{nL} + B_{nR}}{2} - \frac{\psi_R - \psi_L}{2 c_h}, \qquad
\tilde\psi = \frac{\psi_L + \psi_R}{2} - c_h \frac{B_{nR} - B_{nL}}{2}.
$$

Both states take $\tilde B_n$, keeping their pressure and recomputing their energy. The $B_n$ flux is $\tilde\psi$
and the $\psi$ flux is $c_h^2 \tilde B_n$.

**EGLM** (Derigs et al. 2018; `ruth_mhd_eglm_*`, width 9, $\psi^2/2$ in the energy) solves the subsystem in B units:

$$
\tilde B_n = \frac{B_{nL} + B_{nR}}{2} - \frac{\psi_R - \psi_L}{2}, \qquad
\tilde\psi = \frac{\psi_L + \psi_R}{2} - \frac{B_{nR} - B_{nL}}{2}.
$$

The frame solver sees the MHD states, with their energy minus $\psi^2/2$. The $B_n$ flux is $c_h\tilde\psi$ and the
$\psi$ flux is $c_h \tilde B_n$. The energy flux gains $c_h \tilde\psi \tilde B_n$ plus the advected cleaning energy
$F_\rho \tilde\psi^2/(2\rho_{up})$, where $\rho_{up}$ is the upwind density for the sign of $F_\rho$ (Larrouturou
1991). As a result, two equal states give the physical flux.

## The positivity backbone

`ruth_mhd_backbone_flux(gamma, d, qL, qR, f)` and `ruth_mhd_eglm_backbone_flux(ch, gamma, ...)` give the first-order
Lax–Friedrichs flux of the cell states, each with its own $B_n$:

$$
\mathbf F = \tfrac12\big(\mathbf f(\mathbf q_L) + \mathbf f(\mathbf q_R)\big) - \tfrac12 \sigma (\mathbf q_R - \mathbf q_L),
$$

where $\sigma$ is Wu's speed (2018, doi:10.1137/18M1168017; `ruth_mhd_speed_wu(d, qaL, qaR)`):

$$
\sigma = \max\big(s_L,\ s_R,\ |\tilde u_n| + \max(c_{fL}, c_{fR})\big) + \frac{|\mathbf B_L - \mathbf B_R|}{\sqrt{\rho_L} + \sqrt{\rho_R}},
\qquad s = |u_n| + c_f,
$$

with $\tilde u_n$ the $\sqrt\rho$-weighted normal velocity; with EGLM, $\sigma$ is at least $c_h$. Together with the
Godunov–Powell sources, it keeps the first-order update admissible (Wu & Shu 2018, doi:10.1137/18M1168042). This makes
it the low-order flux of a positivity limiter such as SETH's. The barotropic twins are `ruth_mhd_baro_backbone_flux`
and `ruth_mhd_iso_backbone_flux`.

## Verification

`ruth_test_adam_glm` runs $10^6$ random pairs in each of the three directions. It compares the eight routines (GLM and
EGLM LLF, HLL, HLLD, and the two backbones) against the frozen ones: **8 of 8 routines, 0 of 375,000,000 values
differ**. HLLD's fallback flags are equal on every pair, and the GLM and EGLM dispatchers equal the named solvers. On
$10^5$ equal pairs, every routine gives the physical flux to $7.8 \times 10^{-15}$ relative (the gate is $10^{-12}$).
