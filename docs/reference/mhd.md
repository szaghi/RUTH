# MHD system layer

`ruth_mhd` holds the ideal-MHD routines that every MHD solver of RUTH, and every characteristic projection a caller
makes, is built on (decision D1). It is FLUME's `adam_flume_mhd_library`, operation for operation (decision D2). The
port was made by a script that renames identifiers only, so in double precision the results are FLUME's **bit for
bit**. FLUME's face split, back-projection and WENO descaler are not ported: projecting a stencil is the caller's job.

## The state

Code units with a rationalised field, $\mathbf B = \mathbf B_{SI}/\sqrt{\mu_0}$, so the magnetic pressure is
$|\mathbf B|^2/2$:

$$
E = \frac{p}{\gamma - 1} + \frac{\rho |\mathbf u|^2}{2} + \frac{|\mathbf B|^2}{2}, \qquad
T = \frac{p}{\rho R}, \qquad
H = \frac{E + p + |\mathbf B|^2/2}{\rho}.
$$

| Layout | Width | Conservative variables |
|---|---|---|
| MHD without divergence control | `RUTH_NV_MHD` = 8 | $\rho,\ \rho\mathbf u,\ E,\ \mathbf B$ |
| mixed GLM cleaning | `RUTH_NV_MHD_GLM` = 9 | the above, then $\psi$ (not in the energy) |
| EGLM cleaning (Derigs et al. 2018) | `RUTH_NV_MHD_EGLM` = 9 | the above, with $\psi^2/2$ in $E$ |

The auxiliary state `qa(RUTH_NA_MHD = 11)` is Euler's eight entries followed by the field, `RUTH_IA_BX:RUTH_IA_BZ`.

## Routines

| Routine | Computes |
|---|---|
| `ruth_mhd_conservative_to_auxiliary(gamma, R, q, qa)`, `ruth_mhd_eglm_conservative_to_auxiliary` | `qa` (EGLM: with $\psi^2/2$ removed from the energy) |
| `ruth_mhd_primitive_to_conservative(gamma, r, u, v, w, p, bx, by, bz, q)` | `q(1:8)` |
| `ruth_mhd_flux(d, q, qa, f)`, `ruth_mhd_glm_flux(ch, ...)`, `ruth_mhd_eglm_flux(ch, ...)` | the physical flux in direction `d` |
| `ruth_mhd_fast_speed(d, qa)` | $c_f$ |
| `ruth_mhd_eigenvalues(d, qa, lambda)`, `ruth_mhd_glm_eigenvalues(ch, ...)` | $u_n \mp c_f,\ u_n \mp c_a,\ u_n \mp c_s,\ u_n$, and $0$ for $B_n$ (GLM: $\mp c_h$) |
| `ruth_mhd_eigenvectors(gamma, d, qa, el, er)`, `_glm_`, `_eglm_` | left (rows) and right (columns) eigenvectors |
| `ruth_mhd_face_average(gamma, qaL, qaR, avg)` | the arithmetic face average, where the eigenvectors are evaluated |
| `ruth_mhd_frame_indexes(d, pv)` | the state in the frame order of `d` |
| `ruth_mhd_sum3(a, b, c)` | a three-term sum that is independent of the order of its terms |

## Eigenvectors: the normalisation

The eigenvectors are the 7×7 core of Stone et al. (2008, ApJS 178, appendix B), in the **Roe–Balsara** normalisation.
The Ryu–Jones vectors differ from them by a factor $c/c_f$. They are evaluated at the arithmetic face average. That is
a physical state, so the Roe-matrix factors are $X = 0$ and $Y = 1$. The $B_n$ row is decoupled at speed 0; with GLM,
the pair $(B_n, \psi)$ forms a 2×2 block with speeds $\mp c_h$. The factors $\alpha_f$ and $\alpha_s$ come from a
cancellation-free pair. They take their degenerate values in two places: where the transverse field vanishes,
$|\mathbf B_t| \le$ `RUTH_MHD_EPS_BT` $\max(|\mathbf B|, \sqrt\rho\, a)$, and at the triple umbilic,
$c_f^2 - c_s^2 \le$ `RUTH_MHD_EPS_FS` $c_f^2$. Both thresholds are FLUME's `1e-12` in double precision and `5e-4` in
single precision (the same multiple of $\epsilon$).

## The frame and rotations

Every routine works in the frame of direction $d$: the normal $n = d$ and the tangents taken cyclically. Every
three-term sum goes through `ruth_mhd_sum3`, which sorts its terms with branchless `min`/`max`, so its result is a
function of the set of terms. A problem rotated from x to y or z therefore runs the same arithmetic in the same order,
and the rotated results are bitwise equal (FLUME's MV-4). The sum is (smallest + largest) + median, as FLUME's since
ADAM 26f5b089 (#166): negation swaps the smallest and the largest and keeps the median, so the sum is also odd bit for
bit, `ruth_mhd_sum3(-a, -b, -c) = -ruth_mhd_sum3(a, b, c)`, and `u.B` of a face and of its mirror image rounds alike.
The increasing order, (smallest + median) + largest, was not odd. For the same reason the density entries of the four
fast and slow left eigenvectors group the part a wave shares with its mirror apart from the part that changes sign
(`mhd_eigenvectors_core`, ADAM 48fd40de).

## Verification

`ruth_test_mhd_system` runs $10^6$ random pairs in each of the three directions, with one pair in eight without a
transverse field and one in sixteen at the triple umbilic. It compares every routine against the frozen library:
**0 of 1,949,000,000 values differ**. It also checks MV-4 on the left state rotated to y and z: the auxiliary state,
flux, fast speed, eigenvalues and eigenvectors in frame order differ in **0 of 300,000,000 values** (gfortran 16.2,
R8P).

`ruth_test_mhd_properties` checks that the layer is an eigensystem of the flux it computes, with FLUME's states and
tolerances (FLUME's MV-0, moved here by szaghi/adam#176): `L R = I` with and without GLM (1e-11), the 7x7 core against
a central-difference Jacobian of the flux with $B_n$ and $\psi$ held fixed (1e-6 of the largest eigenvalue), the GLM
$(B_n, \psi)$ block, the round trip of the conversions, the face average of a state with itself, the GLM flux and
eigenvectors under a cyclic rotation, the degenerate states ($\mathbf B = 0$, the field along a normal, the triple
umbilic, the transverse field one ulp either side of `RUTH_MHD_EPS_BT`), the EGLM conversion, eigenvectors and flux,
and the relative accuracy of $\alpha_f$, $\alpha_s$ at high and low $\beta$ near the normal against a quadruple-precision
reference (1e-11; skipped by a compiler without quadruple precision, nvfortran). `ruth_test_mhd_mirror` checks the
solvers' mirror symmetry bit for bit, the property the sum and the grouped density entries above exist for: four
mirrors, MHD, GLM, EGLM and isothermal LLF, HLL and HLLD, 2-D and 3-D states. Bit for bit where FMA contraction is off
(gfortran; nvfortran's OpenACC modes with `--varset nofma`, the only modes it acts on), as `ruth_test_euler_fluxes`'s mirror check: with contraction on (nvfortran's
default, and its CPU modes always) a fused `a*b - c*d` rounds a face and its mirror image differently, and the test requires `TOL_MIRROR_HLLC`
(1e-12 relative to the pair's largest flux component; measured with nvfortran 26.9: LLF 0, HLL at most 3.4e-15, HLLD
at most 2.3e-13, the isothermal HLLD the largest; `tests-nvf-oac-lto --varset "cc89 nofma"`: 0 differences).
