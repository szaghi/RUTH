# 3D fifth-order convergence with AMOS

`src/tests/harness/ruth_vv_amos3d.F90` extends the conservative finite-difference integration harness
([Euler 1D](./euler1d), [Euler 2D](./euler2d), [Barotropic Euler and MHD](./phase5-harness)) to three dimensions
(`step_3d` in `ruth_vv_harness.F90` and `ruth_vv_harness_sys.F90`) and verifies all four PDE systems in RUTH against
[AMOS](https://github.com/szaghi/AMOS) manufactured and analytical solutions.

Every operator in the 3D loop comes from its owning library, audited by `scripts/check_separation.py`:
- **Space (`SETH`, `GIDEON`):** characteristic variables projected with RUTH's eigenvectors at each face along
  `d = 1, 2, 3`, interpolated to fifth order by `seth_weno5_js_interp`, evaluated through RUTH's face solver, and
  corrected to fifth-order point-value flux derivatives with `gideon_fd_face_d2_c4` and `gideon_fd_face_d4_c2`.
- **Time (`SELAH`):** `stepper` (`SCHEME_SSP_33`, `FORM_SHU_OSHER_2R`) driving each stage at exact stage time
  `t_n + st%stage_time(k) * dt`.
- **Truth (`AMOS`):** inviscid 3D compressible Euler MMS (`amos_mms_ns_periodic`, `mu0_visc = 0`), inviscid 3D
  solenoidal 8-wave MHD MMS (`amos_mms_mhd`, `AMOS_MHD_MMS_SOLENOIDAL`, $\nabla\cdot\mathbf{B} = 0$), inviscid 3D
  non-solenoidal 9-wave Dedner GLM telegraph MMS (`AMOS_MHD_MMS_GLM_TELEGRAPH`, $\nabla\cdot\mathbf{B} \ne 0$,
  $\psi \ne 0$, `cp_glm = 0`), and a source-free 3D oblique circularly polarized vacuum Maxwell wave from
  `amos_pic_whistler_state` ($\omega_{pe} = 0$, rational unit wave normal $\mathbf{e}_3 = (1, 2, 2)/3$,
  $\mathbf{k} = 2\pi(1, 2, 2)$).

<img class="light-only" src="/verification/amos3d-light.png" alt="3-D fifth-order spatial convergence across Euler, 8-wave MHD, 9-wave GLM, and Maxwell solvers and SELAH stage-time temporal order"><img class="dark-only" src="/verification/amos3d-dark.png" alt="3-D fifth-order spatial convergence across Euler, 8-wave MHD, 9-wave GLM, and Maxwell solvers and SELAH stage-time temporal order">

## Spatial convergence across 18 solvers (`t = 0.006`, `1, 3, 10` steps)

Euler, 8-wave MHD, and 9-wave GLM run on $8^3, 16^3, 32^3$ periodic cells (`8, 16, 32` cells per wavelength). Because
the smallest rational 3D oblique Pythagorean wave vector $\mathbf{k} = 2\pi(1, 2, 2)$ carries two wavelengths along
$y$ and $z$, the Maxwell wave runs on $16^3, 32^3, 64^3$ cells so all four systems are measured at the same `8, 16, 32`
cells per shortest wavelength (on $8^3, 16^3, 32^3$, 4 to 16 cells per wavelength is pre-asymptotic for WENO5-JS at
order 4.33). Every solver passes its gate ($p_{\text{obs}} \ge 4.7$, every stage admissible, `0` WENO fallbacks):

| System and solver | $h/\lambda_{\min} = 1/8$ | $h/\lambda_{\min} = 1/16$ | $h/\lambda_{\min} = 1/32$ | Observed $L_2$ order |
|---|---|---|---|---|
| Euler `exact` | 2.13e-4 | 8.81e-6 | 2.48e-7 | **5.147** |
| Euler `llf` | 2.24e-4 | 1.03e-5 | 3.08e-7 | **5.067** |
| Euler `hll` | 2.19e-4 | 9.42e-6 | 2.73e-7 | **5.108** |
| Euler `hllc` / `hllem` / `two-shock` / `roe-hh` / `hllc-fast` | 2.13e-4 | 8.81e-6 | 2.48e-7 | **5.147** |
| Euler `hllc-thornber` | 2.05e-4 | 8.12e-6 | 2.23e-7 | **5.187** |
| Euler `hllc-apc` | 2.08e-4 | 8.43e-6 | 2.35e-7 | **5.163** |
| 8-wave MHD `llf` ($\nabla\cdot\mathbf{B} = 0$) | 1.46e-4 | 7.11e-6 | 2.15e-7 | **5.048** |
| 8-wave MHD `hll` ($\nabla\cdot\mathbf{B} = 0$) | 1.40e-4 | 6.40e-6 | 1.89e-7 | **5.082** |
| 8-wave MHD `hlld` ($\nabla\cdot\mathbf{B} = 0$) | 1.31e-4 | 5.45e-6 | 1.52e-7 | **5.165** |
| 9-wave GLM `glm-llf` ($\nabla\cdot\mathbf{B} \ne 0, \psi \ne 0$) | 1.59e-4 | 7.63e-6 | 2.29e-7 | **5.060** |
| 9-wave GLM `glm-hll` ($\nabla\cdot\mathbf{B} \ne 0, \psi \ne 0$) | 1.54e-4 | 7.07e-6 | 2.08e-7 | **5.088** |
| 9-wave GLM `glm-hlld` ($\nabla\cdot\mathbf{B} \ne 0, \psi \ne 0$) | 1.47e-4 | 6.32e-6 | 1.78e-7 | **5.150** |
| 3-D Maxwell `llf` (oblique circularly polarized EM) | 2.16e-4 | 9.96e-6 | 2.83e-7 | **5.138** |
| 3-D Maxwell `hll` (oblique circularly polarized EM) | 2.16e-4 | 9.96e-6 | 2.83e-7 | **5.138** |

The 9-wave GLM telegraph run (`AMOS_MHD_MMS_GLM_TELEGRAPH`, $c_h = 1.8$) closes the coverage gap left by 1D and 2D
benchmark problems: in 1D $B_x$ is uniform so the $(B_n, \psi)$ Riemann block has zero jump, and in 2D Orszag-Tang forms
shocks. Here both $\nabla\cdot\mathbf{B}$ and $\psi$ vary smoothly along all three coordinate axes, verifying
`ruth_mhd_glm_eigenvectors`, `ruth_mhd_glm_flux`, and `ruth_mhd_glm_{llf,hll,hlld}` to fifth order.

## Stage-time forcing with SELAH (`st%stage_time(k)`)

On a fixed $12^3$ 3D Euler HLLC grid evolved to $t = 0.12$ (`12, 24, 48` steps against a `192`-step semi-discrete
reference), evaluating `amos_mms_ns_periodic_source` at `t_n + st%stage_time(k) * dt` recovers third-order SSP-RK(3,3)
convergence, whereas freezing the source at `t_n` across stages drops temporal accuracy to first order:

| Source evaluation | $\Delta t = 0.010$ | $\Delta t = 0.005$ | $\Delta t = 0.0025$ | Observed temporal order |
|---|---|---|---|---|
| Stage time `t_n + st%stage_time(k) * dt` | 3.58e-6 | 4.48e-7 | 5.54e-8 | **3.017** (gate $\ge 2.85$) |
| Frozen step start `t_n` | 3.12e-3 | 1.55e-3 | 7.76e-4 | **1.001** (gate $< 1.30$) |

```bash
exe/ruth_vv_amos3d                 # 38 of 38 gates, ~35 s in tests-gnu
exe/ruth_vv_amos3d /tmp/vv && PYTHONNOUSERSITE=1 python3 docs/scripts/make_doc_figures.py --data /tmp/vv
```

gfortran 16.2, double precision (`R8P`), 2026-12-19.
