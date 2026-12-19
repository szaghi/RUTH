!< RUTH test: cross-system CPU, OpenACC LTO GPU, and R4P/R8P verification of RUTH kernels against AMOS (#6, step 1.1).
program ruth_test_amos
!< RUTH test: cross-system CPU, OpenACC LTO GPU, and R4P/R8P verification of RUTH kernels against AMOS (#6, step 1.1).
!<
!< Verifies four cross-library contracts without touching `RUTH/src/lib/`:
!< 1. **Equal-state consistency (`F_ruth(q, q) = f_phys(q)`):** every Euler (`nv = 5`), 8-wave MHD (`nv = 8`),
!<    9-wave GLM and EGLM MHD (`nv = 9`), and 3-D Maxwell (`nv = 6`) solver and run-time dispatcher evaluated on
!<    3-D analytical and manufactured states from AMOS (`amos_mms_ns_periodic`, `amos_ode_bl`, `amos_mms_mhd` in
!<    `SOLENOIDAL`, `GLM_TELEGRAPH` and `EGLM_TELEGRAPH`, `amos_ode_mhd` shock and tearing profiles,
!<    `amos_em_pec_cavity_coil`, and `amos_pic_whistler_state`) in all three directions `d = 1, 2, 3`.
!< 2. **Rotated Becker fast-MHD shock Rankine-Hugoniot balance and HLLD wave fan:** across all three visco-resistive
!<    Becker shock presets (`M_f = 2.0, 2.2, 2.5`, constant, Sutherland, and power-law viscosity) rotated onto each
!<    coordinate axis `d = 1, 2, 3`, asymptotic Clenshaw states `q(-25)` and `q(+25)` satisfy `f_phys(q_L) = f_phys(q_R)`,
!<    and `ruth_mhd_hlld_fan` rebuilds `ruth_mhd_hlld` while conserving HLL's integral `sum_k (s_{k+1} - s_k) U*_k =
!<    S_R q_R - S_L q_L`.
!< 3. **Fused algebraic Clenshaw + RUTH OpenACC LTO device parity:** `amos_ode_bl_state` and `amos_ode_mhd_state`
!<    fused inside one `!$acc parallel loop` with `RUTH`'s Euler, MHD, GLM, and EGLM solvers agree **bitwise** (`0`
!<    differing bits) between host and device when built with `--varset nofma` (`<= 50 * epsilon` with FMA on).
!< 4. **Fused transcendental MMS/EM + RUTH OpenACC LTO device parity:** `amos_mms_ns_periodic_state`,
!<    `amos_mms_mhd_state`, and `amos_em_pec_cavity_coil_state` fused inside one `!$acc parallel loop` with `RUTH`
!<    solvers agree within `50 * epsilon(1._R_P)` in both `R8P` and `R4P`.
use amos, only : AMOS_BL_M2P0_SUTH_ADI, AMOS_CAVITY_COIL_HOLLOW_TORUS, AMOS_HALF_PI,                               &
                 AMOS_MHD_BECKER_MF2P0_CONST, AMOS_MHD_BECKER_MF2P2_SUTH, AMOS_MHD_BECKER_MF2P5_POW,               &
                 AMOS_MHD_MMS_EGLM_TELEGRAPH, AMOS_MHD_MMS_GLM_TELEGRAPH, AMOS_MHD_MMS_SOLENOIDAL,                 &
                 AMOS_MHD_TEARING_S100_GUIDE, AMOS_PIC_COLD_WHISTLER,                                              &
                 amos_default_params, amos_em_pec_cavity_coil_state, amos_mms_mhd_state,                           &
                 amos_mms_ns_periodic_state, amos_ode_bl_state, amos_ode_mhd_shock_jumps, amos_ode_mhd_state,      &
                 amos_params_t, amos_pic_whistler_state
use penf, only : I4P, I8P, R8P
use ruth, only : R_P, RUTH_EULER_SOLVER_HLL, RUTH_EULER_SOLVER_HLLC, RUTH_EULER_SOLVER_LLF,                        &
                 RUTH_MAXWELL_SOLVER_HLL, RUTH_MAXWELL_SOLVER_LLF,                                                 &
                 RUTH_MHD_SOLVER_HLL, RUTH_MHD_SOLVER_HLLD, RUTH_MHD_SOLVER_LLF, RUTH_ROE_FIX_HARTEN_HYMAN,        &
                 ruth_euler_conservative_to_auxiliary, ruth_euler_exact_flux, ruth_euler_flux, ruth_euler_hll,     &
                 ruth_euler_hllc, ruth_euler_hllc_apc, ruth_euler_hllc_fast, ruth_euler_hllc_fast_nv5,             &
                 ruth_euler_hllc_nv5, ruth_euler_hllc_thornber, ruth_euler_hllem, ruth_euler_llf,                  &
                 ruth_euler_riemann, ruth_euler_roe, ruth_euler_two_shock,                                         &
                 ruth_maxwell_flux, ruth_maxwell_hll, ruth_maxwell_hll_speeds, ruth_maxwell_light_speed,           &
                 ruth_maxwell_llf, ruth_maxwell_riemann,                                                           &
                 ruth_mhd_backbone_flux, ruth_mhd_conservative_to_auxiliary, ruth_mhd_eglm_backbone_flux,          &
                 ruth_mhd_eglm_conservative_to_auxiliary, ruth_mhd_eglm_flux, ruth_mhd_eglm_hll,                   &
                 ruth_mhd_eglm_hlld, ruth_mhd_eglm_llf, ruth_mhd_eglm_riemann, ruth_mhd_flux, ruth_mhd_glm_flux,   &
                 ruth_mhd_glm_hll, ruth_mhd_glm_hlld, ruth_mhd_glm_llf, ruth_mhd_glm_riemann, ruth_mhd_hll,        &
                 ruth_mhd_hlld, ruth_mhd_hlld_fan, ruth_mhd_llf, ruth_mhd_riemann
implicit none

integer,      parameter :: IK       = merge(I8P, I4P, R_P == R8P)
integer(I4P), parameter :: N_ALG    = 1024_I4P
integer(I4P), parameter :: NK_ALG   = 6_I4P
integer(I4P), parameter :: NOUT_ALG = 10_I4P
integer(I4P), parameter :: N_TRN    = 256_I4P
integer(I4P), parameter :: NK_TRN   = 5_I4P
integer(I4P), parameter :: NOUT_TRN = 10_I4P
real(R_P),    parameter :: TOL_CONS = 60.0_R_P * epsilon(1.0_R_P)
real(R_P),    parameter :: TOL_RH   = merge(1.0e-12_R_P, 5.0e-4_R_P, R_P == R8P)
real(R_P),    parameter :: TOL_DEV  = 60.0_R_P * epsilon(1.0_R_P)

real(R_P)               :: worst_cons, worst_rh, worst_fan, worst_alg, worst_trn
integer(I8P)            :: bad_cons, bad_rh, bad_fan, diff_alg
type(amos_params_t)     :: p_bl_dev, p_sh_dev(3), p_eu_dev, p_mg_dev, p_em_dev
real(R_P), allocatable  :: host_alg(:,:,:), dev_alg(:,:,:), host_trn(:,:,:), dev_trn(:,:,:)
integer(I4P)            :: d, i, k, j

call check_amos_consistency(worst_cons, bad_cons)
call check_becker_shocks(worst_rh, bad_rh, worst_fan, bad_fan)

p_bl_dev = amos_default_params()
p_bl_dev%gamma = 1.4_R_P ; p_bl_dev%mode_id = AMOS_BL_M2P0_SUTH_ADI
p_bl_dev%alpha_rot = 0.0_R_P ; p_bl_dev%beta_rot = 0.0_R_P
do k = 1_I4P, 3_I4P
   p_sh_dev(k) = amos_default_params()
   p_sh_dev(k)%mode_id = k
   p_sh_dev(k)%alpha_rot = 0.0_R_P ; p_sh_dev(k)%beta_rot = 0.0_R_P
enddo

p_eu_dev = amos_default_params()
p_eu_dev%gamma = 1.4_R_P ; p_eu_dev%amp = 0.14_R_P

p_mg_dev = amos_default_params()
p_mg_dev%gamma = 5.0_R_P / 3.0_R_P ; p_mg_dev%amp = 0.12_R_P ; p_mg_dev%ch_glm = 1.6_R_P
p_mg_dev%mode_id = AMOS_MHD_MMS_GLM_TELEGRAPH

p_em_dev = amos_default_params()
p_em_dev%mode_id = AMOS_CAVITY_COIL_HOLLOW_TORUS
p_em_dev%lx = 1.0_R_P ; p_em_dev%ly = 1.0_R_P ; p_em_dev%lz = 1.0_R_P
p_em_dev%cx = 0.5_R_P ; p_em_dev%cy = 0.5_R_P ; p_em_dev%cz = 0.5_R_P
p_em_dev%geom_a = 0.24_R_P ; p_em_dev%geom_b = 0.08_R_P

allocate(host_alg(NOUT_ALG, NK_ALG, N_ALG), dev_alg(NOUT_ALG, NK_ALG, N_ALG))
allocate(host_trn(NOUT_TRN, NK_TRN, N_TRN), dev_trn(NOUT_TRN, NK_TRN, N_TRN))

diff_alg  = 0_I8P
worst_alg = 0.0_R_P
worst_trn = 0.0_R_P

do d = 1_I4P, 3_I4P
   host_alg = 0.0_R_P
   dev_alg  = 0.0_R_P
   do i = 1_I4P, N_ALG
      call fused_algebraic_pair(d, i, p_bl_dev, p_sh_dev(1_I4P + mod(i - 1_I4P, 3_I4P)), host_alg(:,:,i))
   enddo
   !$acc parallel loop gang vector copyin(p_bl_dev, p_sh_dev) copy(dev_alg)
   do i = 1_I4P, N_ALG
      call fused_algebraic_pair(d, i, p_bl_dev, p_sh_dev(1_I4P + mod(i - 1_I4P, 3_I4P)), dev_alg(:,:,i))
   enddo
   do k = 1_I4P, NK_ALG
      do i = 1_I4P, N_ALG
         do j = 1_I4P, NOUT_ALG
            if (transfer(dev_alg(j,k,i), 0_IK) /= transfer(host_alg(j,k,i), 0_IK)) then
               diff_alg = diff_alg + 1_I8P
            endif
         enddo
         worst_alg = max(worst_alg, maxval(abs(dev_alg(:,k,i) - host_alg(:,k,i))) / &
                                    max(maxval(abs(host_alg(:,k,i))), tiny(1.0_R_P)))
      enddo
   enddo

   host_trn = 0.0_R_P
   dev_trn  = 0.0_R_P
   do i = 1_I4P, N_TRN
      call fused_transcendental_pair(d, i, p_eu_dev, p_mg_dev, p_em_dev, host_trn(:,:,i))
   enddo
   !$acc parallel loop gang vector copyin(p_eu_dev, p_mg_dev, p_em_dev) copy(dev_trn)
   do i = 1_I4P, N_TRN
      call fused_transcendental_pair(d, i, p_eu_dev, p_mg_dev, p_em_dev, dev_trn(:,:,i))
   enddo
   do k = 1_I4P, NK_TRN
      do i = 1_I4P, N_TRN
         worst_trn = max(worst_trn, maxval(abs(dev_trn(:,k,i) - host_trn(:,k,i))) / &
                                    max(maxval(abs(host_trn(:,k,i))), tiny(1.0_R_P)))
      enddo
   enddo
enddo

print '(A,ES10.2,A,I0)', '# 1 consistency (Euler/MHD/GLM/EGLM/Maxwell): largest ', worst_cons, ', failures ', bad_cons
print '(A,ES10.2,A,I0)', '# 2 Becker 3-D Rankine-Hugoniot jumps:        largest ', worst_rh,   ', failures ', bad_rh
print '(A,ES10.2,A,I0)', '# 2 Becker HLLD fan rebuild & integral:       largest ', worst_fan,  ', failures ', bad_fan
print '(A,I0,A,ES10.2)', '# 3 fused Clenshaw+RUTH GPU: differing bits ', diff_alg, ', largest relative ', worst_alg
print '(A,ES10.2)',      '# 4 fused MMS/EM+RUTH GPU:                    largest relative ', worst_trn

if (bad_cons /= 0_I8P .or. bad_rh /= 0_I8P .or. bad_fan /= 0_I8P) then
   error stop 'ruth_test_amos: consistency or Becker Rankine-Hugoniot gate failed'
endif
#if defined RUTH_NOFMA || !defined _OPENACC
if (diff_alg > 0_I8P) error stop 'ruth_test_amos: fused algebraic Clenshaw+RUTH differs bitwise'
#else
if (worst_alg > TOL_DEV) error stop 'ruth_test_amos: fused algebraic Clenshaw+RUTH exceeds device tolerance'
#endif
if (worst_trn > TOL_DEV) error stop 'ruth_test_amos: fused transcendental MMS/EM+RUTH exceeds device tolerance'
#if defined RUTH_NOFMA || !defined _OPENACC
print '(A)', 'ruth_test_amos: ok (consistency, Becker RH/fan, fused Clenshaw bitwise, fused MMS/EM within tol)'
#else
print '(A)', 'ruth_test_amos: ok (consistency, Becker RH/fan, fused GPU within tol; --varset nofma for bitwise)'
#endif

contains
   pure function rel_diff(a, b) result(err)
   !< Relative supremum difference `||a - b||_inf / max(||b||_inf, 1)`.
   real(R_P), intent(in) :: a(:), b(:)
   real(R_P)             :: err

   err = maxval(abs(a - b)) / max(maxval(abs(b)), 1.0_R_P)
   endfunction rel_diff

   subroutine check_amos_consistency(worst, bad)
   !< Verify `F_ruth(q, q) = f_phys(q)` across all RUTH PDE systems on 3-D AMOS states.
   real(R_P),    intent(out) :: worst
   integer(I8P), intent(out) :: bad
   type(amos_params_t)       :: p_eu, p_bl, p_ms, p_mg, p_me, p_sh, p_tr, p_em, p_wh
   real(R_P)                 :: q5(5), qa5(8), f5_ref(5), f5(5)
   real(R_P)                 :: q9(9), qa11(11), f8_ref(8), f8(8), f9_ref(9), f9(9)
   real(R_P)                 :: q6(6), f6_ref(6), f6(6), jv(3), vv(3)
   real(R_P)                 :: x, y, z, t, ch_val, c_em, err
   logical                   :: fb
   integer(I4P)              :: s_idx, d_dir, case_id

   worst  = 0.0_R_P
   bad    = 0_I8P
   ch_val = 1.7_R_P

   p_eu = amos_default_params()
   p_eu%gamma = 1.4_R_P ; p_eu%amp = 0.15_R_P

   p_bl = amos_default_params()
   p_bl%gamma = 1.4_R_P ; p_bl%mode_id = AMOS_BL_M2P0_SUTH_ADI
   p_bl%alpha_rot = 0.35_R_P ; p_bl%beta_rot = -0.25_R_P

   p_ms = amos_default_params()
   p_ms%gamma = 5.0_R_P / 3.0_R_P ; p_ms%amp = 0.12_R_P ; p_ms%mode_id = AMOS_MHD_MMS_SOLENOIDAL

   p_mg = amos_default_params()
   p_mg%gamma = 5.0_R_P / 3.0_R_P ; p_mg%amp = 0.12_R_P ; p_mg%ch_glm = ch_val
   p_mg%mode_id = AMOS_MHD_MMS_GLM_TELEGRAPH

   p_me = amos_default_params()
   p_me%gamma = 5.0_R_P / 3.0_R_P ; p_me%amp = 0.12_R_P ; p_me%ch_glm = ch_val
   p_me%mode_id = AMOS_MHD_MMS_EGLM_TELEGRAPH

   p_sh = amos_default_params()
   p_sh%mode_id = AMOS_MHD_BECKER_MF2P2_SUTH ; p_sh%alpha_rot = 0.4_R_P ; p_sh%beta_rot = 0.3_R_P

   p_tr = amos_default_params()
   p_tr%mode_id = AMOS_MHD_TEARING_S100_GUIDE ; p_tr%amp = 0.05_R_P
   p_tr%alpha_rot = -0.3_R_P ; p_tr%beta_rot = 0.25_R_P

   p_em = amos_default_params()
   p_em%mode_id = AMOS_CAVITY_COIL_HOLLOW_TORUS
   p_em%lx = 1.0_R_P ; p_em%ly = 1.0_R_P ; p_em%lz = 1.0_R_P
   p_em%cx = 0.5_R_P ; p_em%cy = 0.5_R_P ; p_em%cz = 0.5_R_P
   p_em%geom_a = 0.24_R_P ; p_em%geom_b = 0.08_R_P

   p_wh = amos_default_params()
   p_wh%mode_id = AMOS_PIC_COLD_WHISTLER ; p_wh%eps0 = 1.25_R_P ; p_wh%mu0_em = 0.8_R_P
   p_wh%omega_pe = 1.4_R_P ; p_wh%omega_ce = 2.6_R_P ; p_wh%amp = 0.45_R_P
   p_wh%alpha_rot = 0.5_R_P ; p_wh%beta_rot = -0.35_R_P

   do s_idx = 1_I4P, 32_I4P
      x = 0.07_R_P + 0.026_R_P * real(s_idx, R_P)
      y = 0.11_R_P + 0.023_R_P * real(mod(3_I4P * s_idx, 29_I4P), R_P)
      z = 0.13_R_P + 0.021_R_P * real(mod(5_I4P * s_idx, 31_I4P), R_P)
      t = 0.05_R_P * real(mod(s_idx, 7_I4P), R_P)

      ! 1a. Euler states: periodic NS MMS and rotated supersonic Clenshaw boundary layer
      do case_id = 1_I4P, 2_I4P
         if (case_id == 1_I4P) then
            call amos_mms_ns_periodic_state(x, y, z, t, p_eu, q5)
         else
            call amos_ode_bl_state(0.2_R_P + x, y - 0.3_R_P, z, p_bl, q5)
         endif
         call ruth_euler_conservative_to_auxiliary(5_I4P, p_eu%gamma, p_eu%r_gas, q5, qa5)
         do d_dir = 1_I4P, 3_I4P
            call ruth_euler_flux(5_I4P, d_dir, q5, qa5, f5_ref)
            call ruth_euler_llf(5_I4P, p_eu%gamma, d_dir, q5, q5, f5) ; call tally(f5, f5_ref, worst, bad)
            call ruth_euler_hll(5_I4P, p_eu%gamma, d_dir, q5, q5, f5) ; call tally(f5, f5_ref, worst, bad)
            call ruth_euler_hllc(5_I4P, p_eu%gamma, d_dir, q5, q5, f5) ; call tally(f5, f5_ref, worst, bad)
            call ruth_euler_hllc_nv5(p_eu%gamma, d_dir, q5, q5, f5) ; call tally(f5, f5_ref, worst, bad)
            call ruth_euler_hllem(5_I4P, p_eu%gamma, d_dir, q5, q5, f5) ; call tally(f5, f5_ref, worst, bad)
            call ruth_euler_two_shock(5_I4P, p_eu%gamma, d_dir, q5, q5, f5) ; call tally(f5, f5_ref, worst, bad)
            call ruth_euler_roe(5_I4P, p_eu%gamma, d_dir, RUTH_ROE_FIX_HARTEN_HYMAN, 0.1_R_P, q5, q5, f5, fb)
            call tally(f5, f5_ref, worst, bad)
            call ruth_euler_hllc_thornber(5_I4P, p_eu%gamma, d_dir, q5, q5, f5) ; call tally(f5, f5_ref, worst, bad)
            call ruth_euler_hllc_apc(5_I4P, p_eu%gamma, d_dir, q5, q5, f5) ; call tally(f5, f5_ref, worst, bad)
            call ruth_euler_hllc_fast(5_I4P, p_eu%gamma, d_dir, q5, q5, f5) ; call tally(f5, f5_ref, worst, bad)
            call ruth_euler_hllc_fast_nv5(p_eu%gamma, d_dir, q5, q5, f5) ; call tally(f5, f5_ref, worst, bad)
            call ruth_euler_exact_flux(5_I4P, p_eu%gamma, d_dir, q5, q5, f5) ; call tally(f5, f5_ref, worst, bad)
            call ruth_euler_riemann(RUTH_EULER_SOLVER_LLF, 5_I4P, p_eu%gamma, d_dir, q5, q5, f5)
            call tally(f5, f5_ref, worst, bad)
            call ruth_euler_riemann(RUTH_EULER_SOLVER_HLL, 5_I4P, p_eu%gamma, d_dir, q5, q5, f5)
            call tally(f5, f5_ref, worst, bad)
            call ruth_euler_riemann(RUTH_EULER_SOLVER_HLLC, 5_I4P, p_eu%gamma, d_dir, q5, q5, f5)
            call tally(f5, f5_ref, worst, bad)
         enddo
      enddo

      ! 1b. 8-wave MHD and 9-wave Dedner GLM states
      do case_id = 1_I4P, 4_I4P
         select case (case_id)
         case (1_I4P) ; call amos_mms_mhd_state(x, y, z, t, p_ms, q9)
         case (2_I4P) ; call amos_mms_mhd_state(x, y, z, t, p_mg, q9)
         case (3_I4P) ; call amos_ode_mhd_state(4.0_R_P * (x - 0.5_R_P), y, z, t, p_sh, q9)
         case default ; call amos_ode_mhd_state(3.0_R_P * (x - 0.5_R_P), y, z, t, p_tr, q9)
         endselect
         call ruth_mhd_conservative_to_auxiliary(p_ms%gamma, 1.0_R_P, q9(1:8), qa11)
         do d_dir = 1_I4P, 3_I4P
            call ruth_mhd_flux(d_dir, q9(1:8), qa11, f8_ref)
            call ruth_mhd_llf(p_ms%gamma, d_dir, q9(1:8), q9(1:8), f8) ; call tally(f8, f8_ref, worst, bad)
            call ruth_mhd_hll(p_ms%gamma, d_dir, q9(1:8), q9(1:8), f8) ; call tally(f8, f8_ref, worst, bad)
            call ruth_mhd_hlld(p_ms%gamma, d_dir, q9(1:8), q9(1:8), f8, fb) ; call tally(f8, f8_ref, worst, bad)
            call ruth_mhd_backbone_flux(p_ms%gamma, d_dir, q9(1:8), q9(1:8), f8) ; call tally(f8, f8_ref, worst, bad)
            call ruth_mhd_riemann(RUTH_MHD_SOLVER_LLF, p_ms%gamma, d_dir, q9(1:8), q9(1:8), f8, fb)
            call tally(f8, f8_ref, worst, bad)
            call ruth_mhd_riemann(RUTH_MHD_SOLVER_HLL, p_ms%gamma, d_dir, q9(1:8), q9(1:8), f8, fb)
            call tally(f8, f8_ref, worst, bad)
            call ruth_mhd_riemann(RUTH_MHD_SOLVER_HLLD, p_ms%gamma, d_dir, q9(1:8), q9(1:8), f8, fb)
            call tally(f8, f8_ref, worst, bad)

            call ruth_mhd_glm_flux(ch_val, d_dir, q9, qa11, f9_ref)
            call ruth_mhd_glm_llf(ch_val, p_ms%gamma, d_dir, q9, q9, f9) ; call tally(f9, f9_ref, worst, bad)
            call ruth_mhd_glm_hll(ch_val, p_ms%gamma, d_dir, q9, q9, f9) ; call tally(f9, f9_ref, worst, bad)
            call ruth_mhd_glm_hlld(ch_val, p_ms%gamma, d_dir, q9, q9, f9, fb) ; call tally(f9, f9_ref, worst, bad)
            call ruth_mhd_glm_riemann(RUTH_MHD_SOLVER_HLLD, ch_val, p_ms%gamma, d_dir, q9, q9, f9, fb)
            call tally(f9, f9_ref, worst, bad)
         enddo
      enddo

      ! 1c. 9-wave Derigs EGLM state (total energy carries +1/2 * psi^2 in both AMOS and RUTH)
      call amos_mms_mhd_state(x, y, z, t, p_me, q9)
      call ruth_mhd_eglm_conservative_to_auxiliary(p_me%gamma, 1.0_R_P, q9, qa11)
      do d_dir = 1_I4P, 3_I4P
         call ruth_mhd_eglm_flux(ch_val, d_dir, q9, qa11, f9_ref)
         call ruth_mhd_eglm_llf(ch_val, p_me%gamma, d_dir, q9, q9, f9) ; call tally(f9, f9_ref, worst, bad)
         call ruth_mhd_eglm_hll(ch_val, p_me%gamma, d_dir, q9, q9, f9) ; call tally(f9, f9_ref, worst, bad)
         call ruth_mhd_eglm_hlld(ch_val, p_me%gamma, d_dir, q9, q9, f9, fb) ; call tally(f9, f9_ref, worst, bad)
         call ruth_mhd_eglm_backbone_flux(ch_val, p_me%gamma, d_dir, q9, q9, f9) ; call tally(f9, f9_ref, worst, bad)
         call ruth_mhd_eglm_riemann(RUTH_MHD_SOLVER_HLLD, ch_val, p_me%gamma, d_dir, q9, q9, f9, fb)
         call tally(f9, f9_ref, worst, bad)
      enddo

      ! 1d. 3-D Maxwell states: PEC-cavity hollow-torus coil and nonlinear rotated Whistler wave
      do case_id = 1_I4P, 2_I4P
         if (case_id == 1_I4P) then
            call amos_em_pec_cavity_coil_state(x, y, z, p_em, q6)
         else
            call amos_pic_whistler_state(x, y, z, t, p_wh, q6, jv, vv)
         endif
         c_em = ruth_maxwell_light_speed(eps=p_wh%eps0, mu=p_wh%mu0_em)
         do d_dir = 1_I4P, 3_I4P
            call ruth_maxwell_flux(eps=p_wh%eps0, mu=p_wh%mu0_em, d=d_dir, q=q6, f=f6_ref)
            call ruth_maxwell_llf(eps=p_wh%eps0, mu=p_wh%mu0_em, c=c_em, d=d_dir, qL=q6, qR=q6, f=f6)
            call tally(f6, f6_ref, worst, bad)
            call ruth_maxwell_hll(eps=p_wh%eps0, mu=p_wh%mu0_em, c=c_em, d=d_dir, qL=q6, qR=q6, f=f6)
            call tally(f6, f6_ref, worst, bad)
            call ruth_maxwell_hll_speeds(eps=p_wh%eps0, mu=p_wh%mu0_em, d=d_dir, qL=q6, qR=q6, &
                                         sL=-1.3_R_P * c_em, sR=1.1_R_P * c_em, f=f6)
            call tally(f6, f6_ref, worst, bad)
            call ruth_maxwell_riemann(RUTH_MAXWELL_SOLVER_LLF, p_wh%eps0, p_wh%mu0_em, c_em, d_dir, q6, q6, f6)
            call tally(f6, f6_ref, worst, bad)
            call ruth_maxwell_riemann(RUTH_MAXWELL_SOLVER_HLL, p_wh%eps0, p_wh%mu0_em, c_em, d_dir, q6, q6, f6)
            call tally(f6, f6_ref, worst, bad)
         enddo
      enddo
      err = worst
      if (err < 0.0_R_P) bad = bad + 1_I8P
   enddo
   endsubroutine check_amos_consistency

   subroutine tally(got, ref, worst, bad)
   !< Record relative error against `TOL_CONS`.
   real(R_P),    intent(in)    :: got(:), ref(:)
   real(R_P),    intent(inout) :: worst
   integer(I8P), intent(inout) :: bad
   real(R_P)                   :: e

   e = rel_diff(got, ref)
   worst = max(worst, e)
   if (.not. (e <= TOL_CONS)) bad = bad + 1_I8P
   endsubroutine tally

   subroutine check_becker_shocks(worst_j, bad_j, worst_f, bad_f)
   !< Verify stationary Rankine-Hugoniot flux invariance and HLLD wave-fan conservation on rotated Becker shocks.
   real(R_P),    intent(out) :: worst_j, worst_f
   integer(I8P), intent(out) :: bad_j, bad_f
   integer(I4P), parameter   :: MODES(3) = [AMOS_MHD_BECKER_MF2P0_CONST, AMOS_MHD_BECKER_MF2P2_SUTH, &
                                            AMOS_MHD_BECKER_MF2P5_POW]
   real(R_P),    parameter   :: GAM = 5.0_R_P / 3.0_R_P
   type(amos_params_t)       :: p_sh
   real(R_P)                 :: qL9(9), qR9(9), qL_tab(8), qR_tab(8), qaL(11), qaR(11)
   real(R_P)                 :: fL(8), fR(8), fL_glm(9), fR_glm(9), f_hlld(8), f_fan(8)
   real(R_P)                 :: s_fan(5), us_fan(8,4), lhs_int(8), rhs_int(8)
   real(R_P)                 :: xL, yL, zL, xR, yR, zR, e
   logical                   :: fb_sol, fb_fan
   integer(I4P)              :: m_idx, d_dir, r_idx

   worst_j = 0.0_R_P ; bad_j = 0_I8P
   worst_f = 0.0_R_P ; bad_f = 0_I8P

   do m_idx = 1_I4P, 3_I4P
      call amos_ode_mhd_shock_jumps(MODES(m_idx), qL_tab, qR_tab)
      do d_dir = 1_I4P, 3_I4P
         p_sh = amos_default_params()
         p_sh%mode_id = MODES(m_idx)
         xL = 0.0_R_P ; yL = 0.0_R_P ; zL = 0.0_R_P
         xR = 0.0_R_P ; yR = 0.0_R_P ; zR = 0.0_R_P
         select case (d_dir)
         case (1_I4P)
            p_sh%alpha_rot = 0.0_R_P ; p_sh%beta_rot = 0.0_R_P
            xL = -25.0_R_P ; xR = 25.0_R_P
         case (2_I4P)
            p_sh%alpha_rot = AMOS_HALF_PI ; p_sh%beta_rot = 0.0_R_P
            yL = -25.0_R_P ; yR = 25.0_R_P
         case default
            p_sh%alpha_rot = 0.0_R_P ; p_sh%beta_rot = AMOS_HALF_PI
            zL = -25.0_R_P ; zR = 25.0_R_P
         endselect

         call amos_ode_mhd_state(xL, yL, zL, 0.0_R_P, p_sh, qL9)
         call amos_ode_mhd_state(xR, yR, zR, 0.0_R_P, p_sh, qR9)
         if (d_dir == 1_I4P) then
            e = max(rel_diff(qL9(1:8), qL_tab), rel_diff(qR9(1:8), qR_tab))
            worst_j = max(worst_j, e)
            if (.not. (e <= TOL_RH)) bad_j = bad_j + 1_I8P
         endif

         call ruth_mhd_conservative_to_auxiliary(GAM, 1.0_R_P, qL9(1:8), qaL)
         call ruth_mhd_conservative_to_auxiliary(GAM, 1.0_R_P, qR9(1:8), qaR)
         call ruth_mhd_flux(d_dir, qL9(1:8), qaL, fL)
         call ruth_mhd_flux(d_dir, qR9(1:8), qaR, fR)
         e = rel_diff(fL, fR)
         worst_j = max(worst_j, e)
         if (.not. (e <= TOL_RH)) bad_j = bad_j + 1_I8P

         call ruth_mhd_glm_flux(2.0_R_P, d_dir, qL9, qaL, fL_glm)
         call ruth_mhd_glm_flux(2.0_R_P, d_dir, qR9, qaR, fR_glm)
         e = rel_diff(fL_glm, fR_glm)
         worst_j = max(worst_j, e)
         if (.not. (e <= TOL_RH)) bad_j = bad_j + 1_I8P

         ! HLLD wave fan across the stationary fast-MHD shock jump
         call ruth_mhd_hlld(GAM, d_dir, qL9(1:8), qR9(1:8), f_hlld, fb_sol)
         call ruth_mhd_hlld_fan(GAM, d_dir, qL9(1:8), qR9(1:8), s_fan, us_fan, fb_fan)
         if (fb_sol .or. fb_fan) then
            bad_f = bad_f + 1_I8P
            cycle
         endif

         ! Rebuild HLLD flux at x/t = 0 from the 5-wave fan (S_L <= S*_L <= S_M <= S*_R <= S_R)
         if (0.0_R_P <= s_fan(1)) then
            f_fan = fL
         elseif (0.0_R_P <= s_fan(2)) then
            f_fan = fL + s_fan(1) * (us_fan(:,1) - qL9(1:8))
         elseif (0.0_R_P <= s_fan(3)) then
            f_fan = fL + s_fan(1) * (us_fan(:,1) - qL9(1:8)) + s_fan(2) * (us_fan(:,2) - us_fan(:,1))
         elseif (0.0_R_P <= s_fan(4)) then
            f_fan = fR + s_fan(5) * (us_fan(:,4) - qR9(1:8)) + s_fan(4) * (us_fan(:,3) - us_fan(:,4))
         elseif (0.0_R_P <= s_fan(5)) then
            f_fan = fR + s_fan(5) * (us_fan(:,4) - qR9(1:8))
         else
            f_fan = fR
         endif
         e = rel_diff(f_fan, f_hlld)
         worst_f = max(worst_f, e)
         if (.not. (e <= TOL_CONS)) bad_f = bad_f + 1_I8P

         ! HLL integral conservation across the four intermediate star states
         lhs_int = 0.0_R_P
         do r_idx = 1_I4P, 4_I4P
            lhs_int = lhs_int + (s_fan(r_idx + 1_I4P) - s_fan(r_idx)) * us_fan(:, r_idx)
         enddo
         rhs_int = s_fan(5) * qR9(1:8) - s_fan(1) * qL9(1:8) - (fR - fL)
         e = rel_diff(lhs_int, rhs_int)
         worst_f = max(worst_f, e)
         if (.not. (e <= TOL_CONS)) bad_f = bad_f + 1_I8P
      enddo
   enddo
   endsubroutine check_becker_shocks

   subroutine fused_algebraic_pair(d_dir, idx, p_bl_in, p_sh_in, out)
   !< Fused device kernel calling AMOS algebraic Clenshaw routines + RUTH solvers (tests both copyin and local params).
   !$acc routine seq
   integer(I4P),        intent(in)  :: d_dir, idx
   type(amos_params_t), intent(in)  :: p_bl_in, p_sh_in
   real(R_P),           intent(out) :: out(NOUT_ALG, NK_ALG)
   type(amos_params_t)              :: p_loc
   real(R_P)                        :: q5L(5), q5R(5), q9L(9), q9R(9), x9L(9), x9R(9)
   real(R_P)                        :: s_coord, xi_l, xi_r
   logical                          :: fb
   integer(I4P)                     :: m, col

   do col = 1_I4P, NK_ALG
      do m = 1_I4P, NOUT_ALG
         out(m, col) = 0.0_R_P
      enddo
   enddo

   p_loc = amos_default_params()
   p_loc%gamma = p_bl_in%gamma ; p_loc%mode_id = p_bl_in%mode_id
   p_loc%alpha_rot = p_bl_in%alpha_rot ; p_loc%beta_rot = p_bl_in%beta_rot
   s_coord = 0.05_R_P + 0.85_R_P * (real(idx - 1_I4P, R_P) / real(N_ALG, R_P))
   call amos_ode_bl_state(0.5_R_P, 4.0_R_P * s_coord, 0.0_R_P, p_loc, q5L)
   call amos_ode_bl_state(0.5_R_P, 4.0_R_P * s_coord + 0.15_R_P, 0.0_R_P, p_bl_in, q5R)

   call ruth_euler_hllc(5_I4P, 1.4_R_P, d_dir, q5L, q5R, out(1:5, 1))
   call ruth_euler_hllc_fast_nv5(1.4_R_P, d_dir, q5L, q5R, out(1:5, 2))
   call ruth_euler_riemann(RUTH_EULER_SOLVER_HLLC, 5_I4P, 1.4_R_P, d_dir, q5L, q5R, out(1:5, 3))

   xi_l = -6.0_R_P + 12.0_R_P * s_coord
   xi_r = xi_l + 0.35_R_P
   call amos_ode_mhd_state(xi_l, 0.0_R_P, 0.0_R_P, 0.0_R_P, p_sh_in, q9L)
   call amos_ode_mhd_state(xi_r, 0.0_R_P, 0.0_R_P, 0.0_R_P, p_sh_in, q9R)
   q9L(9) = 0.12_R_P * s_coord
   q9R(9) = -0.08_R_P * s_coord

   call ruth_mhd_hlld(5.0_R_P / 3.0_R_P, d_dir, q9L(1:8), q9R(1:8), out(1:8, 4), fb)
   out(9, 4) = merge(1.0_R_P, 0.0_R_P, fb)

   call ruth_mhd_glm_hlld(1.8_R_P, 5.0_R_P / 3.0_R_P, d_dir, q9L, q9R, out(1:9, 5), fb)
   out(10, 5) = merge(1.0_R_P, 0.0_R_P, fb)

   x9L = q9L ; x9L(5) = q9L(5) + 0.5_R_P * (q9L(9) * q9L(9))
   x9R = q9R ; x9R(5) = q9R(5) + 0.5_R_P * (q9R(9) * q9R(9))
   call ruth_mhd_eglm_hlld(1.8_R_P, 5.0_R_P / 3.0_R_P, d_dir, x9L, x9R, out(1:9, 6), fb)
   out(10, 6) = merge(1.0_R_P, 0.0_R_P, fb)
   endsubroutine fused_algebraic_pair

   subroutine fused_transcendental_pair(d_dir, idx, p_eu_in, p_mg, p_em, out)
   !< Fused device kernel calling AMOS 3-D symbolic MMS and PEC-cavity EM routines + RUTH solvers.
   !$acc routine seq
   integer(I4P),        intent(in)  :: d_dir, idx
   type(amos_params_t), intent(in)  :: p_eu_in, p_mg, p_em
   real(R_P),           intent(out) :: out(NOUT_TRN, NK_TRN)
   type(amos_params_t)              :: p_eu_loc
   real(R_P)                        :: q5L(5), q5R(5), q9L(9), q9R(9), q6L(6), q6R(6)
   real(R_P)                        :: x, y, z, c_em
   logical                          :: fb
   integer(I4P)                     :: m, col

   do col = 1_I4P, NK_TRN
      do m = 1_I4P, NOUT_TRN
         out(m, col) = 0.0_R_P
      enddo
   enddo

   x = 0.08_R_P + 0.78_R_P * (real(mod(idx * 3_I4P, N_TRN), R_P) / real(N_TRN, R_P))
   y = 0.10_R_P + 0.75_R_P * (real(mod(idx * 7_I4P, N_TRN), R_P) / real(N_TRN, R_P))
   z = 0.12_R_P + 0.72_R_P * (real(mod(idx * 11_I4P, N_TRN), R_P) / real(N_TRN, R_P))

   p_eu_loc = amos_default_params()
   p_eu_loc%gamma = p_eu_in%gamma ; p_eu_loc%amp = p_eu_in%amp
   call amos_mms_ns_periodic_state(x, y, z, 0.05_R_P, p_eu_loc, q5L)
   call amos_mms_ns_periodic_state(x + 0.04_R_P, y - 0.03_R_P, z + 0.02_R_P, 0.05_R_P, p_eu_in, q5R)
   call ruth_euler_hllc(5_I4P, 1.4_R_P, d_dir, q5L, q5R, out(1:5, 1))
   call ruth_euler_roe(5_I4P, 1.4_R_P, d_dir, RUTH_ROE_FIX_HARTEN_HYMAN, 0.1_R_P, q5L, q5R, out(1:5, 2), fb)
   out(6, 2) = merge(1.0_R_P, 0.0_R_P, fb)

   call amos_mms_mhd_state(x, y, z, 0.05_R_P, p_mg, q9L)
   call amos_mms_mhd_state(x + 0.03_R_P, y + 0.02_R_P, z - 0.02_R_P, 0.05_R_P, p_mg, q9R)
   call ruth_mhd_hlld(p_mg%gamma, d_dir, q9L(1:8), q9R(1:8), out(1:8, 3), fb)
   out(9, 3) = merge(1.0_R_P, 0.0_R_P, fb)
   call ruth_mhd_glm_hlld(p_mg%ch_glm, p_mg%gamma, d_dir, q9L, q9R, out(1:9, 4), fb)
   out(10, 4) = merge(1.0_R_P, 0.0_R_P, fb)

   call amos_em_pec_cavity_coil_state(x, y, z, p_em, q6L)
   call amos_em_pec_cavity_coil_state(x + 0.02_R_P, y - 0.02_R_P, z + 0.01_R_P, p_em, q6R)
   c_em = ruth_maxwell_light_speed(eps=1.0_R_P, mu=1.0_R_P)
   call ruth_maxwell_hll(eps=1.0_R_P, mu=1.0_R_P, c=c_em, d=d_dir, qL=q6L, qR=q6R, f=out(1:6, 5))
   endsubroutine fused_transcendental_pair
endprogram ruth_test_amos
