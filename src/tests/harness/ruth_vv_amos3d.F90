!< RUTH verification: 3-D fifth-order Euler, MHD, 9-wave GLM, and Maxwell convergence with AMOS (#6, step 1.2).
module ruth_vv_amos3d_sources
!< Module-level MMS source callbacks for `ruth_vv_amos3d` (avoids host-association stack trampolines and `.note.GNU-stack`).
use amos, only : amos_mms_mhd_source, amos_mms_ns_periodic_source, amos_params_t
use penf, only : R_P
use ruth_vv_harness,     only : NV_EULER => NV
use ruth_vv_harness_sys, only : NVMAX
implicit none
public

type(amos_params_t) :: p_euler
type(amos_params_t) :: p_mhd_sol
type(amos_params_t) :: p_mhd_glm
logical             :: use_glm_source = .false.

contains
   pure subroutine euler_mms_source_cb(x, y, z, t, s)
   !< Inviscid 3-D Euler MMS source callback evaluated at stage time `t`.
   real(R_P), intent(in)  :: x, y, z, t
   real(R_P), intent(out) :: s(NV_EULER)

   call amos_mms_ns_periodic_source(x, y, z, t, p_euler, s)
   endsubroutine euler_mms_source_cb

   pure subroutine mhd_mms_source_cb(x, y, z, t, s)
   !< Inviscid 3-D solenoidal or 9-wave GLM telegraph MHD MMS source callback evaluated at stage time `t`.
   real(R_P), intent(in)  :: x, y, z, t
   real(R_P), intent(out) :: s(NVMAX)

   if (use_glm_source) then
      call amos_mms_mhd_source(x, y, z, t, p_mhd_glm, s)
   else
      call amos_mms_mhd_source(x, y, z, t, p_mhd_sol, s)
   endif
   endsubroutine mhd_mms_source_cb
endmodule ruth_vv_amos3d_sources

program ruth_vv_amos3d
!< RUTH verification: 3-D fifth-order Euler, MHD, 9-wave GLM, and Maxwell convergence with AMOS (#6, step 1.2).
!<
!< Exercises RUTH's face fluxes across all four PDE systems in true 3-D conservative finite-difference evolution
!< (`SETH` characteristic WENO5 + `GIDEON` even-derivative flux correction + `SELAH` `SSP-RK(3,3)` with
!< `st%stage_time(k)` stage-time source injection) against AMOS analytical and manufactured solutions on `[0, 1]^3`:
!<
!< 1. **3-D Euler MMS (`amos_mms_ns_periodic`, `mu0_visc = 0`):** all 10 Euler solvers (`exact`, `llf`, `hll`, `hllc`,
!<    `hllem`, `two-shock`, `roe-hh`, `hllc-thornber`, `hllc-apc`, `hllc-fast`) on `N = 8, 16, 32`, observed `L_2`
!<    order `p_obs >= 4.7`, zero WENO fallbacks, every stage admissible.
!< 2. **3-D Solenoidal 8-wave MHD MMS (`amos_mms_mhd`, `AMOS_MHD_MMS_SOLENOIDAL`, `div B = 0`):** `llf`, `hll`, `hlld`
!<    on `N = 8, 16, 32`, observed `L_2` order `p_obs >= 4.7`.
!< 3. **3-D Non-solenoidal 9-wave Dedner GLM Telegraph MMS (`amos_mms_mhd`, `AMOS_MHD_MMS_GLM_TELEGRAPH`, `div B /= 0`,
!<    `psi /= 0`, `cp_glm = 0`):** `glm-llf`, `glm-hll`, `glm-hlld` on `N = 8, 16, 32`, observed `L_2` order
!<    `p_obs >= 4.7` (RUTH's fifth-order accuracy gate on the active `(B_n, psi)` 2x2 Riemann subsystem).
!< 4. **3-D Oblique Circularly Polarized Vacuum Maxwell Wave (`amos_pic_whistler_state`, `omega_pe = 0`, rational triad
!<    `e_3 = (1/3, 2/3, 2/3)`, `k = 2*pi*(1, 2, 2)`):** `maxwell-llf`, `maxwell-hll` on `N = 16, 32, 64` (8, 16, 32
!<    cells per shortest wavelength, matching mode-1 Euler/MHD on `8, 16, 32`), observed `L_2` order `p_obs >= 4.7`.
!< 5. **SELAH `st%stage_time(k)` stage-time vs frozen-time source injection (`N = 12`, `nsteps = 12, 24, 48` against
!<    `nsteps_ref = 192`):** evaluating `amos_mms_ns_periodic_source` at `t_n + st%stage_time(k) * dt` achieves
!<    third-order temporal convergence `p_time >= 2.85`, whereas freezing at `t_n` collapses temporal order below `1.3`.
!<
!< With a directory argument, writes `amos3d-spatial.dat` and `amos3d-temporal.dat` for `docs/scripts/make_doc_figures.py`.
!<
!< Usage: ruth_vv_amos3d [directory]
use amos,                   only : AMOS_MHD_MMS_GLM_TELEGRAPH, AMOS_MHD_MMS_SOLENOIDAL, AMOS_PIC_COLD_WHISTLER,    &
                                   amos_default_params, amos_mms_mhd_state, amos_mms_ns_periodic_state,            &
                                   amos_params_t, amos_pic_whistler_state
use penf,                   only : I4P, R_P
use ruth,                   only : RUTH_EULER_SOLVER_HLL, RUTH_EULER_SOLVER_HLLC, RUTH_EULER_SOLVER_LLF
use ruth_vv_amos3d_sources, only : euler_mms_source_cb, mhd_mms_source_cb, p_euler, p_mhd_glm, p_mhd_sol,          &
                                   use_glm_source
use ruth_vv_harness,        only : BC_EULER => BC_PERIODIC, FLUX_APC, FLUX_EXACT, FLUX_HLLC_FAST, FLUX_HLLEM,      &
                                   FLUX_ROE_HH, FLUX_THORNBER, FLUX_TWO_SHOCK, GAMMA_EULER => GAMMA,               &
                                   NG_EULER => NG, NV_EULER => NV, step_euler_3d => step_3d
use ruth_vv_harness_sys,    only : BC_SYS => BC_PERIODIC, FLUX_GLM_HLL, FLUX_GLM_HLLD, FLUX_GLM_LLF,               &
                                   FLUX_SYS_HLL => FLUX_HLL, FLUX_SYS_HLLC_D => FLUX_HLLC_D,                       &
                                   FLUX_SYS_LLF => FLUX_LLF, NG_SYS => NG, NVMAX, SYS_MAXWELL, SYS_MHD,            &
                                   ch, eps_em, gamma_sys => gamma, mu_em, nv_of, step_sys_3d => step_3d
implicit none

integer(I4P),  parameter :: NS(3)             = [8_I4P, 16_I4P, 32_I4P]
integer(I4P),  parameter :: NS_MAX(3)         = [16_I4P, 32_I4P, 64_I4P]
integer(I4P),  parameter :: NSTEPS_SPATIAL(3) = [1_I4P, 3_I4P, 10_I4P]
real(R_P),     parameter :: T_SPATIAL         = 0.006_R_P
real(R_P),     parameter :: ORDER_MIN         = 4.7_R_P

integer(I4P),  parameter :: EULER_FLUXES(10) = [FLUX_EXACT, RUTH_EULER_SOLVER_LLF, RUTH_EULER_SOLVER_HLL,          &
                                                RUTH_EULER_SOLVER_HLLC, FLUX_HLLEM, FLUX_TWO_SHOCK, FLUX_ROE_HH,   &
                                                FLUX_THORNBER, FLUX_APC, FLUX_HLLC_FAST]
character(16), parameter :: EULER_NAMES(10)  = ['euler-exact     ', 'euler-llf       ', 'euler-hll       ',        &
                                                'euler-hllc      ', 'euler-hllem     ', 'euler-two-shock ',        &
                                                'euler-roe-hh    ', 'euler-thornber  ', 'euler-apc       ',        &
                                                'euler-hllc-fast ']

integer(I4P),  parameter :: MHD_FLUXES(3)    = [FLUX_SYS_LLF, FLUX_SYS_HLL, FLUX_SYS_HLLC_D]
character(16), parameter :: MHD_NAMES(3)     = ['mhd-llf         ', 'mhd-hll         ', 'mhd-hlld        ']

integer(I4P),  parameter :: GLM_FLUXES(3)    = [FLUX_GLM_LLF, FLUX_GLM_HLL, FLUX_GLM_HLLD]
character(16), parameter :: GLM_NAMES(3)     = ['glm-llf         ', 'glm-hll         ', 'glm-hlld        ']

integer(I4P),  parameter :: MAX_FLUXES(2)    = [FLUX_SYS_LLF, FLUX_SYS_HLL]
character(16), parameter :: MAX_NAMES(2)     = ['maxwell-llf     ', 'maxwell-hll     ']

type(amos_params_t)      :: p_maxwell
character(512)           :: directory
integer(I4P)             :: checks, failures, s_idx
real(R_P)                :: err_eu_hllc(3), err_mhd_hlld(3), err_glm_hlld(3), err_max_hll(3), err_cur(3)
real(R_P)                :: dts_temp(3), err_stage_time(3), err_frozen_time(3)

directory = ''
if (command_argument_count() >= 1) call get_command_argument(1, directory)

checks   = 0_I4P
failures = 0_I4P

call setup_amos_params

! 1. 3-D Euler MMS across all 10 solvers
do s_idx = 1_I4P, size(EULER_FLUXES)
   call run_euler_convergence(EULER_FLUXES(s_idx), trim(EULER_NAMES(s_idx)), err_cur)
   if (EULER_FLUXES(s_idx) == RUTH_EULER_SOLVER_HLLC) err_eu_hllc = err_cur
enddo

! 2. 3-D Solenoidal 8-wave MHD MMS
use_glm_source = .false.
ch = 0.0_R_P
do s_idx = 1_I4P, size(MHD_FLUXES)
   call run_sys_convergence(SYS_MHD, MHD_FLUXES(s_idx), trim(MHD_NAMES(s_idx)), err_cur)
   if (MHD_FLUXES(s_idx) == FLUX_SYS_HLLC_D) err_mhd_hlld = err_cur
enddo

! 3. 3-D Non-solenoidal 9-wave Dedner GLM Telegraph MMS
use_glm_source = .true.
ch = p_mhd_glm%ch_glm
do s_idx = 1_I4P, size(GLM_FLUXES)
   call run_sys_convergence(SYS_MHD, GLM_FLUXES(s_idx), trim(GLM_NAMES(s_idx)), err_cur)
   if (GLM_FLUXES(s_idx) == FLUX_GLM_HLLD) err_glm_hlld = err_cur
enddo

! 4. 3-D Oblique Circularly Polarized Vacuum Maxwell Wave
eps_em = p_maxwell%eps0
mu_em  = p_maxwell%mu0_em
do s_idx = 1_I4P, size(MAX_FLUXES)
   call run_sys_convergence(SYS_MAXWELL, MAX_FLUXES(s_idx), trim(MAX_NAMES(s_idx)), err_cur)
   if (MAX_FLUXES(s_idx) == FLUX_SYS_HLL) err_max_hll = err_cur
enddo

! 5. SELAH st%stage_time(k) third-order temporal gate vs frozen-stage degradation
call run_temporal_stage_gate(dts_temp, err_stage_time, err_frozen_time)

if (len_trim(directory) > 0) then
   call write_figure_data(trim(directory), err_eu_hllc, err_mhd_hlld, err_glm_hlld, err_max_hll, &
                          dts_temp, err_stage_time, err_frozen_time)
endif

if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_vv_amos3d: ', failures, ' of ', checks, ' gates failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_vv_amos3d: ok (', checks, ' gates)'

contains
   subroutine gate(condition, label)
   !< Record one verification assertion.
   logical,      intent(in) :: condition
   character(*), intent(in) :: label

   checks = checks + 1_I4P
   if (.not.condition) then
      failures = failures + 1_I4P
      print '(A,A)', 'FAILED: ', label
   endif
   endsubroutine gate

   subroutine setup_amos_params
   !< Configure inviscid Euler, solenoidal MHD, non-solenoidal GLM telegraph, and oblique vacuum Maxwell parameters.
   p_euler = amos_default_params()
   p_euler%gamma     = GAMMA_EULER
   p_euler%r_gas     = 1.0_R_P
   p_euler%mu0_visc  = 0.0_R_P
   p_euler%zeta_bulk = 0.0_R_P
   p_euler%amp       = 0.08_R_P

   gamma_sys = 5.0_R_P / 3.0_R_P

   p_mhd_sol = amos_default_params()
   p_mhd_sol%gamma     = gamma_sys
   p_mhd_sol%r_gas     = 1.0_R_P
   p_mhd_sol%mu0_visc  = 0.0_R_P
   p_mhd_sol%zeta_bulk = 0.0_R_P
   p_mhd_sol%eta_mhd   = 0.0_R_P
   p_mhd_sol%amp       = 0.08_R_P
   p_mhd_sol%mode_id   = AMOS_MHD_MMS_SOLENOIDAL

   p_mhd_glm = p_mhd_sol
   p_mhd_glm%ch_glm    = 1.8_R_P
   p_mhd_glm%cp_glm    = 0.0_R_P
   p_mhd_glm%mode_id   = AMOS_MHD_MMS_GLM_TELEGRAPH

   ! Exact rational Pythagorean unit wave normal e3 = (1/3, 2/3, 2/3) with lx = 1/3 -> k = 2*pi*(1, 2, 2)
   p_maxwell = amos_default_params()
   p_maxwell%mode_id   = AMOS_PIC_COLD_WHISTLER
   p_maxwell%eps0      = 1.0_R_P
   p_maxwell%mu0_em    = 1.0_R_P
   p_maxwell%omega_pe  = 0.0_R_P
   p_maxwell%omega_ce  = 25.0_R_P
   p_maxwell%amp       = 0.0032_R_P
   p_maxwell%lx        = 1.0_R_P / 3.0_R_P
   p_maxwell%alpha_rot = atan2(2.0_R_P, 1.0_R_P)
   p_maxwell%beta_rot  = acos(2.0_R_P / 3.0_R_P)
   endsubroutine setup_amos_params

   subroutine run_euler_convergence(flux_id, name, errs)
   !< Run 3-D fifth-order Euler MMS convergence across `NS = [8, 16, 32]`.
   integer(I4P), intent(in)  :: flux_id
   character(*), intent(in)  :: name
   real(R_P),    intent(out) :: errs(3)
   real(R_P), allocatable    :: q(:,:,:,:)
   real(R_P)                 :: q_ex(NV_EULER), h, dt, t, xc, yc, zc, sq_err, p_obs
   logical                   :: ok, all_ok
   integer(I4P)              :: g, n, nst, step_i, i, j, k, nf, total_nf

   all_ok   = .true.
   total_nf = 0_I4P
   do g = 1_I4P, 3_I4P
      n   = NS(g)
      nst = NSTEPS_SPATIAL(g)
      h   = 1.0_R_P / real(n, R_P)
      dt  = T_SPATIAL / real(nst, R_P)
      allocate(q(NV_EULER, 1-NG_EULER:n+NG_EULER, 1-NG_EULER:n+NG_EULER, 1-NG_EULER:n+NG_EULER))
      q = 0.0_R_P
      do k = 1_I4P, n
         zc = (real(k, R_P) - 0.5_R_P) * h
         do j = 1_I4P, n
            yc = (real(j, R_P) - 0.5_R_P) * h
            do i = 1_I4P, n
               xc = (real(i, R_P) - 0.5_R_P) * h
               call amos_mms_ns_periodic_state(xc, yc, zc, 0.0_R_P, p_euler, q(:,i,j,k))
            enddo
         enddo
      enddo
      t  = 0.0_R_P
      nf = 0_I4P
      ok = .true.
      do step_i = 1_I4P, nst
         call step_euler_3d(5_I4P, flux_id, .false., q, n, n, n, h, t, dt, BC_EULER, ok, nf, source=euler_mms_source_cb)
         if (.not.ok) exit
         t = t + dt
      enddo
      all_ok   = all_ok .and. ok
      total_nf = total_nf + nf

      sq_err = 0.0_R_P
      do k = 1_I4P, n
         zc = (real(k, R_P) - 0.5_R_P) * h
         do j = 1_I4P, n
            yc = (real(j, R_P) - 0.5_R_P) * h
            do i = 1_I4P, n
               xc = (real(i, R_P) - 0.5_R_P) * h
               call amos_mms_ns_periodic_state(xc, yc, zc, T_SPATIAL, p_euler, q_ex)
               sq_err = sq_err + sum((q(:,i,j,k) - q_ex)**2)
            enddo
         enddo
      enddo
      errs(g) = sqrt(sq_err * (h * h * h) / real(NV_EULER, R_P))
      deallocate(q)
   enddo
   p_obs = log(errs(2) / errs(3)) / log(2.0_R_P)
   print '(A,A16,A,3ES10.2,A,F6.3,A,I0)', '# ', name, ': L2 ', errs, ', p_obs ', p_obs, ', fallbacks ', total_nf
   call gate(all_ok .and. total_nf == 0_I4P, name // ': admissible with zero WENO fallbacks')
   call gate(p_obs >= ORDER_MIN, name // ': 3-D fifth-order convergence >= 4.7')
   endsubroutine run_euler_convergence

   subroutine run_sys_convergence(sys, flux_id, name, errs)
   !< Run 3-D fifth-order convergence for solenoidal MHD, 9-wave GLM telegraph MHD, or oblique vacuum Maxwell.
   integer(I4P), intent(in)  :: sys, flux_id
   character(*), intent(in)  :: name
   real(R_P),    intent(out) :: errs(3)
   real(R_P), allocatable    :: q(:,:,:,:)
   real(R_P)                 :: q_ex(NVMAX), jv(3), vv(3), h, dt, t, xc, yc, zc, sq_err, p_obs
   logical                   :: ok, all_ok
   integer(I4P)              :: g, n, nst, step_i, i, j, k, nf, total_nf, nv_state_w, nv_cmp

   nv_state_w = nv_of(sys)
   if (sys == SYS_MHD .and. flux_id < FLUX_GLM_LLF) then
      nv_cmp = 8_I4P
   else
      nv_cmp = nv_state_w
   endif

   all_ok   = .true.
   total_nf = 0_I4P
   do g = 1_I4P, 3_I4P
      n   = merge(NS_MAX(g), NS(g), sys == SYS_MAXWELL)
      nst = NSTEPS_SPATIAL(g)
      h   = 1.0_R_P / real(n, R_P)
      dt  = T_SPATIAL / real(nst, R_P)
      allocate(q(nv_state_w, 1-NG_SYS:n+NG_SYS, 1-NG_SYS:n+NG_SYS, 1-NG_SYS:n+NG_SYS))
      q = 0.0_R_P
      do k = 1_I4P, n
         zc = (real(k, R_P) - 0.5_R_P) * h
         do j = 1_I4P, n
            yc = (real(j, R_P) - 0.5_R_P) * h
            do i = 1_I4P, n
               xc = (real(i, R_P) - 0.5_R_P) * h
               if (sys == SYS_MAXWELL) then
                  call amos_pic_whistler_state(xc, yc, zc, 0.0_R_P, p_maxwell, q(1:6,i,j,k), jv, vv)
               elseif (use_glm_source) then
                  call amos_mms_mhd_state(xc, yc, zc, 0.0_R_P, p_mhd_glm, q(1:9,i,j,k))
               else
                  call amos_mms_mhd_state(xc, yc, zc, 0.0_R_P, p_mhd_sol, q(1:9,i,j,k))
               endif
            enddo
         enddo
      enddo
      t  = 0.0_R_P
      nf = 0_I4P
      ok = .true.
      do step_i = 1_I4P, nst
         if (sys == SYS_MAXWELL) then
            call step_sys_3d(sys, 5_I4P, flux_id, q, n, n, n, h, t, dt, BC_SYS, ok, nf)
         else
            call step_sys_3d(sys, 5_I4P, flux_id, q, n, n, n, h, t, dt, BC_SYS, ok, nf, source=mhd_mms_source_cb)
         endif
         if (.not.ok) exit
         t = t + dt
      enddo
      all_ok   = all_ok .and. ok
      total_nf = total_nf + nf

      sq_err = 0.0_R_P
      do k = 1_I4P, n
         zc = (real(k, R_P) - 0.5_R_P) * h
         do j = 1_I4P, n
            yc = (real(j, R_P) - 0.5_R_P) * h
            do i = 1_I4P, n
               xc = (real(i, R_P) - 0.5_R_P) * h
               q_ex = 0.0_R_P
               if (sys == SYS_MAXWELL) then
                  call amos_pic_whistler_state(xc, yc, zc, T_SPATIAL, p_maxwell, q_ex(1:6), jv, vv)
               elseif (use_glm_source) then
                  call amos_mms_mhd_state(xc, yc, zc, T_SPATIAL, p_mhd_glm, q_ex(1:9))
               else
                  call amos_mms_mhd_state(xc, yc, zc, T_SPATIAL, p_mhd_sol, q_ex(1:9))
               endif
               sq_err = sq_err + sum((q(1:nv_cmp,i,j,k) - q_ex(1:nv_cmp))**2)
            enddo
         enddo
      enddo
      errs(g) = sqrt(sq_err * (h * h * h) / real(nv_cmp, R_P))
      deallocate(q)
   enddo
   p_obs = log(errs(2) / errs(3)) / log(2.0_R_P)
   print '(A,A16,A,3ES10.2,A,F6.3,A,I0)', '# ', name, ': L2 ', errs, ', p_obs ', p_obs, ', fallbacks ', total_nf
   call gate(all_ok .and. total_nf == 0_I4P, name // ': admissible with zero WENO fallbacks')
   call gate(p_obs >= ORDER_MIN, name // ': 3-D fifth-order convergence >= 4.7')
   endsubroutine run_sys_convergence

   subroutine run_temporal_stage_gate(dts, err_stg, err_frz)
   !< Verify third-order temporal accuracy of SELAH `st%stage_time(k)` vs first-order frozen-stage degradation.
   real(R_P), intent(out)    :: dts(3), err_stg(3), err_frz(3)
   integer(I4P), parameter   :: NT_GRID       = 12_I4P
   integer(I4P), parameter   :: NSTEPS_T(3)   = [12_I4P, 24_I4P, 48_I4P]
   integer(I4P), parameter   :: NSTEPS_REF    = 192_I4P
   real(R_P),    parameter   :: T_TEMP        = 0.12_R_P
   real(R_P), allocatable    :: q_ref(:,:,:,:), q_run(:,:,:,:)
   real(R_P)                 :: h, dt_ref, dt, t, p_stg, p_frz
   logical                   :: ok
   integer(I4P)              :: m_idx, step_i, nf

   h = 1.0_R_P / real(NT_GRID, R_P)
   allocate(q_ref(NV_EULER, 1-NG_EULER:NT_GRID+NG_EULER, 1-NG_EULER:NT_GRID+NG_EULER, 1-NG_EULER:NT_GRID+NG_EULER))
   allocate(q_run(NV_EULER, 1-NG_EULER:NT_GRID+NG_EULER, 1-NG_EULER:NT_GRID+NG_EULER, 1-NG_EULER:NT_GRID+NG_EULER))

   call init_euler_box(NT_GRID, h, q_ref)
   dt_ref = T_TEMP / real(NSTEPS_REF, R_P)
   t  = 0.0_R_P
   nf = 0_I4P
   do step_i = 1_I4P, NSTEPS_REF
      call step_euler_3d(5_I4P, RUTH_EULER_SOLVER_HLLC, .false., q_ref, NT_GRID, NT_GRID, NT_GRID, h, t, dt_ref, &
                         BC_EULER, ok, nf, source=euler_mms_source_cb, freeze_source_time=.false.)
      t = t + dt_ref
   enddo

   do m_idx = 1_I4P, 3_I4P
      dt         = T_TEMP / real(NSTEPS_T(m_idx), R_P)
      dts(m_idx) = dt

      call init_euler_box(NT_GRID, h, q_run)
      t  = 0.0_R_P
      nf = 0_I4P
      do step_i = 1_I4P, NSTEPS_T(m_idx)
         call step_euler_3d(5_I4P, RUTH_EULER_SOLVER_HLLC, .false., q_run, NT_GRID, NT_GRID, NT_GRID, h, t, dt, &
                            BC_EULER, ok, nf, source=euler_mms_source_cb, freeze_source_time=.false.)
         t = t + dt
      enddo
      err_stg(m_idx) = sqrt(sum((q_run(:,1:NT_GRID,1:NT_GRID,1:NT_GRID) - &
                                 q_ref(:,1:NT_GRID,1:NT_GRID,1:NT_GRID))**2) * (h * h * h) / real(NV_EULER, R_P))

      call init_euler_box(NT_GRID, h, q_run)
      t  = 0.0_R_P
      nf = 0_I4P
      do step_i = 1_I4P, NSTEPS_T(m_idx)
         call step_euler_3d(5_I4P, RUTH_EULER_SOLVER_HLLC, .false., q_run, NT_GRID, NT_GRID, NT_GRID, h, t, dt, &
                            BC_EULER, ok, nf, source=euler_mms_source_cb, freeze_source_time=.true.)
         t = t + dt
      enddo
      err_frz(m_idx) = sqrt(sum((q_run(:,1:NT_GRID,1:NT_GRID,1:NT_GRID) - &
                                 q_ref(:,1:NT_GRID,1:NT_GRID,1:NT_GRID))**2) * (h * h * h) / real(NV_EULER, R_P))
   enddo

   p_stg = log(err_stg(2) / err_stg(3)) / log(2.0_R_P)
   p_frz = log(err_frz(2) / err_frz(3)) / log(2.0_R_P)
   print '(A,3ES10.2,A,F6.3)', '# temporal stage-time (t + c_k dt): L2 ', err_stg, ', p_time ', p_stg
   print '(A,3ES10.2,A,F6.3)', '# temporal frozen     (t_n only):   L2 ', err_frz, ', p_time ', p_frz
   call gate(p_stg >= 2.85_R_P, 'SELAH st%stage_time(k) preserves third-order temporal accuracy >= 2.85')
   call gate(p_frz < 1.30_R_P,  'freezing MMS source time at t_n degrades temporal order < 1.30')
   deallocate(q_ref, q_run)
   endsubroutine run_temporal_stage_gate

   subroutine init_euler_box(n, h, q)
   !< Fill initial 3-D Euler MMS state on `[0, 1]^3`.
   integer(I4P), intent(in)  :: n
   real(R_P),    intent(in)  :: h
   real(R_P),    intent(out) :: q(NV_EULER, 1-NG_EULER:n+NG_EULER, 1-NG_EULER:n+NG_EULER, 1-NG_EULER:n+NG_EULER)
   real(R_P)                 :: xc, yc, zc
   integer(I4P)              :: i, j, k

   q = 0.0_R_P
   do k = 1_I4P, n
      zc = (real(k, R_P) - 0.5_R_P) * h
      do j = 1_I4P, n
         yc = (real(j, R_P) - 0.5_R_P) * h
         do i = 1_I4P, n
            xc = (real(i, R_P) - 0.5_R_P) * h
            call amos_mms_ns_periodic_state(xc, yc, zc, 0.0_R_P, p_euler, q(:,i,j,k))
         enddo
      enddo
   enddo
   endsubroutine init_euler_box

   subroutine write_figure_data(dir, e_eu, e_mhd, e_glm, e_max, dts, e_stg, e_frz)
   !< Write `amos3d-spatial.dat` and `amos3d-temporal.dat` for `docs/scripts/make_doc_figures.py`.
   character(*), intent(in) :: dir
   real(R_P),    intent(in) :: e_eu(3), e_mhd(3), e_glm(3), e_max(3), dts(3), e_stg(3), e_frz(3)
   integer                  :: u, idx

   open(newunit=u, file=dir // '/amos3d-spatial.dat', status='replace', action='write')
   write(u, '(A)') '# h_over_lambda_min euler_hllc mhd_hlld glm_hlld maxwell_hll'
   do idx = 1, 3
      write(u, '(5ES22.14)') 1.0_R_P / real(NS(idx), R_P), e_eu(idx), e_mhd(idx), e_glm(idx), e_max(idx)
   enddo
   close(u)

   open(newunit=u, file=dir // '/amos3d-temporal.dat', status='replace', action='write')
   write(u, '(A)') '# dt stage_time_l2 frozen_time_l2'
   do idx = 1, 3
      write(u, '(3ES22.14)') dts(idx), e_stg(idx), e_frz(idx)
   enddo
   close(u)
   endsubroutine write_figure_data
endprogram ruth_vv_amos3d
