!< RUTH test: the dispatchers of phase 5 call the solver of each id, and an unknown id gives a NaN flux (plan #1, G5).
program ruth_test_dispatch_phase5
!< RUTH test: the dispatchers of phase 5 call the solver of each id, and an unknown id gives a NaN flux (plan #1, G5).
!<
!< On 10,000 random pairs and in the three directions, each of the eight dispatchers of phase 5 (`ruth_euler_iso_riemann`,
!< `ruth_euler_baro_riemann`, `ruth_mhd_riemann`, `_glm_`, `_eglm_`, `ruth_mhd_baro_riemann`, `_baro_glm_`,
!< `ruth_mhd_iso_riemann`, `ruth_mhd_iso_glm_riemann`) gives, for each id, bitwise the flux of the named solver, and
!< HLLD's fallback flag (`.false.` for LLF and HLL); for the ids 0 and 4 every component of the flux is NaN and the
!< flag `.false.` (`ruth_test_dispatch`'s design, step 3.3). The barotropic law of the caller-EOS dispatchers is a
!< polytrope `P = rho^1.4`. Any precision: the comparisons are of RUTH with RUTH.
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use penf,                          only : I4P, I8P, R8P
use ruth
use ruth_test_random,              only : ruth_test_seed
implicit none

integer(I4P), parameter :: N_PAIRS = 10000_I4P        !< Random pairs.
integer,      parameter :: IK = merge(I8P, I4P, R_P == R8P) !< The integer kind of R_P's size.
real(R_P),    parameter :: GAMMA = 5._R_P / 3._R_P     !< Specific heats ratio.
real(R_P),    parameter :: CH = 2._R_P                 !< Cleaning speed.
real(R_P),    parameter :: C02 = 1.3_R_P               !< Isothermal sound speed squared.
integer(I4P)            :: failures, checks            !< Failed and total checks.
integer(I4P)            :: n                           !< Counter.

call ruth_test_seed('ruth_test_dispatch_phase5')
failures = 0_I4P ; checks = 0_I4P
do n=1, N_PAIRS
   call pair
enddo
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_test_dispatch_phase5: ', failures, ' of ', checks, ' checks failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_dispatch_phase5: ok (', checks, ' checks)'

contains
   subroutine same(a, b, fa, fb)
   !< One check: `a` equals `b` bitwise and the flags are equal.
   real(R_P), intent(in) :: a(:), b(:) !< Dispatched, named.
   logical,   intent(in) :: fa, fb     !< Their fallback flags.
   integer(I4P)          :: i          !< Counter.
   logical               :: ok         !< The check holds.

   ok = fa .eqv. fb
   do i=1, size(a)
      ok = ok .and. transfer(a(i), 0_IK) == transfer(b(i), 0_IK)
   enddo
   checks = checks + 1_I4P
   if (.not.ok) failures = failures + 1_I4P
   endsubroutine same

   subroutine nan(a, fa)
   !< One check: every component of `a` is NaN and the flag `.false.`.
   real(R_P), intent(in) :: a(:) !< Flux of an unknown id.
   logical,   intent(in) :: fa   !< Its fallback flag.

   checks = checks + 1_I4P
   if (.not.(all(ieee_is_nan(a)) .and. .not.fa)) failures = failures + 1_I4P
   endsubroutine nan

   subroutine pair
   !< One random pair: every dispatcher, every id, the three directions.
   real(R_P)    :: x(20), eL(5), eR(5), mL(9), mR(9), xL(9), xR(9) !< Deviates, states (Euler, GLM, EGLM).
   real(R_P)    :: pL, pR, aL, aR, aRoe, qL(9), qR(9)              !< The polytrope's values, MHD pressures.
   real(R_P)    :: f(9), g(9), h(5)                                !< Dispatched, named fluxes.
   logical      :: fa, fb                                          !< Flags.
   integer(I4P) :: d, id                                           !< Direction, solver id.

   call random_number(x)
   eL = [10._R_P**(2._R_P * x(1) - 1._R_P), 0._R_P, 0._R_P, 0._R_P, 0._R_P]
   eL(2:4) = eL(1) * (4._R_P * x(2:4) - 2._R_P)
   eR = [10._R_P**(2._R_P * x(5) - 1._R_P), 0._R_P, 0._R_P, 0._R_P, 0._R_P]
   eR(2:4) = eR(1) * (4._R_P * x(6:8) - 2._R_P)
   call ruth_mhd_primitive_to_conservative(GAMMA, eL(1), eL(2) / eL(1), eL(3) / eL(1), eL(4) / eL(1), &
                                           10._R_P**(2._R_P * x(9) - 1._R_P), 4._R_P * x(10) - 2._R_P, &
                                           4._R_P * x(11) - 2._R_P, 4._R_P * x(12) - 2._R_P, mL(1:8))
   call ruth_mhd_primitive_to_conservative(GAMMA, eR(1), eR(2) / eR(1), eR(3) / eR(1), eR(4) / eR(1), &
                                           10._R_P**(2._R_P * x(13) - 1._R_P), 4._R_P * x(14) - 2._R_P, &
                                           4._R_P * x(15) - 2._R_P, 4._R_P * x(16) - 2._R_P, mR(1:8))
   mL(9) = 2._R_P * x(17) - 1._R_P ; mR(9) = 2._R_P * x(18) - 1._R_P
   xL = mL ; xL(5) = mL(5) + 0.5_R_P * mL(9)**2
   xR = mR ; xR(5) = mR(5) + 0.5_R_P * mR(9)**2
   pL = eL(1)**1.4_R_P ; pR = eR(1)**1.4_R_P
   aL = sqrt(1.4_R_P * pL / eL(1)) ; aR = sqrt(1.4_R_P * pR / eR(1))
   aRoe = ruth_euler_baro_roe_sound_speed(eL(1), eR(1), pL, pR, &
                                          sqrt(1.4_R_P * ruth_euler_baro_mean_density(eL(1), eR(1))**0.4_R_P))
   qL = mL ; qR = mR
   do d=1, 3
      do id=0, 4
         fb = .false.
         ! barotropic Euler
         call ruth_euler_iso_riemann(id, C02, d, eL, eR, f(1:5))
         call ruth_euler_baro_riemann(id, d, eL, eR, pL, pR, aL, aR, aRoe, g(1:5))
         select case(id)
         case(RUTH_EULER_SOLVER_LLF)
            call ruth_euler_iso_llf(C02, d, eL, eR, h) ; call same(f(1:5), h, .false., .false.)
            call ruth_euler_baro_llf(d, eL, eR, pL, pR, aL, aR, h) ; call same(g(1:5), h, .false., .false.)
         case(RUTH_EULER_SOLVER_HLL)
            call ruth_euler_iso_hll(C02, d, eL, eR, h) ; call same(f(1:5), h, .false., .false.)
            call ruth_euler_baro_hll(d, eL, eR, pL, pR, aL, aR, aRoe, h) ; call same(g(1:5), h, .false., .false.)
         case(RUTH_EULER_SOLVER_HLLC)
            call ruth_euler_iso_hllc(C02, d, eL, eR, h) ; call same(f(1:5), h, .false., .false.)
            call ruth_euler_baro_hllc(d, eL, eR, pL, pR, aL, aR, aRoe, h) ; call same(g(1:5), h, .false., .false.)
         case default
            call nan(f(1:5), .false.) ; call nan(g(1:5), .false.)
         endselect
         ! ideal MHD, GLM, EGLM
         call ruth_mhd_riemann(id, GAMMA, d, qL(1:8), qR(1:8), f(1:8), fa)
         select case(id)
         case(RUTH_MHD_SOLVER_LLF)  ; call ruth_mhd_llf(GAMMA, d, qL(1:8), qR(1:8), g(1:8))
         case(RUTH_MHD_SOLVER_HLL)  ; call ruth_mhd_hll(GAMMA, d, qL(1:8), qR(1:8), g(1:8))
         case(RUTH_MHD_SOLVER_HLLD) ; call ruth_mhd_hlld(GAMMA, d, qL(1:8), qR(1:8), g(1:8), fb)
         endselect
         call check(id, f(1:8), g(1:8), fa, fb)
         call ruth_mhd_glm_riemann(id, CH, GAMMA, d, mL, mR, f, fa)
         select case(id)
         case(RUTH_MHD_SOLVER_LLF)  ; call ruth_mhd_glm_llf(CH, GAMMA, d, mL, mR, g)
         case(RUTH_MHD_SOLVER_HLL)  ; call ruth_mhd_glm_hll(CH, GAMMA, d, mL, mR, g)
         case(RUTH_MHD_SOLVER_HLLD) ; call ruth_mhd_glm_hlld(CH, GAMMA, d, mL, mR, g, fb)
         endselect
         call check(id, f, g, fa, fb)
         call ruth_mhd_eglm_riemann(id, CH, GAMMA, d, xL, xR, f, fa)
         select case(id)
         case(RUTH_MHD_SOLVER_LLF)  ; call ruth_mhd_eglm_llf(CH, GAMMA, d, xL, xR, g)
         case(RUTH_MHD_SOLVER_HLL)  ; call ruth_mhd_eglm_hll(CH, GAMMA, d, xL, xR, g)
         case(RUTH_MHD_SOLVER_HLLD) ; call ruth_mhd_eglm_hlld(CH, GAMMA, d, xL, xR, g, fb)
         endselect
         call check(id, f, g, fa, fb)
         ! barotropic and isothermal MHD
         call ruth_mhd_baro_riemann(id, d, qL(1:8), qR(1:8), pL, pR, aL, aR, f(1:8), fa)
         select case(id)
         case(RUTH_MHD_SOLVER_LLF)  ; call ruth_mhd_baro_llf(d, qL(1:8), qR(1:8), pL, pR, aL, aR, g(1:8))
         case(RUTH_MHD_SOLVER_HLL)  ; call ruth_mhd_baro_hll(d, qL(1:8), qR(1:8), pL, pR, aL, aR, g(1:8))
         case(RUTH_MHD_SOLVER_HLLD) ; call ruth_mhd_baro_hlld(d, qL(1:8), qR(1:8), pL, pR, aL, aR, g(1:8), fb)
         endselect
         call check(id, f(1:8), g(1:8), fa, fb)
         call ruth_mhd_baro_glm_riemann(id, CH, d, mL, mR, pL, pR, aL, aR, f, fa)
         select case(id)
         case(RUTH_MHD_SOLVER_LLF)  ; call ruth_mhd_baro_glm_llf(CH, d, mL, mR, pL, pR, aL, aR, g)
         case(RUTH_MHD_SOLVER_HLL)  ; call ruth_mhd_baro_glm_hll(CH, d, mL, mR, pL, pR, aL, aR, g)
         case(RUTH_MHD_SOLVER_HLLD) ; call ruth_mhd_baro_glm_hlld(CH, d, mL, mR, pL, pR, aL, aR, g, fb)
         endselect
         call check(id, f, g, fa, fb)
         call ruth_mhd_iso_riemann(id, C02, d, qL(1:8), qR(1:8), f(1:8), fa)
         select case(id)
         case(RUTH_MHD_SOLVER_LLF)  ; call ruth_mhd_iso_llf(C02, d, qL(1:8), qR(1:8), g(1:8))
         case(RUTH_MHD_SOLVER_HLL)  ; call ruth_mhd_iso_hll(C02, d, qL(1:8), qR(1:8), g(1:8))
         case(RUTH_MHD_SOLVER_HLLD) ; call ruth_mhd_iso_hlld(C02, d, qL(1:8), qR(1:8), g(1:8), fb)
         endselect
         call check(id, f(1:8), g(1:8), fa, fb)
         call ruth_mhd_iso_glm_riemann(id, CH, C02, d, mL, mR, f, fa)
         select case(id)
         case(RUTH_MHD_SOLVER_LLF)  ; call ruth_mhd_iso_glm_llf(CH, C02, d, mL, mR, g)
         case(RUTH_MHD_SOLVER_HLL)  ; call ruth_mhd_iso_glm_hll(CH, C02, d, mL, mR, g)
         case(RUTH_MHD_SOLVER_HLLD) ; call ruth_mhd_iso_glm_hlld(CH, C02, d, mL, mR, g, fb)
         endselect
         call check(id, f, g, fa, fb)
      enddo
   enddo
   endsubroutine pair

   subroutine check(id, f, g, fa, fb)
   !< The dispatched flux of `id` against the named one, or NaN for an unknown id.
   integer(I4P), intent(in) :: id         !< Solver id.
   real(R_P),    intent(in) :: f(:), g(:) !< Dispatched, named.
   logical,      intent(in) :: fa, fb     !< Their flags.

   if (id >= 1_I4P .and. id <= 3_I4P) then
      call same(f, g, fa, merge(fb, .false., id == 3_I4P))
   else
      call nan(f, fa)
   endif
   endsubroutine check
endprogram ruth_test_dispatch_phase5
