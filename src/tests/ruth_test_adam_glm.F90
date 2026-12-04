!< RUTH test: the GLM and EGLM solvers and the Wu backbone are FLUME's, bit for bit (plan #1, step 5.4).
program ruth_test_adam_glm
!< RUTH test: the GLM and EGLM solvers and the Wu backbone are FLUME's, bit for bit (plan #1, step 5.4).
!<
!< 1. On 10^6 random pairs and in the three directions, the eight routines against the frozen ones: `ruth_mhd_glm_llf`,
!<    `_hll`, `_hlld` (`mhd_glm_riemann_*`), `ruth_mhd_eglm_llf`, `_hll`, `_hlld` (`mhd_eglm_riemann_*`),
!<    `ruth_mhd_backbone_flux` and `ruth_mhd_eglm_backbone_flux`; HLLD's fallback flag equal on every pair; the GLM and
!<    EGLM dispatchers against the named solvers.
!< 2. Two equal states give the physical flux (`ruth_mhd_glm_flux`, `ruth_mhd_eglm_flux`, `ruth_mhd_flux` for the
!<    backbone) to 1e-12 relative, every routine, on 10^5 states.
!<
!< States: density and pressure log-uniform in [0.1, 10], velocity and field components in [-2, 2], `psi` in [-1, 1],
!< the cleaning speed in [0.5, 4]. R8P, FoBiS-only (frozen modules). With nvfortran `-fast` and ifx, FMA contraction may
!< make values differ by roundoff: the plan's envelope there is 1e-13 relative.
use adam_flume_mhd_library,         only : mhd_primitive_to_conservative
use adam_flume_mhd_riemann_library, only : mhd_backbone_flux, mhd_eglm_backbone_flux, mhd_eglm_riemann_hll,           &
                                           mhd_eglm_riemann_hlld, mhd_eglm_riemann_llf, mhd_glm_riemann_hll,        &
                                           mhd_glm_riemann_hlld, mhd_glm_riemann_llf
use penf,                           only : I4P, I8P, R8P
use ruth,                           only : RUTH_MHD_SOLVER_HLL, RUTH_MHD_SOLVER_HLLD, RUTH_MHD_SOLVER_LLF,               &
                                           ruth_mhd_backbone_flux, ruth_mhd_conservative_to_auxiliary,              &
                                           ruth_mhd_eglm_backbone_flux, ruth_mhd_eglm_conservative_to_auxiliary,    &
                                           ruth_mhd_eglm_flux, ruth_mhd_eglm_hll, ruth_mhd_eglm_hlld,               &
                                           ruth_mhd_eglm_llf, ruth_mhd_eglm_riemann, ruth_mhd_flux,                 &
                                           ruth_mhd_glm_flux, ruth_mhd_glm_hll, ruth_mhd_glm_hlld, ruth_mhd_glm_llf, &
                                           ruth_mhd_glm_riemann
use ruth_test_random,               only : ruth_test_seed
implicit none

integer(I4P), parameter :: N_PAIRS = 1000000_I4P   !< Random pairs.
integer(I4P), parameter :: N_EQUAL = 100000_I4P    !< Random equal pairs.
real(R8P),    parameter :: GAMMA = 5._R8P / 3._R8P !< Specific heats ratio.
real(R8P),    parameter :: TOL_EQUAL = 1.e-12_R8P  !< Equal states: relative distance from the physical flux.
integer(I8P)            :: compared, differing     !< Values compared, differing bitwise.
integer(I8P)            :: flags_bad, routines_bad(8) !< Fallback flags differing; differing values per routine.
real(R8P)               :: worst, worst_equal      !< Largest relative differences.
integer(I4P)            :: n                       !< Counter.

call ruth_test_seed('ruth_test_adam_glm')
compared = 0_I8P ; differing = 0_I8P ; flags_bad = 0_I8P ; routines_bad = 0_I8P ; worst = 0._R8P ; worst_equal = 0._R8P
do n=1, N_PAIRS
   call pair
enddo
do n=1, N_EQUAL
   call equal_pair
enddo
print '(A,ES10.2)', '# largest relative difference from FLUME: ', worst
print '(A,ES10.2)', '# equal states, largest relative distance from the physical flux: ', worst_equal
print '(A,8(1X,I0))', '# differing values per routine (glm llf hll hlld, eglm llf hll hlld, backbones):', routines_bad
if (flags_bad > 0_I8P) then
   print '(A,I0,A)', 'ruth_test_adam_glm: ', flags_bad, ' fallback flags differ'
   error stop 1
endif
if (worst_equal > TOL_EQUAL) then
   print '(A)', 'ruth_test_adam_glm: equal states do not give the physical flux'
   error stop 1
endif
if (differing > 0_I8P) then
   print '(A,I0,A,I0,A)', 'ruth_test_adam_glm: ', differing, ' of ', compared, ' values differ bitwise'
#if defined __GFORTRAN__
   error stop 1
#else
   if (worst > 1.e-13_R8P) error stop 1 ! FMA contraction: the envelope of the plan
#endif
endif
print '(A,I0,A)', 'ruth_test_adam_glm: ok (8 of 8 routines, ', compared, ' values)'

contains
   subroutine compare(r, a, b)
   !< Count the values of `a` that differ bitwise from `b`, per routine `r`, and the largest relative difference.
   integer(I4P), intent(in) :: r          !< Routine.
   real(R8P),    intent(in) :: a(:), b(:) !< RUTH's, FLUME's.
   integer(I4P)             :: i          !< Counter.

   do i=1, size(a)
      compared = compared + 1_I8P
      if (transfer(a(i), 0_I8P) /= transfer(b(i), 0_I8P)) then
         differing = differing + 1_I8P
         if (r > 0_I4P) routines_bad(r) = routines_bad(r) + 1_I8P
         worst = max(worst, abs(a(i) - b(i)) / max(maxval(abs(b)), tiny(1._R8P)))
      endif
   enddo
   endsubroutine compare

   subroutine near(a, b)
   !< The largest relative distance of `a` from `b`.
   real(R8P), intent(in) :: a(:), b(:) !< Flux, physical flux.

   worst_equal = max(worst_equal, maxval(abs(a - b)) / max(maxval(abs(b)), tiny(1._R8P)))
   endsubroutine near

   subroutine state(x, q)
   !< A random GLM state from deviates (`psi` last).
   real(R8P), intent(in)  :: x(:) !< Deviates.
   real(R8P), intent(out) :: q(9) !< Conservative variables.

   call mhd_primitive_to_conservative(GAMMA, 10._R8P**(2._R8P * x(1) - 1._R8P), 4._R8P * x(3) - 2._R8P,           &
                                      4._R8P * x(4) - 2._R8P, 4._R8P * x(5) - 2._R8P, 10._R8P**(2._R8P * x(2) - 1._R8P), &
                                      4._R8P * x(6) - 2._R8P, 4._R8P * x(7) - 2._R8P, 4._R8P * x(8) - 2._R8P, q(1:8))
   q(9) = 2._R8P * x(9) - 1._R8P
   endsubroutine state

   pure function eglm(q) result(qe)
   !< The EGLM state of a GLM one: `psi^2 / 2` added to the energy.
   real(R8P), intent(in) :: q(9)  !< GLM state.
   real(R8P)             :: qe(9) !< EGLM state.

   qe = q
   qe(5) = q(5) + 0.5_R8P * q(9)**2
   endfunction eglm

   subroutine pair
   !< One random pair: the eight routines and the two dispatchers against FLUME, the three directions.
   real(R8P)    :: x(19), qL(9), qR(9), eL(9), eR(9), ch, f(9), ff(9) !< Deviates, states, speed, fluxes.
   logical      :: fb, fbf                                           !< Fallback flags.
   integer(I4P) :: d                                                 !< Direction.

   call random_number(x)
   call state(x(1:9), qL)
   call state(x(10:18), qR)
   eL = eglm(qL) ; eR = eglm(qR)
   ch = 0.5_R8P + 3.5_R8P * x(19)
   do d=1, 3
      call ruth_mhd_glm_llf(ch, GAMMA, d, qL, qR, f) ; call mhd_glm_riemann_llf(ch, GAMMA, d, qL, qR, ff)
      call compare(1_I4P, f, ff)
      call ruth_mhd_glm_riemann(RUTH_MHD_SOLVER_LLF, ch, GAMMA, d, qL, qR, f, fb) ; call compare(0_I4P, f, ff)
      if (fb) flags_bad = flags_bad + 1_I8P
      call ruth_mhd_glm_hll(ch, GAMMA, d, qL, qR, f) ; call mhd_glm_riemann_hll(ch, GAMMA, d, qL, qR, ff)
      call compare(2_I4P, f, ff)
      call ruth_mhd_glm_riemann(RUTH_MHD_SOLVER_HLL, ch, GAMMA, d, qL, qR, f, fb) ; call compare(0_I4P, f, ff)
      if (fb) flags_bad = flags_bad + 1_I8P
      call ruth_mhd_glm_hlld(ch, GAMMA, d, qL, qR, f, fb) ; call mhd_glm_riemann_hlld(ch, GAMMA, d, qL, qR, ff, fbf)
      call compare(3_I4P, f, ff)
      if (fb .neqv. fbf) flags_bad = flags_bad + 1_I8P
      call ruth_mhd_glm_riemann(RUTH_MHD_SOLVER_HLLD, ch, GAMMA, d, qL, qR, f, fb) ; call compare(0_I4P, f, ff)
      if (fb .neqv. fbf) flags_bad = flags_bad + 1_I8P
      call ruth_mhd_eglm_llf(ch, GAMMA, d, eL, eR, f) ; call mhd_eglm_riemann_llf(ch, GAMMA, d, eL, eR, ff)
      call compare(4_I4P, f, ff)
      call ruth_mhd_eglm_riemann(RUTH_MHD_SOLVER_LLF, ch, GAMMA, d, eL, eR, f, fb) ; call compare(0_I4P, f, ff)
      if (fb) flags_bad = flags_bad + 1_I8P
      call ruth_mhd_eglm_hll(ch, GAMMA, d, eL, eR, f) ; call mhd_eglm_riemann_hll(ch, GAMMA, d, eL, eR, ff)
      call compare(5_I4P, f, ff)
      call ruth_mhd_eglm_riemann(RUTH_MHD_SOLVER_HLL, ch, GAMMA, d, eL, eR, f, fb) ; call compare(0_I4P, f, ff)
      if (fb) flags_bad = flags_bad + 1_I8P
      call ruth_mhd_eglm_hlld(ch, GAMMA, d, eL, eR, f, fb) ; call mhd_eglm_riemann_hlld(ch, GAMMA, d, eL, eR, ff, fbf)
      call compare(6_I4P, f, ff)
      if (fb .neqv. fbf) flags_bad = flags_bad + 1_I8P
      call ruth_mhd_eglm_riemann(RUTH_MHD_SOLVER_HLLD, ch, GAMMA, d, eL, eR, f, fb) ; call compare(0_I4P, f, ff)
      if (fb .neqv. fbf) flags_bad = flags_bad + 1_I8P
      call ruth_mhd_backbone_flux(GAMMA, d, qL(1:8), qR(1:8), f(1:8))
      call mhd_backbone_flux(GAMMA, d, qL(1:8), qR(1:8), ff(1:8)) ; call compare(7_I4P, f(1:8), ff(1:8))
      call ruth_mhd_eglm_backbone_flux(ch, GAMMA, d, eL, eR, f) ; call mhd_eglm_backbone_flux(ch, GAMMA, d, eL, eR, ff)
      call compare(8_I4P, f, ff)
   enddo
   endsubroutine pair

   subroutine equal_pair
   !< Two equal states: every routine gives the physical flux, the three directions.
   real(R8P)    :: x(19), q(9), e(9), qa(11), ch, f(9), fp(9) !< Deviates, states, speed, fluxes.
   logical      :: fb                                         !< Fallback flag.
   integer(I4P) :: d                                          !< Direction.

   call random_number(x)
   call state(x(1:9), q)
   e = eglm(q)
   ch = 0.5_R8P + 3.5_R8P * x(19)
   do d=1, 3
      call ruth_mhd_conservative_to_auxiliary(GAMMA, 1._R8P, q(1:8), qa)
      call ruth_mhd_glm_flux(ch, d, q, qa, fp)
      call ruth_mhd_glm_llf(ch, GAMMA, d, q, q, f) ; call near(f, fp)
      call ruth_mhd_glm_hll(ch, GAMMA, d, q, q, f) ; call near(f, fp)
      call ruth_mhd_glm_hlld(ch, GAMMA, d, q, q, f, fb) ; call near(f, fp)
      call ruth_mhd_flux(d, q(1:8), qa, fp(1:8))
      call ruth_mhd_backbone_flux(GAMMA, d, q(1:8), q(1:8), f(1:8)) ; call near(f(1:8), fp(1:8))
      call ruth_mhd_eglm_conservative_to_auxiliary(GAMMA, 1._R8P, e, qa)
      call ruth_mhd_eglm_flux(ch, d, e, qa, fp)
      call ruth_mhd_eglm_llf(ch, GAMMA, d, e, e, f) ; call near(f, fp)
      call ruth_mhd_eglm_hll(ch, GAMMA, d, e, e, f) ; call near(f, fp)
      call ruth_mhd_eglm_hlld(ch, GAMMA, d, e, e, f, fb) ; call near(f, fp)
      call ruth_mhd_eglm_backbone_flux(ch, GAMMA, d, e, e, f) ; call near(f, fp)
   enddo
   endsubroutine equal_pair
endprogram ruth_test_adam_glm
