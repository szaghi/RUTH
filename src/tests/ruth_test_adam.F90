!< RUTH test: LLF, HLL and HLLC are FLUME's, bit for bit (plan #1, step 3.2; decision D2).
program ruth_test_adam
!< RUTH test: LLF, HLL and HLLC are FLUME's, bit for bit (plan #1, step 3.2; decision D2).
!<
!< On 10^6 random pairs of admissible states for each width FLUME instantiates (5, 6, 9, 10) and in the three
!< directions, each of RUTH's entry points against the frozen FLUME kernel of that width, and its `_waves` twin and its
!< `_speeds` core (fed the twin's speeds) against the entry point. The entry points select the instance of the width
!< (step 3.8); the run-time-width body (`ruth_euler_solvers_any`, the default of any other width) is compared with FLUME
!< too, so both builds of the one body are held to it. States: density and pressure log-uniform in
!< [0.1, 10], velocities in [-2, 2] (subsonic and supersonic faces, every branch). R8P, FoBiS-only. With nvfortran
!< `-fast` and ifx, FMA contraction may make values differ by roundoff: the plan's envelope there is 1e-13 relative.
use adam_flume_euler_library,       only : f5_llf=>compute_riemann_llf, f5_hll=>compute_riemann_hll,                 &
                                           f5_hllc=>compute_riemann_hllc
use adam_flume_euler_de_library,    only : f6_llf=>compute_riemann_llf, f6_hll=>compute_riemann_hll,                 &
                                           f6_hllc=>compute_riemann_hllc
use adam_flume_euler_ps_library,    only : f9_llf=>compute_riemann_llf, f9_hll=>compute_riemann_hll,                 &
                                           f9_hllc=>compute_riemann_hllc
use adam_flume_euler_de_ps_library, only : f10_llf=>compute_riemann_llf, f10_hll=>compute_riemann_hll,               &
                                           f10_hllc=>compute_riemann_hllc
use penf,                           only : I4P, I8P, R8P
use ruth,                           only : ruth_euler_conservative_to_auxiliary, ruth_euler_hll,                     &
                                           ruth_euler_hll_speeds, ruth_euler_hll_waves, ruth_euler_hllc,           &
                                           ruth_euler_hllc_speeds, ruth_euler_hllc_waves, ruth_euler_llf,          &
                                           ruth_euler_llf_speeds, ruth_euler_llf_waves
use ruth_euler_solvers_any,         only : ruth_euler_hll_any, ruth_euler_hllc_any, ruth_euler_llf_any
use ruth_test_random,     only : ruth_test_seed
implicit none

real(R8P),    parameter :: GAMMA = 1.4_R8P       !< Specific heats ratio.
integer(I4P), parameter :: N_PAIRS = 1000000_I4P !< Random pairs per width.
integer(I4P), parameter :: WIDTHS(4) = [5_I4P, 6_I4P, 9_I4P, 10_I4P] !< FLUME's widths.
integer(I8P)            :: compared, differing   !< Values compared, differing bitwise.
real(R8P)               :: worst                 !< Largest relative difference (envelope of FMA compilers).
integer(I4P)            :: w                     !< Counter.

call ruth_test_seed('ruth_test_adam')
compared = 0_I8P ; differing = 0_I8P ; worst = 0._R8P
do w=1, size(WIDTHS)
   call width(WIDTHS(w))
enddo
print '(A,ES10.2)', '# largest relative difference: ', worst
if (differing > 0_I8P) then
   print '(A,I0,A,I0,A)', 'ruth_test_adam: ', differing, ' of ', compared, ' values differ bitwise'
#if defined __GFORTRAN__
   error stop 1
#else
   if (worst > 1.e-13_R8P) error stop 1 ! FMA contraction: the envelope of the plan
#endif
endif
print '(A,I0,A)', 'ruth_test_adam: ok (', compared, ' values)'

contains
   subroutine compare(a, b)
   !< Count the values of `a` that differ bitwise from `b`, and the largest relative difference.
   real(R8P), intent(in) :: a(:), b(:) !< RUTH's, FLUME's.
   integer(I4P)          :: i          !< Counter.

   do i=1, size(a)
      compared = compared + 1_I8P
      if (transfer(a(i), 0_I8P) /= transfer(b(i), 0_I8P)) then
         differing = differing + 1_I8P
         worst = max(worst, abs(a(i) - b(i)) / max(maxval(abs(b)), tiny(1._R8P)))
      endif
   enddo
   endsubroutine compare

   subroutine state(x, nv, q)
   !< A random admissible state from deviates.
   real(R8P),    intent(in)  :: x(:)  !< Deviates.
   integer(I4P), intent(in)  :: nv    !< Conservative variables.
   real(R8P),    intent(out) :: q(nv) !< Conservative variables.
   real(R8P)                 :: r, p  !< Density, pressure.

   r = 10._R8P**(2._R8P * x(1) - 1._R8P)
   p = 10._R8P**(2._R8P * x(2) - 1._R8P)
   q(1) = r
   q(2:4) = r * (4._R8P * x(3:5) - 2._R8P)
   q(5) = p / (GAMMA - 1._R8P) + 0.5_R8P * (q(2)**2 + q(3)**2 + q(4)**2) / r
   if (nv > 5) q(6:nv) = r * (0.1_R8P + 0.9_R8P * x(6:nv))
   endsubroutine state

   subroutine width(nv)
   !< One width: the three solvers, their twins and cores, against FLUME.
   integer(I4P), intent(in) :: nv                                   !< Conservative variables.
   real(R8P)                :: x(20), qL(nv), qR(nv), qaL(nv+3), qaR(nv+3) !< Deviates, states.
   real(R8P)                :: f(nv), ff(nv), fw(nv), fs(nv), fa(nv) !< RUTH's, FLUME's, twin's, core's, any width's.
   real(R8P)                :: s, sL, sR, sM, sMc                    !< Speeds.
   integer(I4P)             :: n, d                                  !< Counters.

   do n=1, N_PAIRS
      call random_number(x)
      call state(x(1:10), nv, qL)
      call state(x(11:20), nv, qR)
      call ruth_euler_conservative_to_auxiliary(nv, GAMMA, 1._R8P, qL, qaL)
      call ruth_euler_conservative_to_auxiliary(nv, GAMMA, 1._R8P, qR, qaR)
      do d=1, 3
         ! LLF
         call ruth_euler_llf(nv, GAMMA, d, qL, qR, f)
         select case(nv)
         case(5) ; call f5_llf(GAMMA, d, qL, qR, ff)
         case(6) ; call f6_llf(GAMMA, d, qL, qR, ff)
         case(9) ; call f9_llf(GAMMA, d, qL, qR, ff)
         case default ; call f10_llf(GAMMA, d, qL, qR, ff)
         endselect
         call compare(f, ff)
         call ruth_euler_llf_any(nv, GAMMA, d, qL, qR, fa) ; call compare(fa, ff)
         call ruth_euler_llf_waves(nv, GAMMA, d, qL, qR, fw, s)
         call ruth_euler_llf_speeds(nv, d, qL, qaL, qR, qaR, s, fs)
         call compare(fw, f) ; call compare(fs, f)
         ! HLL
         call ruth_euler_hll(nv, GAMMA, d, qL, qR, f)
         select case(nv)
         case(5) ; call f5_hll(GAMMA, d, qL, qR, ff)
         case(6) ; call f6_hll(GAMMA, d, qL, qR, ff)
         case(9) ; call f9_hll(GAMMA, d, qL, qR, ff)
         case default ; call f10_hll(GAMMA, d, qL, qR, ff)
         endselect
         call compare(f, ff)
         call ruth_euler_hll_any(nv, GAMMA, d, qL, qR, fa) ; call compare(fa, ff)
         call ruth_euler_hll_waves(nv, GAMMA, d, qL, qR, fw, sL, sR)
         call ruth_euler_hll_speeds(nv, d, qL, qaL, qR, qaR, sL, sR, fs)
         call compare(fw, f) ; call compare(fs, f)
         ! HLLC
         call ruth_euler_hllc(nv, GAMMA, d, qL, qR, f)
         select case(nv)
         case(5) ; call f5_hllc(GAMMA, d, qL, qR, ff)
         case(6) ; call f6_hllc(GAMMA, d, qL, qR, ff)
         case(9) ; call f9_hllc(GAMMA, d, qL, qR, ff)
         case default ; call f10_hllc(GAMMA, d, qL, qR, ff)
         endselect
         call compare(f, ff)
         call ruth_euler_hllc_any(nv, GAMMA, d, qL, qR, fa) ; call compare(fa, ff)
         call ruth_euler_hllc_waves(nv, GAMMA, d, qL, qR, fw, sL, sR, sM)
         call ruth_euler_hllc_speeds(nv, d, qL, qaL, qR, qaR, sL, sR, fs, sMc)
         call compare(fw, f) ; call compare(fs, f) ; call compare([sMc], [sM])
      enddo
   enddo
   endsubroutine width
endprogram ruth_test_adam
