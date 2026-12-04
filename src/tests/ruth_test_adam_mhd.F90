!< RUTH test: MHD LLF, HLL and HLLD are FLUME's, bit for bit, every HLLD branch taken (plan #1, step 5.3).
program ruth_test_adam_mhd
!< RUTH test: MHD LLF, HLL and HLLD are FLUME's, bit for bit, every HLLD branch taken (plan #1, step 5.3).
!<
!< On 10^6 random pairs and in the three directions, `ruth_mhd_llf`, `_hll`, `_hlld` and the dispatcher
!< `ruth_mhd_riemann` against the frozen `mhd_riemann_llf`, `_hll`, `_hlld`: the flux bitwise, HLLD's fallback flag
!< equal on every pair. The branch HLLD takes on each pair is read by `ruth_test_mhd_probe` (FLUME's own decisions), and
!< every branch must be taken by at least one pair: the outer states, the single star, the double star, the HLL
!< fallback, a degenerate star (outer transverse velocity and field) and a zero normal field.
!<
!< Pairs: 7 in 10 generic (density and pressure log-uniform in [0.1, 10], velocity and field components in [-2, 2]);
!< 1 in 10 two equal states with a field `(B_x, B_t, 0)`, `B_x^2 > gamma p`, `B_t ~ 1e-7` (the fast speed is nearly the
!< Alfven speed: a degenerate star in x, where, with `B_t /= 0`, the general star formulas would give other values); 1
!< in 10 with `B_x = 0` on both sides; 1 in 10 a small jump (states within 1 %). R8P,
!< FoBiS-only (frozen modules). With nvfortran `-fast` and ifx, FMA contraction may make values differ by roundoff: the
!< plan's envelope there is 1e-13 relative, and the fallback flags must still be equal.
use adam_flume_mhd_library,         only : mhd_primitive_to_conservative
use adam_flume_mhd_riemann_library, only : mhd_riemann_hll, mhd_riemann_hlld, mhd_riemann_llf
use penf,                           only : I4P, I8P, R8P
use ruth,                           only : RUTH_MHD_SOLVER_HLL, RUTH_MHD_SOLVER_HLLD, RUTH_MHD_SOLVER_LLF, ruth_mhd_hll, &
                                           ruth_mhd_hlld, ruth_mhd_llf, ruth_mhd_riemann
use ruth_test_mhd_probe,            only : hlld_branch
use ruth_test_random,               only : ruth_test_seed
implicit none

integer(I4P), parameter :: N_PAIRS = 1000000_I4P   !< Random pairs.
real(R8P),    parameter :: GAMMA = 5._R8P / 3._R8P !< Specific heats ratio.
character(*), parameter :: BRANCH_NAMES(7) = ['left state   ', 'right state  ', 'HLL fallback ', 'single star  ', &
                                               'double star  ', 'degenerate   ', 'B_n = 0      '] !< Branch names.
integer(I8P)            :: compared, differing     !< Values compared, differing bitwise.
integer(I8P)            :: flags_bad               !< Fallback flags differing.
integer(I8P)            :: taken(7)                !< Pairs taking each branch.
real(R8P)               :: worst                   !< Largest relative difference (envelope of FMA compilers).
integer(I4P)            :: n, b                    !< Counters.

call ruth_test_seed('ruth_test_adam_mhd')
compared = 0_I8P ; differing = 0_I8P ; flags_bad = 0_I8P ; taken = 0_I8P ; worst = 0._R8P
do n=1, N_PAIRS
   call pair
enddo
print '(A,ES10.2)', '# largest relative difference: ', worst
do b=1, size(taken)
   print '(A,A,I0)', '# HLLD branch ', BRANCH_NAMES(b), taken(b)
enddo
if (flags_bad > 0_I8P) then
   print '(A,I0,A)', 'ruth_test_adam_mhd: ', flags_bad, ' fallback flags differ'
   error stop 1
endif
if (any(taken == 0_I8P)) then
   print '(A)', 'ruth_test_adam_mhd: an HLLD branch was never taken'
   error stop 1
endif
if (differing > 0_I8P) then
   print '(A,I0,A,I0,A)', 'ruth_test_adam_mhd: ', differing, ' of ', compared, ' values differ bitwise'
#if defined __GFORTRAN__
   error stop 1
#else
   if (worst > 1.e-13_R8P) error stop 1 ! FMA contraction: the envelope of the plan
#endif
endif
print '(A,I0,A)', 'ruth_test_adam_mhd: ok (', compared, ' values)'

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

   subroutine state(x, q)
   !< A random state from deviates.
   real(R8P), intent(in)  :: x(:) !< Deviates.
   real(R8P), intent(out) :: q(8) !< Conservative variables.

   call mhd_primitive_to_conservative(GAMMA, 10._R8P**(2._R8P * x(1) - 1._R8P), 4._R8P * x(3) - 2._R8P,           &
                                      4._R8P * x(4) - 2._R8P, 4._R8P * x(5) - 2._R8P, 10._R8P**(2._R8P * x(2) - 1._R8P), &
                                      4._R8P * x(6) - 2._R8P, 4._R8P * x(7) - 2._R8P, 4._R8P * x(8) - 2._R8P, q)
   endsubroutine state

   subroutine pair
   !< One random pair, the three solvers and the dispatcher against FLUME, the three directions.
   real(R8P)    :: x(18), qL(8), qR(8), f(8), ff(8), r, p, bx, s  !< Deviates, states, fluxes, primitives.
   logical      :: fb, fbf, degenerate, bn_zero                   !< Fallback flags, branch flags.
   integer(I4P) :: d, branch                                      !< Direction, branch.

   call random_number(x)
   call state(x(1:8), qL)
   call state(x(9:16), qR)
   if (x(17) < 0.1_R8P) then ! equal states, (B_x, ~1e-7, 0) with B_x^2 > gamma p: a degenerate star in x
      r = 10._R8P**(2._R8P * x(1) - 1._R8P)
      p = 10._R8P**(2._R8P * x(2) - 1._R8P)
      bx = sqrt(GAMMA * p) * (1.5_R8P + x(6))
      call mhd_primitive_to_conservative(GAMMA, r, 0.2_R8P * x(3), 0.1_R8P, -0.1_R8P, p, bx, &
                                         1.e-7_R8P * (1._R8P + x(7)), 0._R8P, qL)
      qR = qL
   elseif (x(17) < 0.2_R8P) then ! no normal field in x
      qL(6) = 0._R8P
      qR(6) = 0._R8P
   elseif (x(17) < 0.3_R8P) then ! a small jump
      s = 1._R8P + 0.01_R8P * (2._R8P * x(18) - 1._R8P)
      qR = qL * s
   endif
   do d=1, 3
      call ruth_mhd_llf(GAMMA, d, qL, qR, f) ; call mhd_riemann_llf(GAMMA, d, qL, qR, ff) ; call compare(f, ff)
      call ruth_mhd_riemann(RUTH_MHD_SOLVER_LLF, GAMMA, d, qL, qR, f, fb) ; call compare(f, ff)
      if (fb) flags_bad = flags_bad + 1_I8P
      call ruth_mhd_hll(GAMMA, d, qL, qR, f) ; call mhd_riemann_hll(GAMMA, d, qL, qR, ff) ; call compare(f, ff)
      call ruth_mhd_riemann(RUTH_MHD_SOLVER_HLL, GAMMA, d, qL, qR, f, fb) ; call compare(f, ff)
      if (fb) flags_bad = flags_bad + 1_I8P
      call ruth_mhd_hlld(GAMMA, d, qL, qR, f, fb) ; call mhd_riemann_hlld(GAMMA, d, qL, qR, ff, fbf) ; call compare(f, ff)
      if (fb .neqv. fbf) flags_bad = flags_bad + 1_I8P
      call ruth_mhd_riemann(RUTH_MHD_SOLVER_HLLD, GAMMA, d, qL, qR, f, fb) ; call compare(f, ff)
      if (fb .neqv. fbf) flags_bad = flags_bad + 1_I8P
      call hlld_branch(GAMMA, d, qL, qR, branch, degenerate, bn_zero)
      if ((branch == 3_I4P) .neqv. fbf) flags_bad = flags_bad + 1_I8P ! the probe agrees with FLUME's flag
      taken(branch) = taken(branch) + 1_I8P
      if (degenerate .and. branch > 3_I4P) taken(6) = taken(6) + 1_I8P
      if (bn_zero .and. branch > 3_I4P) taken(7) = taken(7) + 1_I8P
   enddo
   endsubroutine pair
endprogram ruth_test_adam_mhd
