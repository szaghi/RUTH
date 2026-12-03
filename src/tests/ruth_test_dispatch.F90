!< RUTH test: the Euler dispatcher returns its solver's flux, bit for bit (plan #1, step 3.3).
program ruth_test_dispatch
!< RUTH test: the Euler dispatcher returns its solver's flux, bit for bit (plan #1, step 3.3).
!<
!< On 10,000 random pairs, nv = 5, 6, 7, 9 and 10 (each instance of step 3.8 and the run-time body), three
!< directions: every id gives its entry point's flux bitwise (3 of 3 solvers); an unknown id (0, 4, -1) gives a flux
!< that is NaN in every component.
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use penf,                 only : I4P, I8P, R8P
use ruth,                 only : R_P, RUTH_EULER_SOLVER_HLL, RUTH_EULER_SOLVER_HLLC, RUTH_EULER_SOLVER_LLF,         &
                                 ruth_euler_hll, ruth_euler_hllc, ruth_euler_llf, ruth_euler_riemann
use ruth_test_random,     only : ruth_test_seed
implicit none

real(R_P)    :: x(20), qL(10), qR(10), f(10), g(10) !< Deviates, states, fluxes.
integer(I8P) :: differing(3)                         !< Values differing bitwise, per solver.
integer,      parameter :: IK = merge(I8P, I4P, R_P == R8P) !< The integer kind of R_P's size: a transfer to
                                                       !< a wider integer leaves bytes processor-dependent.
logical      :: unknown_nan                          !< Unknown ids give NaN.
integer(I4P) :: n, d, w, nv, k, bad                  !< Counters, width.
integer(I4P), parameter :: UNKNOWN(3) = [0_I4P, 4_I4P, -1_I4P] !< Ids no solver has.
integer(I4P), parameter :: WIDTHS(5) = [5_I4P, 6_I4P, 7_I4P, 9_I4P, 10_I4P] !< The instances' widths and one other.

call ruth_test_seed('ruth_test_dispatch')
differing = 0_I8P
unknown_nan = .true.
do w=1, size(WIDTHS)
   nv = WIDTHS(w)
   do n=1, 10000
      call random_number(x)
      call state(x(1:10), nv, qL(1:nv))
      call state(x(11:20), nv, qR(1:nv))
      do d=1, 3
         call ruth_euler_riemann(RUTH_EULER_SOLVER_LLF, nv, 1.4_R_P, d, qL(1:nv), qR(1:nv), f(1:nv))
         call ruth_euler_llf(nv, 1.4_R_P, d, qL(1:nv), qR(1:nv), g(1:nv))
         differing(1) = differing(1) + count(transfer(f(1:nv), [0_IK]) /= transfer(g(1:nv), [0_IK]))
         call ruth_euler_riemann(RUTH_EULER_SOLVER_HLL, nv, 1.4_R_P, d, qL(1:nv), qR(1:nv), f(1:nv))
         call ruth_euler_hll(nv, 1.4_R_P, d, qL(1:nv), qR(1:nv), g(1:nv))
         differing(2) = differing(2) + count(transfer(f(1:nv), [0_IK]) /= transfer(g(1:nv), [0_IK]))
         call ruth_euler_riemann(RUTH_EULER_SOLVER_HLLC, nv, 1.4_R_P, d, qL(1:nv), qR(1:nv), f(1:nv))
         call ruth_euler_hllc(nv, 1.4_R_P, d, qL(1:nv), qR(1:nv), g(1:nv))
         differing(3) = differing(3) + count(transfer(f(1:nv), [0_IK]) /= transfer(g(1:nv), [0_IK]))
         do k=1, 3
            call ruth_euler_riemann(UNKNOWN(k), nv, 1.4_R_P, d, qL(1:nv), qR(1:nv), f(1:nv))
            unknown_nan = unknown_nan .and. all(ieee_is_nan(f(1:nv)))
         enddo
      enddo
   enddo
enddo
bad = count(differing > 0_I8P)
print '(A,3I6,A,L1)', '# values differing bitwise (llf, hll, hllc): ', differing, '; unknown ids NaN: ', unknown_nan
if (bad > 0 .or. .not.unknown_nan) then
   print '(A,I0,A)', 'ruth_test_dispatch: ', 3 - bad, ' of 3 solvers bitwise; unknown id check failed or not'
   error stop 1
endif
print '(A)', 'ruth_test_dispatch: ok (3 of 3 solvers bitwise, unknown ids NaN)'

contains
   subroutine state(x, nv, q)
   !< A random admissible state from deviates.
   real(R_P),    intent(in)  :: x(10)  !< Deviates.
   integer(I4P), intent(in)  :: nv     !< Conservative variables.
   real(R_P),    intent(out) :: q(nv)  !< Conservative variables.
   real(R_P)                 :: r, p   !< Density, pressure.

   r = 10._R_P**(2._R_P * x(1) - 1._R_P)
   p = 10._R_P**(2._R_P * x(2) - 1._R_P)
   q(1) = r
   q(2:4) = r * (4._R_P * x(3:5) - 2._R_P)
   q(5) = p / (0.4_R_P) + 0.5_R_P * (q(2)**2 + q(3)**2 + q(4)**2) / r
   if (nv > 5) q(6:nv) = r * (0.1_R_P + 0.9_R_P * x(6:nv))
   endsubroutine state
endprogram ruth_test_dispatch
