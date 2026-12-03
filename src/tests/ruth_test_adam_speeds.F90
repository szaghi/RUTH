!< RUTH test: Einfeldt's speeds are FLUME's, bit for bit (plan #1, step 3.1).
program ruth_test_adam_speeds
!< RUTH test: Einfeldt's speeds are FLUME's, bit for bit (plan #1, step 3.1).
!<
!< On 10^6 random pairs of admissible states, widths 5 and 10, three directions, `ruth_euler_speeds_einfeldt` against
!< FLUME's private `compute_einfeldt_speeds`, opened by `ruth_test_flume_open5`/`10` around the frozen body. R8P,
!< FoBiS-only.
use penf,                   only : I4P, I8P, R8P
use ruth,                   only : ruth_euler_conservative_to_auxiliary, ruth_euler_speeds_einfeldt
use ruth_test_flume_open5,  only : f5_speeds=>compute_einfeldt_speeds
use ruth_test_flume_open10, only : f10_speeds=>compute_einfeldt_speeds
use ruth_test_random,     only : ruth_test_seed
implicit none

real(R8P),    parameter :: GAMMA = 1.4_R8P   !< Specific heats ratio.
integer(I4P), parameter :: N_PAIRS = 1000000_I4P !< Random pairs per width.
real(R8P)               :: x(20), qL(10), qR(10), qaL(13), qaR(13), sL, sR, fL, fR !< Deviates, states, speeds.
integer(I8P)            :: compared, differing !< Values compared, differing bitwise.
integer(I4P)            :: n, d, w, nv         !< Counters, width.

call ruth_test_seed('ruth_test_adam_speeds')
compared = 0_I8P
differing = 0_I8P
do w=1, 2
   nv = merge(5_I4P, 10_I4P, w == 1)
   do n=1, N_PAIRS
      call random_number(x)
      call state(x(1:10), qL(1:nv), nv)
      call state(x(11:20), qR(1:nv), nv)
      call ruth_euler_conservative_to_auxiliary(nv, GAMMA, 1._R8P, qL(1:nv), qaL(1:nv+3))
      call ruth_euler_conservative_to_auxiliary(nv, GAMMA, 1._R8P, qR(1:nv), qaR(1:nv+3))
      do d=1, 3
         call ruth_euler_speeds_einfeldt(nv, GAMMA, d, qaL(1:nv+3), qaR(1:nv+3), sL, sR)
         if (nv == 5_I4P) then
            call f5_speeds(GAMMA, d, qaL(1:8), qaR(1:8), fL, fR)
         else
            call f10_speeds(GAMMA, d, qaL(1:13), qaR(1:13), fL, fR)
         endif
         compared = compared + 2_I8P
         if (transfer(sL, 0_I8P) /= transfer(fL, 0_I8P)) differing = differing + 1_I8P
         if (transfer(sR, 0_I8P) /= transfer(fR, 0_I8P)) differing = differing + 1_I8P
      enddo
   enddo
enddo
if (differing > 0_I8P) then
   print '(A,I0,A,I0,A)', 'ruth_test_adam_speeds: ', differing, ' of ', compared, ' values differ bitwise'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_adam_speeds: ok (0 of ', compared, ' values differ bitwise)'

contains
   subroutine state(x, q, nv)
   !< A random admissible state from deviates.
   real(R8P),    intent(in)  :: x(10)  !< Deviates.
   integer(I4P), intent(in)  :: nv     !< Conservative variables.
   real(R8P),    intent(out) :: q(nv)  !< Conservative variables.
   real(R8P)                 :: r, p   !< Density, pressure.

   r = 10._R8P**(2._R8P * x(1) - 1._R8P)
   p = 10._R8P**(2._R8P * x(2) - 1._R8P)
   q(1) = r
   q(2:4) = r * (4._R8P * x(3:5) - 2._R8P)
   q(5) = p / (GAMMA - 1._R8P) + 0.5_R8P * (q(2)**2 + q(3)**2 + q(4)**2) / r
   if (nv > 5) q(6:nv) = r * (0.1_R8P + 0.9_R8P * x(6:nv))
   endsubroutine state
endprogram ruth_test_adam_speeds
