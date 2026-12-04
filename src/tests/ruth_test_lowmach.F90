!< RUTH test: the low-Mach corrections of HLLC scale their momentum dissipation with the Mach number (plan #1, 6.3).
program ruth_test_lowmach
!< RUTH test: the low-Mach corrections of HLLC scale their momentum dissipation with the Mach number (plan #1, 6.3).
!<
!< Two states of the same density (1) and pressure (1/gamma, sound speed 1), moving along the normal at
!< `u = M (1 -+ 0.01)`: a fixed relative velocity jump. The normal-momentum dissipation of a flux is
!< `D = |F_m - (f_mL + f_mR)/2|`, relative to `rho a |u_R - u_L|`. Measured at nine Mach numbers from 1e-1 to 1e-3 (log
!< spaced), three directions, and fitted in log-log by least squares:
!<
!< 1. Thornber et al.'s and Chen et al.'s corrected fluxes: slope within 0.1 of 1 (the dissipation falls with M);
!< 2. plain HLLC: slope within 0.1 of 0 (constant: the low-Mach defect);
!< 3. at Mach 1.2 to 3 (the states above, 1,000 random Mach numbers and directions, and random tangential velocities):
!<    both variants equal HLLC to TOL_EXACT_FLUX of the flux size (z = 1);
!< 4. Chen et al.'s correction is a pressure term: its energy correction is `S_M` times its normal-momentum correction
!<    and it changes nothing else, on 1,000 random pairs at Mach 1e-3 to 0.5 with tangential velocity, to TOL_EXACT_FLUX
!<    of the flux size (added with G6's mutation run: checks 1 to 3 read the normal momentum only, and a defect in the
!<    energy term survived nothing else).
!<
!< Checks 1 and 2 run in R8P only: at M = 1e-3 the corrected dissipation is about 5e-9 of a flux of size 0.7, below R4P's
!< roundoff; in R4P they are printed and skipped.
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use penf,                 only : I4P
use ruth,                 only : R_P, ruth_euler_conservative_to_auxiliary, ruth_euler_flux, ruth_euler_hllc, &
                                 ruth_euler_hllc_apc, ruth_euler_hllc_thornber, ruth_euler_hllc_waves
use ruth_test_parameters, only : TOL_EXACT_FLUX
use ruth_test_random,     only : ruth_test_seed
implicit none

real(R_P),    parameter :: GAMMA = 1.4_R_P    !< Specific heats ratio.
integer(I4P), parameter :: NM = 9_I4P         !< Mach numbers.
character(8), parameter :: NAMES(3) = ['hllc    ', 'thornber', 'apc     '] !< Fluxes.
real(R_P)               :: slope(3)           !< Fitted slopes.
integer(I4P)            :: failures, checks   !< Checks failed, checks made.

call ruth_test_seed('ruth_test_lowmach')
failures = 0_I4P
checks = 0_I4P
call scaling
call supersonic
call apc_structure
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_test_lowmach: ', failures, ' of ', checks, ' checks failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_lowmach: ok (', checks, ' checks)'

contains
   subroutine check(condition, label)
   !< Count one check.
   logical,      intent(in) :: condition !< Passed.
   character(*), intent(in) :: label     !< What.

   checks = checks + 1_I4P
   if (.not.condition) then
      failures = failures + 1_I4P
      print '(A,A)', 'FAILED: ', label
   endif
   endsubroutine check

   subroutine pair(d, m, t, qL, qR)
   !< The two states at Mach `m` in direction `d`, tangential velocity `t` on both.
   integer(I4P), intent(in)  :: d             !< Direction.
   real(R_P),    intent(in)  :: m, t          !< Mach number, tangential velocity.
   real(R_P),    intent(out) :: qL(5), qR(5)  !< States.

   call put(d, m * 0.99_R_P, t, qL)
   call put(d, m * 1.01_R_P, t, qR)
   endsubroutine pair

   subroutine put(d, un, t, q)
   !< A state of unit density and sound speed, normal velocity `un`, tangential velocity `t`, in direction `d`.
   integer(I4P), intent(in)  :: d     !< Direction.
   real(R_P),    intent(in)  :: un, t !< Normal and tangential velocity.
   real(R_P),    intent(out) :: q(5)  !< State.
   real(R_P)                 :: u(3)  !< Velocity.

   u = 0._R_P ; u(d) = un ; u(mod(d, 3) + 1) = t
   q = [1._R_P, u(1), u(2), u(3), 1._R_P / (GAMMA * (GAMMA - 1._R_P)) + 0.5_R_P * sum(u**2)]
   endsubroutine put

   subroutine flux(k, d, qL, qR, f)
   !< The flux `k`: HLLC, Thornber's, Chen's.
   integer(I4P), intent(in)  :: k, d          !< Flux, direction.
   real(R_P),    intent(in)  :: qL(5), qR(5)  !< States.
   real(R_P),    intent(out) :: f(5)          !< Flux.

   select case(k)
   case(1) ; call ruth_euler_hllc(5_I4P, GAMMA, d, qL, qR, f)
   case(2) ; call ruth_euler_hllc_thornber(5_I4P, GAMMA, d, qL, qR, f)
   case default ; call ruth_euler_hllc_apc(5_I4P, GAMMA, d, qL, qR, f)
   endselect
   endsubroutine flux

   subroutine scaling
   !< 1, 2: the slopes of the normalised dissipation against the Mach number.
   real(R_P)    :: qL(5), qR(5), qa(8), f(5), fl(5), fr(5), m, x(NM), y(NM, 3), dm !< Data, fit points.
   integer(I4P) :: i, d, k                                                         !< Counters.

   y = 0._R_P
   do i=1, NM
      m = 10._R_P**(-1._R_P - 2._R_P * real(i - 1, R_P) / real(NM - 1, R_P))
      x(i) = log(m)
      do d=1, 3
         call pair(d, m, 0._R_P, qL, qR)
         call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qL, qa)
         call ruth_euler_flux(5_I4P, d, qL, qa, fl)
         call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qR, qa)
         call ruth_euler_flux(5_I4P, d, qR, qa, fr)
         do k=1, 3
            call flux(k, d, qL, qR, f)
            dm = abs(f(1+d) - 0.5_R_P * (fl(1+d) + fr(1+d))) / (0.02_R_P * m)
            y(i,k) = y(i,k) + log(dm) / 3._R_P
         enddo
      enddo
   enddo
   do k=1, 3
      slope(k) = (NM * sum(x * y(:,k)) - sum(x) * sum(y(:,k))) / (NM * sum(x**2) - sum(x)**2)
   enddo
   print '(A,3F8.4)', '# log-log slope of the normal-momentum dissipation, M = 1e-1..1e-3 (hllc, thornber, apc): ', slope
   print '(A,3ES10.2)', '# normalised dissipation at M = 1e-3: ', exp(y(NM,:))
#ifndef _R_P_IS_R4P
   call check(abs(slope(1)) <= 0.1_R_P, '2. plain hllc: constant dissipation (slope 0)')
   call check(abs(slope(2) - 1._R_P) <= 0.1_R_P, '1. thornber: dissipation linear in M (slope 1)')
   call check(abs(slope(3) - 1._R_P) <= 0.1_R_P, '1. apc: dissipation linear in M (slope 1)')
#else
   print '(A)', '# checks 1 and 2 skipped in R4P (below roundoff at M = 1e-3)'
#endif
   endsubroutine scaling

   subroutine supersonic
   !< 3: above Mach 1 the variants are HLLC.
   real(R_P)    :: x(3), qL(5), qR(5), f(5), g(5), worst(2:3) !< Deviates, states, fluxes, errors (by flux).
   integer(I4P) :: n, d, k                                  !< Counters.

   worst = 0._R_P
   do n=1, 1000
      call random_number(x)
      d = 1_I4P + mod(n, 3_I4P)
      call pair(d, 1.2_R_P + 1.8_R_P * x(1), 2._R_P * x(2) - 1._R_P, qL, qR)
      call flux(1_I4P, d, qL, qR, g)
      do k=2, 3
         call flux(k, d, qL, qR, f)
         worst(k) = max(worst(k), maxval(abs(f - g)) / max(maxval(abs(g)), tiny(1._R_P)))
         if (any(ieee_is_nan(f))) worst(k) = huge(1._R_P)
      enddo
   enddo
   print '(A,2ES10.2)', '# above Mach 1, against HLLC (thornber, apc): ', worst
   call check(worst(2) <= TOL_EXACT_FLUX, '3. thornber equals hllc above Mach 1')
   call check(worst(3) <= TOL_EXACT_FLUX, '3. apc equals hllc above Mach 1')
   endsubroutine supersonic

   subroutine apc_structure
   !< 4: Chen et al.'s correction is (z - 1) p_d in the normal momentum and S_M times it in the energy, nothing else.
   real(R_P)    :: x(3), qL(5), qR(5), f(5), g(5), dfl(5), sL, sR, sM, worst !< Data, error.
   integer(I4P) :: n, d                                                     !< Counters.

   worst = 0._R_P
   do n=1, 1000
      call random_number(x)
      d = 1_I4P + mod(n, 3_I4P)
      call pair(d, 10._R_P**(-3._R_P + 2.7_R_P * x(1)), 0.2_R_P * x(2) - 0.1_R_P, qL, qR)
      qR(2:4) = qR(2:4) * (1._R_P + 2._R_P * x(3)) ! a larger, random jump
      qR(5) = 1._R_P / (GAMMA * (GAMMA - 1._R_P)) + 0.5_R_P * sum(qR(2:4)**2)
      call ruth_euler_hllc_waves(5_I4P, GAMMA, d, qL, qR, g, sL, sR, sM)
      call ruth_euler_hllc_apc(5_I4P, GAMMA, d, qL, qR, f)
      dfl = f - g
      worst = max(worst, abs(dfl(5) - sM * dfl(1+d)) / max(maxval(abs(g)), tiny(1._R_P)))
      dfl(1+d) = 0._R_P ; dfl(5) = 0._R_P
      worst = max(worst, maxval(abs(dfl)) / max(maxval(abs(g)), tiny(1._R_P)))
      if (any(ieee_is_nan(f))) worst = huge(1._R_P)
   enddo
   print '(A,ES10.2)', '# apc: energy correction against S_M times the momentum one, other components: ', worst
   call check(worst <= TOL_EXACT_FLUX, '4. apc is a pressure correction')
   endsubroutine apc_structure
endprogram ruth_test_lowmach
