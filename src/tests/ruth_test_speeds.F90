!< RUTH test: the wave-speed kernels (plan #1, step 3.1).
program ruth_test_speeds
!< RUTH test: the wave-speed kernels (plan #1, step 3.1).
!<
!< * Two equal states, 10,000 random ones, nv = 5 and 10, three directions: Davis's speeds are `u_n -+ a` exactly;
!<   Einfeldt's within ULPS_EQUAL_STATES units of the roundoff of the Roe-average sound speed, `eps (gamma - 1)
!<   (H + |u|^2/2) / a` (it comes from `H - |u|^2/2`, which cancels when `|u| >> a`; Einfeldt's min and max take the
!<   larger of it and `a`), and Batten's contact speed is `u_n` within the same.
!< * Davis's speeds of two different states, 10,000 random pairs: `S_L` is exactly the smaller of the two `u_n - a`,
!<   `S_R` exactly the larger of the two `u_n + a` (`davis-left`, a mutant of step 3.5, survived the equal states alone);
!< * Roe's property: on 1,000 isolated shocks of each family built from the Rankine-Hugoniot relations (pre-shock
!<   states random, Mach numbers in [1.01, 10], tangential velocities and advected components the same on both sides),
!<   the Roe-average eigenvalue of the shock's family, `u~_n -+ a~`, is the shock speed to TOL_ROE_SHOCK of
!<   `|S| + a` of the pre-shock state.
!< * Which of Toro's five tests each estimate bounds (Einfeldt, Davis): printed, not a gate (no estimate bounds the
!<   exact fan in general).
!< The bitwise comparison with FLUME's Einfeldt speeds is `ruth_test_adam_speeds` (R8P only).
use penf,                 only : I4P
use ruth,                 only : R_P, ruth_euler_conservative_to_auxiliary, ruth_euler_exact_star, ruth_euler_roe_average, &
                                 ruth_euler_speed_contact, ruth_euler_speeds_davis, ruth_euler_speeds_einfeldt
use ruth_test_parameters, only : TOL_ROE_SHOCK, ULPS_EQUAL_STATES
use ruth_test_random,     only : ruth_test_seed
implicit none

real(R_P),    parameter :: GAMMA = 1.4_R_P !< Specific heats ratio.
integer(I4P)            :: failures, checks !< Checks failed, checks made.

call ruth_test_seed('ruth_test_speeds')
failures = 0_I4P
checks = 0_I4P
call equal_states
call davis_pairs
call roe_property
call toro_bounds
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_test_speeds: ', failures, ' of ', checks, ' checks failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_speeds: ok (', checks, ' checks)'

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

   subroutine state(x, nv, q)
   !< A random admissible state of width nv from deviates.
   real(R_P),    intent(in)  :: x(:)  !< Deviates (at least 5 + nv).
   integer(I4P), intent(in)  :: nv    !< Conservative variables.
   real(R_P),    intent(out) :: q(nv) !< Conservative variables.
   real(R_P)                 :: r, p  !< Density, pressure.

   r = 10._R_P**(2._R_P * x(1) - 1._R_P)
   p = 10._R_P**(2._R_P * x(2) - 1._R_P)
   q(1) = r
   q(2:4) = r * (4._R_P * x(3:5) - 2._R_P)
   q(5) = p / (GAMMA - 1._R_P) + 0.5_R_P * (q(2)**2 + q(3)**2 + q(4)**2) / r
   if (nv > 5) q(6:nv) = r * (0.1_R_P + 0.9_R_P * x(6:nv))
   endsubroutine state

   subroutine equal_states
   !< Two equal states: Davis exact, Einfeldt and Batten to a few units of roundoff.
   real(R_P)    :: x(15), q(10), qa(13), sL, sR, sM, un, a, unit !< Deviates, state, speeds, roundoff unit.
   integer(I4P) :: n, d, w, nv                                   !< Counters, width.
   logical      :: davis_exact, einfeldt_close, contact_close    !< Results.

   davis_exact = .true. ; einfeldt_close = .true. ; contact_close = .true.
   do w=1, 2
      nv = merge(5_I4P, 10_I4P, w == 1)
      do n=1, 10000
         call random_number(x)
         call state(x, nv, q(1:nv))
         call ruth_euler_conservative_to_auxiliary(nv, GAMMA, 1._R_P, q(1:nv), qa(1:nv+3))
         do d=1, 3
            un = qa(1+d) ; a = qa(8)
            unit = ULPS_EQUAL_STATES * epsilon(1._R_P) * (GAMMA - 1._R_P) * &
                   (qa(7) + 0.5_R_P * (qa(2)**2 + qa(3)**2 + qa(4)**2)) / a
            call ruth_euler_speeds_davis(un, a, un, a, sL, sR)
            davis_exact = davis_exact .and. .not.(abs(sL - (un - a)) > 0._R_P) .and. .not.(abs(sR - (un + a)) > 0._R_P)
            call ruth_euler_speeds_einfeldt(nv, GAMMA, d, qa(1:nv+3), qa(1:nv+3), sL, sR)
            einfeldt_close = einfeldt_close .and. abs(sL - (un - a)) <= unit .and. abs(sR - (un + a)) <= unit
            call ruth_euler_speed_contact(qa(1), un, qa(5), qa(1), un, qa(5), sL, sR, sM)
            contact_close = contact_close .and. abs(sM - un) <= unit
         enddo
      enddo
   enddo
   call check(davis_exact, 'equal states: Davis speeds exactly u_n -+ a')
   call check(einfeldt_close, 'equal states: Einfeldt speeds u_n -+ a to a few units of roundoff')
   call check(contact_close, 'equal states: Batten contact speed u_n to a few units of roundoff')
   endsubroutine equal_states

   subroutine davis_pairs
   !< Davis's speeds of two different states are the extreme acoustic speeds of the two, exactly.
   real(R_P)    :: x(15), qL(5), qR(5), qaL(8), qaR(8), sL, sR !< Deviates, states, speeds.
   integer(I4P) :: n, d                                        !< Counters.
   logical      :: exact                                       !< Every pair exact.

   exact = .true.
   do n=1, 10000
      call random_number(x)
      call state(x(1:5), 5_I4P, qL)
      call random_number(x)
      call state(x(1:5), 5_I4P, qR)
      call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qL, qaL)
      call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qR, qaR)
      do d=1, 3
         call ruth_euler_speeds_davis(qaL(1+d), qaL(8), qaR(1+d), qaR(8), sL, sR)
         exact = exact .and. .not.(abs(sL - min(qaL(1+d) - qaL(8), qaR(1+d) - qaR(8))) > 0._R_P) &
                       .and. .not.(abs(sR - max(qaL(1+d) + qaL(8), qaR(1+d) + qaR(8))) > 0._R_P)
      enddo
   enddo
   call check(exact, 'Davis speeds of different states: the extreme acoustic speeds, exactly')
   endsubroutine davis_pairs

   subroutine roe_property
   !< Roe's property on isolated shocks of both families.
   real(R_P)    :: x(8), rR, uR, pR, aR, mach, rL, uL, pL, speed, vt, wt, s(5) !< Pre- and post-shock states.
   real(R_P)    :: qL(10), qR(10), qaL(13), qaR(13), roe(13), error, worst      !< States, Roe average, errors.
   integer(I4P) :: n, family                                                   !< Counters.

   worst = 0._R_P
   do family=1, 2 ! 1: left-facing shock (u - a family), 2: right-facing (u + a)
      do n=1, 1000
         call random_number(x)
         rR = 10._R_P**(2._R_P * x(1) - 1._R_P) ; pR = 10._R_P**(2._R_P * x(2) - 1._R_P)
         uR = 4._R_P * x(3) - 2._R_P ; vt = 4._R_P * x(4) - 2._R_P ; wt = 4._R_P * x(5) - 2._R_P
         aR = sqrt(GAMMA * pR / rR)
         mach = 1.01_R_P + 8.99_R_P * x(6)
         call random_number(s)
         rL = rR * (GAMMA + 1._R_P) * mach**2 / ((GAMMA - 1._R_P) * mach**2 + 2._R_P)
         pL = pR * (2._R_P * GAMMA * mach**2 - (GAMMA - 1._R_P)) / (GAMMA + 1._R_P)
         if (family == 2) then ! shock moving right into the pre-shock state, post-shock state on the left
            speed = uR + aR * mach
            uL = uR + 2._R_P * aR / (GAMMA + 1._R_P) * (mach - 1._R_P / mach)
            call fill(rL, uL, pL, vt, wt, s, qL) ; call fill(rR, uR, pR, vt, wt, s, qR)
         else ! shock moving left into the pre-shock state, post-shock state on the right
            speed = uR - aR * mach
            uL = uR - 2._R_P * aR / (GAMMA + 1._R_P) * (mach - 1._R_P / mach)
            call fill(rR, uR, pR, vt, wt, s, qL) ; call fill(rL, uL, pL, vt, wt, s, qR)
         endif
         call ruth_euler_conservative_to_auxiliary(10_I4P, GAMMA, 1._R_P, qL, qaL)
         call ruth_euler_conservative_to_auxiliary(10_I4P, GAMMA, 1._R_P, qR, qaR)
         call ruth_euler_roe_average(10_I4P, GAMMA, qaL, qaR, roe)
         if (family == 2) then
            error = abs(roe(2) + roe(8) - speed) / (abs(speed) + aR)
         else
            error = abs(roe(2) - roe(8) - speed) / (abs(speed) + aR)
         endif
         if (.not.(error <= worst)) worst = error
      enddo
   enddo
   print '(A,ES10.2)', '# Roe property on 2,000 shocks: largest relative error ', worst
   call check(worst <= TOL_ROE_SHOCK, 'Roe speed of an isolated shock is its speed')
   endsubroutine roe_property

   pure subroutine fill(r, u, p, vt, wt, s, q)
   !< A state of a shock with the shared tangential velocity and advected components.
   real(R_P), intent(in)  :: r, u, p !< Density, normal velocity, pressure.
   real(R_P), intent(in)  :: vt, wt  !< Tangential velocity.
   real(R_P), intent(in)  :: s(5)    !< Specific advected components.
   real(R_P), intent(out) :: q(10)   !< Conservative variables.

   q(1:5) = [r, r * u, r * vt, r * wt, p / (GAMMA - 1._R_P) + 0.5_R_P * r * (u**2 + vt**2 + wt**2)]
   q(6:10) = r * (0.1_R_P + 0.9_R_P * s)
   endsubroutine fill

   subroutine toro_bounds
   !< Which of Toro's five tests each estimate bounds: printed for docs/reference/speeds.md.
   real(R_P), parameter :: DATA(6,5) = reshape([                                            &
      1._R_P,       0._R_P,      1._R_P,     0.125_R_P,   0._R_P,       0.1_R_P,     &
      1._R_P,      -2._R_P,      0.4_R_P,    1._R_P,      2._R_P,       0.4_R_P,     &
      1._R_P,       0._R_P,   1000._R_P,     1._R_P,      0._R_P,       0.01_R_P,    &
      1._R_P,       0._R_P,      0.01_R_P,   1._R_P,      0._R_P,     100._R_P,      &
      5.99924_R_P, 19.5975_R_P, 460.894_R_P, 5.99242_R_P, -6.19633_R_P, 46.0950_R_P], [6, 5]) !< rL uL pL rR uR pR.
   real(R_P)    :: qL(5), qR(5), qaL(8), qaR(8), aL, aR, p_star, u_star, true_l, true_r !< States, exact fastest waves.
   real(R_P)    :: eL, eR, dL, dR                                                       !< Einfeldt's, Davis's.
   integer(I4P) :: t, iterations                                                       !< Counters.

   print '(A)', '# test | exact fastest left, right | Einfeldt S_L, S_R (bounds) | Davis S_L, S_R (bounds)'
   do t=1, 5
      qL = [DATA(1,t), DATA(1,t) * DATA(2,t), 0._R_P, 0._R_P, DATA(3,t) / (GAMMA - 1._R_P) + 0.5_R_P * DATA(1,t) * DATA(2,t)**2]
      qR = [DATA(4,t), DATA(4,t) * DATA(5,t), 0._R_P, 0._R_P, DATA(6,t) / (GAMMA - 1._R_P) + 0.5_R_P * DATA(4,t) * DATA(5,t)**2]
      call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qL, qaL)
      call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qR, qaR)
      aL = qaL(8) ; aR = qaR(8)
      call ruth_euler_exact_star(GAMMA, DATA(1,t), DATA(2,t), DATA(3,t), DATA(4,t), DATA(5,t), DATA(6,t), &
                                 p_star, u_star, iterations)
      if (p_star > DATA(3,t)) then
         true_l = DATA(2,t) - aL * sqrt((GAMMA + 1._R_P) / (2._R_P * GAMMA) * p_star / DATA(3,t) + &
                                        (GAMMA - 1._R_P) / (2._R_P * GAMMA))
      else
         true_l = DATA(2,t) - aL
      endif
      if (p_star > DATA(6,t)) then
         true_r = DATA(5,t) + aR * sqrt((GAMMA + 1._R_P) / (2._R_P * GAMMA) * p_star / DATA(6,t) + &
                                        (GAMMA - 1._R_P) / (2._R_P * GAMMA))
      else
         true_r = DATA(5,t) + aR
      endif
      call ruth_euler_speeds_einfeldt(5_I4P, GAMMA, 1_I4P, qaL, qaR, eL, eR)
      call ruth_euler_speeds_davis(DATA(2,t), aL, DATA(5,t), aR, dL, dR)
      print '(A,I0,A,2F11.4,A,2F11.4,A,L1,A,2F11.4,A,L1)', '# ', t, ' | ', true_l, true_r, ' | ', eL, eR, ' ', &
                                                        eL <= true_l .and. eR >= true_r, ' | ', dL, dR, ' ', &
                                                        dL <= true_l .and. dR >= true_r
   enddo
   endsubroutine toro_bounds
endprogram ruth_test_speeds
