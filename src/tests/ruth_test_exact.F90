!< RUTH test: the exact Riemann solver is exact (plan #1, step 2.3).
program ruth_test_exact
!< RUTH test: the exact Riemann solver is exact (plan #1, step 2.3).
!<
!< (a) Toro's five tests (Toro 2009, Table 4.1): the star pressure, velocity and the two star densities equal the
!<     book's Table 4.3 to half a unit of its last printed digit, plus 16 units of roundoff of the working precision
!<     (negligible in R8P), 5 of 5 tests, 20 values. Test 5 collides the shocks of tests 3 and 4, and Table 4.3 solves
!<     it from their unrounded star states: from the rounded data of Table 4.1 the star pressure is 1691.6470, not
!<     1691.64, and the velocity 8.689774, not 8.68975 (measured 2026-11-30). Its data are therefore this solver's
!<     star states of tests 3 and 4;
!< (b) vacuum: two cases that generate it and two with a vacuum data state; in each region of the solution the closed
!<     form holds to TOL_EXACT_VACUUM: the data states outside the waves; in a fan the Riemann invariant of the wave,
!<     the isentrope of its data state and the characteristic `u -+ c = s`; exactly zero density, velocity and pressure
!<     in the vacuum;
!< (c) 1,000 random problems: the residual of the pressure function at the star pressure is below TOL_EXACT_RESIDUAL
!<     of the speeds `c_L + c_R + |u_R - u_L|` (the pressure function is a velocity), and an independent solution, the
!<     iteration on the contact velocity of FORESEER rewritten here (bisection: each side's pressure from its own wave
!<     curve, the shock relation inverted in closed form), agrees to TOL_EXACT_CROSS;
!< (d) no problem of (a) or (c) needs more Newton steps than RUTH_EXACT_ITERATIONS_MAX.
use penf,                 only : I4P
use ruth,                 only : R_P, RUTH_EXACT_ITERATIONS_MAX, ruth_euler_exact_sample, ruth_euler_exact_star
use ruth_test_parameters, only : TOL_EXACT_CROSS, TOL_EXACT_RESIDUAL, TOL_EXACT_VACUUM
implicit none

real(R_P),    parameter :: GAMMA = 1.4_R_P     !< Specific heats ratio.
integer(I4P), parameter :: N_RANDOM = 1000_I4P !< Random problems of (c).
integer(I4P)            :: failures            !< Checks failed.
integer(I4P)            :: checks              !< Checks made.
integer(I4P)            :: max_iterations      !< Largest number of Newton steps.

failures = 0_I4P
checks = 0_I4P
max_iterations = 0_I4P
call toro_tests
call vacuum_tests
call random_tests
call check(max_iterations <= RUTH_EXACT_ITERATIONS_MAX, '(d) Newton steps within the cap')
print '(A,I0,A,I0)', '# largest number of Newton steps: ', max_iterations, ', cap ', RUTH_EXACT_ITERATIONS_MAX
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_test_exact: ', failures, ' of ', checks, ' checks failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_exact: ok (', checks, ' checks)'

contains
   subroutine check(condition, label)
   !< Count one check.
   logical,      intent(in) :: condition !< Passed.
   character(*), intent(in) :: label     !< What is checked.

   checks = checks + 1_I4P
   if (.not.condition) then
      failures = failures + 1_I4P
      if (failures <= 20_I4P) print '(A,A)', 'FAILED: ', label
   endif
   endsubroutine check

   subroutine toro_tests
   !< (a) Toro's Table 4.3, each value to half a unit of its last printed digit.
   real(R_P), parameter :: DATA(6,5) = reshape([                    &
      1._R_P,       0._R_P,      1._R_P,     0.125_R_P,   0._R_P,       0.1_R_P,     &
      1._R_P,      -2._R_P,      0.4_R_P,    1._R_P,      2._R_P,       0.4_R_P,     &
      1._R_P,       0._R_P,   1000._R_P,     1._R_P,      0._R_P,       0.01_R_P,    &
      1._R_P,       0._R_P,      0.01_R_P,   1._R_P,      0._R_P,     100._R_P,      &
      5.99924_R_P, 19.5975_R_P, 460.894_R_P, 5.99242_R_P, -6.19633_R_P, 46.0950_R_P], [6, 5]) !< rL uL pL rR uR pR.
   real(R_P), parameter :: STAR(4,5) = reshape([                    &
      0.30313_R_P,  0.92745_R_P, 0.42632_R_P, 0.26557_R_P, &
      0.00189_R_P,  0._R_P,      0.02185_R_P, 0.02185_R_P, &
      460.894_R_P, 19.5975_R_P,  0.57506_R_P, 5.99924_R_P, &
      46.0950_R_P, -6.19633_R_P, 5.99242_R_P, 0.57511_R_P, &
      1691.64_R_P,  8.68975_R_P, 14.2823_R_P, 31.0426_R_P], [4, 5]) !< p*, u*, rho*L, rho*R of Table 4.3.
   real(R_P), parameter :: HALF_UNIT(4,5) = reshape([          &
      5.e-6_R_P, 5.e-6_R_P, 5.e-6_R_P, 5.e-6_R_P, &
      5.e-6_R_P, 5.e-6_R_P, 5.e-6_R_P, 5.e-6_R_P, &
      5.e-4_R_P, 5.e-5_R_P, 5.e-6_R_P, 5.e-6_R_P, &
      5.e-5_R_P, 5.e-6_R_P, 5.e-6_R_P, 5.e-6_R_P, &
      5.e-3_R_P, 5.e-6_R_P, 5.e-5_R_P, 5.e-5_R_P], [4, 5]) !< Half a unit of the last printed digit.
   real(R_P)    :: p_star, u_star, value(4), r, u, p, cR !< Solution, its four values, a sample.
   real(R_P)    :: data_(6,5)                             !< The data solved (test 5: unrounded).
   real(R_P)    :: p_star_(5), u_star_(5), rho_star(4,5)  !< Star values of each test (rho_star(3:4,t): rho*L, rho*R).
   integer(I4P) :: iterations, side, t, k                 !< Newton steps, side, counters.
   character(32) :: label                                 !< Check label.

   data_ = DATA
   do t=1, 5
      if (t == 5) then ! the unrounded star states of tests 3 (left) and 4 (right)
         data_(:,5) = [rho_star(4,3), u_star_(3), p_star_(3), rho_star(3,4), u_star_(4), p_star_(4)]
      endif
      call ruth_euler_exact_star(GAMMA, data_(1,t), data_(2,t), data_(3,t), data_(4,t), data_(5,t), data_(6,t), &
                                 p_star, u_star, iterations)
      max_iterations = max(max_iterations, iterations)
      value(1) = p_star
      value(2) = u_star
      call ruth_euler_exact_sample(GAMMA, data_(1,t), data_(2,t), data_(3,t), data_(4,t), data_(5,t), data_(6,t), &
                                   p_star, u_star, u_star, r, u, p, side) ! just left of the contact
      value(3) = r
      cR = sqrt(GAMMA * data_(6,t) / data_(4,t))
      call ruth_euler_exact_sample(GAMMA, data_(1,t), data_(2,t), data_(3,t), data_(4,t), data_(5,t), data_(6,t), &
                                   p_star, u_star, u_star + 1.e-6_R_P * (abs(u_star) + cR), r, u, p, side)
      value(4) = r
      p_star_(t) = value(1) ; u_star_(t) = value(2) ; rho_star(:,t) = value
      print '(A,I0,A,4G16.8)', '# Toro test ', t, ': p*, u*, rho*L, rho*R = ', value
      do k=1, 4
         write(label, '(A,I0,A,I0)') '(a) Toro test ', t, ' value ', k
         call check(abs(value(k) - STAR(k,t)) <= HALF_UNIT(k,t) + 16._R_P * epsilon(1._R_P) * abs(STAR(k,t)), &
                    trim(label))
      enddo
   enddo
   endsubroutine toro_tests

   subroutine vacuum_tests
   !< (b) The vacuum cases against their closed form, sampled across the whole fan structure.
   call vacuum_case(1._R_P, -4._R_P, 0.4_R_P, 1._R_P, 4._R_P, 0.4_R_P, '(b) generated, symmetric')
   call vacuum_case(1._R_P, -6._R_P, 1._R_P, 0.5_R_P, 6._R_P, 0.2_R_P, '(b) generated, asymmetric')
   call vacuum_case(1._R_P, 0.5_R_P, 1._R_P, 0._R_P, 0._R_P, 0._R_P, '(b) vacuum on the right')
   call vacuum_case(0._R_P, 0._R_P, 0._R_P, 0.5_R_P, -0.3_R_P, 0.2_R_P, '(b) vacuum on the left')
   endsubroutine vacuum_tests

   subroutine vacuum_case(rL, uL, pL, rR, uR, pR, label)
   !< One vacuum case: 2,001 samples from s = -12 to 12; each must match the closed form of its region.
   real(R_P),    intent(in) :: rL, uL, pL, rR, uR, pR !< Data states.
   character(*), intent(in) :: label                  !< Case.
   real(R_P)    :: cL, cR, p_star, u_star, s, r, u, p, c, error !< Speeds of sound, solution, sample, error.
   real(R_P)    :: worst                                        !< Largest error of the case.
   integer(I4P) :: iterations, side, i                          !< Newton steps, side, counter.

   cL = 0._R_P ; if (rL > 0._R_P) cL = sqrt(GAMMA * pL / rL)
   cR = 0._R_P ; if (rR > 0._R_P) cR = sqrt(GAMMA * pR / rR)
   call ruth_euler_exact_star(GAMMA, rL, uL, pL, rR, uR, pR, p_star, u_star, iterations)
   call check(iterations == 0_I4P .and. .not.(abs(p_star) > 0._R_P), label//': no star region') ! p_star exactly 0
   worst = 0._R_P
   do i=0, 2000
      s = -12._R_P + 24._R_P * real(i, R_P) / 2000._R_P
      call ruth_euler_exact_sample(GAMMA, rL, uL, pL, rR, uR, pR, p_star, u_star, s, r, u, p, side)
      if (rL > 0._R_P .and. s <= uL - cL) then ! left data state
         error = max(abs(r - rL) / rL, abs(u - uL) / (cL + abs(uL)), abs(p - pL) / pL)
         if (side /= -1_I4P) error = huge(1._R_P)
      elseif (rL > 0._R_P .and. s < uL + 2._R_P / (GAMMA - 1._R_P) * cL) then ! left fan
         c = sqrt(GAMMA * p / r)
         error = max(abs(u + 2._R_P / (GAMMA - 1._R_P) * c - uL - 2._R_P / (GAMMA - 1._R_P) * cL) / (cL + abs(uL)), &
                     abs(p / r**GAMMA - pL / rL**GAMMA) / (pL / rL**GAMMA),                                         &
                     abs(u - c - s) / (cL + abs(uL)))
         if (side /= -1_I4P) error = huge(1._R_P)
      elseif (rR > 0._R_P .and. s >= uR + cR) then ! right data state
         error = max(abs(r - rR) / rR, abs(u - uR) / (cR + abs(uR)), abs(p - pR) / pR)
         if (side /= 1_I4P) error = huge(1._R_P)
      elseif (rR > 0._R_P .and. s > uR - 2._R_P / (GAMMA - 1._R_P) * cR) then ! right fan
         c = sqrt(GAMMA * p / r)
         error = max(abs(u - 2._R_P / (GAMMA - 1._R_P) * c - uR + 2._R_P / (GAMMA - 1._R_P) * cR) / (cR + abs(uR)), &
                     abs(p / r**GAMMA - pR / rR**GAMMA) / (pR / rR**GAMMA),                                         &
                     abs(u + c - s) / (cR + abs(uR)))
         if (side /= 1_I4P) error = huge(1._R_P)
      else ! vacuum: exactly zero
         error = merge(0._R_P, huge(1._R_P), .not.(max(abs(r), abs(u), abs(p)) > 0._R_P) .and. side == 0_I4P)
      endif
      if (.not.(error <= worst)) worst = error
   enddo
   print '(A,A,ES10.2)', '# ', label//': largest error ', worst
   call check(worst <= TOL_EXACT_VACUUM, label)
   endsubroutine vacuum_case

   subroutine random_tests
   !< (c) Random problems without vacuum: the residual and the cross-check by the contact-velocity iteration.
   real(R_P)    :: x(6), rL, uL, pL, rR, uR, pR, cL, cR   !< Deviates, data, speeds of sound.
   real(R_P)    :: p_star, u_star, p_check, u_check       !< The two solutions.
   real(R_P)    :: fL, fR, speeds, residual               !< Pressure functions, speed scale, residual.
   real(R_P)    :: worst_residual, worst_p, worst_u       !< Largest errors.
   integer(I4P) :: iterations, n                          !< Newton steps, counter.

   worst_residual = 0._R_P ; worst_p = 0._R_P ; worst_u = 0._R_P
   n = 0_I4P
   do while (n < N_RANDOM)
      call random_number(x)
      rL = 10._R_P**(2._R_P * x(1) - 1._R_P) ; uL = 4._R_P * x(2) - 2._R_P ; pL = 10._R_P**(2._R_P * x(3) - 1._R_P)
      rR = 10._R_P**(2._R_P * x(4) - 1._R_P) ; uR = 4._R_P * x(5) - 2._R_P ; pR = 10._R_P**(2._R_P * x(6) - 1._R_P)
      cL = sqrt(GAMMA * pL / rL)
      cR = sqrt(GAMMA * pR / rR)
      if (2._R_P / (GAMMA - 1._R_P) * (cL + cR) <= uR - uL) cycle ! vacuum: (b)
      n = n + 1_I4P
      call ruth_euler_exact_star(GAMMA, rL, uL, pL, rR, uR, pR, p_star, u_star, iterations)
      max_iterations = max(max_iterations, iterations)
      fL = wave_function(p_star, rL, pL, cL)
      fR = wave_function(p_star, rR, pR, cR)
      speeds = cL + cR + abs(uR - uL)
      residual = abs(fL + fR + uR - uL) / speeds
      call contact_iteration(rL, uL, pL, cL, rR, uR, pR, cR, p_check, u_check)
      if (.not.(residual <= worst_residual)) worst_residual = residual
      if (.not.(abs(p_star - p_check) / p_check <= worst_p)) worst_p = abs(p_star - p_check) / p_check
      if (.not.(abs(u_star - u_check) / speeds <= worst_u)) worst_u = abs(u_star - u_check) / speeds
   enddo
   print '(A,3ES10.2)', '# random problems: residual, p* and u* against the contact iteration: ', worst_residual, &
                        worst_p, worst_u
   call check(worst_residual <= TOL_EXACT_RESIDUAL, '(c) residual of the pressure function')
   call check(worst_p <= TOL_EXACT_CROSS, '(c) p* against the contact-velocity iteration')
   call check(worst_u <= TOL_EXACT_CROSS, '(c) u* against the contact-velocity iteration')
   endsubroutine random_tests

   pure function wave_function(p, rK, pK, cK) result(f)
   !< The pressure function of one side, written here from Toro's eqs. 4.6-4.7 (not the solver's).
   real(R_P), intent(in) :: p, rK, pK, cK !< Pressure; density, pressure, speed of sound of the side.
   real(R_P)             :: f             !< f_K(p).

   if (p > pK) then
      f = (p - pK) * sqrt((2._R_P / ((GAMMA + 1._R_P) * rK)) / (p + (GAMMA - 1._R_P) / (GAMMA + 1._R_P) * pK))
   else
      f = 2._R_P * cK / (GAMMA - 1._R_P) * ((p / pK)**((GAMMA - 1._R_P) / (2._R_P * GAMMA)) - 1._R_P)
   endif
   endfunction wave_function

   pure function curve_pressure(du, rK, pK, cK) result(p)
   !< The pressure that a wave of one side reaches for the velocity change `du` (`du > 0` compresses: a shock): the
   !< inverse of the wave curve, the shock relation solved for the pressure in closed form.
   real(R_P), intent(in) :: du, rK, pK, cK !< Velocity change; density, pressure, speed of sound of the side.
   real(R_P)             :: p              !< Pressure.
   real(R_P)             :: aK, bK         !< Shock coefficients.

   if (du > 0._R_P) then ! (p - pK)^2 aK = du^2 (p + bK)
      aK = 2._R_P / ((GAMMA + 1._R_P) * rK)
      bK = (GAMMA - 1._R_P) / (GAMMA + 1._R_P) * pK
      p = pK + du**2 / (2._R_P * aK) + du * sqrt(du**2 / (4._R_P * aK**2) + (pK + bK) / aK)
   else
      p = pK * max(0._R_P, 1._R_P + 0.5_R_P * (GAMMA - 1._R_P) * du / cK)**(2._R_P * GAMMA / (GAMMA - 1._R_P))
   endif
   endfunction curve_pressure

   subroutine contact_iteration(rL, uL, pL, cL, rR, uR, pR, cR, p_star, u_star)
   !< FORESEER's formulation: find the contact velocity where the pressures of the two wave curves meet; the left
   !< pressure decreases with the velocity and the right one increases, so their difference is bisected between the
   !< velocities at which each side's rarefaction reaches vacuum.
   real(R_P), intent(in)  :: rL, uL, pL, cL, rR, uR, pR, cR !< Data and speeds of sound.
   real(R_P), intent(out) :: p_star, u_star                 !< Star pressure and velocity.
   real(R_P)              :: u_lo, u_hi, gap                !< Bracket, difference of the pressures.
   integer(I4P)           :: i                              !< Counter.

   u_lo = uR - 2._R_P / (GAMMA - 1._R_P) * cR
   u_hi = uL + 2._R_P / (GAMMA - 1._R_P) * cL
   do i=1, 400
      u_star = 0.5_R_P * (u_lo + u_hi)
      if (u_star <= u_lo .or. u_star >= u_hi) exit ! the bracket is two neighbouring numbers
      gap = curve_pressure(uL - u_star, rL, pL, cL) - curve_pressure(u_star - uR, rR, pR, cR)
      if (gap > 0._R_P) then
         u_lo = u_star
      else
         u_hi = u_star
      endif
   enddo
   p_star = 0.5_R_P * (curve_pressure(uL - u_star, rL, pL, cL) + curve_pressure(u_star - uR, rR, pR, cR))
   endsubroutine contact_iteration
endprogram ruth_test_exact
