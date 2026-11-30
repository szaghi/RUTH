!< RUTH verification: the exact solution of Toro's five tests, sampled for the documentation's figures (plan step 2.3).
program ruth_vv_riemann
!< RUTH verification: the exact solution of Toro's five tests, sampled for the documentation's figures (plan step 2.3).
!<
!< Toro (2009), Table 4.1, gamma = 1.4, on [0, 1] with the initial discontinuity at x0 = 0.5, at the book's output times
!< 0.25, 0.15, 0.012, 0.035, 0.035. With a directory argument, writes `exact-test<n>.dat` there: 1,001 rows of
!< `x rho u p e`, `e = p / ((gamma - 1) rho)` (read by docs/scripts/make_doc_figures.py). Without one, samples the
!< same points and checks that every value is finite and the density and pressure non-negative.
!<
!< Usage: ruth_vv_riemann [directory]
use penf, only : I4P
use ruth, only : R_P, ruth_euler_exact_sample, ruth_euler_exact_star
implicit none

real(R_P),    parameter :: GAMMA = 1.4_R_P  !< Specific heats ratio.
integer(I4P), parameter :: N_POINTS = 1001_I4P !< Samples per test.
real(R_P),    parameter :: X0 = 0.5_R_P      !< Initial discontinuity.
real(R_P),    parameter :: DATA(6,5) = reshape([                                            &
   1._R_P,       0._R_P,      1._R_P,     0.125_R_P,   0._R_P,       0.1_R_P,     &
   1._R_P,      -2._R_P,      0.4_R_P,    1._R_P,      2._R_P,       0.4_R_P,     &
   1._R_P,       0._R_P,   1000._R_P,     1._R_P,      0._R_P,       0.01_R_P,    &
   1._R_P,       0._R_P,      0.01_R_P,   1._R_P,      0._R_P,     100._R_P,      &
   5.99924_R_P, 19.5975_R_P, 460.894_R_P, 5.99242_R_P, -6.19633_R_P, 46.0950_R_P], [6, 5]) !< rL uL pL rR uR pR.
real(R_P),    parameter :: TIMES(5) = [0.25_R_P, 0.15_R_P, 0.012_R_P, 0.035_R_P, 0.035_R_P] !< Output times.
character(512)          :: directory  !< Output directory, empty: no files.
real(R_P)               :: p_star, u_star, x, r, u, p !< Star values, a sample.
integer(I4P)            :: iterations, side, t, i, unit, bad !< Newton steps, side, counters, unit, bad samples.

directory = ''
if (command_argument_count() >= 1) call get_command_argument(1, directory)
bad = 0_I4P
do t=1, 5
   call ruth_euler_exact_star(GAMMA, DATA(1,t), DATA(2,t), DATA(3,t), DATA(4,t), DATA(5,t), DATA(6,t), &
                              p_star, u_star, iterations)
   if (len_trim(directory) > 0) then
      open(newunit=unit, file=trim(directory)//'/exact-test'//achar(48 + t)//'.dat', action='write', status='replace')
      write(unit, '(A,I0,A,F6.3,A)') '# Toro test ', t, ', exact solution at t = ', TIMES(t), ': x rho u p e'
   endif
   do i=0, N_POINTS-1
      x = real(i, R_P) / real(N_POINTS - 1, R_P)
      call ruth_euler_exact_sample(GAMMA, DATA(1,t), DATA(2,t), DATA(3,t), DATA(4,t), DATA(5,t), DATA(6,t), &
                                   p_star, u_star, (x - X0) / TIMES(t), r, u, p, side)
      if (.not.(r > 0._R_P .and. p > 0._R_P .and. abs(u) < huge(1._R_P))) bad = bad + 1_I4P
      if (len_trim(directory) > 0) write(unit, '(5ES24.15E3)') x, r, u, p, p / ((GAMMA - 1._R_P) * r)
   enddo
   if (len_trim(directory) > 0) close(unit)
enddo
if (bad > 0_I4P) then
   print '(A,I0,A)', 'ruth_vv_riemann: ', bad, ' samples not finite and positive'
   error stop 1
endif
print '(A)', 'ruth_vv_riemann: ok'
endprogram ruth_vv_riemann
