!< RUTH verification: RUTH's fluxes in a 1D Euler solver on SETH, GIDEON and SELAH (plan #1, step 2.4).
program ruth_vv_euler1d
!< RUTH verification: RUTH's fluxes in a 1D Euler solver on SETH, GIDEON and SELAH (plan #1, step 2.4).
!<
!< Gates (decided before the first run), for each solver of `FLUXES`:
!<
!< 1. a smooth density wave `rho = 1 + 0.2 sin(2 pi x)`, `u = 1`, `p = 1`, periodic on [0, 1], one period: the order of
!<    the L1 density error, measured between the two finest grids, is within 0.1 of 1 at first order (N = 100, 200,
!<    400, CFL 0.5) and at least 4.5 at fifth order (N = 20, 40, 80, CFL 0.5 (h/h_20)^(2/3), so that the time error of
!<    RK3 falls as h^5); mass, momentum and energy are conserved to 1e-12 of their initial size;
!< 2. Toro's five tests (Table 4.1, x0 = 0.5, transmissive boundaries, the book's output times): the L1 density error
!<    against the exact solution (`ruth_euler_exact_sample`) falls from N = 100 to 200 to 400, at first order and at
!<    fifth order with SETH's positivity limiter, CFL 0.5; no stage of any run has a cell with rho <= 0 or p <= 0.
!<
!< With a directory argument, writes `euler1d-test<n>.dat` (x, exact density, first- and fifth-order density at N = 200)
!< there, for docs/scripts/make_doc_figures.py.
!<
!< Usage: ruth_vv_euler1d [directory]
use penf,            only : I4P, R_P
use ruth,            only : RUTH_EULER_SOLVER_HLL, RUTH_EULER_SOLVER_HLLC, RUTH_EULER_SOLVER_LLF, ruth_euler_exact_sample, &
                            ruth_euler_exact_star
use ruth_vv_harness, only : GAMMA, NG, NV, FLUX_EXACT, FLUX_HLLEM, FLUX_TWO_SHOCK, FLUX_ROE_HH, FLUX_THORNBER, &
                            FLUX_APC, FLUX_HLLC_FAST, BC_PERIODIC, BC_TRANSMISSIVE, conservative, &
                            dt_1d, step_1d
implicit none

integer(I4P),  parameter :: FLUXES(10) = [FLUX_EXACT, RUTH_EULER_SOLVER_LLF, RUTH_EULER_SOLVER_HLL,         &
                                          RUTH_EULER_SOLVER_HLLC, FLUX_HLLEM, FLUX_TWO_SHOCK, FLUX_ROE_HH,       &
                                          FLUX_THORNBER, FLUX_APC, FLUX_HLLC_FAST] !< RUTH's solvers under test.
character(16), parameter :: FLUX_NAMES(10) = ['exact           ', 'llf             ', 'hll             ', &
                                              'hllc            ', 'hllem           ', 'two-shock       ', &
                                              'roe-hh          ', 'hllc-thornber   ', 'hllc-apc        ', &
                                              'hllc-fast       '] !< Their names.
real(R_P),     parameter :: PI = acos(-1._R_P)        !< Pi.
real(R_P),     parameter :: TORO(6,5) = reshape([                                            &
   1._R_P,       0._R_P,      1._R_P,     0.125_R_P,   0._R_P,       0.1_R_P,     &
   1._R_P,      -2._R_P,      0.4_R_P,    1._R_P,      2._R_P,       0.4_R_P,     &
   1._R_P,       0._R_P,   1000._R_P,     1._R_P,      0._R_P,       0.01_R_P,    &
   1._R_P,       0._R_P,      0.01_R_P,   1._R_P,      0._R_P,     100._R_P,      &
   5.99924_R_P, 19.5975_R_P, 460.894_R_P, 5.99242_R_P, -6.19633_R_P, 46.0950_R_P], [6, 5]) !< rL uL pL rR uR pR.
real(R_P),     parameter :: TORO_TIME(5) = [0.25_R_P, 0.15_R_P, 0.012_R_P, 0.035_R_P, 0.035_R_P] !< Output times.
character(512)           :: directory             !< Output directory of the figure data (empty: none).
integer(I4P)             :: failures, checks      !< Gates failed, gates checked.
integer(I4P)             :: s                     !< Counter.

directory = ''
if (command_argument_count() >= 1) call get_command_argument(1, directory)
failures = 0_I4P
checks = 0_I4P
do s=1, size(FLUXES)
   call smooth_wave(FLUXES(s), trim(FLUX_NAMES(s)))
   call toro_tests(FLUXES(s), trim(FLUX_NAMES(s)))
enddo
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_vv_euler1d: ', failures, ' of ', checks, ' gates failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_vv_euler1d: ok (', checks, ' gates)'

contains
   subroutine gate(condition, label)
   !< Count one gate.
   logical,      intent(in) :: condition !< Passed.
   character(*), intent(in) :: label     !< What.

   checks = checks + 1_I4P
   if (.not.condition) then
      failures = failures + 1_I4P
      print '(A,A)', 'FAILED: ', label
   endif
   endsubroutine gate

   subroutine run(order, flux_id, limiter, q, n, h, t_end, bc, cfl, cfl_scale, ok, nfallback)
   !< Advance `q` to `t_end`, the last step shortened to land on it.
   integer(I4P), intent(in)    :: order, flux_id, n, bc  !< Order, solver, cells, boundary condition.
   logical,      intent(in)    :: limiter                !< Positivity limiter on.
   real(R_P),    intent(inout) :: q(NV,1-NG:n+NG)        !< States.
   real(R_P),    intent(in)    :: h, t_end, cfl          !< Grid step, final time, CFL number.
   real(R_P),    intent(in)    :: cfl_scale              !< Factor of the CFL number (the fifth-order refinement).
   logical,      intent(out)   :: ok                     !< Every stage admissible.
   integer(I4P), intent(inout) :: nfallback              !< Fallen-back faces.
   real(R_P)                   :: t, dt                  !< Time, step.

   t = 0._R_P
   ok = .true.
   do while (t < t_end .and. ok)
      dt = min(dt_1d(q, n, h, cfl * cfl_scale), t_end - t)
      call step_1d(order, flux_id, limiter, q, n, h, dt, bc, ok, nfallback)
      t = t + dt
   enddo
   endsubroutine run

   subroutine smooth_wave(flux_id, name)
   !< Gate 1: order and conservation on the smooth density wave.
   integer(I4P), intent(in) :: flux_id                !< Solver.
   character(*), intent(in) :: name                   !< Its name.
   integer(I4P), parameter  :: N1(3) = [100_I4P, 200_I4P, 400_I4P] !< First-order grids.
   integer(I4P), parameter  :: N5(3) = [20_I4P, 40_I4P, 80_I4P]    !< Fifth-order grids.
   real(R_P)                :: error(3), drift(3), order_measured     !< L1 errors, conservation drifts, order.
   integer(I4P)             :: g, o, ord                               !< Counters, order.
   character(96)            :: label                                   !< Gate label.

   do o=1, 2
      ord = merge(1_I4P, 5_I4P, o == 1)
      do g=1, 3
         if (ord == 1_I4P) then
            call wave(flux_id, ord, N1(g), 1._R_P, error(g), drift(g))
         else
            call wave(flux_id, ord, N5(g), (real(N5(1), R_P) / real(N5(g), R_P))**(2._R_P / 3._R_P), error(g), drift(g))
         endif
      enddo
      order_measured = log(error(2) / error(3)) / log(2._R_P)
      print '(A,A,A,I0,A,3ES10.2,A,F6.3,A,ES9.2)', '# ', name, ' order ', ord, ': L1 errors ', error, &
                                                   ', order ', order_measured, ', drift ', maxval(drift)
      write(label, '(A,A,I0)') name, ': smooth wave, order of the scheme of order ', ord
      if (ord == 1_I4P) then
         call gate(abs(order_measured - 1._R_P) <= 0.1_R_P, trim(label))
      else
         call gate(order_measured >= 4.5_R_P, trim(label))
      endif
      write(label, '(A,A,I0)') name, ': smooth wave, conservation, order ', ord
      call gate(maxval(drift) <= 1.e-12_R_P, trim(label))
   enddo
   endsubroutine smooth_wave

   subroutine wave(flux_id, order, n, cfl_scale, error, drift)
   !< One period of the density wave on n cells: the L1 density error and the largest relative drift of the totals.
   integer(I4P), intent(in)  :: flux_id, order, n       !< Solver, order, cells.
   real(R_P),    intent(in)  :: cfl_scale               !< Factor of the CFL number.
   real(R_P),    intent(out) :: error, drift            !< L1 error, conservation drift.
   real(R_P)                 :: q(NV,1-NG:n+NG), q0(NV,1-NG:n+NG) !< States, initial states.
   real(R_P)                 :: h, x                    !< Grid step, cell centre.
   integer(I4P)              :: i, k, nfallback         !< Counters, fallen-back faces.
   logical                   :: ok                      !< Admissible run.

   h = 1._R_P / real(n, R_P)
   do i=1, n
      x = (real(i, R_P) - 0.5_R_P) * h
      q(:,i) = conservative(1._R_P + 0.2_R_P * sin(2._R_P * PI * x), 1._R_P, 0._R_P, 0._R_P, 1._R_P)
   enddo
   q0 = q
   nfallback = 0_I4P
   call run(order, flux_id, .false., q, n, h, 1._R_P, BC_PERIODIC, 0.5_R_P, cfl_scale, ok, nfallback)
   error = sum(abs(q(1,1:n) - q0(1,1:n))) * h
   drift = 0._R_P
   do k=1, NV
      if (k == 3 .or. k == 4) cycle ! zero momenta: no size to drift against
      drift = max(drift, abs(sum(q(k,1:n)) - sum(q0(k,1:n))) / sum(abs(q0(k,1:n))))
   enddo
   if (.not.ok) error = huge(1._R_P)
   endsubroutine wave

   subroutine toro_tests(flux_id, name)
   !< Gate 2: Toro's five tests at three resolutions, first order and fifth order with the limiter.
   integer(I4P), intent(in) :: flux_id                         !< Solver.
   character(*), intent(in) :: name                            !< Its name.
   integer(I4P), parameter  :: NS(3) = [100_I4P, 200_I4P, 400_I4P] !< Grids.
   real(R_P)                :: error(3)                        !< L1 density errors.
   logical                  :: admissible_runs                 !< Every stage of every run admissible.
   integer(I4P)             :: t, g, o, ord, nfallback, unit   !< Counters, order, fallen-back faces, unit.
   real(R_P), allocatable   :: profile(:,:)                    !< Figure data at N = 200.
   character(96)            :: label                           !< Gate label.

   do t=1, 5
      allocate(profile(4,200))
      do o=1, 2
         ord = merge(1_I4P, 5_I4P, o == 1)
         admissible_runs = .true.
         nfallback = 0_I4P
         do g=1, 3
            call shock_tube(flux_id, ord, t, NS(g), error(g), admissible_runs, nfallback, profile, o)
         enddo
         print '(A,A,A,I0,A,I0,A,3ES10.2,A,L1,A,I0)', '# ', name, ' Toro ', t, ' order ', ord, ': L1 errors ', error, &
                                                      ', admissible ', admissible_runs, ', fallbacks ', nfallback
         write(label, '(A,A,I0,A,I0)') name, ': Toro test ', t, ', L1 error falls with N, order ', ord
         call gate(error(2) < error(1) .and. error(3) < error(2), trim(label))
         write(label, '(A,A,I0,A,I0)') name, ': Toro test ', t, ', every stage admissible, order ', ord
         call gate(admissible_runs, trim(label))
      enddo
      if (len_trim(directory) > 0 .and. name == 'exact') then
         open(newunit=unit, file=trim(directory)//'/euler1d-test'//achar(48 + t)//'.dat', action='write', &
              status='replace')
         write(unit, '(A,I0,A)') '# Toro test ', t, ', N = 200: x, exact rho, first-order rho, fifth-order rho'
         do g=1, 200
            write(unit, '(4ES24.15E3)') profile(:,g)
         enddo
         close(unit)
      endif
      deallocate(profile)
   enddo
   endsubroutine toro_tests

   subroutine shock_tube(flux_id, order, t, n, error, admissible_runs, nfallback, profile, column)
   !< Toro's test t on n cells: the L1 density error against the exact solution at the cell centres.
   integer(I4P), intent(in)    :: flux_id, order, t, n      !< Solver, order, test, cells.
   real(R_P),    intent(out)   :: error                     !< L1 density error.
   logical,      intent(inout) :: admissible_runs           !< Every stage admissible so far.
   integer(I4P), intent(inout) :: nfallback                 !< Fallen-back faces.
   real(R_P),    intent(inout) :: profile(:,:)              !< Figure data (N = 200 only).
   integer(I4P), intent(in)    :: column                    !< 1 first order, 2 fifth order.
   real(R_P)                   :: q(NV,1-NG:n+NG)           !< States.
   real(R_P)                   :: h, x, p_star, u_star, r, u, p !< Grid step, centre, exact solution.
   integer(I4P)                :: i, iterations, side       !< Counters, Newton steps, side.
   logical                     :: ok                        !< Admissible run.

   h = 1._R_P / real(n, R_P)
   do i=1, n
      x = (real(i, R_P) - 0.5_R_P) * h
      if (x < 0.5_R_P) then
         q(:,i) = conservative(TORO(1,t), TORO(2,t), 0._R_P, 0._R_P, TORO(3,t))
      else
         q(:,i) = conservative(TORO(4,t), TORO(5,t), 0._R_P, 0._R_P, TORO(6,t))
      endif
   enddo
   call run(order, flux_id, order == 5_I4P, q, n, h, TORO_TIME(t), BC_TRANSMISSIVE, 0.5_R_P, 1._R_P, ok, nfallback)
   admissible_runs = admissible_runs .and. ok
   call ruth_euler_exact_star(GAMMA, TORO(1,t), TORO(2,t), TORO(3,t), TORO(4,t), TORO(5,t), TORO(6,t), &
                              p_star, u_star, iterations)
   error = 0._R_P
   do i=1, n
      x = (real(i, R_P) - 0.5_R_P) * h
      call ruth_euler_exact_sample(GAMMA, TORO(1,t), TORO(2,t), TORO(3,t), TORO(4,t), TORO(5,t), TORO(6,t), &
                                   p_star, u_star, (x - 0.5_R_P) / TORO_TIME(t), r, u, p, side)
      error = error + abs(q(1,i) - r) * h
      if (n == size(profile, 2)) then
         profile(1,i) = x
         profile(2,i) = r
         profile(2+column,i) = q(1,i)
      endif
   enddo
   if (.not.ok) error = huge(1._R_P)
   endsubroutine shock_tube
endprogram ruth_vv_euler1d
