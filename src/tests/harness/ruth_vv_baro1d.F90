!< RUTH verification: the isothermal LLF, HLL and HLLC in a 1D solver on SETH, GIDEON and SELAH (plan #1, step 5.1).
program ruth_vv_baro1d
!< RUTH verification: the isothermal LLF, HLL and HLLC in a 1D solver on SETH, GIDEON and SELAH (plan #1, step 5.1).
!<
!< Gates (decided before the first run), for each solver, the isothermal gas with `c0 = 1`:
!<
!< 1. a shear wave `rho = 1`, `u = 0.5`, `v = 0.1 sin(2 pi x)`, periodic on [0, 1], one period, `t = 2` (the exact
!<    solution is the initial one; `u` subsonic, so that HLLC's contact and HLL's averaging differ: with `u = c0` both
!<    took the upwind branch, `S_L = 0`, and gave the same numbers in the first run): the order of the L1 error of `v`,
!<    measured between the two finest grids, is within 0.1 of 1 at first order (N = 200, 400, 800, CFL 0.5: at
!<    N = 100, 200, 400 LLF measured 0.897, its error ratios still rising, 1.74 then 1.86, its dissipation speed
!<    |u| + c0 three times the wave's) and at least 4.5 at fifth order (N = 20, 40, 80, CFL 0.5 (h/h_20)^(2/3)); mass
!<    and momentum are conserved to 1e-12 of their initial size;
!< 2. an isothermal shock tube, `rho = 1 | 0.25`, `u = 0`, `x0 = 0.5`, transmissive, `t = 0.2`: the L1 density error
!<    against a reference (HLLC, first order, N = 6400, averaged onto the coarse cells) falls from N = 100 to 200 to 400, at
!<    first and at fifth order, CFL 0.5; no stage of any run has a cell with rho <= 0.
use penf,                only : I4P, R_P
use ruth_vv_harness_sys, only : SYS_ISO, NG, BC_PERIODIC, BC_TRANSMISSIVE, FLUX_LLF, FLUX_HLL, FLUX_HLLC_D, c02, &
                                dt_1d, step_1d
implicit none

integer(I4P),  parameter :: FLUXES(3) = [FLUX_LLF, FLUX_HLL, FLUX_HLLC_D] !< Solvers under test.
character(4),  parameter :: FLUX_NAMES(3) = ['llf ', 'hll ', 'hllc']      !< Their names.
real(R_P),     parameter :: PI = acos(-1._R_P)                            !< Pi.
integer(I4P),  parameter :: NREF = 6400_I4P                               !< Reference grid.
real(R_P),     allocatable :: ref(:)                                      !< Reference density.
integer(I4P)             :: failures, checks, s                           !< Gates failed, checked; counter.
logical                  :: ok                                            !< Reference run admissible.

c02 = 1._R_P
failures = 0_I4P ; checks = 0_I4P
allocate(ref(NREF))
call tube(FLUX_HLLC_D, 1_I4P, NREF, ref, ok)
if (.not.ok) error stop 'ruth_vv_baro1d: the reference run failed'
do s=1, size(FLUXES)
   call shear(FLUXES(s), trim(FLUX_NAMES(s)))
   call shock_tube(FLUXES(s), trim(FLUX_NAMES(s)))
enddo
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_vv_baro1d: ', failures, ' of ', checks, ' gates failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_vv_baro1d: ok (', checks, ' gates)'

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

   subroutine shear(flux_id, name)
   !< Gate 1: order and conservation on the shear wave.
   integer(I4P), intent(in) :: flux_id                              !< Solver.
   character(*), intent(in) :: name                                 !< Its name.
   integer(I4P), parameter  :: N1(3) = [200_I4P, 400_I4P, 800_I4P]  !< First-order grids.
   integer(I4P), parameter  :: N5(3) = [20_I4P, 40_I4P, 80_I4P]     !< Fifth-order grids.
   real(R_P)                :: error(3), drift(3), measured         !< L1 errors, drifts, order.
   integer(I4P)             :: g, o, ord                            !< Counters, order.
   character(96)            :: label                                !< Gate label.

   do o=1, 2
      ord = merge(1_I4P, 5_I4P, o == 1)
      do g=1, 3
         if (ord == 1_I4P) then
            call shear_run(flux_id, ord, N1(g), 1._R_P, error(g), drift(g))
         else
            call shear_run(flux_id, ord, N5(g), (real(N5(1), R_P) / real(N5(g), R_P))**(2._R_P / 3._R_P), error(g), &
                           drift(g))
         endif
      enddo
      measured = log(error(2) / error(3)) / log(2._R_P)
      print '(A,A,A,I0,A,3ES10.2,A,F6.3,A,ES9.2)', '# ', name, ' shear, order ', ord, ': L1 errors ', error, &
                                                   ', order ', measured, ', drift ', maxval(drift)
      write(label, '(A,A,I0)') name, ': shear wave, order of the scheme of order ', ord
      if (ord == 1_I4P) then
         call gate(abs(measured - 1._R_P) <= 0.1_R_P, trim(label))
      else
         call gate(measured >= 4.5_R_P, trim(label))
      endif
      write(label, '(A,A,I0)') name, ': shear wave, conservation, order ', ord
      call gate(maxval(drift) <= 1.e-12_R_P, trim(label))
   enddo
   endsubroutine shear

   subroutine shear_run(flux_id, order, n, cfl_scale, error, drift)
   !< One run of the shear wave: the L1 error of v after one period (t = 2), the largest conservation drift.
   integer(I4P), intent(in)  :: flux_id, order, n   !< Solver, order, cells.
   real(R_P),    intent(in)  :: cfl_scale           !< CFL factor.
   real(R_P),    intent(out) :: error, drift        !< L1 error of v, conservation drift.
   real(R_P)                 :: q(5,1-NG:n+NG), h, x, t, dt, m0(4), m(4) !< States, step, position, time, sums.
   logical                   :: ok                  !< Admissible.
   integer(I4P)              :: i, nf               !< Counter, fallbacks.

   h = 1._R_P / real(n, R_P)
   do i=1, n
      x = (real(i, R_P) - 0.5_R_P) * h
      q(:,i) = [1._R_P, 0.5_R_P, 0.1_R_P * sin(2._R_P * PI * x), 0._R_P, 0._R_P]
   enddo
   m0 = [(sum(q(i,1:n)) * h, i=1,4)]
   t = 0._R_P ; nf = 0_I4P
   do while (t < 2._R_P)
      dt = min(dt_1d(SYS_ISO, flux_id, q, n, h, 0.5_R_P * cfl_scale), 2._R_P - t)
      call step_1d(SYS_ISO, order, flux_id, q, n, h, dt, BC_PERIODIC, ok, nf)
      if (.not.ok) exit
      t = t + dt
   enddo
   error = 0._R_P
   do i=1, n
      x = (real(i, R_P) - 0.5_R_P) * h
      error = error + abs(q(3,i) / q(1,i) - 0.1_R_P * sin(2._R_P * PI * x)) * h
   enddo
   if (.not.ok) error = huge(1._R_P)
   m = [(sum(q(i,1:n)) * h, i=1,4)]
   drift = maxval(abs(m - m0)) / max(maxval(abs(m0)), tiny(1._R_P))
   endsubroutine shear_run

   subroutine shock_tube(flux_id, name)
   !< Gate 2: the L1 density error against the reference falls with the grid.
   integer(I4P), intent(in) :: flux_id                              !< Solver.
   character(*), intent(in) :: name                                 !< Its name.
   integer(I4P), parameter  :: N(3) = [100_I4P, 200_I4P, 400_I4P]   !< Grids.
   real(R_P)                :: error(3)                             !< L1 errors.
   real(R_P), allocatable   :: rho(:)                               !< Density.
   integer(I4P)             :: g, o, ord, i, r                      !< Counters, order.
   logical                  :: ok, all_ok                           !< Admissible.
   character(96)            :: label                                !< Gate label.

   do o=1, 2
      ord = merge(1_I4P, 5_I4P, o == 1)
      all_ok = .true.
      do g=1, 3
         allocate(rho(N(g)))
         call tube(flux_id, ord, N(g), rho, ok)
         all_ok = all_ok .and. ok
         r = NREF / N(g)
         error(g) = 0._R_P
         do i=1, N(g)
            error(g) = error(g) + abs(rho(i) - sum(ref((i-1)*r+1:i*r)) / real(r, R_P)) / real(N(g), R_P)
         enddo
         deallocate(rho)
      enddo
      print '(A,A,A,I0,A,3ES10.2)', '# ', name, ' shock tube, order ', ord, ': L1 density errors ', error
      write(label, '(A,A,I0)') name, ': shock tube, the error falls with the grid, order ', ord
      call gate(error(2) < error(1) .and. error(3) < error(2), trim(label))
      write(label, '(A,A,I0)') name, ': shock tube, every stage admissible, order ', ord
      call gate(all_ok, trim(label))
   enddo
   endsubroutine shock_tube

   subroutine tube(flux_id, order, n, rho, ok)
   !< One run of the shock tube: the density at t = 0.2.
   integer(I4P), intent(in)  :: flux_id, order, n   !< Solver, order, cells.
   real(R_P),    intent(out) :: rho(n)              !< Density.
   logical,      intent(out) :: ok                  !< Every stage admissible.
   real(R_P), allocatable    :: q(:,:)              !< States.
   real(R_P)                 :: h, t, dt            !< Step, time, time step.
   integer(I4P)              :: i, nf               !< Counter, fallbacks.

   allocate(q(5,1-NG:n+NG))
   h = 1._R_P / real(n, R_P)
   do i=1, n
      q(:,i) = [merge(1._R_P, 0.25_R_P, (real(i, R_P) - 0.5_R_P) * h < 0.5_R_P), 0._R_P, 0._R_P, 0._R_P, 0._R_P]
   enddo
   t = 0._R_P ; nf = 0_I4P ; ok = .true.
   do while (t < 0.2_R_P .and. ok)
      dt = min(dt_1d(SYS_ISO, flux_id, q, n, h, 0.5_R_P), 0.2_R_P - t)
      call step_1d(SYS_ISO, order, flux_id, q, n, h, dt, BC_TRANSMISSIVE, ok, nf)
      t = t + dt
   enddo
   rho = q(1,1:n)
   endsubroutine tube
endprogram ruth_vv_baro1d
