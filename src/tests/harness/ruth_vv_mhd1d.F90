!< RUTH verification: MHD LLF, HLL, HLLD and GLM-HLLD in a 1D solver on SETH, GIDEON and SELAH (plan #1, 5.3-5.4).
program ruth_vv_mhd1d
!< RUTH verification: MHD LLF, HLL, HLLD and GLM-HLLD in a 1D solver on SETH, GIDEON and SELAH (plan #1, 5.3-5.4).
!<
!< Gates (decided before the first run), for each solver (LLF, HLL, HLLD, and HLLD with GLM cleaning, `c_h = 2`):
!<
!< 1. a circularly polarised Alfven wave, `rho = 1`, `p = 0.1`, `u_x = 0`, `B_x = 1`, `B_y = 0.1 sin(2 pi x)`,
!<    `B_z = 0.1 cos(2 pi x)`, `(u_y, u_z) = -(B_y, B_z)`, `gamma = 5/3`, periodic on [0, 1], one period (the exact solution
!<    is the initial one): the order of the L1 error of `B_y`, measured between the two finest grids, is within 0.1 of 1
!<    at first order (N = 100, 200, 400, CFL 0.5) and at least 4.5 at fifth order (N = 20, 40, 80, CFL 0.5 (h/h_20)^(2/3));
!<    mass, momentum, energy and field conserved to 1e-12 of their initial size;
!< 2. Brio & Wu's shock tube (`rho, p, B_y = 1, 1, 1 | 0.125, 0.1, -1`, `B_x = 0.75`, `gamma = 2`, `x0 = 0.5`,
!<    transmissive, `t = 0.1`): the L1 density error against a reference (HLLD, first order, N = 6400, averaged onto the
!<    coarse cells) falls from N = 100 to 200 to 400, at first and at fifth order, CFL 0.5; no stage of any run has a
!<    cell with rho <= 0 or p <= 0.
use penf,                only : I4P, R_P
use ruth,                only : ruth_mhd_primitive_to_conservative
use ruth_vv_harness_sys, only : SYS_MHD, NG, BC_PERIODIC, BC_TRANSMISSIVE, FLUX_LLF, FLUX_HLL, FLUX_HLLC_D,            &
                                FLUX_GLM_HLLD, gamma, ch, dt_1d, step_1d
implicit none

integer(I4P),  parameter :: FLUXES(4) = [FLUX_LLF, FLUX_HLL, FLUX_HLLC_D, FLUX_GLM_HLLD] !< Solvers under test.
character(8),  parameter :: FLUX_NAMES(4) = ['llf     ', 'hll     ', 'hlld    ', 'glm-hlld'] !< Their names.
real(R_P),     parameter :: PI = acos(-1._R_P)                            !< Pi.
integer(I4P),  parameter :: NREF = 6400_I4P                               !< Reference grid.
real(R_P),     allocatable :: ref(:)                                      !< Reference density.
integer(I4P)             :: failures, checks, s                           !< Gates failed, checked; counter.
logical                  :: ok                                            !< Reference run admissible.

ch = 2._R_P
failures = 0_I4P ; checks = 0_I4P
allocate(ref(NREF))
call brio_wu_run(FLUX_HLLC_D, 1_I4P, NREF, ref, ok)
if (.not.ok) error stop 'ruth_vv_mhd1d: the reference run failed'
do s=1, size(FLUXES)
   call alfven(FLUXES(s), trim(FLUX_NAMES(s)))
   call brio_wu(FLUXES(s), trim(FLUX_NAMES(s)))
enddo
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_vv_mhd1d: ', failures, ' of ', checks, ' gates failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_vv_mhd1d: ok (', checks, ' gates)'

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

   subroutine alfven(flux_id, name)
   !< Gate 1: order and conservation on the circularly polarised Alfven wave.
   integer(I4P), intent(in) :: flux_id                              !< Solver.
   character(*), intent(in) :: name                                 !< Its name.
   integer(I4P), parameter  :: N1(3) = [100_I4P, 200_I4P, 400_I4P]  !< First-order grids.
   integer(I4P), parameter  :: N5(3) = [20_I4P, 40_I4P, 80_I4P]     !< Fifth-order grids.
   real(R_P)                :: error(3), drift(3), measured         !< L1 errors, drifts, order.
   integer(I4P)             :: g, o, ord                            !< Counters, order.
   character(96)            :: label                                !< Gate label.

   do o=1, 2
      ord = merge(1_I4P, 5_I4P, o == 1)
      do g=1, 3
         if (ord == 1_I4P) then
            call alfven_run(flux_id, ord, N1(g), 1._R_P, error(g), drift(g))
         else
            call alfven_run(flux_id, ord, N5(g), (real(N5(1), R_P) / real(N5(g), R_P))**(2._R_P / 3._R_P), error(g), &
                            drift(g))
         endif
      enddo
      measured = log(error(2) / error(3)) / log(2._R_P)
      print '(A,A,A,I0,A,3ES10.2,A,F6.3,A,ES9.2)', '# ', name, ' Alfven wave, order ', ord, ': L1 errors ', error, &
                                                   ', order ', measured, ', drift ', maxval(drift)
      write(label, '(A,A,I0)') name, ': Alfven wave, order of the scheme of order ', ord
      if (ord == 1_I4P) then
         call gate(abs(measured - 1._R_P) <= 0.1_R_P, trim(label))
      else
         call gate(measured >= 4.5_R_P, trim(label))
      endif
      write(label, '(A,A,I0)') name, ': Alfven wave, conservation, order ', ord
      call gate(maxval(drift) <= 1.e-12_R_P, trim(label))
   enddo
   endsubroutine alfven

   subroutine alfven_run(flux_id, order, n, cfl_scale, error, drift)
   !< One run of the Alfven wave: the L1 error of B_y after one period, the largest conservation drift.
   integer(I4P), intent(in)  :: flux_id, order, n   !< Solver, order, cells.
   real(R_P),    intent(in)  :: cfl_scale           !< CFL factor.
   real(R_P),    intent(out) :: error, drift        !< L1 error of B_y, conservation drift.
   real(R_P)                 :: q(9,1-NG:n+NG), h, x, t, dt, m0(8), m(8), by, bz !< States, step, sums, field.
   logical                   :: ok                  !< Admissible.
   integer(I4P)              :: i, nf               !< Counter, fallbacks.

   gamma = 5._R_P / 3._R_P
   h = 1._R_P / real(n, R_P)
   do i=1, n
      x = (real(i, R_P) - 0.5_R_P) * h
      by = 0.1_R_P * sin(2._R_P * PI * x) ; bz = 0.1_R_P * cos(2._R_P * PI * x)
      call ruth_mhd_primitive_to_conservative(gamma, 1._R_P, 0._R_P, -by, -bz, 0.1_R_P, 1._R_P, by, bz, q(1:8,i))
      q(9,i) = 0._R_P
   enddo
   m0 = [(sum(q(i,1:n)) * h, i=1,8)]
   t = 0._R_P ; nf = 0_I4P
   do while (t < 1._R_P)
      dt = min(dt_1d(SYS_MHD, flux_id, q, n, h, 0.5_R_P * cfl_scale), 1._R_P - t)
      call step_1d(SYS_MHD, order, flux_id, q, n, h, dt, BC_PERIODIC, ok, nf)
      if (.not.ok) exit
      t = t + dt
   enddo
   error = 0._R_P
   do i=1, n
      x = (real(i, R_P) - 0.5_R_P) * h
      error = error + abs(q(7,i) - 0.1_R_P * sin(2._R_P * PI * x)) * h
   enddo
   if (.not.ok) error = huge(1._R_P)
   m = [(sum(q(i,1:n)) * h, i=1,8)]
   drift = maxval(abs(m - m0)) / max(maxval(abs(m0)), tiny(1._R_P))
   endsubroutine alfven_run

   subroutine brio_wu(flux_id, name)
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
         call brio_wu_run(flux_id, ord, N(g), rho, ok)
         all_ok = all_ok .and. ok
         r = NREF / N(g)
         error(g) = 0._R_P
         do i=1, N(g)
            error(g) = error(g) + abs(rho(i) - sum(ref((i-1)*r+1:i*r)) / real(r, R_P)) / real(N(g), R_P)
         enddo
         deallocate(rho)
      enddo
      print '(A,A,A,I0,A,3ES10.2)', '# ', name, ' Brio-Wu, order ', ord, ': L1 density errors ', error
      write(label, '(A,A,I0)') name, ': Brio-Wu, the error falls with the grid, order ', ord
      call gate(error(2) < error(1) .and. error(3) < error(2), trim(label))
      write(label, '(A,A,I0)') name, ': Brio-Wu, every stage admissible, order ', ord
      call gate(all_ok, trim(label))
   enddo
   endsubroutine brio_wu

   subroutine brio_wu_run(flux_id, order, n, rho, ok)
   !< One run of Brio & Wu's shock tube: the density at t = 0.1.
   integer(I4P), intent(in)  :: flux_id, order, n   !< Solver, order, cells.
   real(R_P),    intent(out) :: rho(n)              !< Density.
   logical,      intent(out) :: ok                  !< Every stage admissible.
   real(R_P), allocatable    :: q(:,:)              !< States.
   real(R_P)                 :: h, t, dt            !< Step, time, time step.
   logical                   :: left                !< Left of the diaphragm.
   integer(I4P)              :: i, nf               !< Counter, fallbacks.

   gamma = 2._R_P
   allocate(q(9,1-NG:n+NG))
   h = 1._R_P / real(n, R_P)
   do i=1, n
      left = (real(i, R_P) - 0.5_R_P) * h < 0.5_R_P
      call ruth_mhd_primitive_to_conservative(gamma, merge(1._R_P, 0.125_R_P, left), 0._R_P, 0._R_P, 0._R_P, &
                                              merge(1._R_P, 0.1_R_P, left), 0.75_R_P, merge(1._R_P, -1._R_P, left), &
                                              0._R_P, q(1:8,i))
      q(9,i) = 0._R_P
   enddo
   t = 0._R_P ; nf = 0_I4P ; ok = .true.
   do while (t < 0.1_R_P .and. ok)
      dt = min(dt_1d(SYS_MHD, flux_id, q, n, h, 0.5_R_P), 0.1_R_P - t)
      call step_1d(SYS_MHD, order, flux_id, q, n, h, dt, BC_TRANSMISSIVE, ok, nf)
      t = t + dt
   enddo
   rho = q(1,1:n)
   endsubroutine brio_wu_run
endprogram ruth_vv_mhd1d
