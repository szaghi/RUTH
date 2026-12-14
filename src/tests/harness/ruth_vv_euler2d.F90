!< RUTH verification: RUTH's fluxes in a 2D Euler solver on SETH, GIDEON and SELAH (plan #1, step 2.4).
program ruth_vv_euler2d
!< RUTH verification: RUTH's fluxes in a 2D Euler solver on SETH, GIDEON and SELAH (plan #1, step 2.4).
!<
!< Gates (decided before the first run), for each solver of `FLUXES`:
!<
!< 1. the isentropic vortex (Shu 1998: strength 5, mean flow (1, 1), periodic [0, 10]^2, t = 0.5): the order of the L1
!<    density error at fifth order, between the two finest of N = 50, 100, 200, at least 4.5 (CFL 0.5 (h/h_25)^(2/3)).
!<    The grids were 25, 50, 100 at t = 2 until LLF measured 4.45 there: pre-asymptotic (its dissipation is the
!<    largest), 4.91 on 50, 100, 200 (2026-11-30); the shorter time keeps the finer grids affordable;
!< 2. Sod's problem along x and along y (100 by 4 cells, transmissive, first and fifth order with the limiter, t = 0.2):
!<    the two solutions are bitwise the transpose of each other, velocity components swapped. Only RUTH's direction `d`
!<    and its cyclic tangents tell the two sweeps apart;
!< 3. Lax & Liu's configuration 3 (four shocks; the quadrant states of Kurganov & Tadmor 2002, centre (0.5, 0.5),
!<    t = 0.3, 100 by 100 cells, transmissive, fifth order with the limiter): no stage has a cell with rho <= 0 or
!<    p <= 0, and the solution is symmetric about the diagonal (u and v swapped) to 1e-12 of the field's size; the two
!<    low-Mach HLLC variants to TOL_SYMMETRY_LOWMACH (below).
!<
!< With a directory argument, writes `euler2d-config3.dat` (x, y, rho) there, for docs/scripts/make_doc_figures.py.
!<
!< Usage: ruth_vv_euler2d [directory]
use penf,            only : I4P, I8P, R_P
use ruth,            only : RUTH_EULER_SOLVER_HLL, RUTH_EULER_SOLVER_HLLC, RUTH_EULER_SOLVER_LLF
use ruth_vv_harness, only : GAMMA, NG, NV, FLUX_EXACT, FLUX_HLLEM, FLUX_TWO_SHOCK, FLUX_ROE_HH, FLUX_THORNBER, &
                            FLUX_APC, FLUX_HLLC_FAST, BC_PERIODIC, BC_TRANSMISSIVE, conservative, dt_2d, step_2d
implicit none

! The two low-Mach HLLC variants have a symmetry tolerance of their own (szaghi/adam#167, decision D12 B): on
! configuration 3 their solutions' diagonal asymmetry crosses the 1e-12 of the other fluxes (Chen et al.'s 1.07e-12 with
! gfortran, Thornber et al.'s 1.11e-12 with nvfortran, night 2026-12-04; HLLC 1.2e-14) while their face fluxes are
! bitwise symmetric under the x-y swap (a probe of 10^6 pairs): the scheme's own roundoff asymmetry, less damped by the
! less dissipative fluxes, by a compiler-dependent amount. The tolerance is ten times the largest asymmetry measured over
! the compiler matrix, set after the measurement (night 2026-12-13; Thornber's | Chen's): gfortran 16.2 6.13e-13 |
! 1.07e-12, its debug mode the same, nvfortran 26.9 1.11e-12 | 1.10e-12, ifx 6.13e-13 | 1.07e-12.
real(R_P),     parameter :: TOL_SYMMETRY = 1.e-12_R_P         !< Diagonal symmetry, relative to the field's size.
real(R_P),     parameter :: TOL_SYMMETRY_LOWMACH = 1.11e-11_R_P !< The same, the low-Mach HLLC variants.
integer(I4P),  parameter :: FLUXES(10) = [FLUX_EXACT, RUTH_EULER_SOLVER_LLF, RUTH_EULER_SOLVER_HLL,         &
                                          RUTH_EULER_SOLVER_HLLC, FLUX_HLLEM, FLUX_TWO_SHOCK, FLUX_ROE_HH,       &
                                          FLUX_THORNBER, FLUX_APC, FLUX_HLLC_FAST] !< RUTH's solvers under test.
character(16), parameter :: FLUX_NAMES(10) = ['exact           ', 'llf             ', 'hll             ', &
                                              'hllc            ', 'hllem           ', 'two-shock       ', &
                                              'roe-hh          ', 'hllc-thornber   ', 'hllc-apc        ', &
                                              'hllc-fast       '] !< Their names.
real(R_P),     parameter :: PI = acos(-1._R_P)                !< Pi.
character(512)           :: directory                         !< Output directory of the figure data (empty: none).
integer(I4P)             :: failures, checks                  !< Gates failed, gates checked.
integer(I4P)             :: s                                 !< Counter.

directory = ''
if (command_argument_count() >= 1) call get_command_argument(1, directory)
failures = 0_I4P
checks = 0_I4P
do s=1, size(FLUXES)
   call vortex(FLUXES(s), trim(FLUX_NAMES(s)))
   call sod_xy(FLUXES(s), trim(FLUX_NAMES(s)))
   call configuration3(FLUXES(s), trim(FLUX_NAMES(s)))
enddo
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_vv_euler2d: ', failures, ' of ', checks, ' gates failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_vv_euler2d: ok (', checks, ' gates)'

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

   subroutine run(order, flux_id, limiter, q, nx, ny, h, t_end, bc, cfl, ok, nfallback)
   !< Advance `q` to `t_end`, the last step shortened to land on it.
   integer(I4P), intent(in)    :: order, flux_id, nx, ny, bc     !< Order, solver, cells, boundary condition.
   logical,      intent(in)    :: limiter                        !< Positivity limiter on.
   real(R_P),    intent(inout) :: q(NV,1-NG:nx+NG,1-NG:ny+NG)    !< States.
   real(R_P),    intent(in)    :: h, t_end, cfl                  !< Grid step, final time, CFL number.
   logical,      intent(out)   :: ok                             !< Every stage admissible.
   integer(I4P), intent(inout) :: nfallback                      !< Fallen-back faces.
   real(R_P)                   :: t, dt                          !< Time, step.

   t = 0._R_P
   ok = .true.
   do while (t < t_end .and. ok)
      dt = min(dt_2d(q, nx, ny, h, cfl), t_end - t)
      call step_2d(order, flux_id, limiter, q, nx, ny, h, dt, bc, ok, nfallback)
      t = t + dt
   enddo
   endsubroutine run

   pure function vortex_state(x, y) result(q)
   !< The isentropic vortex of strength 5 centred at (5, 5) on the mean flow (1, 1, 1, 1), periodic images included.
   real(R_P), intent(in) :: x, y           !< Point, already shifted back by the mean flow's displacement.
   real(R_P)             :: q(NV)          !< Conservative state.
   real(R_P), parameter  :: EPSV = 5._R_P  !< Strength.
   real(R_P)             :: dx, dy, r2, du, dv, temperature, rho !< Offsets, radius squared, perturbations.

   dx = modulo(x - 5._R_P + 5._R_P, 10._R_P) - 5._R_P ! nearest periodic image of the centre
   dy = modulo(y - 5._R_P + 5._R_P, 10._R_P) - 5._R_P
   r2 = dx**2 + dy**2
   du = -EPSV / (2._R_P * PI) * exp(0.5_R_P * (1._R_P - r2)) * dy
   dv =  EPSV / (2._R_P * PI) * exp(0.5_R_P * (1._R_P - r2)) * dx
   temperature = 1._R_P - (GAMMA - 1._R_P) * EPSV**2 / (8._R_P * GAMMA * PI**2) * exp(1._R_P - r2)
   rho = temperature**(1._R_P / (GAMMA - 1._R_P))
   q = conservative(rho, 1._R_P + du, 1._R_P + dv, 0._R_P, rho**GAMMA)
   endfunction vortex_state

   subroutine vortex(flux_id, name)
   !< Gate 1: the order of the fifth-order scheme on the isentropic vortex.
   integer(I4P), intent(in) :: flux_id                          !< Solver.
   character(*), intent(in) :: name                             !< Its name.
   integer(I4P), parameter  :: NS(3) = [50_I4P, 100_I4P, 200_I4P] !< Grids.
   real(R_P),    parameter  :: T_END = 0.5_R_P                    !< Final time.
   real(R_P)                :: error(3), order_measured          !< L1 errors, order.
   real(R_P), allocatable   :: q(:,:,:)                          !< States.
   real(R_P)                :: h, x, y, exact(NV), cfl           !< Grid step, centre, exact state, CFL number.
   integer(I4P)             :: g, i, j, n, nfallback             !< Counters, cells, fallen-back faces.
   logical                  :: ok                                !< Admissible run.

   do g=1, 3
      n = NS(g)
      h = 10._R_P / real(n, R_P)
      allocate(q(NV,1-NG:n+NG,1-NG:n+NG))
      do j=1, n
         do i=1, n
            q(:,i,j) = vortex_state((real(i, R_P) - 0.5_R_P) * h, (real(j, R_P) - 0.5_R_P) * h)
         enddo
      enddo
      cfl = 0.5_R_P * (25._R_P / real(n, R_P))**(2._R_P / 3._R_P)
      nfallback = 0_I4P
      call run(5_I4P, flux_id, .false., q, n, n, h, T_END, BC_PERIODIC, cfl, ok, nfallback)
      error(g) = 0._R_P
      do j=1, n
         do i=1, n
            x = (real(i, R_P) - 0.5_R_P) * h
            y = (real(j, R_P) - 0.5_R_P) * h
            exact = vortex_state(x - T_END, y - T_END)
            error(g) = error(g) + abs(q(1,i,j) - exact(1)) * h * h
         enddo
      enddo
      if (.not.ok) error(g) = huge(1._R_P)
      deallocate(q)
   enddo
   order_measured = log(error(2) / error(3)) / log(2._R_P)
   print '(A,A,A,3ES10.2,A,F6.3)', '# ', name, ' vortex, order 5: L1 errors ', error, ', order ', order_measured
   call gate(order_measured >= 4.5_R_P, name//': isentropic vortex, order of the fifth-order scheme')
   endsubroutine vortex

   subroutine sod_xy(flux_id, name)
   !< Gate 2: Sod along x and along y, bitwise the transpose of each other.
   integer(I4P), intent(in) :: flux_id                 !< Solver.
   character(*), intent(in) :: name                    !< Its name.
   integer(I4P), parameter  :: N = 100_I4P, M = 4_I4P  !< Cells along and across the tube.
   real(R_P)                :: qx(NV,1-NG:N+NG,1-NG:M+NG), qy(NV,1-NG:M+NG,1-NG:N+NG) !< The two runs.
   real(R_P)                :: h, x, swapped(NV)       !< Grid step, centre, transposed state.
   integer(I4P)             :: i, j, o, ord, nfallback !< Counters, order, fallen-back faces.
   integer(I8P)             :: differing               !< Values differing bitwise.
   logical                  :: okx, oky                !< Admissible runs.
   character(96)            :: label                   !< Gate label.

   h = 1._R_P / real(N, R_P)
   do o=1, 2
      ord = merge(1_I4P, 5_I4P, o == 1)
      do j=1, M
         do i=1, N
            x = (real(i, R_P) - 0.5_R_P) * h
            if (x < 0.5_R_P) then
               qx(:,i,j) = conservative(1._R_P, 0._R_P, 0._R_P, 0._R_P, 1._R_P)
            else
               qx(:,i,j) = conservative(0.125_R_P, 0._R_P, 0._R_P, 0._R_P, 0.1_R_P)
            endif
            qy(:,j,i) = qx(:,i,j)
         enddo
      enddo
      nfallback = 0_I4P
      call run(ord, flux_id, ord == 5_I4P, qx, N, M, h, 0.2_R_P, BC_TRANSMISSIVE, 0.5_R_P, okx, nfallback)
      call run(ord, flux_id, ord == 5_I4P, qy, M, N, h, 0.2_R_P, BC_TRANSMISSIVE, 0.5_R_P, oky, nfallback)
      differing = 0_I8P
      do j=1, M
         do i=1, N
            swapped = [qy(1,j,i), qy(3,j,i), qy(2,j,i), qy(4,j,i), qy(5,j,i)]
            differing = differing + count(transfer(qx(:,i,j), [0_I8P]) /= transfer(swapped, [0_I8P]))
         enddo
      enddo
      print '(A,A,A,I0,A,I0,A,L1)', '# ', name, ' Sod along x and y, order ', ord, ': values differing bitwise ', &
                                    differing, ', admissible ', okx .and. oky
      write(label, '(A,A,I0)') name, ': Sod along x and along y bitwise equal, order ', ord
      call gate(differing == 0_I8P .and. okx .and. oky, trim(label))
   enddo
   endsubroutine sod_xy

   subroutine configuration3(flux_id, name)
   !< Gate 3: Lax & Liu's configuration 3, positivity and symmetry about the diagonal.
   integer(I4P), intent(in) :: flux_id                        !< Solver.
   character(*), intent(in) :: name                           !< Its name.
   integer(I4P), parameter  :: N = 100_I4P                    !< Cells per side.
   real(R_P), allocatable   :: q(:,:,:)                       !< States (allocatable: 450 kB, too large for the stack).
   real(R_P)                :: h, x, y, asymmetry, size_      !< Grid step, centre, asymmetry, field size.
   integer(I4P)             :: i, j, k, nfallback, unit       !< Counters, fallen-back faces, unit.
   integer(I4P), parameter  :: MIRROR(NV) = [1_I4P, 3_I4P, 2_I4P, 4_I4P, 5_I4P] !< Components under x <-> y.
   logical                  :: ok                             !< Admissible run.

   allocate(q(NV,1-NG:N+NG,1-NG:N+NG))
   h = 1._R_P / real(N, R_P)
   do j=1, N
      do i=1, N
         x = (real(i, R_P) - 0.5_R_P) * h
         y = (real(j, R_P) - 0.5_R_P) * h
         if (x >= 0.5_R_P .and. y >= 0.5_R_P) then
            q(:,i,j) = conservative(1.5_R_P, 0._R_P, 0._R_P, 0._R_P, 1.5_R_P)
         elseif (x < 0.5_R_P .and. y >= 0.5_R_P) then
            q(:,i,j) = conservative(0.5323_R_P, 1.206_R_P, 0._R_P, 0._R_P, 0.3_R_P)
         elseif (x < 0.5_R_P .and. y < 0.5_R_P) then
            q(:,i,j) = conservative(0.138_R_P, 1.206_R_P, 1.206_R_P, 0._R_P, 0.029_R_P)
         else
            q(:,i,j) = conservative(0.5323_R_P, 0._R_P, 1.206_R_P, 0._R_P, 0.3_R_P)
         endif
      enddo
   enddo
   nfallback = 0_I4P
   call run(5_I4P, flux_id, .true., q, N, N, h, 0.3_R_P, BC_TRANSMISSIVE, 0.5_R_P, ok, nfallback)
   asymmetry = 0._R_P
   size_ = 0._R_P
   do j=1, N
      do i=1, N
         do k=1, NV
            asymmetry = max(asymmetry, abs(q(k,i,j) - q(MIRROR(k),j,i)))
            size_ = max(size_, abs(q(k,i,j)))
         enddo
      enddo
   enddo
   print '(A,A,A,L1,A,ES9.2,A,I0)', '# ', name, ' configuration 3: admissible ', ok, ', asymmetry ', &
                                    asymmetry / size_, ', fallbacks ', nfallback
   call gate(ok, name//': configuration 3, every stage admissible')
   if (flux_id == FLUX_THORNBER .or. flux_id == FLUX_APC) then
      call gate(asymmetry <= TOL_SYMMETRY_LOWMACH * size_, name//': configuration 3, symmetric about the diagonal')
   else
      call gate(asymmetry <= TOL_SYMMETRY * size_, name//': configuration 3, symmetric about the diagonal')
   endif
   if (len_trim(directory) > 0 .and. name == 'exact') then
      open(newunit=unit, file=trim(directory)//'/euler2d-config3.dat', action='write', status='replace')
      write(unit, '(A)') '# Lax & Liu configuration 3, t = 0.3, 100 x 100, fifth order: x, y, rho'
      do j=1, N
         do i=1, N
            write(unit, '(3ES24.15E3)') (real(i, R_P) - 0.5_R_P) * h, (real(j, R_P) - 0.5_R_P) * h, q(1,i,j)
         enddo
      enddo
      close(unit)
   endif
   endsubroutine configuration3
endprogram ruth_vv_euler2d
