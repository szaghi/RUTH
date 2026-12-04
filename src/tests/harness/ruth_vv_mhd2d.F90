!< RUTH verification: the Orszag-Tang vortex with HLLD and GLM-HLLD on SETH, GIDEON and SELAH (plan #1, 5.3-5.4).
program ruth_vv_mhd2d
!< RUTH verification: the Orszag-Tang vortex with HLLD and GLM-HLLD on SETH, GIDEON and SELAH (plan #1, 5.3-5.4).
!<
!< The Orszag-Tang vortex on [0, 1]^2, periodic, `gamma = 5/3`, `rho = 25/(36 pi)`, `p = 5/(12 pi)`,
!< `u = (-sin 2 pi y, sin 2 pi x)`, `B = (-sin 2 pi y, sin 4 pi x) / sqrt(4 pi)`, 64^2 cells, CFL 0.4, to t = 0.5 (shocks
!< formed and interacting). Gates (decided before the first run):
!<
!< 1. HLLD and GLM-HLLD (`c_h` the largest signal speed of the initial state), at first and at fifth order: no stage has a
!<    cell with rho <= 0 or p <= 0;
!< 2. mass, momentum, energy and field conserved to 1e-12 of their initial size (the scheme is conservative, the domain
!<    periodic; GLM's damping changes only psi);
!< 3. at fifth order, the L1 norm of the discrete divergence of B (central differences) at t = 0.5 is smaller with GLM
!<    cleaning than without (step 5.4: the face solve of the `(B_n, psi)` subsystem and the damping carry the divergence
!<    errors away).
use penf,                only : I4P, R_P
use ruth,                only : ruth_mhd_conservative_to_auxiliary, ruth_mhd_fast_speed, ruth_mhd_primitive_to_conservative
use ruth_vv_harness_sys, only : SYS_MHD, NG, BC_PERIODIC, FLUX_HLLC_D, FLUX_GLM_HLLD, gamma, ch, dt_2d, step_2d
implicit none

real(R_P),    parameter :: PI = acos(-1._R_P) !< Pi.
integer(I4P), parameter :: N = 64_I4P         !< Cells per side.
real(R_P),    parameter :: T_END = 0.5_R_P    !< Final time.
integer(I4P)            :: failures, checks   !< Gates failed, checked.
real(R_P)               :: div(2)             !< Divergence norms at fifth order: HLLD, GLM-HLLD.
integer(I4P)            :: o                  !< Counter.
character(96)           :: label              !< Gate label.

gamma = 5._R_P / 3._R_P
failures = 0_I4P ; checks = 0_I4P
call set_ch
do o=1, 2
   call vortex(FLUX_HLLC_D, merge(1_I4P, 5_I4P, o == 1), 'hlld', div(1))
   call vortex(FLUX_GLM_HLLD, merge(1_I4P, 5_I4P, o == 1), 'glm-hlld', div(2))
enddo
print '(A,2ES10.2)', '# fifth order, L1 norm of div B at t = 0.5, HLLD and GLM-HLLD: ', div
write(label, '(A)') 'fifth order: GLM cleaning lowers the divergence of B'
call gate(div(2) < div(1), trim(label))
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_vv_mhd2d: ', failures, ' of ', checks, ' gates failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_vv_mhd2d: ok (', checks, ' gates)'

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

   subroutine initial(q)
   !< The Orszag-Tang state.
   real(R_P), intent(out) :: q(9,1-NG:N+NG,1-NG:N+NG) !< States.
   real(R_P)              :: h, x, y                   !< Step, position.
   integer(I4P)           :: i, j                      !< Counters.

   h = 1._R_P / real(N, R_P)
   q = 0._R_P
   do j=1, N
      do i=1, N
         x = (real(i, R_P) - 0.5_R_P) * h ; y = (real(j, R_P) - 0.5_R_P) * h
         call ruth_mhd_primitive_to_conservative(gamma, 25._R_P / (36._R_P * PI), -sin(2._R_P * PI * y),         &
                                                 sin(2._R_P * PI * x), 0._R_P, 5._R_P / (12._R_P * PI),         &
                                                 -sin(2._R_P * PI * y) / sqrt(4._R_P * PI),                     &
                                                 sin(4._R_P * PI * x) / sqrt(4._R_P * PI), 0._R_P, q(1:8,i,j))
      enddo
   enddo
   endsubroutine initial

   subroutine set_ch
   !< The cleaning speed: the largest signal speed of the initial state.
   real(R_P), allocatable :: q(:,:,:)             !< States (allocatable: too large for the stack limit of the debug flags).
   real(R_P)              :: qa(11)               !< Auxiliary state.
   integer(I4P)           :: i, j, d              !< Counters.

   allocate(q(9,1-NG:N+NG,1-NG:N+NG))
   call initial(q)
   ch = 0._R_P
   do j=1, N
      do i=1, N
         call ruth_mhd_conservative_to_auxiliary(gamma, 1._R_P, q(1:8,i,j), qa)
         do d=1, 2
            ch = max(ch, abs(qa(1+d)) + ruth_mhd_fast_speed(d, qa))
         enddo
      enddo
   enddo
   endsubroutine set_ch

   subroutine vortex(flux_id, order, name, divergence)
   !< One run: gates 1 and 2, and the divergence norm at the end.
   integer(I4P), intent(in)  :: flux_id, order      !< Solver, order.
   character(*), intent(in)  :: name                !< Solver name.
   real(R_P),    intent(out) :: divergence          !< L1 norm of the discrete div B at the end.
   real(R_P), allocatable    :: q(:,:,:)            !< States.
   real(R_P)                 :: h, t, dt, m0(8), m(8), drift !< Step, time, sums, drift.
   logical                   :: ok                  !< Admissible.
   integer(I4P)              :: i, j, k, nf         !< Counters, fallbacks.

   allocate(q(9,1-NG:N+NG,1-NG:N+NG))
   call initial(q)
   h = 1._R_P / real(N, R_P)
   m0 = [(sum(q(k,1:N,1:N)) * h * h, k=1,8)]
   t = 0._R_P ; nf = 0_I4P ; ok = .true.
   do while (t < T_END .and. ok)
      dt = min(dt_2d(SYS_MHD, flux_id, q, N, N, h, 0.4_R_P), T_END - t)
      call step_2d(SYS_MHD, order, flux_id, q, N, N, h, dt, BC_PERIODIC, ok, nf)
      t = t + dt
   enddo
   m = [(sum(q(k,1:N,1:N)) * h * h, k=1,8)]
   drift = maxval(abs(m - m0)) / max(maxval(abs(m0)), tiny(1._R_P))
   divergence = 0._R_P
   do j=1, N
      do i=1, N
         divergence = divergence + abs((q(6,i+1,j) - q(6,i-1,j)) / (2._R_P * h) + &
                                       (q(7,i,j+1) - q(7,i,j-1)) / (2._R_P * h)) * h * h
      enddo
   enddo
   print '(A,A,A,I0,A,L1,A,ES9.2,A,ES9.2,A,I0)', '# ', name, ' order ', order, ': admissible ', ok, ', drift ', drift, &
                                                ', |div B|_1 ', divergence, ', fallen-back faces ', nf
   write(label, '(A,A,I0)') name, ': Orszag-Tang, every stage admissible, order ', order
   call gate(ok, trim(label))
   write(label, '(A,A,I0)') name, ': Orszag-Tang, conservation, order ', order
   call gate(drift <= 1.e-12_R_P, trim(label))
   endsubroutine vortex
endprogram ruth_vv_mhd2d
