!< RUTH verification: the Euler solver of the integration harness (plan #1, step 2.4), around RUTH's fluxes.
module ruth_vv_harness
!< RUTH verification: the Euler solver of the integration harness (plan #1, step 2.4), around RUTH's fluxes.
!<
!< A minimal conservative finite-difference solver of the 3D Euler equations on 1D lines and 2D grids, whose only
!< own code is the glue: the operators come from the family, the face fluxes from RUTH.
!<
!< * **Space** (SETH, GIDEON): point values at the cell centres, `dq/dt = -(F_{i+1/2} - F_{i-1/2})/h` per direction.
!<   First order: the face flux of the two cell states. Fifth order: the alternative formulation of the WENO finite
!<   differences (Shu & Osher 1988; Jiang, Shu & Zhang 2013; SETH's interpolation path): the characteristic variables
!<   of the face (Roe eigenvectors, `ruth_euler_eigenvectors`) interpolated to it from both sides by SETH's
!<   `seth_weno5_js_interp`, the face flux of the two states, corrected to fifth order with the even derivatives of the
!<   node fluxes, `F = F0 - h^2/24 f_xx + 7 h^4/5760 f_xxxx`, the derivatives from GIDEON (`gideon_fd_face_d2_c4`,
!<   `gideon_fd_face_d4_c2`). A face state with `rho <= 0` or `p <= 0` falls back to the cell states (counted). With
!<   the limiter on, each face flux is blended with the first-order one by SETH's positivity limiter (Hu, Adams & Shu
!<   2013, `seth_positivity_euler`). Finite differences, not finite volumes: a dimension-by-dimension finite-volume
!<   scheme is second order in 2D, this one is fifth.
!< * **Time** (SELAH): SSP-RK(3,3) in the two-register Shu-Osher form, `stepper` over the whole field.
!< * **Flux** (RUTH): the solver chosen by `flux_id`: the exact solver's Godunov flux (step 2.3, FLUX_EXACT), LLF, HLL
!<   and HLLC (step 3.2, RUTH's solver ids), and the phase-6 kernels, which have no dispatcher id (harness ids
!<   FLUX_HLLEM, FLUX_TWO_SHOCK, FLUX_ROE_HH (Roe with Harten and Hyman's fix), FLUX_THORNBER, FLUX_APC, FLUX_HLLC_FAST).
!<
!< Test harness, not library API: R8P, host memory, one face at a time.
use gideon, only : gideon_fd_face_d2_c4, gideon_fd_face_d4_c2
use penf,   only : I4P, R_P
use ruth,   only : RUTH_EULER_SOLVER_HLL, RUTH_EULER_SOLVER_HLLC, RUTH_EULER_SOLVER_LLF, RUTH_IA_A, RUTH_IA_P,    &
                   RUTH_IA_U, RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, ruth_euler_conservative_to_auxiliary,           &
                   ruth_euler_eigenvectors, ruth_euler_exact_flux, ruth_euler_flux, ruth_euler_hll,             &
                   ruth_euler_hllc, ruth_euler_llf, ruth_euler_roe_average, RUTH_ROE_FIX_HARTEN_HYMAN,          &
                   ruth_euler_hllc_apc, ruth_euler_hllc_fast, ruth_euler_hllc_thornber, ruth_euler_hllem,       &
                   ruth_euler_roe, ruth_euler_two_shock
use selah,  only : box, box_interior, stepper, FORM_SHU_OSHER_2R, SCHEME_SSP_33
use seth,   only : SETH_WENO_JS_EPS, seth_positivity_euler, seth_weno5_js_interp
implicit none
private
public :: GAMMA, NG, NV, FLUX_EXACT, BC_PERIODIC, BC_TRANSMISSIVE
public :: FLUX_HLLEM, FLUX_TWO_SHOCK, FLUX_ROE_HH, FLUX_THORNBER, FLUX_APC, FLUX_HLLC_FAST
public :: euler_source_3d_i
public :: admissible, conservative, dt_1d, dt_2d, dt_3d, step_1d, step_2d, step_3d

real(R_P),    parameter :: GAMMA = 1.4_R_P           !< Specific heats ratio.
integer(I4P), parameter :: NG = 3_I4P                !< Ghost cells: WENO5 reads cells -2..3 around a face.
integer(I4P), parameter :: NV = 5_I4P                !< Conservative variables: rho, rho u, rho v, rho w, E.
integer(I4P), parameter :: FLUX_EXACT = 0_I4P        !< The exact solver's Godunov flux.
integer(I4P), parameter :: FLUX_HLLEM = 11_I4P       !< HLLEM (step 6.1).
integer(I4P), parameter :: FLUX_TWO_SHOCK = 12_I4P   !< The two-shock solver (step 6.1).
integer(I4P), parameter :: FLUX_ROE_HH = 13_I4P      !< Roe with Harten and Hyman's fix (step 6.2).
integer(I4P), parameter :: FLUX_THORNBER = 14_I4P    !< HLLC with Thornber et al.'s low-Mach correction (step 6.3).
integer(I4P), parameter :: FLUX_APC = 15_I4P         !< HLLC with Chen et al.'s low-Mach correction (step 6.3).
integer(I4P), parameter :: FLUX_HLLC_FAST = 16_I4P   !< The tuned HLLC (step 6.4).
integer(I4P), parameter :: BC_PERIODIC = 1_I4P       !< Periodic boundaries.
integer(I4P), parameter :: BC_TRANSMISSIVE = 2_I4P   !< Zero-gradient boundaries.
real(R_P),    parameter :: EPS_FLOOR = 1.e-13_R_P    !< Floors of density and pressure of the positivity limiter.

abstract interface
   pure subroutine euler_source_3d_i(x, y, z, t, s)
   !< Pointwise 3-D Euler source term evaluated at `(x, y, z)` and stage time `t`.
   import :: R_P, NV
   real(R_P), intent(in)  :: x, y, z, t !< Cell-centre coordinates and stage evaluation time.
   real(R_P), intent(out) :: s(NV)      !< Conservative source vector.
   endsubroutine euler_source_3d_i
endinterface

contains
   pure function conservative(r, u, v, w, p) result(q)
   !< The conservative state of the primitive one.
   real(R_P), intent(in) :: r, u, v, w, p !< Density, velocity, pressure.
   real(R_P)             :: q(NV)         !< Conservative state.

   q = [r, r * u, r * v, r * w, p / (GAMMA - 1._R_P) + 0.5_R_P * r * (u**2 + v**2 + w**2)]
   endfunction conservative

   pure function admissible(q) result(ok)
   !< rho > 0 and p > 0 (false for NaN too).
   real(R_P), intent(in) :: q(NV) !< Conservative state.
   logical               :: ok    !< Admissible.

   ok = q(RUTH_IQ_R) > 0._R_P
   if (ok) ok = q(RUTH_IQ_RE) - 0.5_R_P * (q(2)**2 + q(3)**2 + q(4)**2) / q(RUTH_IQ_R) > 0._R_P
   endfunction admissible

   subroutine face_flux(flux_id, d, qL, qR, f)
   !< The face flux of RUTH's solver `flux_id`.
   integer(I4P), intent(in)  :: flux_id    !< Solver.
   integer(I4P), intent(in)  :: d          !< Direction.
   real(R_P),    intent(in)  :: qL(NV)     !< Left state.
   real(R_P),    intent(in)  :: qR(NV)     !< Right state.
   real(R_P),    intent(out) :: f(NV)      !< Flux.
   logical                   :: fallback   !< Roe's HLL fallback (not reported).

   select case(flux_id)
   case(FLUX_EXACT)
      call ruth_euler_exact_flux(nv=NV, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_EULER_SOLVER_LLF)
      call ruth_euler_llf(nv=NV, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_EULER_SOLVER_HLL)
      call ruth_euler_hll(nv=NV, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_EULER_SOLVER_HLLC)
      call ruth_euler_hllc(nv=NV, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(FLUX_HLLEM)
      call ruth_euler_hllem(nv=NV, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(FLUX_TWO_SHOCK)
      call ruth_euler_two_shock(nv=NV, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(FLUX_ROE_HH)
      call ruth_euler_roe(nv=NV, gamma=GAMMA, d=d, fix=RUTH_ROE_FIX_HARTEN_HYMAN, eps=0.1_R_P, qL=qL, qR=qR, f=f, &
                          fallback=fallback)
   case(FLUX_THORNBER)
      call ruth_euler_hllc_thornber(nv=NV, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(FLUX_APC)
      call ruth_euler_hllc_apc(nv=NV, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(FLUX_HLLC_FAST)
      call ruth_euler_hllc_fast(nv=NV, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case default
      f = huge(1._R_P)
   endselect
   endsubroutine face_flux

   subroutine line_fluxes(order, flux_id, limiter, d, n, h, lam, q, fhat, nfallback)
   !< The face fluxes `fhat(:,i)` at the faces `i+1/2`, i = 0..n, of one line of cells in direction `d`.
   integer(I4P), intent(in)    :: order               !< 1 or 5.
   integer(I4P), intent(in)    :: flux_id             !< Solver.
   logical,      intent(in)    :: limiter             !< Positivity limiter on.
   integer(I4P), intent(in)    :: d                   !< Direction of the line.
   integer(I4P), intent(in)    :: n                   !< Interior cells.
   real(R_P),    intent(in)    :: h                   !< Grid step.
   real(R_P),    intent(in)    :: lam                 !< The limiter's 2 dt / (w h).
   real(R_P),    intent(in)    :: q(NV,1-NG:n+NG)     !< States, ghosts filled.
   real(R_P),    intent(out)   :: fhat(NV,0:n)        !< Face fluxes.
   integer(I4P), intent(inout) :: nfallback           !< Faces whose high-order states fell back to the cells'.
   real(R_P)                   :: fn(1-NG:n+NG,NV)    !< Node fluxes, by cell first (contiguous stencils).
   real(R_P)                   :: qa(NV+3), qaL(NV+3), qaR(NV+3), roe(NV+3) !< Auxiliary states.
   real(R_P)                   :: el(NV,NV), er(NV,NV) !< Eigenvectors of the face.
   real(R_P)                   :: w(-2:3,NV)          !< Characteristic variables of the stencil, by cell first.
   real(R_P)                   :: wl(NV), wr(NV)      !< Interpolated characteristic variables.
   real(R_P)                   :: qL(NV), qR(NV)      !< Face states.
   real(R_P)                   :: f0(NV), flow(NV), f(NV) !< Face fluxes.
   real(R_P)                   :: d2, d4, theta       !< Flux derivatives, limiting factor.
   integer(I4P)                :: i, k, m             !< Counters.

   if (order == 1_I4P) then
      do i=0, n
         call face_flux(flux_id, d, q(:,i), q(:,i+1), fhat(:,i))
      enddo
      return
   endif
   do i=1-NG, n+NG
      call ruth_euler_conservative_to_auxiliary(nv=NV, gamma=GAMMA, R=1._R_P, q=q(:,i), qa=qa)
      call ruth_euler_flux(nv=NV, d=d, q=q(:,i), qa=qa, f=f)
      fn(i,:) = f
   enddo
   do i=0, n
      call ruth_euler_conservative_to_auxiliary(nv=NV, gamma=GAMMA, R=1._R_P, q=q(:,i), qa=qaL)
      call ruth_euler_conservative_to_auxiliary(nv=NV, gamma=GAMMA, R=1._R_P, q=q(:,i+1), qa=qaR)
      call ruth_euler_roe_average(nv=NV, gamma=GAMMA, qaL=qaL, qaR=qaR, roe=roe)
      call ruth_euler_eigenvectors(nv=NV, gamma=GAMMA, d=d, qa=roe, el=el, er=er)
      do m=-2, 3
         do k=1, NV
            w(m,k) = sum(el(k,:) * q(:,i+m))
         enddo
      enddo
      do k=1, NV
         call seth_weno5_js_interp(w(:,k), w(:,k), SETH_WENO_JS_EPS, 1._R_P, wl(k), wr(k))
      enddo
      do k=1, NV
         qL(k) = sum(er(k,:) * wl)
         qR(k) = sum(er(k,:) * wr)
      enddo
      if (.not.(admissible(qL) .and. admissible(qR))) then
         qL = q(:,i)
         qR = q(:,i+1)
         nfallback = nfallback + 1_I4P
      endif
      call face_flux(flux_id, d, qL, qR, f0)
      do k=1, NV
         call gideon_fd_face_d2_c4(fn(i-2:i+3,k), h, d2)
         call gideon_fd_face_d4_c2(fn(i-2:i+3,k), h, d4)
         f(k) = f0(k) - h**2 / 24._R_P * d2 + 7._R_P * h**4 / 5760._R_P * d4
      enddo
      if (limiter) then
         call face_flux(flux_id, d, q(:,i), q(:,i+1), flow)
         call seth_positivity_euler(NV, GAMMA, lam, EPS_FLOOR, EPS_FLOOR, q(:,i), q(:,i+1), f, flow, fhat(:,i), theta)
      else
         fhat(:,i) = f
      endif
   enddo
   endsubroutine line_fluxes

   ! 1D
   subroutine ghosts_1d(q, n, bc)
   !< Fill the ghost cells of a line.
   integer(I4P), intent(in)    :: n, bc            !< Interior cells, boundary condition.
   real(R_P),    intent(inout) :: q(NV,1-NG:n+NG)  !< States.
   integer(I4P)                :: g                !< Counter.

   do g=1, NG
      if (bc == BC_PERIODIC) then
         q(:,1-g) = q(:,n+1-g)
         q(:,n+g) = q(:,g)
      else
         q(:,1-g) = q(:,1)
         q(:,n+g) = q(:,n)
      endif
   enddo
   endsubroutine ghosts_1d

   function dt_1d(q, n, h, cfl) result(dt)
   !< The time step of the CFL number `cfl`: cfl h / max(|u| + a).
   integer(I4P), intent(in) :: n                !< Interior cells.
   real(R_P),    intent(in) :: q(NV,1-NG:n+NG)  !< States.
   real(R_P),    intent(in) :: h, cfl           !< Grid step, CFL number.
   real(R_P)                :: dt               !< Time step.
   real(R_P)                :: qa(NV+3), s      !< Auxiliary state, largest speed.
   integer(I4P)             :: i                !< Counter.

   s = 0._R_P
   do i=1, n
      call ruth_euler_conservative_to_auxiliary(nv=NV, gamma=GAMMA, R=1._R_P, q=q(:,i), qa=qa)
      s = max(s, abs(qa(RUTH_IA_U)) + qa(RUTH_IA_A))
   enddo
   dt = cfl * h / s
   endfunction dt_1d

   subroutine step_1d(order, flux_id, limiter, q, n, h, dt, bc, ok, nfallback)
   !< One SSP-RK(3,3) step of a line; `ok` false, and q left at the stage, when a stage has an inadmissible cell.
   integer(I4P), intent(in)    :: order, flux_id   !< Order, solver.
   logical,      intent(in)    :: limiter          !< Positivity limiter on.
   integer(I4P), intent(in)    :: n, bc            !< Interior cells, boundary condition.
   real(R_P),    intent(inout) :: q(NV,1-NG:n+NG)  !< States.
   real(R_P),    intent(in)    :: h, dt            !< Grid step, time step.
   logical,      intent(out)   :: ok               !< Every stage admissible.
   integer(I4P), intent(inout) :: nfallback        !< Fallen-back faces.
   type(stepper)               :: st               !< Time integrator.
   type(box)                   :: bx               !< Interior box.
   real(R_P), pointer          :: r(:,:)           !< Residual register.
   real(R_P)                   :: fhat(NV,0:n)     !< Face fluxes.
   integer(I4P)                :: i, k             !< Counters.

   bx = box_interior(lb=[1_I4P, 1-NG], ub=[NV, n+NG], ngc=NG, components=.true.)
   call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, lb=[1_I4P, 1-NG], ub=[NV, n+NG], components=.true.)
   call st%begin_step(bx, q)
   ok = .true.
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, q)
      call st%rhs_register_view(r)
      call ghosts_1d(q, n, bc)
      call line_fluxes(order, flux_id, limiter, 1_I4P, n, h, 2._R_P * dt / h, q, fhat, nfallback)
      do i=1, n
         r(:,i) = -(fhat(:,i) - fhat(:,i-1)) / h
      enddo
      call st%end_stage(k, bx, dt, q)
      do i=1, n
         ok = ok .and. admissible(q(:,i))
      enddo
      if (.not.ok) exit
   enddo
   if (ok) call st%finish_step(bx, dt, q)
   call st%destroy
   call ghosts_1d(q, n, bc)
   endsubroutine step_1d

   ! 2D
   subroutine ghosts_2d(q, nx, ny, bc)
   !< Fill the ghost cells of a grid (corners are not read).
   integer(I4P), intent(in)    :: nx, ny, bc                      !< Interior cells, boundary condition.
   real(R_P),    intent(inout) :: q(NV,1-NG:nx+NG,1-NG:ny+NG)    !< States.
   integer(I4P)                :: g                               !< Counter.

   do g=1, NG
      if (bc == BC_PERIODIC) then
         q(:,1-g,1:ny)  = q(:,nx+1-g,1:ny)
         q(:,nx+g,1:ny) = q(:,g,1:ny)
         q(:,1:nx,1-g)  = q(:,1:nx,ny+1-g)
         q(:,1:nx,ny+g) = q(:,1:nx,g)
      else
         q(:,1-g,1:ny)  = q(:,1,1:ny)
         q(:,nx+g,1:ny) = q(:,nx,1:ny)
         q(:,1:nx,1-g)  = q(:,1:nx,1)
         q(:,1:nx,ny+g) = q(:,1:nx,ny)
      endif
   enddo
   endsubroutine ghosts_2d

   function dt_2d(q, nx, ny, h, cfl) result(dt)
   !< The time step of the CFL number `cfl` on a grid of step h: cfl / max((|u| + a)/h + (|v| + a)/h).
   integer(I4P), intent(in) :: nx, ny                          !< Interior cells.
   real(R_P),    intent(in) :: q(NV,1-NG:nx+NG,1-NG:ny+NG)    !< States.
   real(R_P),    intent(in) :: h, cfl                          !< Grid step, CFL number.
   real(R_P)                :: dt                              !< Time step.
   real(R_P)                :: qa(NV+3), s                     !< Auxiliary state, largest rate.
   integer(I4P)             :: i, j                            !< Counters.

   s = 0._R_P
   do j=1, ny
      do i=1, nx
         call ruth_euler_conservative_to_auxiliary(nv=NV, gamma=GAMMA, R=1._R_P, q=q(:,i,j), qa=qa)
         s = max(s, (abs(qa(RUTH_IA_U)) + qa(RUTH_IA_A)) / h + (abs(qa(RUTH_IA_U+1)) + qa(RUTH_IA_A)) / h)
      enddo
   enddo
   dt = cfl / s
   endfunction dt_2d

   subroutine step_2d(order, flux_id, limiter, q, nx, ny, h, dt, bc, ok, nfallback)
   !< One SSP-RK(3,3) step of a grid, x and y lines through the same `line_fluxes`; `ok` as `step_1d`.
   integer(I4P), intent(in)    :: order, flux_id                   !< Order, solver.
   logical,      intent(in)    :: limiter                          !< Positivity limiter on.
   integer(I4P), intent(in)    :: nx, ny, bc                       !< Interior cells, boundary condition.
   real(R_P),    intent(inout) :: q(NV,1-NG:nx+NG,1-NG:ny+NG)     !< States.
   real(R_P),    intent(in)    :: h, dt                            !< Grid step, time step.
   logical,      intent(out)   :: ok                               !< Every stage admissible.
   integer(I4P), intent(inout) :: nfallback                        !< Fallen-back faces.
   type(stepper)               :: st                               !< Time integrator.
   type(box)                   :: bx                               !< Interior box.
   real(R_P), pointer          :: r(:,:,:)                         !< Residual register.
   real(R_P), allocatable      :: fx(:,:,:), fy(:,:,:)             !< Face fluxes of the x and y faces.
   real(R_P)                   :: line(NV,1-NG:max(nx,ny)+NG)      !< One line of states.
   real(R_P)                   :: fline(NV,0:max(nx,ny))           !< Its face fluxes.
   integer(I4P)                :: i, j, k                          !< Counters.

   allocate(fx(NV,0:nx,1:ny), fy(NV,0:ny,1:nx))
   bx = box_interior(lb=[1_I4P, 1-NG, 1-NG], ub=[NV, nx+NG, ny+NG], ngc=NG, components=.true.)
   call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, lb=[1_I4P, 1-NG, 1-NG], ub=[NV, nx+NG, ny+NG], &
                      components=.true.)
   call st%begin_step(bx, q)
   ok = .true.
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, q)
      call st%rhs_register_view(r)
      call ghosts_2d(q, nx, ny, bc)
      do j=1, ny
         line(:,1-NG:nx+NG) = q(:,:,j)
         call line_fluxes(order, flux_id, limiter, 1_I4P, nx, h, 4._R_P * dt / h, line(:,1-NG:nx+NG), &
                          fline(:,0:nx), nfallback)
         fx(:,:,j) = fline(:,0:nx)
      enddo
      do i=1, nx
         line(:,1-NG:ny+NG) = q(:,i,:)
         call line_fluxes(order, flux_id, limiter, 2_I4P, ny, h, 4._R_P * dt / h, line(:,1-NG:ny+NG), &
                          fline(:,0:ny), nfallback)
         fy(:,:,i) = fline(:,0:ny)
      enddo
      do j=1, ny
         do i=1, nx
            r(:,i,j) = -(fx(:,i,j) - fx(:,i-1,j)) / h - (fy(:,j,i) - fy(:,j-1,i)) / h
         enddo
      enddo
      call st%end_stage(k, bx, dt, q)
      do j=1, ny
         do i=1, nx
            ok = ok .and. admissible(q(:,i,j))
         enddo
      enddo
      if (.not.ok) exit
   enddo
   if (ok) call st%finish_step(bx, dt, q)
   call st%destroy
   call ghosts_2d(q, nx, ny, bc)
   endsubroutine step_2d

   ! 3D
   subroutine ghosts_3d(q, nx, ny, nz, bc)
   !< Fill the ghost cells of a 3-D grid along x, y and z (edges and corners are not read by dimension-by-dimension lines).
   integer(I4P), intent(in)    :: nx, ny, nz, bc                          !< Interior cells, boundary condition.
   real(R_P),    intent(inout) :: q(NV,1-NG:nx+NG,1-NG:ny+NG,1-NG:nz+NG)  !< States.
   integer(I4P)                :: g                                       !< Counter.

   do g=1, NG
      if (bc == BC_PERIODIC) then
         q(:,1-g,1:ny,1:nz)  = q(:,nx+1-g,1:ny,1:nz)
         q(:,nx+g,1:ny,1:nz) = q(:,g,1:ny,1:nz)
         q(:,1:nx,1-g,1:nz)  = q(:,1:nx,ny+1-g,1:nz)
         q(:,1:nx,ny+g,1:nz) = q(:,1:nx,g,1:nz)
         q(:,1:nx,1:ny,1-g)  = q(:,1:nx,1:ny,nz+1-g)
         q(:,1:nx,1:ny,nz+g) = q(:,1:nx,1:ny,g)
      else
         q(:,1-g,1:ny,1:nz)  = q(:,1,1:ny,1:nz)
         q(:,nx+g,1:ny,1:nz) = q(:,nx,1:ny,1:nz)
         q(:,1:nx,1-g,1:nz)  = q(:,1:nx,1,1:nz)
         q(:,1:nx,ny+g,1:nz) = q(:,1:nx,ny,1:nz)
         q(:,1:nx,1:ny,1-g)  = q(:,1:nx,1:ny,1)
         q(:,1:nx,1:ny,nz+g) = q(:,1:nx,1:ny,nz)
      endif
   enddo
   endsubroutine ghosts_3d

   function dt_3d(q, nx, ny, nz, h, cfl) result(dt)
   !< The time step of the CFL number `cfl` on a 3-D grid of step h.
   integer(I4P), intent(in) :: nx, ny, nz                             !< Interior cells.
   real(R_P),    intent(in) :: q(NV,1-NG:nx+NG,1-NG:ny+NG,1-NG:nz+NG) !< States.
   real(R_P),    intent(in) :: h, cfl                                 !< Grid step, CFL number.
   real(R_P)                :: dt                                     !< Time step.
   real(R_P)                :: qa(NV+3), s                            !< Auxiliary state, largest rate.
   integer(I4P)             :: i, j, k                                !< Counters.

   s = 0._R_P
   do k=1, nz
      do j=1, ny
         do i=1, nx
            call ruth_euler_conservative_to_auxiliary(nv=NV, gamma=GAMMA, R=1._R_P, q=q(:,i,j,k), qa=qa)
            s = max(s, (abs(qa(RUTH_IA_U)) + qa(RUTH_IA_A) + abs(qa(RUTH_IA_U+1)) + qa(RUTH_IA_A) + &
                        abs(qa(RUTH_IA_U+2)) + qa(RUTH_IA_A)) / h)
         enddo
      enddo
   enddo
   dt = cfl / s
   endfunction dt_3d

   subroutine step_3d(order, flux_id, limiter, q, nx, ny, nz, h, t, dt, bc, ok, nfallback, source, freeze_source_time)
   !< One SSP-RK(3,3) step of a 3-D grid with optional stage-time source `t + st%stage_time(s) * dt`.
   integer(I4P),                   intent(in)    :: order, flux_id                !< Order, solver.
   logical,                        intent(in)    :: limiter                       !< Positivity limiter on.
   integer(I4P),                   intent(in)    :: nx, ny, nz, bc                !< Interior cells, boundary condition.
   real(R_P),                      intent(inout) :: q(NV,1-NG:nx+NG,1-NG:ny+NG,1-NG:nz+NG) !< States.
   real(R_P),                      intent(in)    :: h, t, dt                      !< Grid step, step start time, time step.
   logical,                        intent(out)   :: ok                            !< Every stage admissible.
   integer(I4P),                   intent(inout) :: nfallback                     !< Fallen-back faces.
   procedure(euler_source_3d_i),   optional      :: source                        !< Optional pointwise 3-D source.
   logical,              optional, intent(in)    :: freeze_source_time            !< Evaluate `source` at `t` when `.true.`.
   type(stepper)                                 :: st                            !< Time integrator.
   type(box)                                     :: bx                            !< Interior box.
   real(R_P), pointer                            :: r(:,:,:,:)                    !< Residual register.
   real(R_P), allocatable                        :: fx(:,:,:,:), fy(:,:,:,:), fz(:,:,:,:) !< Face fluxes.
   real(R_P)                                     :: line(NV,1-NG:max(nx,ny,nz)+NG) !< One line of states.
   real(R_P)                                     :: fline(NV,0:max(nx,ny,nz))      !< Its face fluxes.
   real(R_P)                                     :: s_src(NV), t_stage, xc, yc, zc !< Source vector, stage time, point.
   logical                                       :: frozen                         !< Frozen stage time flag.
   integer(I4P)                                  :: i, j, k, stg                   !< Counters.

   frozen = .false.
   if (present(freeze_source_time)) frozen = freeze_source_time
   allocate(fx(NV,0:nx,1:ny,1:nz), fy(NV,0:ny,1:nx,1:nz), fz(NV,0:nz,1:nx,1:ny))
   bx = box_interior(lb=[1_I4P, 1-NG, 1-NG, 1-NG], ub=[NV, nx+NG, ny+NG, nz+NG], ngc=NG, components=.true.)
   call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, lb=[1_I4P, 1-NG, 1-NG, 1-NG], ub=[NV, nx+NG, ny+NG, nz+NG], &
                      components=.true.)
   call st%begin_step(bx, q)
   ok = .true.
   do stg=1, st%stages()
      call st%begin_stage(stg, bx, dt, q)
      call st%rhs_register_view(r)
      call ghosts_3d(q, nx, ny, nz, bc)
      do k=1, nz
         do j=1, ny
            line(:,1-NG:nx+NG) = q(:,:,j,k)
            call line_fluxes(order, flux_id, limiter, 1_I4P, nx, h, 6._R_P * dt / h, line(:,1-NG:nx+NG), &
                             fline(:,0:nx), nfallback)
            fx(:,:,j,k) = fline(:,0:nx)
         enddo
      enddo
      do k=1, nz
         do i=1, nx
            line(:,1-NG:ny+NG) = q(:,i,:,k)
            call line_fluxes(order, flux_id, limiter, 2_I4P, ny, h, 6._R_P * dt / h, line(:,1-NG:ny+NG), &
                             fline(:,0:ny), nfallback)
            fy(:,:,i,k) = fline(:,0:ny)
         enddo
      enddo
      do j=1, ny
         do i=1, nx
            line(:,1-NG:nz+NG) = q(:,i,j,:)
            call line_fluxes(order, flux_id, limiter, 3_I4P, nz, h, 6._R_P * dt / h, line(:,1-NG:nz+NG), &
                             fline(:,0:nz), nfallback)
            fz(:,:,i,j) = fline(:,0:nz)
         enddo
      enddo
      t_stage = merge(t, t + st%stage_time(stg) * dt, frozen)
      do k=1, nz
         zc = (real(k, R_P) - 0.5_R_P) * h
         do j=1, ny
            yc = (real(j, R_P) - 0.5_R_P) * h
            do i=1, nx
               r(:,i,j,k) = -(fx(:,i,j,k) - fx(:,i-1,j,k)) / h - (fy(:,j,i,k) - fy(:,j-1,i,k)) / h - &
                             (fz(:,k,i,j) - fz(:,k-1,i,j)) / h
               if (present(source)) then
                  xc = (real(i, R_P) - 0.5_R_P) * h
                  call source(xc, yc, zc, t_stage, s_src)
                  r(:,i,j,k) = r(:,i,j,k) + s_src
               endif
            enddo
         enddo
      enddo
      call st%end_stage(stg, bx, dt, q)
      do k=1, nz
         do j=1, ny
            do i=1, nx
               ok = ok .and. admissible(q(:,i,j,k))
            enddo
         enddo
      enddo
      if (.not.ok) exit
   enddo
   if (ok) call st%finish_step(bx, dt, q)
   call st%destroy
   call ghosts_3d(q, nx, ny, nz, bc)
   endsubroutine step_3d
endmodule ruth_vv_harness
