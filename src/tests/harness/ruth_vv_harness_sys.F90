!< RUTH verification: the integration harness of phase 5, isothermal Euler and ideal MHD around RUTH's fluxes (plan #1).
module ruth_vv_harness_sys
!< RUTH verification: the integration harness of phase 5, isothermal Euler and ideal MHD around RUTH's fluxes (plan #1).
!<
!< The scheme of `ruth_vv_harness` (step 2.4) for the systems of phase 5 (steps 5.1, 5.3, 5.4): a conservative
!< finite-difference solver on 1D lines and 2D grids whose operators come from the family and whose face fluxes come from
!< RUTH. First order: the face flux of the two cell states. Fifth order: the characteristic variables of the face
!< (isothermal: RUTH's barotropic eigenvectors on the Roe average; MHD: the eigenvectors of the face average, with the
!< `(B_n, psi)` block under GLM) interpolated by SETH's `seth_weno5_js_interp`, the face flux of the two states, corrected
!< with GIDEON's even derivatives of the node fluxes; a face state that is not admissible falls back to the cell states
!< (counted). No positivity limiter: SETH's is Euler's. Time: SELAH's SSP-RK(3,3).
!<
!< Systems: `SYS_ISO`, the isothermal gas `P = c0^2 rho` (width 5, the energy slot inert); `SYS_MHD`, ideal MHD with the
!< cleaning scalar `psi` carried as a ninth component: the plain solvers (`FLUX_LLF`, `FLUX_HLL`, `FLUX_HLLC_D`: HLLC for
!< the isothermal gas, HLLD for MHD) leave it at zero, the GLM ones (`FLUX_GLM_*`) solve the `(B_n, psi)` subsystem at the
!< face and damp `psi` after each step (Dedner et al. 2002: `d psi / dt = -(c_h / c_r) psi`, `c_r = 0.18`). The
!< constants of the run are module variables set by the program (`gamma`, `c02`, `ch`). Test harness: R8P, host memory.
use gideon, only : gideon_fd_face_d2_c4, gideon_fd_face_d4_c2
use penf,   only : I4P, R_P
use ruth,   only : RUTH_IA_U, RUTH_NV_MAXWELL, ruth_euler_baro_eigenvectors, ruth_euler_baro_flux,                     &
                   ruth_euler_iso_conservative_to_auxiliary, ruth_euler_iso_hll, ruth_euler_iso_hllc,                  &
                   ruth_euler_iso_llf, ruth_euler_iso_roe_average,                                                     &
                   ruth_maxwell_eigenvectors, ruth_maxwell_flux, ruth_maxwell_hll, ruth_maxwell_light_speed,           &
                   ruth_maxwell_llf,                                                                                   &
                   ruth_mhd_conservative_to_auxiliary, ruth_mhd_eigenvectors, ruth_mhd_face_average,                   &
                   ruth_mhd_fast_speed, ruth_mhd_flux, ruth_mhd_glm_eigenvectors, ruth_mhd_glm_flux,                   &
                   ruth_mhd_glm_hll, ruth_mhd_glm_hlld, ruth_mhd_glm_llf, ruth_mhd_hll, ruth_mhd_hlld, ruth_mhd_llf
use selah,  only : box, box_interior, stepper, FORM_SHU_OSHER_2R, SCHEME_SSP_33
use seth,   only : SETH_WENO_JS_EPS, seth_weno5_js_interp
implicit none
private
public :: SYS_ISO, SYS_MHD, SYS_MAXWELL, NG, NVMAX, BC_PERIODIC, BC_TRANSMISSIVE
public :: FLUX_LLF, FLUX_HLL, FLUX_HLLC_D, FLUX_GLM_LLF, FLUX_GLM_HLL, FLUX_GLM_HLLD
public :: gamma, c02, ch, eps_em, mu_em
public :: sys_source_3d_i
public :: admissible, dt_1d, dt_2d, dt_3d, nv_of, step_1d, step_2d, step_3d

integer(I4P), parameter :: SYS_ISO = 1_I4P          !< The isothermal gas.
integer(I4P), parameter :: SYS_MHD = 2_I4P          !< Ideal MHD (psi the ninth component).
integer(I4P), parameter :: SYS_MAXWELL = 3_I4P      !< 3-D linear Maxwell equations (D, B).
integer(I4P), parameter :: NG = 3_I4P               !< Ghost cells: WENO5 reads cells -2..3 around a face.
integer(I4P), parameter :: NVMAX = 9_I4P            !< Widest state.
integer(I4P), parameter :: BC_PERIODIC = 1_I4P      !< Periodic boundaries.
integer(I4P), parameter :: BC_TRANSMISSIVE = 2_I4P  !< Zero-gradient boundaries.
integer(I4P), parameter :: FLUX_LLF = 1_I4P         !< LLF.
integer(I4P), parameter :: FLUX_HLL = 2_I4P         !< HLL.
integer(I4P), parameter :: FLUX_HLLC_D = 3_I4P      !< HLLC (isothermal) or HLLD (MHD).
integer(I4P), parameter :: FLUX_GLM_LLF = 11_I4P    !< MHD LLF with GLM cleaning.
integer(I4P), parameter :: FLUX_GLM_HLL = 12_I4P    !< MHD HLL with GLM cleaning.
integer(I4P), parameter :: FLUX_GLM_HLLD = 13_I4P   !< MHD HLLD with GLM cleaning.
real(R_P),    parameter :: C_R = 0.18_R_P           !< Dedner's damping constant c_r.
real(R_P)               :: gamma = 5._R_P / 3._R_P  !< Specific heats ratio (MHD).
real(R_P)               :: c02 = 1._R_P             !< Isothermal sound speed squared.
real(R_P)               :: ch = 0._R_P              !< GLM cleaning speed (set by the program for GLM runs).
real(R_P)               :: eps_em = 1._R_P          !< Electric permittivity for SYS_MAXWELL.
real(R_P)               :: mu_em = 1._R_P           !< Magnetic permeability for SYS_MAXWELL.

abstract interface
   pure subroutine sys_source_3d_i(x, y, z, t, s)
   !< Pointwise 3-D conservative source term evaluated at `(x, y, z)` and stage time `t`.
   import :: R_P, NVMAX
   real(R_P), intent(in)  :: x, y, z, t !< Cell-centre coordinates and stage evaluation time.
   real(R_P), intent(out) :: s(NVMAX)   !< Conservative source vector (leading `nv_of(sys)` entries used).
   endsubroutine sys_source_3d_i
endinterface

contains
   pure function nv_of(sys) result(nv)
   !< The width of a system's state.
   integer(I4P), intent(in) :: sys !< System.
   integer(I4P)             :: nv  !< Width.

   select case (sys)
   case (SYS_ISO)     ; nv = 5_I4P
   case (SYS_MAXWELL) ; nv = RUTH_NV_MAXWELL
   case default       ; nv = NVMAX
   endselect
   endfunction nv_of

   function admissible(sys, q) result(ok)
   !< rho > 0, and p > 0 for MHD; finite fields for Maxwell (false for NaN too).
   integer(I4P), intent(in) :: sys      !< System.
   real(R_P),    intent(in) :: q(:)     !< State.
   logical                  :: ok       !< Admissible.
   real(R_P)                :: qa(11)   !< Auxiliary state.

   if (sys == SYS_MAXWELL) then
      ok = all(abs(q(1:RUTH_NV_MAXWELL)) < huge(1._R_P))
      return
   endif
   ok = q(1) > 0._R_P
   if (ok .and. sys == SYS_MHD) then
      call ruth_mhd_conservative_to_auxiliary(gamma, 1._R_P, q(1:8), qa)
      ok = qa(5) > 0._R_P
   endif
   endfunction admissible

   subroutine face_flux(sys, flux_id, d, qL, qR, f)
   !< The face flux of RUTH's solver `flux_id` for the system.
   integer(I4P), intent(in)  :: sys, flux_id, d !< System, solver, direction.
   real(R_P),    intent(in)  :: qL(:), qR(:)    !< States.
   real(R_P),    intent(out) :: f(:)            !< Flux.
   real(R_P)                 :: c_em            !< Maxwell light speed.
   logical                   :: fb              !< HLLD's fallback flag (unused).

   f = 0._R_P
   if (sys == SYS_ISO) then
      select case(flux_id)
      case(FLUX_LLF) ; call ruth_euler_iso_llf(c02, d, qL(1:5), qR(1:5), f(1:5))
      case(FLUX_HLL) ; call ruth_euler_iso_hll(c02, d, qL(1:5), qR(1:5), f(1:5))
      case default   ; call ruth_euler_iso_hllc(c02, d, qL(1:5), qR(1:5), f(1:5))
      endselect
   elseif (sys == SYS_MAXWELL) then
      c_em = ruth_maxwell_light_speed(eps=eps_em, mu=mu_em)
      select case(flux_id)
      case(FLUX_LLF) ; call ruth_maxwell_llf(eps=eps_em, mu=mu_em, c=c_em, d=d, qL=qL(1:6), qR=qR(1:6), f=f(1:6))
      case default   ; call ruth_maxwell_hll(eps=eps_em, mu=mu_em, c=c_em, d=d, qL=qL(1:6), qR=qR(1:6), f=f(1:6))
      endselect
   else
      select case(flux_id)
      case(FLUX_LLF)      ; call ruth_mhd_llf(gamma, d, qL(1:8), qR(1:8), f(1:8))
      case(FLUX_HLL)      ; call ruth_mhd_hll(gamma, d, qL(1:8), qR(1:8), f(1:8))
      case(FLUX_HLLC_D)   ; call ruth_mhd_hlld(gamma, d, qL(1:8), qR(1:8), f(1:8), fb)
      case(FLUX_GLM_LLF)  ; call ruth_mhd_glm_llf(ch, gamma, d, qL(1:9), qR(1:9), f(1:9))
      case(FLUX_GLM_HLL)  ; call ruth_mhd_glm_hll(ch, gamma, d, qL(1:9), qR(1:9), f(1:9))
      case default        ; call ruth_mhd_glm_hlld(ch, gamma, d, qL(1:9), qR(1:9), f(1:9), fb)
      endselect
   endif
   endsubroutine face_flux

   subroutine node_flux(sys, glm, d, q, f)
   !< The physical flux of a node.
   integer(I4P), intent(in)  :: sys, d !< System, direction.
   logical,      intent(in)  :: glm    !< GLM cleaning on.
   real(R_P),    intent(in)  :: q(:)   !< State.
   real(R_P),    intent(out) :: f(:)   !< Flux.
   real(R_P)                 :: qa(11) !< Auxiliary state.

   f = 0._R_P
   if (sys == SYS_ISO) then
      call ruth_euler_iso_conservative_to_auxiliary(c02, 1._R_P, q(1:5), qa(1:8))
      call ruth_euler_baro_flux(d, q(1:5), qa(1:8), f(1:5))
   elseif (sys == SYS_MAXWELL) then
      call ruth_maxwell_flux(eps=eps_em, mu=mu_em, d=d, q=q(1:6), f=f(1:6))
   else
      call ruth_mhd_conservative_to_auxiliary(gamma, 1._R_P, q(1:8), qa)
      if (glm) then
         call ruth_mhd_glm_flux(ch, d, q(1:9), qa, f(1:9))
      else
         call ruth_mhd_flux(d, q(1:8), qa, f(1:8))
      endif
   endif
   endsubroutine node_flux

   subroutine eigen(sys, glm, d, qL, qR, nv, el, er)
   !< The eigenvectors of the face between two cells (the psi row the identity without GLM).
   integer(I4P), intent(in)  :: sys, d, nv          !< System, direction, width.
   logical,      intent(in)  :: glm                 !< GLM cleaning on.
   real(R_P),    intent(in)  :: qL(:), qR(:)        !< Cell states.
   real(R_P),    intent(out) :: el(nv,nv), er(nv,nv) !< Left (rows), right (columns) eigenvectors.
   real(R_P)                 :: qaL(11), qaR(11), avg(11) !< Auxiliary states, face average.

   if (sys == SYS_ISO) then
      call ruth_euler_iso_conservative_to_auxiliary(c02, 1._R_P, qL(1:5), qaL(1:8))
      call ruth_euler_iso_conservative_to_auxiliary(c02, 1._R_P, qR(1:5), qaR(1:8))
      call ruth_euler_iso_roe_average(c02, qaL(1:8), qaR(1:8), avg(1:8))
      call ruth_euler_baro_eigenvectors(d, avg(1:8), el, er)
   elseif (sys == SYS_MAXWELL) then
      call ruth_maxwell_eigenvectors(eps=eps_em, mu=mu_em, d=d, el=el, er=er)
   else
      call ruth_mhd_conservative_to_auxiliary(gamma, 1._R_P, qL(1:8), qaL)
      call ruth_mhd_conservative_to_auxiliary(gamma, 1._R_P, qR(1:8), qaR)
      call ruth_mhd_face_average(gamma, qaL, qaR, avg)
      if (glm) then
         call ruth_mhd_glm_eigenvectors(ch, gamma, d, avg, el, er)
      else
         el = 0._R_P ; er = 0._R_P
         call ruth_mhd_eigenvectors(gamma, d, avg, el(1:8,1:8), er(1:8,1:8))
         el(9,9) = 1._R_P ; er(9,9) = 1._R_P
      endif
   endif
   endsubroutine eigen

   subroutine line_fluxes(sys, order, flux_id, d, n, h, q, fhat, nfallback)
   !< The face fluxes of one line of cells, first or fifth order.
   integer(I4P), intent(in)    :: sys, order, flux_id, d, n !< System, order, solver, direction, interior cells.
   real(R_P),    intent(in)    :: h                         !< Grid step.
   real(R_P),    intent(in)    :: q(:,1-NG:)                !< States, ghosts filled.
   real(R_P),    intent(out)   :: fhat(:,0:)                !< Face fluxes.
   integer(I4P), intent(inout) :: nfallback                 !< Faces whose high-order states fell back.
   real(R_P)                   :: fn(1-NG:n+NG,NVMAX)       !< Node fluxes, by cell first.
   real(R_P)                   :: el(NVMAX,NVMAX), er(NVMAX,NVMAX) !< Eigenvectors of the face.
   real(R_P)                   :: w(-2:3,NVMAX), wl(NVMAX), wr(NVMAX) !< Characteristic variables.
   real(R_P)                   :: qL(NVMAX), qR(NVMAX), f0(NVMAX), f(NVMAX) !< Face states and fluxes.
   real(R_P)                   :: d2, d4                    !< Flux derivatives.
   logical                     :: glm                       !< GLM cleaning on.
   integer(I4P)                :: i, k, m, nv               !< Counters, width.

   nv = nv_of(sys)
   glm = flux_id > 10_I4P
   if (order == 1_I4P) then
      do i=0, n
         call face_flux(sys, flux_id, d, q(:,i), q(:,i+1), fhat(:,i))
      enddo
      return
   endif
   do i=1-NG, n+NG
      call node_flux(sys, glm, d, q(:,i), f(1:nv))
      fn(i,1:nv) = f(1:nv)
   enddo
   do i=0, n
      call eigen(sys, glm, d, q(:,i), q(:,i+1), nv, el(1:nv,1:nv), er(1:nv,1:nv))
      do m=-2, 3
         do k=1, nv
            w(m,k) = sum(el(k,1:nv) * q(1:nv,i+m))
         enddo
      enddo
      do k=1, nv
         call seth_weno5_js_interp(w(:,k), w(:,k), SETH_WENO_JS_EPS, 1._R_P, wl(k), wr(k))
      enddo
      do k=1, nv
         qL(k) = sum(er(k,1:nv) * wl(1:nv))
         qR(k) = sum(er(k,1:nv) * wr(1:nv))
      enddo
      if (.not.(admissible(sys, qL(1:nv)) .and. admissible(sys, qR(1:nv)))) then
         qL(1:nv) = q(1:nv,i)
         qR(1:nv) = q(1:nv,i+1)
         nfallback = nfallback + 1_I4P
      endif
      call face_flux(sys, flux_id, d, qL(1:nv), qR(1:nv), f0(1:nv))
      do k=1, nv
         call gideon_fd_face_d2_c4(fn(i-2:i+3,k), h, d2)
         call gideon_fd_face_d4_c2(fn(i-2:i+3,k), h, d4)
         fhat(k,i) = f0(k) - h**2 / 24._R_P * d2 + 7._R_P * h**4 / 5760._R_P * d4
      enddo
   enddo
   endsubroutine line_fluxes

   function speed(sys, flux_id, d, q) result(s)
   !< The largest signal speed of a cell in direction `d` (c_h included under GLM).
   integer(I4P), intent(in) :: sys, flux_id, d !< System, solver, direction.
   real(R_P),    intent(in) :: q(:)            !< State.
   real(R_P)                :: s               !< Speed.
   real(R_P)                :: qa(11)          !< Auxiliary state.

   if (sys == SYS_ISO) then
      s = abs(q(1+d) / q(1)) + sqrt(c02)
   elseif (sys == SYS_MAXWELL) then
      s = ruth_maxwell_light_speed(eps=eps_em, mu=mu_em)
   else
      call ruth_mhd_conservative_to_auxiliary(gamma, 1._R_P, q(1:8), qa)
      s = abs(qa(RUTH_IA_U+d-1)) + ruth_mhd_fast_speed(d, qa)
      if (flux_id > 10_I4P) s = max(s, ch)
   endif
   endfunction speed

   subroutine damp(sys, flux_id, q, dt)
   !< GLM's parabolic damping of psi over a step, `psi exp(-dt c_h / c_r)` (operator split; none without GLM).
   integer(I4P), intent(in)    :: sys, flux_id !< System, solver.
   real(R_P),    intent(inout) :: q(:,:)       !< States (component first).
   real(R_P),    intent(in)    :: dt           !< Time step.

   if (sys == SYS_MHD .and. flux_id > 10_I4P) q(9,:) = q(9,:) * exp(-dt * ch / C_R)
   endsubroutine damp

   ! 1D
   subroutine ghosts_1d(q, n, bc)
   !< Fill the ghost cells of a line.
   integer(I4P), intent(in)    :: n, bc       !< Interior cells, boundary condition.
   real(R_P),    intent(inout) :: q(:,1-NG:)  !< States.
   integer(I4P)                :: g           !< Counter.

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

   function dt_1d(sys, flux_id, q, n, h, cfl) result(dt)
   !< The time step of a line.
   integer(I4P), intent(in) :: sys, flux_id, n !< System, solver, interior cells.
   real(R_P),    intent(in) :: q(:,1-NG:)      !< States.
   real(R_P),    intent(in) :: h, cfl          !< Grid step, CFL number.
   real(R_P)                :: dt              !< Time step.
   real(R_P)                :: s               !< Largest speed.
   integer(I4P)             :: i               !< Counter.

   s = 0._R_P
   do i=1, n
      s = max(s, speed(sys, flux_id, 1_I4P, q(:,i)))
   enddo
   dt = cfl * h / s
   endfunction dt_1d

   subroutine step_1d(sys, order, flux_id, q, n, h, dt, bc, ok, nfallback)
   !< One SSP-RK(3,3) step of a line.
   integer(I4P), intent(in)    :: sys, order, flux_id, n, bc !< System, order, solver, cells, boundary condition.
   real(R_P),    intent(inout) :: q(:,1-NG:)                 !< States.
   real(R_P),    intent(in)    :: h, dt                      !< Grid step, time step.
   logical,      intent(out)   :: ok                         !< Every stage admissible.
   integer(I4P), intent(inout) :: nfallback                  !< Fallen-back faces.
   type(stepper)               :: st                         !< Time integrator.
   type(box)                   :: bx                         !< Interior box.
   real(R_P), pointer          :: r(:,:)                     !< Residual register.
   real(R_P)                   :: fhat(NVMAX,0:n)            !< Face fluxes.
   integer(I4P)                :: i, k, nv                   !< Counters, width.

   nv = nv_of(sys)
   bx = box_interior(lb=[1_I4P, 1-NG], ub=[nv, n+NG], ngc=NG, components=.true.)
   call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, lb=[1_I4P, 1-NG], ub=[nv, n+NG], components=.true.)
   call st%begin_step(bx, q)
   ok = .true.
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, q)
      call st%rhs_register_view(r)
      call ghosts_1d(q, n, bc)
      call line_fluxes(sys, order, flux_id, 1_I4P, n, h, q, fhat(1:nv,:), nfallback)
      do i=1, n
         r(:,i) = -(fhat(1:nv,i) - fhat(1:nv,i-1)) / h
      enddo
      call st%end_stage(k, bx, dt, q)
      do i=1, n
         ok = ok .and. admissible(sys, q(:,i))
      enddo
      if (.not.ok) exit
   enddo
   if (ok) call st%finish_step(bx, dt, q)
   call st%destroy
   call damp(sys, flux_id, q(:,1:n), dt)
   call ghosts_1d(q, n, bc)
   endsubroutine step_1d

   ! 2D
   subroutine ghosts_2d(q, nx, ny, bc)
   !< Fill the ghost cells of a grid.
   integer(I4P), intent(in)    :: nx, ny, bc     !< Interior cells, boundary condition.
   real(R_P),    intent(inout) :: q(:,1-NG:,1-NG:) !< States.
   integer(I4P)                :: g              !< Counter.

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

   function dt_2d(sys, flux_id, q, nx, ny, h, cfl) result(dt)
   !< The time step of a grid.
   integer(I4P), intent(in) :: sys, flux_id, nx, ny !< System, solver, interior cells.
   real(R_P),    intent(in) :: q(:,1-NG:,1-NG:)     !< States.
   real(R_P),    intent(in) :: h, cfl               !< Grid step, CFL number.
   real(R_P)                :: dt                   !< Time step.
   real(R_P)                :: s                    !< Largest rate.
   integer(I4P)             :: i, j                 !< Counters.

   s = 0._R_P
   do j=1, ny
      do i=1, nx
         s = max(s, speed(sys, flux_id, 1_I4P, q(:,i,j)) / h + speed(sys, flux_id, 2_I4P, q(:,i,j)) / h)
      enddo
   enddo
   dt = cfl / s
   endfunction dt_2d

   subroutine step_2d(sys, order, flux_id, q, nx, ny, h, dt, bc, ok, nfallback)
   !< One SSP-RK(3,3) step of a grid, dimension by dimension.
   integer(I4P), intent(in)    :: sys, order, flux_id, nx, ny, bc !< System, order, solver, cells, boundaries.
   real(R_P),    intent(inout) :: q(:,1-NG:,1-NG:)                 !< States.
   real(R_P),    intent(in)    :: h, dt                            !< Grid step, time step.
   logical,      intent(out)   :: ok                               !< Every stage admissible.
   integer(I4P), intent(inout) :: nfallback                        !< Fallen-back faces.
   type(stepper)               :: st                               !< Time integrator.
   type(box)                   :: bx                               !< Interior box.
   real(R_P), pointer          :: r(:,:,:)                         !< Residual register.
   real(R_P), allocatable      :: fx(:,:,:), fy(:,:,:)             !< Face fluxes of the x and y faces.
   real(R_P)                   :: line(NVMAX,1-NG:max(nx,ny)+NG)   !< One line of states.
   real(R_P)                   :: fline(NVMAX,0:max(nx,ny))        !< Its face fluxes.
   integer(I4P)                :: i, j, k, nv                      !< Counters, width.

   nv = nv_of(sys)
   allocate(fx(nv,0:nx,1:ny), fy(nv,0:ny,1:nx))
   bx = box_interior(lb=[1_I4P, 1-NG, 1-NG], ub=[nv, nx+NG, ny+NG], ngc=NG, components=.true.)
   call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, lb=[1_I4P, 1-NG, 1-NG], ub=[nv, nx+NG, ny+NG], &
                      components=.true.)
   call st%begin_step(bx, q)
   ok = .true.
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, q)
      call st%rhs_register_view(r)
      call ghosts_2d(q, nx, ny, bc)
      do j=1, ny
         line(1:nv,1-NG:nx+NG) = q(:,:,j)
         call line_fluxes(sys, order, flux_id, 1_I4P, nx, h, line(1:nv,1-NG:nx+NG), fline(1:nv,0:nx), nfallback)
         fx(:,:,j) = fline(1:nv,0:nx)
      enddo
      do i=1, nx
         line(1:nv,1-NG:ny+NG) = q(:,i,:)
         call line_fluxes(sys, order, flux_id, 2_I4P, ny, h, line(1:nv,1-NG:ny+NG), fline(1:nv,0:ny), nfallback)
         fy(:,:,i) = fline(1:nv,0:ny)
      enddo
      do j=1, ny
         do i=1, nx
            r(:,i,j) = -(fx(:,i,j) - fx(:,i-1,j)) / h - (fy(:,j,i) - fy(:,j-1,i)) / h
         enddo
      enddo
      call st%end_stage(k, bx, dt, q)
      do j=1, ny
         do i=1, nx
            ok = ok .and. admissible(sys, q(:,i,j))
         enddo
      enddo
      if (.not.ok) exit
   enddo
   if (ok) call st%finish_step(bx, dt, q)
   call st%destroy
   do j=1, ny
      call damp(sys, flux_id, q(:,1:nx,j), dt)
   enddo
   call ghosts_2d(q, nx, ny, bc)
   endsubroutine step_2d

   ! 3D
   subroutine ghosts_3d(q, nx, ny, nz, bc)
   !< Fill the ghost cells of a 3-D grid along x, y and z.
   integer(I4P), intent(in)    :: nx, ny, nz, bc        !< Interior cells, boundary condition.
   real(R_P),    intent(inout) :: q(:,1-NG:,1-NG:,1-NG:) !< States.
   integer(I4P)                :: g                     !< Counter.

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

   function dt_3d(sys, flux_id, q, nx, ny, nz, h, cfl) result(dt)
   !< The time step of a 3-D grid.
   integer(I4P), intent(in) :: sys, flux_id, nx, ny, nz !< System, solver, interior cells.
   real(R_P),    intent(in) :: q(:,1-NG:,1-NG:,1-NG:)   !< States.
   real(R_P),    intent(in) :: h, cfl                   !< Grid step, CFL number.
   real(R_P)                :: dt                       !< Time step.
   real(R_P)                :: s                        !< Largest rate.
   integer(I4P)             :: i, j, k                  !< Counters.

   s = 0._R_P
   do k=1, nz
      do j=1, ny
         do i=1, nx
            s = max(s, (speed(sys, flux_id, 1_I4P, q(:,i,j,k)) + speed(sys, flux_id, 2_I4P, q(:,i,j,k)) + &
                        speed(sys, flux_id, 3_I4P, q(:,i,j,k))) / h)
         enddo
      enddo
   enddo
   dt = cfl / s
   endfunction dt_3d

   subroutine step_3d(sys, order, flux_id, q, nx, ny, nz, h, t, dt, bc, ok, nfallback, source)
   !< One SSP-RK(3,3) step of a 3-D grid with optional unsplit stage-time source `t + st%stage_time(s) * dt`.
   integer(I4P),                 intent(in)    :: sys, order, flux_id, nx, ny, nz, bc !< System, order, solver, cells, BC.
   real(R_P),                    intent(inout) :: q(:,1-NG:,1-NG:,1-NG:)              !< States.
   real(R_P),                    intent(in)    :: h, t, dt                            !< Grid step, start time, time step.
   logical,                      intent(out)   :: ok                                  !< Every stage admissible.
   integer(I4P),                 intent(inout) :: nfallback                           !< Fallen-back faces.
   procedure(sys_source_3d_i),   optional      :: source                              !< Optional pointwise 3-D source.
   type(stepper)                               :: st                                  !< Time integrator.
   type(box)                                   :: bx                                  !< Interior box.
   real(R_P), pointer                          :: r(:,:,:,:)                          !< Residual register.
   real(R_P), allocatable                      :: fx(:,:,:,:), fy(:,:,:,:), fz(:,:,:,:) !< Face fluxes.
   real(R_P)                                   :: line(NVMAX,1-NG:max(nx,ny,nz)+NG)   !< One line of states.
   real(R_P)                                   :: fline(NVMAX,0:max(nx,ny,nz))        !< Its face fluxes.
   real(R_P)                                   :: s_src(NVMAX), t_stage, xc, yc, zc   !< Source vector, stage time, point.
   integer(I4P)                                :: i, j, k, stg, nv                    !< Counters, width.

   nv = nv_of(sys)
   allocate(fx(nv,0:nx,1:ny,1:nz), fy(nv,0:ny,1:nx,1:nz), fz(nv,0:nz,1:nx,1:ny))
   bx = box_interior(lb=[1_I4P, 1-NG, 1-NG, 1-NG], ub=[nv, nx+NG, ny+NG, nz+NG], ngc=NG, components=.true.)
   call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, lb=[1_I4P, 1-NG, 1-NG, 1-NG], ub=[nv, nx+NG, ny+NG, nz+NG], &
                      components=.true.)
   call st%begin_step(bx, q)
   ok = .true.
   do stg=1, st%stages()
      call st%begin_stage(stg, bx, dt, q)
      call st%rhs_register_view(r)
      call ghosts_3d(q, nx, ny, nz, bc)
      do k=1, nz
         do j=1, ny
            line(1:nv,1-NG:nx+NG) = q(1:nv,1-NG:nx+NG,j,k)
            call line_fluxes(sys, order, flux_id, 1_I4P, nx, h, line(1:nv,1-NG:nx+NG), fline(1:nv,0:nx), nfallback)
            fx(:,:,j,k) = fline(1:nv,0:nx)
         enddo
      enddo
      do k=1, nz
         do i=1, nx
            line(1:nv,1-NG:ny+NG) = q(1:nv,i,1-NG:ny+NG,k)
            call line_fluxes(sys, order, flux_id, 2_I4P, ny, h, line(1:nv,1-NG:ny+NG), fline(1:nv,0:ny), nfallback)
            fy(:,:,i,k) = fline(1:nv,0:ny)
         enddo
      enddo
      do j=1, ny
         do i=1, nx
            line(1:nv,1-NG:nz+NG) = q(1:nv,i,j,1-NG:nz+NG)
            call line_fluxes(sys, order, flux_id, 3_I4P, nz, h, line(1:nv,1-NG:nz+NG), fline(1:nv,0:nz), nfallback)
            fz(:,:,i,j) = fline(1:nv,0:nz)
         enddo
      enddo
      t_stage = t + st%stage_time(stg) * dt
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
                  r(:,i,j,k) = r(:,i,j,k) + s_src(1:nv)
               endif
            enddo
         enddo
      enddo
      call st%end_stage(stg, bx, dt, q)
      do k=1, nz
         do j=1, ny
            do i=1, nx
               ok = ok .and. admissible(sys, q(:,i,j,k))
            enddo
         enddo
      enddo
      if (.not.ok) exit
   enddo
   if (ok) call st%finish_step(bx, dt, q)
   call st%destroy
   if (.not.present(source)) then
      do k=1, nz
         do j=1, ny
            call damp(sys, flux_id, q(:,1:nx,j,k), dt)
         enddo
      enddo
   endif
   call ghosts_3d(q, nx, ny, nz, bc)
   endsubroutine step_3d
endmodule ruth_vv_harness_sys
