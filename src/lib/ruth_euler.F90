!< RUTH, the system layer of the ideal-gas Euler equations: conversions, physical flux, eigensystem, Roe average.
module ruth_euler
!< RUTH, the system layer of the ideal-gas Euler equations: conversions, physical flux, eigensystem, Roe average.
!<
!< Calorically perfect ideal gas: `p = (gamma - 1) (E - rho |u|^2 / 2)`, `T = p / (rho R)`, `a = sqrt(gamma p / rho)`,
!< with `nv - 5` advected components `rho s` (layout: `ruth_parameters`). Every routine is FLUME's
!< (`adam_flume_euler_library_body.INC`, ADAM 3532240738) operation for operation, with the width a dummy `nv` instead
!< of a module constant (decisions D2, D3): in R8P the results are bitwise FLUME's
!< (`src/tests/ruth_test_adam_euler_system.F90`).
!<
!< Eigensystem in direction `d`: normal `n = e_d`, tangents `t1 = e_{mod(d,3)+1}`, `t2 = e_{mod(d+1,3)+1}`; with
!< `b2 = (gamma-1)/a^2`, `b1 = b2 |u|^2 / 2`, `u_n = u.n`:
!<```
!< r1 = (1, u - a n, H - a u_n)        l1 = (b1 + u_n/a, -b2 u - n/a, b2) / 2
!< r2 = (1, u, |u|^2 / 2)              l2 = (1 - b1, b2 u, -b2)
!< r3 = (0, t1, u.t1)                  l3 = (-u.t1, t1, 0)
!< r4 = (0, t2, u.t2)                  l4 = (-u.t2, t2, 0)
!< r5 = (1, u + a n, H + a u_n)        l5 = (b1 - u_n/a, -b2 u + n/a, b2) / 2
!<```
!< eigenvalues `(u_n - a, u_n, u_n, u_n, u_n + a)`; an advected component `s` rides the acoustic and entropy waves
!< (`r_k(v) = s` for k = 1, 2, 5) and has its own wave `e_v` at speed `u_n`. Storage: `el(k,:)` is the row `l_k`,
!< `er(:,k)` the column `r_k`; projection `w_k = sum_v el(k,v) q_v`, back-projection `q_v = sum_k er(v,k) w_k`.
use penf,                 only : I4P
use ruth_kind_parameters, only : R_P
use ruth_parameters,      only : RUTH_IA_A, RUTH_IA_H, RUTH_IA_P, RUTH_IA_R, RUTH_IA_S, RUTH_IA_T, RUTH_IA_U, &
                                 RUTH_IA_V, RUTH_IA_W, RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_IQ_RV,        &
                                 RUTH_IQ_RW, RUTH_NA_EULER, RUTH_NV_EULER
implicit none
private
public :: ruth_euler_conservative_to_auxiliary
public :: ruth_euler_eigenvalues
public :: ruth_euler_eigenvectors
public :: ruth_euler_flux
public :: ruth_euler_flux_p
public :: ruth_euler_primitive_to_conservative
public :: ruth_euler_roe_average

contains
   pure subroutine ruth_euler_conservative_to_auxiliary(nv, gamma, R, q, qa)
   !< The auxiliary variables of a state from its conservative variables.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   real(R_P),    intent(in)  :: R           !< Gas constant (the temperature only).
   real(R_P),    intent(in)  :: q(nv)       !< Conservative variables.
   real(R_P),    intent(out) :: qa(nv+3)    !< Auxiliary variables.
   integer(I4P)              :: v           !< Counter.
   !$acc routine seq
   !$omp declare target

   qa(RUTH_IA_R) = q(RUTH_IQ_R)
   qa(RUTH_IA_U) = q(RUTH_IQ_RU) / q(RUTH_IQ_R)
   qa(RUTH_IA_V) = q(RUTH_IQ_RV) / q(RUTH_IQ_R)
   qa(RUTH_IA_W) = q(RUTH_IQ_RW) / q(RUTH_IQ_R)
   qa(RUTH_IA_P) = (gamma - 1._R_P) * (q(RUTH_IQ_RE) - 0.5_R_P * q(RUTH_IQ_R) * &
                   (qa(RUTH_IA_U)**2 + qa(RUTH_IA_V)**2 + qa(RUTH_IA_W)**2))
   qa(RUTH_IA_T) = qa(RUTH_IA_P) / (q(RUTH_IQ_R) * R)
   qa(RUTH_IA_H) = (q(RUTH_IQ_RE) + qa(RUTH_IA_P)) / q(RUTH_IQ_R)
   qa(RUTH_IA_A) = sqrt(gamma * qa(RUTH_IA_P) / q(RUTH_IQ_R))
   do v=RUTH_NV_EULER+1, nv ! advected components, specific
      qa(RUTH_IA_S+v-RUTH_NV_EULER-1) = q(v) / q(RUTH_IQ_R)
   enddo
   endsubroutine ruth_euler_conservative_to_auxiliary

   pure subroutine ruth_euler_eigenvalues(nv, d, qa, lambda)
   !< The eigenvalues of the flux Jacobian in direction `d`: `(u_n - a, u_n, u_n, u_n, u_n + a, u_n, ...)`.
   integer(I4P), intent(in)  :: nv         !< Conservative variables.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(nv+3)   !< Auxiliary variables.
   real(R_P),    intent(out) :: lambda(nv) !< Eigenvalues.
   real(R_P)                 :: un         !< Normal velocity.
   integer(I4P)              :: v          !< Counter.
   !$acc routine seq
   !$omp declare target

   un = qa(RUTH_IA_U+d-1)
   lambda(1) = un - qa(RUTH_IA_A)
   lambda(2) = un
   lambda(3) = un
   lambda(4) = un
   lambda(5) = un + qa(RUTH_IA_A)
   do v=RUTH_NV_EULER+1, nv ! advected components
      lambda(v) = un
   enddo
   endsubroutine ruth_euler_eigenvalues

   pure subroutine ruth_euler_eigenvectors(nv, gamma, d, qa, el, er)
   !< The left (rows) and right (columns) eigenvectors of the flux Jacobian in direction `d` at the state `qa`.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(nv+3)    !< Auxiliary variables (e.g. a Roe average).
   real(R_P),    intent(out) :: el(nv,nv)   !< Left eigenvectors, el(k,:) = l_k.
   real(R_P),    intent(out) :: er(nv,nv)   !< Right eigenvectors, er(:,k) = r_k.
   real(R_P)                 :: u(3)        !< Velocity.
   real(R_P)                 :: a, H        !< Speed of sound, total specific enthalpy.
   real(R_P)                 :: b1, b2      !< Eigenvector coefficients.
   real(R_P)                 :: sc          !< Specific advected component.
   integer(I4P)              :: d1, d2      !< Tangential directions.
   integer(I4P)              :: c, v        !< Counters.
   !$acc routine seq
   !$omp declare target

   d1 = mod(d, 3) + 1
   d2 = mod(d + 1, 3) + 1
   u(1) = qa(RUTH_IA_U) ; u(2) = qa(RUTH_IA_V) ; u(3) = qa(RUTH_IA_W)
   a  = qa(RUTH_IA_A)
   H  = qa(RUTH_IA_H)
   b2 = (gamma - 1._R_P) / (a * a)
   b1 = 0.5_R_P * b2 * (u(1)**2 + u(2)**2 + u(3)**2)
   er = 0._R_P
   el = 0._R_P
   ! right eigenvectors (columns)
   er(1,1) = 1._R_P
   er(1,2) = 1._R_P
   er(1,5) = 1._R_P
   do c=1, 3
      er(1+c,1) = u(c)
      er(1+c,2) = u(c)
      er(1+c,5) = u(c)
   enddo
   er(1+d,1)  = u(d) - a
   er(1+d,5)  = u(d) + a
   er(1+d1,3) = 1._R_P
   er(1+d2,4) = 1._R_P
   er(5,1)    = H - a * u(d)
   er(5,2)    = 0.5_R_P * (u(1)**2 + u(2)**2 + u(3)**2)
   er(5,3)    = u(d1)
   er(5,4)    = u(d2)
   er(5,5)    = H + a * u(d)
   ! left eigenvectors (rows)
   el(1,1) = 0.5_R_P * (b1 + u(d) / a)
   el(2,1) = 1._R_P - b1
   el(3,1) = -u(d1)
   el(4,1) = -u(d2)
   el(5,1) = 0.5_R_P * (b1 - u(d) / a)
   do c=1, 3
      el(1,1+c) = -0.5_R_P * b2 * u(c)
      el(2,1+c) = b2 * u(c)
      el(5,1+c) = -0.5_R_P * b2 * u(c)
   enddo
   el(1,1+d)  = el(1,1+d) - 0.5_R_P / a
   el(5,1+d)  = el(5,1+d) + 0.5_R_P / a
   el(3,1+d1) = 1._R_P
   el(4,1+d2) = 1._R_P
   el(1,5)    = 0.5_R_P * b2
   el(2,5)    = -b2
   el(5,5)    = 0.5_R_P * b2
   do v=RUTH_NV_EULER+1, nv ! advected components: s rides the acoustic and entropy waves, its own wave is e_v
      sc = qa(RUTH_IA_S+v-RUTH_NV_EULER-1)
      er(v,1) = sc
      er(v,2) = sc
      er(v,5) = sc
      er(v,v) = 1._R_P
      el(v,1) = -sc
      el(v,v) = 1._R_P
   enddo
   endsubroutine ruth_euler_eigenvectors

   pure subroutine ruth_euler_flux(nv, d, q, qa, f)
   !< The physical flux in direction `d`: `rho u_d (1, u, v, w, H, s) + p (0, e_d, 0, 0)`.
   integer(I4P), intent(in)  :: nv        !< Conservative variables.
   integer(I4P), intent(in)  :: d         !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: q(nv)     !< Conservative variables.
   real(R_P),    intent(in)  :: qa(nv+3)  !< Auxiliary variables.
   real(R_P),    intent(out) :: f(nv)     !< Physical flux.
   real(R_P)                 :: un        !< Normal velocity.
   integer(I4P)              :: v         !< Counter.
   !$acc routine seq
   !$omp declare target

   un = qa(RUTH_IA_U+d-1)
   f(RUTH_IQ_R)  = q(RUTH_IQ_R)  * un
   f(RUTH_IQ_RU) = q(RUTH_IQ_RU) * un
   f(RUTH_IQ_RV) = q(RUTH_IQ_RV) * un
   f(RUTH_IQ_RW) = q(RUTH_IQ_RW) * un
   f(RUTH_IQ_RU+d-1) = f(RUTH_IQ_RU+d-1) + qa(RUTH_IA_P)
   f(RUTH_IQ_RE) = (q(RUTH_IQ_RE) + qa(RUTH_IA_P)) * un
   do v=RUTH_NV_EULER+1, nv ! advected components
      f(v) = q(v) * un
   enddo
   endsubroutine ruth_euler_flux

   pure subroutine ruth_euler_flux_p(nv, d, q, p, f)
   !< The physical flux in direction `d` from the conservative state and its pressure, no equation of state (decision
   !< D5, layer 1): the operations of `ruth_euler_flux`, the normal velocity computed as `q(1+d)/q(1)` (its value in
   !< `qa`), so the two agree bit for bit.
   integer(I4P), intent(in)  :: nv        !< Conservative variables.
   integer(I4P), intent(in)  :: d         !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: q(nv)     !< Conservative variables.
   real(R_P),    intent(in)  :: p         !< Pressure.
   real(R_P),    intent(out) :: f(nv)     !< Physical flux.
   real(R_P)                 :: un        !< Normal velocity.
   integer(I4P)              :: v         !< Counter.
   !$acc routine seq
   !$omp declare target

   un = q(RUTH_IQ_RU+d-1) / q(RUTH_IQ_R)
   f(RUTH_IQ_R)  = q(RUTH_IQ_R)  * un
   f(RUTH_IQ_RU) = q(RUTH_IQ_RU) * un
   f(RUTH_IQ_RV) = q(RUTH_IQ_RV) * un
   f(RUTH_IQ_RW) = q(RUTH_IQ_RW) * un
   f(RUTH_IQ_RU+d-1) = f(RUTH_IQ_RU+d-1) + p
   f(RUTH_IQ_RE) = (q(RUTH_IQ_RE) + p) * un
   do v=RUTH_NV_EULER+1, nv ! advected components
      f(v) = q(v) * un
   enddo
   endsubroutine ruth_euler_flux_p

   pure subroutine ruth_euler_primitive_to_conservative(nv, gamma, r, u, v, w, p, q)
   !< The Euler components of the conservative variables from the primitive ones; the advected components `q(6:nv)`
   !< are the caller's (they have no primitive argument here) and are left as they are.
   integer(I4P), intent(in)    :: nv      !< Conservative variables.
   real(R_P),    intent(in)    :: gamma   !< Specific heats ratio.
   real(R_P),    intent(in)    :: r       !< Density.
   real(R_P),    intent(in)    :: u, v, w !< Velocity components.
   real(R_P),    intent(in)    :: p       !< Pressure.
   real(R_P),    intent(inout) :: q(nv)   !< Conservative variables.
   !$acc routine seq
   !$omp declare target

   q(RUTH_IQ_R)  = r
   q(RUTH_IQ_RU) = r * u
   q(RUTH_IQ_RV) = r * v
   q(RUTH_IQ_RW) = r * w
   q(RUTH_IQ_RE) = p / (gamma - 1._R_P) + 0.5_R_P * r * (u**2 + v**2 + w**2)
   endsubroutine ruth_euler_primitive_to_conservative

   pure subroutine ruth_euler_roe_average(nv, gamma, qaL, qaR, roe)
   !< The Roe average of two states: `sqrt(rho)`-weighted velocity, total enthalpy and specific advected components.
   !<
   !< The average holds the density `sqrt(rho_L rho_R)`, the velocity, the total enthalpy, the speed of sound
   !< `sqrt((gamma-1)(H - |u|^2/2))` and the matching pressure `rho a^2 / gamma`; the temperature is not defined for the
   !< average and is set to zero.
   integer(I4P), intent(in)  :: nv        !< Conservative variables.
   real(R_P),    intent(in)  :: gamma     !< Specific heats ratio.
   real(R_P),    intent(in)  :: qaL(nv+3) !< Left auxiliary variables.
   real(R_P),    intent(in)  :: qaR(nv+3) !< Right auxiliary variables.
   real(R_P),    intent(out) :: roe(nv+3) !< Roe average.
   real(R_P)                 :: wL, wR    !< Square roots of the densities.
   real(R_P)                 :: cL, cR    !< Normalised weights.
   integer(I4P)              :: v         !< Counter.
   !$acc routine seq
   !$omp declare target

   wL = sqrt(qaL(RUTH_IA_R))
   wR = sqrt(qaR(RUTH_IA_R))
   cL = wL / (wL + wR)
   cR = wR / (wL + wR)
   roe(RUTH_IA_R) = wL * wR
   roe(RUTH_IA_U) = cL * qaL(RUTH_IA_U) + cR * qaR(RUTH_IA_U)
   roe(RUTH_IA_V) = cL * qaL(RUTH_IA_V) + cR * qaR(RUTH_IA_V)
   roe(RUTH_IA_W) = cL * qaL(RUTH_IA_W) + cR * qaR(RUTH_IA_W)
   roe(RUTH_IA_H) = cL * qaL(RUTH_IA_H) + cR * qaR(RUTH_IA_H)
   roe(RUTH_IA_A) = sqrt((gamma - 1._R_P) * (roe(RUTH_IA_H) - 0.5_R_P * &
                    (roe(RUTH_IA_U)**2 + roe(RUTH_IA_V)**2 + roe(RUTH_IA_W)**2)))
   roe(RUTH_IA_P) = roe(RUTH_IA_R) * roe(RUTH_IA_A)**2 / gamma
   roe(RUTH_IA_T) = 0._R_P
   do v=RUTH_NA_EULER+1, nv+3 ! advected components, sqrt(rho)-weighted like the velocity
      roe(v) = cL * qaL(v) + cR * qaR(v)
   enddo
   endsubroutine ruth_euler_roe_average
endmodule ruth_euler
