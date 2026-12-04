!< RUTH, Euler for a barotropic gas `P = P(rho)`: system layer, wave speeds, LLF, HLL and HLLC (plan #1, step 5.1).
module ruth_euler_baro
!< RUTH, Euler for a barotropic gas `P = P(rho)`: system layer, wave speeds, LLF, HLL and HLLC (plan #1, step 5.1).
!<
!< FLUME's isothermal and barotropic Euler kernels (`adam_flume_euler_iso_library_body.INC`), operation for operation
!< (decision D2), on the layers of decision D5, so that the equation of state stays the caller's:
!<
!< 1. **core kernels** (`ruth_euler_baro_<solver>_speeds`) on each side's `q`, its auxiliary state `qa` (velocities,
!<    pressure and sound speed read) and the outer speeds, with no equation of state inside;
!< 2. **speed kernels**: Rusanov's speed, Einfeldt's speeds on the caller's sound speed of the Roe average, and FLUME's
!<    barotropic Roe sound speed (the secant `sqrt([P]/[rho])`, `c(rho mean)` below a relative density gap);
!< 3. **entry points**: `ruth_euler_baro_<solver>` take each side's pressure and sound speed (and the Roe sound speed)
!<    from the caller, whatever its law; `ruth_euler_iso_<solver>` are the isothermal gas, `P = c0^2 rho`, on FLUME's
!<    argument `c0^2`.
!<
!< The state is Euler's, width 5: `(rho, rho u, rho v, rho w, slot)`, the energy slot inert (FLUME's D-M13-1): its flux
!< is `+0` from every routine, its eigenvalue 0 and its eigenvector the unit vector. FLUME instantiates its barotropic
!< body at this width only, so RUTH has no other. The auxiliary state is Euler's `qa(8)`: `(rho, u, v, w, p, T, H, a)`,
!< `H = 0` (no energy equation).
use penf,                 only : I4P
use ruth_kind_parameters, only : R_P, RUTH_BARO_SECANT_MIN
use ruth_parameters,      only : RUTH_IA_A, RUTH_IA_H, RUTH_IA_P, RUTH_IA_R, RUTH_IA_T, RUTH_IA_U, RUTH_IA_V, RUTH_IA_W, &
                                 RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_IQ_RV, RUTH_IQ_RW, RUTH_NA_EULER, RUTH_NV_EULER
implicit none
private
! system layer
public :: ruth_euler_baro_conservative_to_auxiliary, ruth_euler_iso_conservative_to_auxiliary
public :: ruth_euler_baro_primitive_to_conservative
public :: ruth_euler_baro_flux, ruth_euler_baro_eigenvalues, ruth_euler_baro_eigenvectors
public :: ruth_euler_baro_roe_average, ruth_euler_iso_roe_average
! speeds
public :: ruth_euler_baro_speed_rusanov, ruth_euler_baro_speeds_einfeldt
public :: ruth_euler_baro_mean_density, ruth_euler_baro_secant_ok, ruth_euler_baro_secant, ruth_euler_baro_roe_sound_speed
! solvers: cores, caller's equation of state, isothermal gas
public :: ruth_euler_baro_llf_speeds, ruth_euler_baro_hll_speeds, ruth_euler_baro_hllc_speeds
public :: ruth_euler_baro_llf, ruth_euler_baro_hll, ruth_euler_baro_hllc
public :: ruth_euler_iso_llf, ruth_euler_iso_hll, ruth_euler_iso_hllc

integer(I4P), parameter :: NV = RUTH_NV_EULER !< Conservative variables.
integer(I4P), parameter :: NA = RUTH_NA_EULER !< Auxiliary variables.

contains
   ! system layer
   pure subroutine ruth_euler_baro_conservative_to_auxiliary(q, p, t, a, qa)
   !< The auxiliary state of `q` with the caller's pressure, temperature and sound speed; `H = 0`.
   real(R_P), intent(in)  :: q(NV)  !< Conservative variables.
   real(R_P), intent(in)  :: p      !< Pressure P(rho).
   real(R_P), intent(in)  :: t      !< Temperature (P / (rho R) for FLUME's tables; not read by any solver).
   real(R_P), intent(in)  :: a      !< Sound speed sqrt(dP/drho).
   real(R_P), intent(out) :: qa(NA) !< Auxiliary variables.
   !$acc routine seq
   !$omp declare target

   qa(RUTH_IA_R) = q(RUTH_IQ_R)
   qa(RUTH_IA_U) = q(RUTH_IQ_RU) / q(RUTH_IQ_R)
   qa(RUTH_IA_V) = q(RUTH_IQ_RV) / q(RUTH_IQ_R)
   qa(RUTH_IA_W) = q(RUTH_IQ_RW) / q(RUTH_IQ_R)
   qa(RUTH_IA_P) = p
   qa(RUTH_IA_T) = t
   qa(RUTH_IA_H) = 0._R_P
   qa(RUTH_IA_A) = a
   endsubroutine ruth_euler_baro_conservative_to_auxiliary

   pure subroutine ruth_euler_iso_conservative_to_auxiliary(c02, R, q, qa)
   !< The auxiliary state of `q` for the isothermal gas: `p = c0^2 rho`, `T = c0^2 / R`, `a = c0`, `H = 0`.
   real(R_P), intent(in)  :: c02    !< Isothermal sound speed squared c0^2 (FLUME's `eos_arg`).
   real(R_P), intent(in)  :: R      !< Gas constant.
   real(R_P), intent(in)  :: q(NV)  !< Conservative variables.
   real(R_P), intent(out) :: qa(NA) !< Auxiliary variables.
   !$acc routine seq
   !$omp declare target

   qa(RUTH_IA_R) = q(RUTH_IQ_R)
   qa(RUTH_IA_U) = q(RUTH_IQ_RU) / q(RUTH_IQ_R)
   qa(RUTH_IA_V) = q(RUTH_IQ_RV) / q(RUTH_IQ_R)
   qa(RUTH_IA_W) = q(RUTH_IQ_RW) / q(RUTH_IQ_R)
   qa(RUTH_IA_P) = c02 * q(RUTH_IQ_R)
   qa(RUTH_IA_T) = c02 / R
   qa(RUTH_IA_H) = 0._R_P
   qa(RUTH_IA_A) = sqrt(c02)
   endsubroutine ruth_euler_iso_conservative_to_auxiliary

   pure subroutine ruth_euler_baro_primitive_to_conservative(r, u, v, w, q)
   !< The conservative state of density and velocity; the inert slot 0 (the pressure is not a state variable).
   real(R_P), intent(in)  :: r       !< Density.
   real(R_P), intent(in)  :: u, v, w !< Velocity components.
   real(R_P), intent(out) :: q(NV)   !< Conservative variables.
   !$acc routine seq
   !$omp declare target

   q(RUTH_IQ_R)  = r
   q(RUTH_IQ_RU) = r * u
   q(RUTH_IQ_RV) = r * v
   q(RUTH_IQ_RW) = r * w
   q(RUTH_IQ_RE) = 0._R_P
   endsubroutine ruth_euler_baro_primitive_to_conservative

   pure subroutine ruth_euler_baro_flux(d, q, qa, f)
   !< The physical flux in direction `d`: `rho u_d (1, u, v, w, 0) + p (0, e_d, 0)`, the slot's `+0`.
   integer(I4P), intent(in)  :: d      !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: q(NV)  !< Conservative variables.
   real(R_P),    intent(in)  :: qa(NA) !< Auxiliary variables (velocity and pressure read).
   real(R_P),    intent(out) :: f(NV)  !< Physical flux.
   real(R_P)                 :: un     !< Normal velocity.
   !$acc routine seq
   !$omp declare target

   un = qa(RUTH_IA_U+d-1)
   f(RUTH_IQ_R)  = q(RUTH_IQ_R)  * un
   f(RUTH_IQ_RU) = q(RUTH_IQ_RU) * un
   f(RUTH_IQ_RV) = q(RUTH_IQ_RV) * un
   f(RUTH_IQ_RW) = q(RUTH_IQ_RW) * un
   f(RUTH_IQ_RU+d-1) = f(RUTH_IQ_RU+d-1) + qa(RUTH_IA_P)
   f(RUTH_IQ_RE) = 0._R_P
   endsubroutine ruth_euler_baro_flux

   pure subroutine ruth_euler_baro_eigenvalues(d, qa, lambda)
   !< The eigenvalues in direction `d`: `(u_n - a, 0, u_n, u_n, u_n + a)`, the second of the inert slot.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(NA)     !< Auxiliary variables.
   real(R_P),    intent(out) :: lambda(NV) !< Eigenvalues.
   real(R_P)                 :: un         !< Normal velocity.
   !$acc routine seq
   !$omp declare target

   un = qa(RUTH_IA_U+d-1)
   lambda(1) = un - qa(RUTH_IA_A)
   lambda(2) = 0._R_P
   lambda(3) = un
   lambda(4) = un
   lambda(5) = un + qa(RUTH_IA_A)
   endsubroutine ruth_euler_baro_eigenvalues

   pure subroutine ruth_euler_baro_eigenvectors(d, qa, el, er)
   !< The left (rows) and right (columns) eigenvectors in direction `d`, the waves in the order of the eigenvalues:
   !< `r1 = (1, u - a n, 0)`, `r2 = e_5`, `r3 = (0, t1, 0)`, `r4 = (0, t2, 0)`, `r5 = (1, u + a n, 0)`, the tangents
   !< taken cyclically.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(NA)     !< Auxiliary variables (e.g. a Roe average).
   real(R_P),    intent(out) :: el(NV,NV)  !< Left eigenvectors, el(k,:) = l_k.
   real(R_P),    intent(out) :: er(NV,NV)  !< Right eigenvectors, er(:,k) = r_k.
   real(R_P)                 :: u(3)       !< Velocity.
   real(R_P)                 :: a          !< Speed of sound.
   integer(I4P)              :: d1, d2     !< Tangential directions.
   integer(I4P)              :: c          !< Counter.
   !$acc routine seq
   !$omp declare target

   d1 = mod(d, 3) + 1
   d2 = mod(d + 1, 3) + 1
   u(1) = qa(RUTH_IA_U) ; u(2) = qa(RUTH_IA_V) ; u(3) = qa(RUTH_IA_W)
   a  = qa(RUTH_IA_A)
   er = 0._R_P
   el = 0._R_P
   ! right eigenvectors (columns)
   er(1,1) = 1._R_P
   er(1,5) = 1._R_P
   do c=1, 3
      er(1+c,1) = u(c)
      er(1+c,5) = u(c)
   enddo
   er(1+d,1)  = u(d) - a
   er(1+d,5)  = u(d) + a
   er(RUTH_IQ_RE,2) = 1._R_P
   er(1+d1,3) = 1._R_P
   er(1+d2,4) = 1._R_P
   ! left eigenvectors (rows)
   el(1,1)    = 0.5_R_P * (u(d) + a) / a
   el(1,1+d)  = -0.5_R_P / a
   el(2,RUTH_IQ_RE) = 1._R_P
   el(3,1)    = -u(d1)
   el(3,1+d1) = 1._R_P
   el(4,1)    = -u(d2)
   el(4,1+d2) = 1._R_P
   el(5,1)    = -0.5_R_P * (u(d) - a) / a
   el(5,1+d)  = 0.5_R_P / a
   endsubroutine ruth_euler_baro_eigenvectors

   pure subroutine ruth_euler_baro_roe_average(qaL, qaR, a, p, roe)
   !< The Roe average of two barotropic states: the `sqrt(rho)`-weighted velocity, the density `sqrt(rho_L rho_R)`,
   !< the caller's sound speed `a` of the average (`ruth_euler_baro_roe_sound_speed`) and pressure `p` of the average
   !< density; enthalpy and temperature 0.
   real(R_P), intent(in)  :: qaL(NA) !< Left auxiliary state.
   real(R_P), intent(in)  :: qaR(NA) !< Right auxiliary state.
   real(R_P), intent(in)  :: a       !< Sound speed of the average.
   real(R_P), intent(in)  :: p       !< Pressure of the average density, P(sqrt(rho_L rho_R)).
   real(R_P), intent(out) :: roe(NA) !< Roe average.
   real(R_P)              :: wL, wR  !< Square roots of the densities.
   real(R_P)              :: cL, cR  !< Normalized weights.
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
   roe(RUTH_IA_H) = 0._R_P
   roe(RUTH_IA_A) = a
   roe(RUTH_IA_P) = p
   roe(RUTH_IA_T) = 0._R_P
   endsubroutine ruth_euler_baro_roe_average

   pure subroutine ruth_euler_iso_roe_average(c02, qaL, qaR, roe)
   !< The Roe average of two isothermal states: sound speed c0, pressure `c0^2 sqrt(rho_L rho_R)`.
   real(R_P), intent(in)  :: c02     !< Isothermal sound speed squared c0^2.
   real(R_P), intent(in)  :: qaL(NA) !< Left auxiliary state.
   real(R_P), intent(in)  :: qaR(NA) !< Right auxiliary state.
   real(R_P), intent(out) :: roe(NA) !< Roe average.
   real(R_P)              :: wL, wR  !< Square roots of the densities.
   real(R_P)              :: cL, cR  !< Normalized weights.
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
   roe(RUTH_IA_H) = 0._R_P
   roe(RUTH_IA_A) = sqrt(c02)
   roe(RUTH_IA_P) = c02 * roe(RUTH_IA_R)
   roe(RUTH_IA_T) = 0._R_P
   endsubroutine ruth_euler_iso_roe_average

   ! speeds
   pure function ruth_euler_baro_speed_rusanov(d, qaL, qaR) result(s)
   !< Rusanov's speed `max(|u_n| + a)` of the two sides.
   integer(I4P), intent(in) :: d       !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in) :: qaL(NA) !< Left auxiliary state.
   real(R_P),    intent(in) :: qaR(NA) !< Right auxiliary state.
   real(R_P)                :: s       !< Rusanov speed.
   !$acc routine seq
   !$omp declare target

   s = max(abs(qaL(RUTH_IA_U+d-1)) + qaL(RUTH_IA_A), abs(qaR(RUTH_IA_U+d-1)) + qaR(RUTH_IA_A))
   endfunction ruth_euler_baro_speed_rusanov

   pure subroutine ruth_euler_baro_speeds_einfeldt(d, qaL, qaR, aRoe, sL, sR)
   !< Einfeldt's outer speeds `S_L = min(u_nL - a_L, u~_n - a~)`, `S_R = max(u_nR + a_R, u~_n + a~)`, `u~_n` the
   !< `sqrt(rho)`-weighted normal velocity, `a~` the caller's sound speed of the Roe average.
   integer(I4P), intent(in)  :: d       !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qaL(NA) !< Left auxiliary state.
   real(R_P),    intent(in)  :: qaR(NA) !< Right auxiliary state.
   real(R_P),    intent(in)  :: aRoe    !< Sound speed of the Roe average.
   real(R_P),    intent(out) :: sL, sR  !< Outer speeds.
   real(R_P)                 :: wL, wR  !< Square roots of the densities.
   real(R_P)                 :: cL, cR  !< Normalized weights.
   real(R_P)                 :: un      !< Normal velocity of the Roe average.
   !$acc routine seq
   !$omp declare target

   wL = sqrt(qaL(RUTH_IA_R))
   wR = sqrt(qaR(RUTH_IA_R))
   cL = wL / (wL + wR)
   cR = wR / (wL + wR)
   un = cL * qaL(RUTH_IA_U+d-1) + cR * qaR(RUTH_IA_U+d-1)
   sL = min(qaL(RUTH_IA_U+d-1) - qaL(RUTH_IA_A), un - aRoe)
   sR = max(qaR(RUTH_IA_U+d-1) + qaR(RUTH_IA_A), un + aRoe)
   endsubroutine ruth_euler_baro_speeds_einfeldt

   pure function ruth_euler_baro_mean_density(rhoL, rhoR) result(rho)
   !< The density at which the Roe sound speed falls back to `c(rho)`: the arithmetic mean, FLUME's operations.
   real(R_P), intent(in) :: rhoL, rhoR !< Densities.
   real(R_P)             :: rho        !< Mean density.
   !$acc routine seq
   !$omp declare target

   rho = 0.5_R_P * (rhoL + rhoR)
   endfunction ruth_euler_baro_mean_density

   pure function ruth_euler_baro_secant_ok(rhoL, rhoR) result(ok)
   !< Whether the secant `sqrt([P]/[rho])` is the Roe sound speed: the relative density gap above
   !< RUTH_BARO_SECANT_MIN (below it the secant loses digits to cancellation, about eps / gap, while `c(rho mean)` errs
   !< by O(gap^2)). False: the caller's `c(ruth_euler_baro_mean_density(rhoL, rhoR))` is the Roe sound speed.
   real(R_P), intent(in) :: rhoL, rhoR !< Densities.
   logical               :: ok         !< The secant is used.
   !$acc routine seq
   !$omp declare target

   ok = abs(rhoR - rhoL) > RUTH_BARO_SECANT_MIN * max(rhoL, rhoR)
   endfunction ruth_euler_baro_secant_ok

   pure function ruth_euler_baro_secant(rhoL, rhoR, pL, pR) result(a)
   !< The secant sound speed `sqrt([P]/[rho])`: with it the Roe matrix satisfies `[F] = A~ [U]` for any `P(rho)`.
   real(R_P), intent(in) :: rhoL, rhoR !< Densities.
   real(R_P), intent(in) :: pL, pR     !< Pressures.
   real(R_P)             :: a          !< Secant sound speed.
   !$acc routine seq
   !$omp declare target

   a = sqrt((pR - pL) / (rhoR - rhoL))
   endfunction ruth_euler_baro_secant

   pure function ruth_euler_baro_roe_sound_speed(rhoL, rhoR, pL, pR, aMean) result(a)
   !< FLUME's sound speed of the barotropic Roe average: the secant where `ruth_euler_baro_secant_ok`, else the
   !< caller's `aMean = c(ruth_euler_baro_mean_density(rhoL, rhoR))` (a caller whose `c` costs may test
   !< `ruth_euler_baro_secant_ok` first and evaluate it only when needed).
   real(R_P), intent(in) :: rhoL, rhoR !< Densities.
   real(R_P), intent(in) :: pL, pR     !< Pressures.
   real(R_P), intent(in) :: aMean      !< Sound speed at the mean density.
   real(R_P)             :: a          !< Sound speed of the Roe average.
   !$acc routine seq
   !$omp declare target

   if (abs(rhoR - rhoL) > RUTH_BARO_SECANT_MIN * max(rhoL, rhoR)) then
      a = sqrt((pR - pL) / (rhoR - rhoL))
   else
      a = aMean
   endif
   endfunction ruth_euler_baro_roe_sound_speed

   ! core kernels: no equation of state
   pure subroutine ruth_euler_baro_llf_speeds(d, qL, qaL, qR, qaR, s, f)
   !< The LLF flux for the given Rusanov speed, the slot's flux `+0`.
   integer(I4P), intent(in)  :: d       !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV)  !< Left state.
   real(R_P),    intent(in)  :: qaL(NA) !< Left auxiliary state (velocity and pressure read).
   real(R_P),    intent(in)  :: qR(NV)  !< Right state.
   real(R_P),    intent(in)  :: qaR(NA) !< Right auxiliary state (velocity and pressure read).
   real(R_P),    intent(in)  :: s       !< Rusanov speed.
   real(R_P),    intent(out) :: f(NV)   !< Flux.
   real(R_P)                 :: fL(NV), fR(NV) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_baro_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_euler_baro_flux(d=d, q=qR, qa=qaR, f=fR)
   call llf_core(qL=qL, qR=qR, fL=fL, fR=fR, s=s, f=f)
   endsubroutine ruth_euler_baro_llf_speeds

   pure subroutine ruth_euler_baro_hll_speeds(d, qL, qaL, qR, qaR, sL, sR, f)
   !< The HLL flux for the given outer speeds, the slot's flux `+0`.
   integer(I4P), intent(in)  :: d       !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV)  !< Left state.
   real(R_P),    intent(in)  :: qaL(NA) !< Left auxiliary state (velocity and pressure read).
   real(R_P),    intent(in)  :: qR(NV)  !< Right state.
   real(R_P),    intent(in)  :: qaR(NA) !< Right auxiliary state (velocity and pressure read).
   real(R_P),    intent(in)  :: sL, sR  !< Outer speeds.
   real(R_P),    intent(out) :: f(NV)   !< Flux.
   real(R_P)                 :: fL(NV), fR(NV) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_baro_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_euler_baro_flux(d=d, q=qR, qa=qaR, f=fR)
   call hll_core(qL=qL, qR=qR, fL=fL, fR=fR, sL=sL, sR=sR, f=f)
   endsubroutine ruth_euler_baro_hll_speeds

   pure subroutine ruth_euler_baro_hllc_speeds(d, qL, qaL, qR, qaR, sL, sR, f)
   !< The barotropic HLLC flux for the given outer speeds: HLL for the mass and the normal momentum, the transverse
   !< momenta the HLL mass flux times the upwind tangential velocity (the contact, the only wave between the acoustic
   !< ones, carries the tangential velocity and nothing else: no star pressure), the slot's flux `+0`.
   integer(I4P), intent(in)  :: d       !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV)  !< Left state.
   real(R_P),    intent(in)  :: qaL(NA) !< Left auxiliary state (velocity and pressure read).
   real(R_P),    intent(in)  :: qR(NV)  !< Right state.
   real(R_P),    intent(in)  :: qaR(NA) !< Right auxiliary state (velocity and pressure read).
   real(R_P),    intent(in)  :: sL, sR  !< Outer speeds.
   real(R_P),    intent(out) :: f(NV)   !< Flux.
   real(R_P)                 :: fL(NV), fR(NV) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_baro_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_euler_baro_flux(d=d, q=qR, qa=qaR, f=fR)
   call hll_core(qL=qL, qR=qR, fL=fL, fR=fR, sL=sL, sR=sR, f=f)
   call hllc_contact(d=d, qaL=qaL, qaR=qaR, f=f)
   endsubroutine ruth_euler_baro_hllc_speeds

   ! entry points: the caller's equation of state
   pure subroutine ruth_euler_baro_llf(d, qL, qR, pL, pR, aL, aR, f)
   !< The LLF flux of two barotropic states, the pressure and sound speed of each side the caller's.
   integer(I4P), intent(in)  :: d       !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV)  !< Left state.
   real(R_P),    intent(in)  :: qR(NV)  !< Right state.
   real(R_P),    intent(in)  :: pL, pR  !< Pressures P(rho).
   real(R_P),    intent(in)  :: aL, aR  !< Sound speeds sqrt(dP/drho).
   real(R_P),    intent(out) :: f(NV)   !< Flux.
   real(R_P)                 :: qaL(NA), qaR(NA) !< Auxiliary states.
   real(R_P)                 :: fL(NV), fR(NV)   !< Physical fluxes.
   real(R_P)                 :: s                !< Rusanov speed.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_baro_conservative_to_auxiliary(q=qL, p=pL, t=0._R_P, a=aL, qa=qaL)
   call ruth_euler_baro_conservative_to_auxiliary(q=qR, p=pR, t=0._R_P, a=aR, qa=qaR)
   call ruth_euler_baro_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_euler_baro_flux(d=d, q=qR, qa=qaR, f=fR)
   s = max(abs(qaL(RUTH_IA_U+d-1)) + qaL(RUTH_IA_A), abs(qaR(RUTH_IA_U+d-1)) + qaR(RUTH_IA_A))
   call llf_core(qL=qL, qR=qR, fL=fL, fR=fR, s=s, f=f)
   endsubroutine ruth_euler_baro_llf

   pure subroutine ruth_euler_baro_hll(d, qL, qR, pL, pR, aL, aR, aRoe, f)
   !< The HLL flux of two barotropic states with Einfeldt's speeds, the pressures and sound speeds the caller's.
   integer(I4P), intent(in)  :: d       !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV)  !< Left state.
   real(R_P),    intent(in)  :: qR(NV)  !< Right state.
   real(R_P),    intent(in)  :: pL, pR  !< Pressures P(rho).
   real(R_P),    intent(in)  :: aL, aR  !< Sound speeds sqrt(dP/drho).
   real(R_P),    intent(in)  :: aRoe    !< Sound speed of the Roe average (ruth_euler_baro_roe_sound_speed).
   real(R_P),    intent(out) :: f(NV)   !< Flux.
   real(R_P)                 :: qaL(NA), qaR(NA) !< Auxiliary states.
   real(R_P)                 :: fL(NV), fR(NV)   !< Physical fluxes.
   real(R_P)                 :: sL, sR           !< Outer speeds.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_baro_conservative_to_auxiliary(q=qL, p=pL, t=0._R_P, a=aL, qa=qaL)
   call ruth_euler_baro_conservative_to_auxiliary(q=qR, p=pR, t=0._R_P, a=aR, qa=qaR)
   call ruth_euler_baro_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_euler_baro_flux(d=d, q=qR, qa=qaR, f=fR)
   call ruth_euler_baro_speeds_einfeldt(d=d, qaL=qaL, qaR=qaR, aRoe=aRoe, sL=sL, sR=sR)
   call hll_core(qL=qL, qR=qR, fL=fL, fR=fR, sL=sL, sR=sR, f=f)
   endsubroutine ruth_euler_baro_hll

   pure subroutine ruth_euler_baro_hllc(d, qL, qR, pL, pR, aL, aR, aRoe, f)
   !< The HLLC flux of two barotropic states with Einfeldt's speeds, the pressures and sound speeds the caller's.
   integer(I4P), intent(in)  :: d       !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV)  !< Left state.
   real(R_P),    intent(in)  :: qR(NV)  !< Right state.
   real(R_P),    intent(in)  :: pL, pR  !< Pressures P(rho).
   real(R_P),    intent(in)  :: aL, aR  !< Sound speeds sqrt(dP/drho).
   real(R_P),    intent(in)  :: aRoe    !< Sound speed of the Roe average (ruth_euler_baro_roe_sound_speed).
   real(R_P),    intent(out) :: f(NV)   !< Flux.
   real(R_P)                 :: qaL(NA), qaR(NA) !< Auxiliary states.
   real(R_P)                 :: fL(NV), fR(NV)   !< Physical fluxes.
   real(R_P)                 :: sL, sR           !< Outer speeds.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_baro_conservative_to_auxiliary(q=qL, p=pL, t=0._R_P, a=aL, qa=qaL)
   call ruth_euler_baro_conservative_to_auxiliary(q=qR, p=pR, t=0._R_P, a=aR, qa=qaR)
   call ruth_euler_baro_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_euler_baro_flux(d=d, q=qR, qa=qaR, f=fR)
   call ruth_euler_baro_speeds_einfeldt(d=d, qaL=qaL, qaR=qaR, aRoe=aRoe, sL=sL, sR=sR)
   call hll_core(qL=qL, qR=qR, fL=fL, fR=fR, sL=sL, sR=sR, f=f)
   call hllc_contact(d=d, qaL=qaL, qaR=qaR, f=f)
   endsubroutine ruth_euler_baro_hllc

   ! entry points: the isothermal gas
   pure subroutine ruth_euler_iso_llf(c02, d, qL, qR, f)
   !< The LLF flux of two isothermal states, `alpha = max(|u_n|) + c0`.
   real(R_P),    intent(in)  :: c02     !< Isothermal sound speed squared c0^2.
   integer(I4P), intent(in)  :: d       !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV)  !< Left state.
   real(R_P),    intent(in)  :: qR(NV)  !< Right state.
   real(R_P),    intent(out) :: f(NV)   !< Flux.
   real(R_P)                 :: qaL(NA), qaR(NA) !< Auxiliary states.
   real(R_P)                 :: fL(NV), fR(NV)   !< Physical fluxes.
   real(R_P)                 :: s                !< Rusanov speed.
   !$acc routine seq
   !$omp declare target

   ! the gas constant only sets the temperature, which the flux does not use
   call ruth_euler_iso_conservative_to_auxiliary(c02=c02, R=1._R_P, q=qL, qa=qaL)
   call ruth_euler_iso_conservative_to_auxiliary(c02=c02, R=1._R_P, q=qR, qa=qaR)
   call ruth_euler_baro_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_euler_baro_flux(d=d, q=qR, qa=qaR, f=fR)
   s = max(abs(qaL(RUTH_IA_U+d-1)) + qaL(RUTH_IA_A), abs(qaR(RUTH_IA_U+d-1)) + qaR(RUTH_IA_A))
   call llf_core(qL=qL, qR=qR, fL=fL, fR=fR, s=s, f=f)
   endsubroutine ruth_euler_iso_llf

   pure subroutine ruth_euler_iso_hll(c02, d, qL, qR, f)
   !< The HLL flux of two isothermal states with Einfeldt's speeds (`a~ = c0`).
   real(R_P),    intent(in)  :: c02     !< Isothermal sound speed squared c0^2.
   integer(I4P), intent(in)  :: d       !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV)  !< Left state.
   real(R_P),    intent(in)  :: qR(NV)  !< Right state.
   real(R_P),    intent(out) :: f(NV)   !< Flux.
   real(R_P)                 :: qaL(NA), qaR(NA) !< Auxiliary states.
   real(R_P)                 :: fL(NV), fR(NV)   !< Physical fluxes.
   real(R_P)                 :: sL, sR           !< Outer speeds.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_iso_conservative_to_auxiliary(c02=c02, R=1._R_P, q=qL, qa=qaL)
   call ruth_euler_iso_conservative_to_auxiliary(c02=c02, R=1._R_P, q=qR, qa=qaR)
   call ruth_euler_baro_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_euler_baro_flux(d=d, q=qR, qa=qaR, f=fR)
   call ruth_euler_baro_speeds_einfeldt(d=d, qaL=qaL, qaR=qaR, aRoe=sqrt(c02), sL=sL, sR=sR)
   call hll_core(qL=qL, qR=qR, fL=fL, fR=fR, sL=sL, sR=sR, f=f)
   endsubroutine ruth_euler_iso_hll

   pure subroutine ruth_euler_iso_hllc(c02, d, qL, qR, f)
   !< The HLLC flux of two isothermal states with Einfeldt's speeds (`a~ = c0`).
   real(R_P),    intent(in)  :: c02     !< Isothermal sound speed squared c0^2.
   integer(I4P), intent(in)  :: d       !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV)  !< Left state.
   real(R_P),    intent(in)  :: qR(NV)  !< Right state.
   real(R_P),    intent(out) :: f(NV)   !< Flux.
   real(R_P)                 :: qaL(NA), qaR(NA) !< Auxiliary states.
   real(R_P)                 :: fL(NV), fR(NV)   !< Physical fluxes.
   real(R_P)                 :: sL, sR           !< Outer speeds.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_iso_conservative_to_auxiliary(c02=c02, R=1._R_P, q=qL, qa=qaL)
   call ruth_euler_iso_conservative_to_auxiliary(c02=c02, R=1._R_P, q=qR, qa=qaR)
   call ruth_euler_baro_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_euler_baro_flux(d=d, q=qR, qa=qaR, f=fR)
   call ruth_euler_baro_speeds_einfeldt(d=d, qaL=qaL, qaR=qaR, aRoe=sqrt(c02), sL=sL, sR=sR)
   call hll_core(qL=qL, qR=qR, fL=fL, fR=fR, sL=sL, sR=sR, f=f)
   call hllc_contact(d=d, qaL=qaL, qaR=qaR, f=f)
   endsubroutine ruth_euler_iso_hllc

   ! private procedures
   pure subroutine llf_core(qL, qR, fL, fR, s, f)
   !< `F = (f_L + f_R) / 2 - s (q_R - q_L) / 2`, the slot's flux `+0`.
   real(R_P), intent(in)  :: qL(NV), qR(NV) !< States.
   real(R_P), intent(in)  :: fL(NV), fR(NV) !< Physical fluxes.
   real(R_P), intent(in)  :: s              !< Rusanov speed.
   real(R_P), intent(out) :: f(NV)          !< Flux.
   integer(I4P)           :: v              !< Counter.
   !$acc routine seq
   !$omp declare target

   do v=1, NV
      f(v) = 0.5_R_P * (fL(v) + fR(v)) - 0.5_R_P * s * (qR(v) - qL(v))
   enddo
   f(RUTH_IQ_RE) = 0._R_P
   endsubroutine llf_core

   pure subroutine hll_core(qL, qR, fL, fR, sL, sR, f)
   !< The HLL flux of the two states, their physical fluxes and the outer speeds, the slot's flux `+0`.
   real(R_P), intent(in)  :: qL(NV), qR(NV) !< States.
   real(R_P), intent(in)  :: fL(NV), fR(NV) !< Physical fluxes.
   real(R_P), intent(in)  :: sL, sR         !< Outer speeds.
   real(R_P), intent(out) :: f(NV)          !< Flux.
   integer(I4P)           :: v              !< Counter.
   !$acc routine seq
   !$omp declare target

   if (sL >= 0._R_P) then
      f = fL
   elseif (sR <= 0._R_P) then
      f = fR
   else
      do v=1, NV
         f(v) = (sR * fL(v) - sL * fR(v) + sL * sR * (qR(v) - qL(v))) / (sR - sL)
      enddo
   endif
   f(RUTH_IQ_RE) = 0._R_P
   endsubroutine hll_core

   pure subroutine hllc_contact(d, qaL, qaR, f)
   !< Replace the transverse momentum fluxes of the HLL flux `f` by its mass flux times the upwind tangential velocity.
   integer(I4P), intent(in)    :: d                !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)    :: qaL(NA), qaR(NA) !< Auxiliary states.
   real(R_P),    intent(inout) :: f(NV)            !< Flux.
   integer(I4P)                :: d1, d2           !< Tangential directions.
   !$acc routine seq
   !$omp declare target

   d1 = mod(d, 3) + 1
   d2 = mod(d + 1, 3) + 1
   if (f(RUTH_IQ_R) >= 0._R_P) then
      f(RUTH_IQ_RU+d1-1) = f(RUTH_IQ_R) * qaL(RUTH_IA_U+d1-1)
      f(RUTH_IQ_RU+d2-1) = f(RUTH_IQ_R) * qaL(RUTH_IA_U+d2-1)
   else
      f(RUTH_IQ_RU+d1-1) = f(RUTH_IQ_R) * qaR(RUTH_IA_U+d1-1)
      f(RUTH_IQ_RU+d2-1) = f(RUTH_IQ_R) * qaR(RUTH_IA_U+d2-1)
   endif
   endsubroutine hllc_contact
endmodule ruth_euler_baro
