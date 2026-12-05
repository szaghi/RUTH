!< RUTH, MHD for a barotropic gas `P = P(rho)`: system layer, LLF, HLL, HLLD, GLM wrappers, Wu backbone (plan #1, 5.5).
module ruth_mhd_baro
!< RUTH, MHD for a barotropic gas `P = P(rho)`: system layer, LLF, HLL, HLLD, GLM wrappers, Wu backbone (plan #1, 5.5).
!<
!< FLUME's `adam_flume_mhd_iso_library_body.INC` (the body of its isothermal and barotropic MHD libraries), operation
!< for
!< operation (decision D2), with the equation of state the caller's (decision D5): FLUME evaluates its EOS hooks on the
!< argument named `gamma` (`c0^2` or a table id); here the `ruth_mhd_baro_*` routines take each side's pressure `P(rho)`
!< and sound speed `sqrt(dP/drho)` (and, for the face average, those of the average density) from the caller, and the
!< `ruth_mhd_iso_*` routines are the isothermal gas on FLUME's `c0^2` (`P = c0^2 rho`, `a = c0`).
!<
!< The system is ideal MHD without an energy equation (Mignone 2007, eqs. 1-6), the total pressure `P(rho) + |B|^2 / 2`;
!< the energy slot is inert (FLUME's D-M13-1): zero flux, zero state, its eigenvector the unit vector at speed 0. The
!< layout is MHD's (`RUTH_NV_MHD`, `RUTH_NV_MHD_GLM` with mixed GLM cleaning); `qa(RUTH_IA_H)` is the total pressure
!< over
!< the density.
!<
!< **Eigensystem**: the six waves of Kim et al. (1999, ApJ 514, 506) on `(rho, rho u_n, rho u_t1, rho u_t2, B_t1, B_t2)`
!< with `a^2 = dP/drho`; Kim's `alpha_f`, `alpha_s` from the cancellation-free pair of the adiabatic core, with its
!< degenerate values (`RUTH_MHD_EPS_BT`, `RUTH_MHD_EPS_FS`).
!<
!< **HLLD** (Mignone 2007, J. Comput. Phys. 225, 1427, section 3): three states between the outer speeds (Miyoshi &
!< Kusano 2005, eq. 67) and the rotational speeds `S*_{L,R} = u* -+ |B_n| / sqrt(rho*)`; `rho*`, `m_n*` and the
!< first two flux components the HLL averages, `u* = F_rho^hll / rho^hll`, the transverse components from eqs. 30-37,
!< the flux by eq. 38; `(S - S*_L)(S - S*_R) -> 0` keeps the outer transverse state. HLL is used, and `fallback` set, when
!< `rho* <= 0` or the speeds are out of order. With `B = 0` the flux is the isothermal HLLC's.
!<
!< **Frame**: FLUME's frame primitive state `w` (`rho, u_n, u_t1, u_t2, p, B_n, B_t1, B_t2`) carries, here, the side's
!< sound speed in a ninth slot (`NW`), where FLUME's fast speed calls its EOS hook: `a^2` is `w(9)**2`, FLUME's
!< `eos_sound_speed(...)**2` (for the isothermal gas both are `sqrt(c0^2)**2`, bit for bit).
use penf,                 only : I4P
use ruth_kind_parameters, only : R_P, RUTH_MHD_EPS_BT, RUTH_MHD_EPS_FS, RUTH_MHD_EPS_HLLD
use ruth_parameters,     only : RUTH_IA_A, RUTH_IA_BX, RUTH_IA_BY, RUTH_IA_BZ, RUTH_IA_H, RUTH_IA_P, RUTH_IA_R, &
                                RUTH_IA_T, RUTH_IA_U, RUTH_IA_V, RUTH_IA_W, RUTH_IQ_BX, RUTH_IQ_BY, RUTH_IQ_BZ, &
                                RUTH_IQ_PSI, RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_IQ_RV, RUTH_IQ_RW, RUTH_NA_MHD, &
                                RUTH_NV_MHD, RUTH_NV_MHD_GLM
implicit none
private
public :: ruth_mhd_baro_conservative_to_auxiliary, ruth_mhd_iso_conservative_to_auxiliary
public :: ruth_mhd_baro_primitive_to_conservative
public :: ruth_mhd_baro_flux, ruth_mhd_baro_glm_flux, ruth_mhd_baro_fast_speed
public :: ruth_mhd_baro_eigenvalues, ruth_mhd_baro_glm_eigenvalues
public :: ruth_mhd_baro_eigenvectors, ruth_mhd_baro_glm_eigenvectors
public :: ruth_mhd_baro_face_average, ruth_mhd_iso_face_average
public :: ruth_mhd_baro_llf, ruth_mhd_baro_hll, ruth_mhd_baro_hlld
public :: ruth_mhd_baro_glm_llf, ruth_mhd_baro_glm_hll, ruth_mhd_baro_glm_hlld, ruth_mhd_baro_backbone_flux
public :: ruth_mhd_iso_llf, ruth_mhd_iso_hll, ruth_mhd_iso_hlld
public :: ruth_mhd_iso_glm_llf, ruth_mhd_iso_glm_hll, ruth_mhd_iso_glm_hlld, ruth_mhd_iso_backbone_flux

integer(I4P), parameter :: NW = RUTH_NV_MHD + 1_I4P !< Frame primitive state and the side's sound speed.

contains
   pure subroutine ruth_mhd_baro_conservative_to_auxiliary(q, p, t, a, qa)
   !< Compute the auxiliary variables of a cell: `qa(RUTH_IA_P) = P(rho)`, `qa(RUTH_IA_A) = sqrt(dP/drho)`,
   !< `qa(RUTH_IA_H)` the total
   !< pressure over the density (no enthalpy without an energy equation), the field copied into
   !< `qa(RUTH_IA_BX:RUTH_IA_BZ)`.
   real(R_P), intent(in)  :: p              !< Pressure P(rho).
   real(R_P), intent(in)  :: t              !< Temperature (not read by any solver).
   real(R_P), intent(in)  :: a              !< Sound speed sqrt(dP/drho).
   real(R_P), intent(in)  :: q(RUTH_NV_MHD)      !< Conservative variables.
   real(R_P), intent(out) :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P)              :: pb             !< Magnetic pressure, |B|^2 / 2.
   !$acc routine seq
   !$omp declare target

   pb = 0.5_R_P * ruth_mhd_baro_sum3(q(RUTH_IQ_BX)**2, q(RUTH_IQ_BY)**2, q(RUTH_IQ_BZ)**2)
   qa(RUTH_IA_R)  = q(RUTH_IQ_R)
   qa(RUTH_IA_U)  = q(RUTH_IQ_RU) / q(RUTH_IQ_R)
   qa(RUTH_IA_V)  = q(RUTH_IQ_RV) / q(RUTH_IQ_R)
   qa(RUTH_IA_W)  = q(RUTH_IQ_RW) / q(RUTH_IQ_R)
   qa(RUTH_IA_P)  = p
   qa(RUTH_IA_T)  = t
   qa(RUTH_IA_H)  = (qa(RUTH_IA_P) + pb) / q(RUTH_IQ_R)
   qa(RUTH_IA_A)  = a
   qa(RUTH_IA_BX) = q(RUTH_IQ_BX)
   qa(RUTH_IA_BY) = q(RUTH_IQ_BY)
   qa(RUTH_IA_BZ) = q(RUTH_IQ_BZ)
   endsubroutine ruth_mhd_baro_conservative_to_auxiliary

   pure subroutine ruth_mhd_iso_conservative_to_auxiliary(c02, R, q, qa)
   !< Compute the auxiliary variables of a cell: `qa(RUTH_IA_P) = P(rho)`, `qa(RUTH_IA_A) = sqrt(dP/drho)`,
   !< `qa(RUTH_IA_H)` the total
   !< pressure over the density (no enthalpy without an energy equation), the field copied into
   !< `qa(RUTH_IA_BX:RUTH_IA_BZ)`.
   real(R_P), intent(in)  :: c02            !< Isothermal sound speed squared c0^2.
   real(R_P), intent(in)  :: R              !< Gas constant.
   real(R_P), intent(in)  :: q(RUTH_NV_MHD)      !< Conservative variables.
   real(R_P), intent(out) :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P)              :: pb             !< Magnetic pressure, |B|^2 / 2.
   !$acc routine seq
   !$omp declare target

   pb = 0.5_R_P * ruth_mhd_baro_sum3(q(RUTH_IQ_BX)**2, q(RUTH_IQ_BY)**2, q(RUTH_IQ_BZ)**2)
   qa(RUTH_IA_R)  = q(RUTH_IQ_R)
   qa(RUTH_IA_U)  = q(RUTH_IQ_RU) / q(RUTH_IQ_R)
   qa(RUTH_IA_V)  = q(RUTH_IQ_RV) / q(RUTH_IQ_R)
   qa(RUTH_IA_W)  = q(RUTH_IQ_RW) / q(RUTH_IQ_R)
   qa(RUTH_IA_P)  = c02 * q(RUTH_IQ_R)
   qa(RUTH_IA_T)  = c02 / R
   qa(RUTH_IA_H)  = (qa(RUTH_IA_P) + pb) / q(RUTH_IQ_R)
   qa(RUTH_IA_A)  = sqrt(c02)
   qa(RUTH_IA_BX) = q(RUTH_IQ_BX)
   qa(RUTH_IA_BY) = q(RUTH_IQ_BY)
   qa(RUTH_IA_BZ) = q(RUTH_IQ_BZ)
   endsubroutine ruth_mhd_iso_conservative_to_auxiliary


   pure subroutine ruth_mhd_baro_primitive_to_conservative(r, u, v, w, bx, by, bz, q)
   !< Compute the conservative variables of a cell from its primitive variables: the energy slot is inert (0), the
   !< pressure `p` is that of the gas law and is not read (`psi`, if any, is set by the caller).
   real(R_P), intent(in)  :: r          !< Density.
   real(R_P), intent(in)  :: u, v, w    !< Velocity components.
   real(R_P), intent(in)  :: bx, by, bz !< Magnetic field components.
   real(R_P), intent(out) :: q(RUTH_NV_MHD)  !< Conservative variables.
   !$acc routine seq
   !$omp declare target

   q(RUTH_IQ_R)  = r
   q(RUTH_IQ_RU) = r * u
   q(RUTH_IQ_RV) = r * v
   q(RUTH_IQ_RW) = r * w
   q(RUTH_IQ_RE) = 0._R_P
   q(RUTH_IQ_BX) = bx
   q(RUTH_IQ_BY) = by
   q(RUTH_IQ_BZ) = bz
   endsubroutine ruth_mhd_baro_primitive_to_conservative


   pure subroutine ruth_mhd_baro_flux(d, q, qa, f)
   !< Compute the physical flux in direction `d`: `(rho u_n, rho u u_n + p_t n - B B_n, 0, B u_n - u B_n)`, `p_t =
   !< P(rho)
   !< + |B|^2 / 2`, the energy slot and the `B_n` component zero.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: q(RUTH_NV_MHD)      !< Conservative variables.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)      !< Physical flux.
   real(R_P)                 :: un, bn         !< Normal velocity and magnetic field.
   real(R_P)                 :: pt             !< Total pressure, P + |B|^2 / 2.
   integer(I4P)              :: c              !< Counter.
   !$acc routine seq
   !$omp declare target

   un = qa(RUTH_IA_U+d-1)
   bn = qa(RUTH_IA_BX+d-1)
   pt = qa(RUTH_IA_P) + 0.5_R_P * ruth_mhd_baro_sum3(qa(RUTH_IA_BX)**2, qa(RUTH_IA_BY)**2, qa(RUTH_IA_BZ)**2)
   f(RUTH_IQ_R) = q(RUTH_IQ_R) * un
   do c=1, 3
      f(RUTH_IQ_RU+c-1) = q(RUTH_IQ_RU+c-1) * un - bn * qa(RUTH_IA_BX+c-1)
      f(RUTH_IQ_BX+c-1) = qa(RUTH_IA_BX+c-1) * un - qa(RUTH_IA_U+c-1) * bn
   enddo
   f(RUTH_IQ_RU+d-1) = f(RUTH_IQ_RU+d-1) + pt
   f(RUTH_IQ_BX+d-1) = 0._R_P
   f(RUTH_IQ_RE) = 0._R_P
   endsubroutine ruth_mhd_baro_flux


   pure function ruth_mhd_baro_fast_speed(d, qa) result(cf)
   !< Return the fast magnetosonic speed of a cell along direction `d` (as the adiabatic library, `a = qa(RUTH_IA_A)`).
   integer(I4P), intent(in) :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in) :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P)                :: cf             !< Fast magnetosonic speed.
   real(R_P)                :: a2             !< Squared sound speed.
   real(R_P)                :: b2             !< Squared Alfven speed, |B|^2 / rho.
   real(R_P)                :: bt2            !< Transverse part of b2.
   !$acc routine seq
   !$omp declare target

   a2  = qa(RUTH_IA_A)**2
   b2  = ruth_mhd_baro_sum3(qa(RUTH_IA_BX)**2, qa(RUTH_IA_BY)**2, qa(RUTH_IA_BZ)**2) / qa(RUTH_IA_R)
   bt2 = max(b2 - qa(RUTH_IA_BX+d-1)**2 / qa(RUTH_IA_R), 0._R_P)
   cf  = sqrt(0.5_R_P * (a2 + b2 + sqrt((a2 - b2)**2 + 4._R_P * a2 * bt2)))
   endfunction ruth_mhd_baro_fast_speed


   pure subroutine ruth_mhd_baro_eigenvalues(d, qa, lambda)
   !< Compute the eigenvalues in direction `d`: `(u_n - c_f, u_n - c_a, u_n - c_s, u_n + c_s, u_n + c_a, u_n + c_f, 0,
   !< 0)`,
   !< the last two of the inert energy slot and of the decoupled `B_n`.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P),    intent(out) :: lambda(RUTH_NV_MHD) !< Eigenvalues.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_wave_eigenvalues(d=d, qa=qa, lambda=lambda)
   lambda(7) = 0._R_P
   lambda(8) = 0._R_P
   endsubroutine ruth_mhd_baro_eigenvalues


   pure subroutine ruth_mhd_baro_eigenvectors(d, qa, el, er)
   !< Compute the left (rows) and right (columns) eigenvectors in direction `d` at state `qa`: the 6x6 core of Kim et
   !< al.
   !< on `(rho, rho u_n, rho u_t1, rho u_t2, B_t1, B_t2)`, the inert energy slot and the decoupled `B_n` (unit rows).
   integer(I4P), intent(in)  :: d                 !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD)    !< Auxiliary variables (e.g. a face average).
   real(R_P),    intent(out) :: el(RUTH_NV_MHD,RUTH_NV_MHD) !< Left eigenvectors, el(k,:) = l_k.
   real(R_P),    intent(out) :: er(RUTH_NV_MHD,RUTH_NV_MHD) !< Right eigenvectors, er(:,k) = r_k.
   real(R_P)                 :: l6(6,6)           !< Core left eigenvectors.
   real(R_P)                 :: r6(6,6)           !< Core right eigenvectors.
   integer(I4P)              :: mp(6)             !< Core variables in the full state.
   integer(I4P)              :: i, k              !< Counters.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_eigenvectors_core(d=d, qa=qa, l6=l6, r6=r6, mp=mp)
   er = 0._R_P
   el = 0._R_P
   do k=1, 6
      do i=1, 6
         er(mp(i),k) = r6(i,k)
         el(k,mp(i)) = l6(k,i)
      enddo
   enddo
   er(RUTH_IQ_RE,7) = 1._R_P
   el(7,RUTH_IQ_RE) = 1._R_P
   er(RUTH_IQ_BX+d-1,8) = 1._R_P
   el(8,RUTH_IQ_BX+d-1) = 1._R_P
   endsubroutine ruth_mhd_baro_eigenvectors


   pure subroutine ruth_mhd_baro_face_average(qaL, qaR, p, a, avg)
   !< Compute the arithmetic average of two states for the face eigenvectors: density, velocity and field averaged, the
   !< pressure and the speed of sound of the averaged density (a physical state, so its eigensystem is exact).
   real(R_P), intent(in)  :: qaL(RUTH_NA_MHD) !< Left state auxiliary variables.
   real(R_P), intent(in)  :: qaR(RUTH_NA_MHD) !< Right state auxiliary variables.
   real(R_P), intent(in)  :: p              !< Pressure P(rho) at the average density.
   real(R_P), intent(in)  :: a              !< Sound speed at the average density.
   real(R_P), intent(out) :: avg(RUTH_NA_MHD) !< Average state auxiliary variables.
   !$acc routine seq
   !$omp declare target

   avg(RUTH_IA_R)  = 0.5_R_P * (qaL(RUTH_IA_R)  + qaR(RUTH_IA_R))
   avg(RUTH_IA_U)  = 0.5_R_P * (qaL(RUTH_IA_U)  + qaR(RUTH_IA_U))
   avg(RUTH_IA_V)  = 0.5_R_P * (qaL(RUTH_IA_V)  + qaR(RUTH_IA_V))
   avg(RUTH_IA_W)  = 0.5_R_P * (qaL(RUTH_IA_W)  + qaR(RUTH_IA_W))
   avg(RUTH_IA_T)  = 0.5_R_P * (qaL(RUTH_IA_T)  + qaR(RUTH_IA_T))
   avg(RUTH_IA_BX) = 0.5_R_P * (qaL(RUTH_IA_BX) + qaR(RUTH_IA_BX))
   avg(RUTH_IA_BY) = 0.5_R_P * (qaL(RUTH_IA_BY) + qaR(RUTH_IA_BY))
   avg(RUTH_IA_BZ) = 0.5_R_P * (qaL(RUTH_IA_BZ) + qaR(RUTH_IA_BZ))
   avg(RUTH_IA_P)  = p
   avg(RUTH_IA_A)  = a
   avg(RUTH_IA_H)  = (avg(RUTH_IA_P) + 0.5_R_P * ruth_mhd_baro_sum3(avg(RUTH_IA_BX)**2, avg(RUTH_IA_BY)**2, &
      avg(RUTH_IA_BZ)**2)) / avg(RUTH_IA_R)
   endsubroutine ruth_mhd_baro_face_average


   pure subroutine ruth_mhd_iso_face_average(c02, qaL, qaR, avg)
   !< Compute the arithmetic average of two states for the face eigenvectors: density, velocity and field averaged, the
   !< pressure and the speed of sound of the averaged density (a physical state, so its eigensystem is exact).
   real(R_P), intent(in)  :: c02            !< Isothermal sound speed squared c0^2.
   real(R_P), intent(in)  :: qaL(RUTH_NA_MHD) !< Left state auxiliary variables.
   real(R_P), intent(in)  :: qaR(RUTH_NA_MHD) !< Right state auxiliary variables.
   real(R_P), intent(out) :: avg(RUTH_NA_MHD) !< Average state auxiliary variables.
   !$acc routine seq
   !$omp declare target

   avg(RUTH_IA_R)  = 0.5_R_P * (qaL(RUTH_IA_R)  + qaR(RUTH_IA_R))
   avg(RUTH_IA_U)  = 0.5_R_P * (qaL(RUTH_IA_U)  + qaR(RUTH_IA_U))
   avg(RUTH_IA_V)  = 0.5_R_P * (qaL(RUTH_IA_V)  + qaR(RUTH_IA_V))
   avg(RUTH_IA_W)  = 0.5_R_P * (qaL(RUTH_IA_W)  + qaR(RUTH_IA_W))
   avg(RUTH_IA_T)  = 0.5_R_P * (qaL(RUTH_IA_T)  + qaR(RUTH_IA_T))
   avg(RUTH_IA_BX) = 0.5_R_P * (qaL(RUTH_IA_BX) + qaR(RUTH_IA_BX))
   avg(RUTH_IA_BY) = 0.5_R_P * (qaL(RUTH_IA_BY) + qaR(RUTH_IA_BY))
   avg(RUTH_IA_BZ) = 0.5_R_P * (qaL(RUTH_IA_BZ) + qaR(RUTH_IA_BZ))
   avg(RUTH_IA_P)  = c02 * avg(RUTH_IA_R)
   avg(RUTH_IA_A)  = sqrt(c02)
   avg(RUTH_IA_H)  = (avg(RUTH_IA_P) + 0.5_R_P * ruth_mhd_baro_sum3(avg(RUTH_IA_BX)**2, avg(RUTH_IA_BY)**2, &
      avg(RUTH_IA_BZ)**2)) / avg(RUTH_IA_R)
   endsubroutine ruth_mhd_iso_face_average


   pure subroutine ruth_mhd_baro_frame_indexes(d, pv)
   !< Return the conservative variables in the frame order of direction `d`, `(rho, rho u_n, rho u_t1, rho u_t2, slot5,
   !< B_n, B_t1, B_t2)`, tangents cyclic (bitwise rotation invariance, issue #41, MV-4).
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(out) :: pv(RUTH_NV_MHD) !< Full-state index of each frame variable.
   integer(I4P)              :: d1, d2     !< Tangential directions.
   !$acc routine seq
   !$omp declare target

   d1 = mod(d, 3) + 1
   d2 = mod(d + 1, 3) + 1
   pv(1) = RUTH_IQ_R
   pv(2) = RUTH_IQ_RU + d  - 1
   pv(3) = RUTH_IQ_RU + d1 - 1
   pv(4) = RUTH_IQ_RU + d2 - 1
   pv(5) = RUTH_IQ_RE
   pv(6) = RUTH_IQ_BX + d  - 1
   pv(7) = RUTH_IQ_BX + d1 - 1
   pv(8) = RUTH_IQ_BX + d2 - 1
   endsubroutine ruth_mhd_baro_frame_indexes


   pure function ruth_mhd_baro_sum3(a, b, c) result(s)
   !< Return `a + b + c` summed as (smallest + largest) + median, as `ruth_mhd_sum3`: rotation-invariant (ADAM issue #41,
   !< MV-4) and odd under negation (ADAM issue #166), bit for bit.
   real(R_P), intent(in) :: a, b, c !< Terms.
   real(R_P)             :: s       !< Sum.
   !$acc routine seq
   !$omp declare target

   s = (min(a, b, c) + max(a, b, c)) + max(min(a, b), min(max(a, b), c))
   endfunction ruth_mhd_baro_sum3


   pure subroutine ruth_mhd_baro_glm_flux(ch, d, q, qa, f)
   !< Compute the physical flux with GLM cleaning in direction `d`: the flux with the `B_n` component `psi` and the
   !< `psi` component `c_h^2 B_n` (mixed GLM).
   real(R_P),    intent(in)  :: ch              !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d               !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: q(RUTH_NV_MHD_GLM)   !< Conservative variables.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD)  !< Auxiliary variables.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)   !< Physical flux.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_flux(d=d, q=q, qa=qa, f=f)
   f(RUTH_IQ_BX+d-1) = q(RUTH_IQ_PSI)
   f(RUTH_IQ_PSI)    = ch * ch * q(RUTH_IQ_BX+d-1)
   endsubroutine ruth_mhd_baro_glm_flux


   pure subroutine ruth_mhd_baro_glm_eigenvalues(ch, d, qa, lambda)
   !< Compute the eigenvalues with GLM cleaning in direction `d`: the six waves, the energy slot (0) and the `(B_n,
   !< psi)`
   !< pair `-c_h, +c_h`.
   real(R_P),    intent(in)  :: ch                 !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d                  !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD)     !< Auxiliary variables.
   real(R_P),    intent(out) :: lambda(RUTH_NV_MHD_GLM) !< Eigenvalues.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_wave_eigenvalues(d=d, qa=qa, lambda=lambda)
   lambda(7) = 0._R_P
   lambda(8) = -ch
   lambda(9) =  ch
   endsubroutine ruth_mhd_baro_glm_eigenvalues


   pure subroutine ruth_mhd_baro_glm_eigenvectors(ch, d, qa, el, er)
   !< Compute the left (rows) and right (columns) eigenvectors with GLM cleaning in direction `d`: block-diagonal, the
   !< core, the energy slot and the `(B_n, psi)` pair of the flux `(psi, c_h^2 B_n)`, `r = (1, -+c_h)`,
   !< `l = (1, -+1/c_h) / 2`.
   real(R_P),    intent(in)  :: ch                        !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d                         !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD)            !< Auxiliary variables (e.g. a face average).
   real(R_P),    intent(out) :: el(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM) !< Left eigenvectors, el(k,:) = l_k.
   real(R_P),    intent(out) :: er(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM) !< Right eigenvectors, er(:,k) = r_k.
   real(R_P)                 :: l6(6,6)                   !< Core left eigenvectors.
   real(R_P)                 :: r6(6,6)                   !< Core right eigenvectors.
   integer(I4P)              :: mp(6)                     !< Core variables in the full state.
   integer(I4P)              :: i, k                      !< Counters.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_eigenvectors_core(d=d, qa=qa, l6=l6, r6=r6, mp=mp)
   er = 0._R_P
   el = 0._R_P
   do k=1, 6
      do i=1, 6
         er(mp(i),k) = r6(i,k)
         el(k,mp(i)) = l6(k,i)
      enddo
   enddo
   er(RUTH_IQ_RE,7)     = 1._R_P
   el(7,RUTH_IQ_RE)     = 1._R_P
   er(RUTH_IQ_BX+d-1,8) = 1._R_P
   er(RUTH_IQ_PSI,8)    = -ch
   er(RUTH_IQ_BX+d-1,9) = 1._R_P
   er(RUTH_IQ_PSI,9)    =  ch
   el(8,RUTH_IQ_BX+d-1) =  0.5_R_P
   el(8,RUTH_IQ_PSI)    = -0.5_R_P / ch
   el(9,RUTH_IQ_BX+d-1) =  0.5_R_P
   el(9,RUTH_IQ_PSI)    =  0.5_R_P / ch
   endsubroutine ruth_mhd_baro_glm_eigenvectors


   pure subroutine ruth_mhd_baro_eigenvectors_core(d, qa, l6, r6, mp)
   !< Compute the 6x6 eigenvectors of Kim et al. (1999) in direction `d` at the physical state `qa` (`a =
   !< qa(RUTH_IA_A)`),
   !< core variables `(rho, rho u_n, rho u_t1, rho u_t2, B_t1, B_t2)` in the full-state indexes `mp`, waves ordered
   !< `(u_n - c_f, u_n - c_a, u_n - c_s, u_n + c_s, u_n + c_a, u_n + c_f)`; `l6(k,:)` the row `l_k`, `r6(:,k)` the
   !< column
   !< `r_k`, `l6 r6 = I`. Kim's `b = B / sqrt(rho)`; `alpha_f = alf c_f / a`, `alpha_s = als` with the cancellation-free
   !< Ryu-Jones pair `(alf, als)` and the degenerate values of the adiabatic core (see the module); Kim's eq. 2-53 flips
   !< the slow pair (`a^2 > c_a^2`) or the fast pair (`a^2 < c_a^2`) with the sign of the transverse field.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P),    intent(out) :: l6(6,6)        !< Left eigenvectors, rows.
   real(R_P),    intent(out) :: r6(6,6)        !< Right eigenvectors, columns.
   integer(I4P), intent(out) :: mp(6)          !< Full-state index of each core variable.
   real(R_P)                 :: rho, sqrtd     !< Density and its square root.
   real(R_P)                 :: v1, v2, v3     !< Velocity: normal, tangential 1 and 2.
   real(R_P)                 :: b1, b2, b3     !< Magnetic field: normal, tangential 1 and 2.
   real(R_P)                 :: bxs            !< Kim's b_x = B_n / sqrt(rho), signed.
   real(R_P)                 :: btsq, bt       !< |B_t|^2, |B_t|.
   real(R_P)                 :: asq, a         !< Squared sound speed and the speed.
   real(R_P)                 :: vaxsq, ca      !< Squared normal Alfven speed and the speed.
   real(R_P)                 :: ct2, tsum      !< Squared transverse Alfven speed, sum of the squared speeds.
   real(R_P)                 :: tdif, cf2_cs2  !< Difference of the squared speeds, c_f^2 - c_s^2.
   real(R_P)                 :: asq_m_cssq     !< a^2 - c_s^2, cancellation-free.
   real(R_P)                 :: cfsq_m_asq     !< c_f^2 - a^2, cancellation-free.
   real(R_P)                 :: cfsq, cf       !< Squared fast speed and the speed.
   real(R_P)                 :: cs             !< Slow speed.
   real(R_P)                 :: bet2, bet3     !< Transverse field direction.
   real(R_P)                 :: alf, als       !< Ryu-Jones normalisation pair.
   real(R_P)                 :: af, as         !< Kim's alpha_f, alpha_s.
   real(R_P)                 :: sbx, sbt       !< sign(B_n) (+1 if zero), Kim's sign(b_T).
   real(R_P)                 :: th1, th2       !< Kim's theta_1, theta_2.
   real(R_P)                 :: vt             !< beta . u_t.
   real(R_P)                 :: sg             !< -1, +1 for the two members of a pair.
   integer(I4P)              :: d1, d2         !< Tangential directions.
   integer(I4P)              :: k, c           !< Pair member and column.
   !$acc routine seq
   !$omp declare target

   d1 = mod(d, 3) + 1
   d2 = mod(d + 1, 3) + 1
   mp(1) = RUTH_IQ_R
   mp(2) = RUTH_IQ_RU + d  - 1
   mp(3) = RUTH_IQ_RU + d1 - 1
   mp(4) = RUTH_IQ_RU + d2 - 1
   mp(5) = RUTH_IQ_BX + d1 - 1
   mp(6) = RUTH_IQ_BX + d2 - 1
   rho   = qa(RUTH_IA_R)
   sqrtd = sqrt(rho)
   v1    = qa(RUTH_IA_U  + d  - 1)
   v2    = qa(RUTH_IA_U  + d1 - 1)
   v3    = qa(RUTH_IA_U  + d2 - 1)
   b1    = qa(RUTH_IA_BX + d  - 1)
   b2    = qa(RUTH_IA_BX + d1 - 1)
   b3    = qa(RUTH_IA_BX + d2 - 1)
   a     = qa(RUTH_IA_A)
   asq   = a * a
   bxs   = b1 / sqrtd
   btsq  = b2 * b2 + b3 * b3
   vaxsq = b1 * b1 / rho
   ca    = sqrt(vaxsq)
   ! fast and slow speeds
   ct2     = btsq / rho
   tsum    = vaxsq + ct2 + asq
   tdif    = vaxsq + ct2 - asq
   cf2_cs2 = sqrt(tdif * tdif + 4._R_P * asq * ct2)
   cfsq    = 0.5_R_P * (tsum + cf2_cs2)
   cf      = sqrt(cfsq)
   cs      = sqrt(asq * vaxsq / cfsq)
   ! transverse field direction
   bt = sqrt(btsq)
   if (bt <= RUTH_MHD_EPS_BT * max(sqrt(b1 * b1 + btsq), sqrtd * a)) then
      bet2 = 1._R_P
      bet3 = 0._R_P
   else
      bet2 = b2 / bt
      bet3 = b3 / bt
   endif
   ! the Ryu-Jones pair without cancellation (as the adiabatic core), then Kim's alpha_f = alf c_f / a
   if (cf2_cs2 <= RUTH_MHD_EPS_FS * cfsq) then
      alf = 1._R_P
      als = 0._R_P
   else
      if (tdif >= 0._R_P) then
         asq_m_cssq = 2._R_P * asq * ct2 / (cf2_cs2 + tdif)
         cfsq_m_asq = cf2_cs2 - asq_m_cssq
      else
         cfsq_m_asq = 2._R_P * asq * ct2 / (cf2_cs2 - tdif)
         asq_m_cssq = cf2_cs2 - cfsq_m_asq
      endif
      alf = min(1._R_P, sqrt(asq_m_cssq / cf2_cs2))
      als = min(1._R_P, sqrt(cfsq_m_asq / cf2_cs2))
   endif
   af  = alf * cf / a
   as  = als
   sbx = 1._R_P ; if (b1 < 0._R_P) sbx = -1._R_P
   ! FLUME's `b2 == 0` written as `b2 <= 0 .and. b2 >= 0`: the same truth for every value (+-0 true, NaN false), no
   ! equality of reals (-Wcompare-reals)
   sbt = 1._R_P ; if (b2 < 0._R_P .or. (b2 <= 0._R_P .and. b2 >= 0._R_P .and. b3 < 0._R_P)) sbt = -1._R_P
   th1 = 2._R_P * (af * af * asq + as * as * cfsq)
   th2 = 2._R_P * (af * af * cf * a + as * as * ca * cs)
   vt  = bet2 * v2 + bet3 * v3
   do k=1, 2
      sg = real(2 * k - 3, R_P)
      ! fast pair, Kim eqs. 2-21 and 2-31..2-36: columns 1 (u - c_f) and 6 (u + c_f)
      c = merge(1_I4P, 6_I4P, k == 1)
      r6(1,c) = af
      r6(2,c) = af * (v1 + sg * cf)
      r6(3,c) = af * v2 - sg * as * bet2 * bxs
      r6(4,c) = af * v3 - sg * as * bet3 * bxs
      r6(5,c) = as * bet2 * cf / sqrtd
      r6(6,c) = as * bet3 * cf / sqrtd
      l6(c,1) = af * asq / th1 + sg * (-af * a * v1 + as * cs * vt * sbx) / th2
      l6(c,2) = sg * af * a / th2
      l6(c,3) = -sg * as * bet2 * cs * sbx / th2
      l6(c,4) = -sg * as * bet3 * cs * sbx / th2
      l6(c,5) = as * bet2 * cf * sqrtd / th1
      l6(c,6) = as * bet3 * cf * sqrtd / th1
      ! Alfven pair, eqs. 2-22 and 2-38..2-43: columns 2 (u - c_a) and 5 (u + c_a)
      c = merge(2_I4P, 5_I4P, k == 1)
      r6(1,c) = 0._R_P
      r6(2,c) = 0._R_P
      r6(3,c) = -sg * bet3 * sbx
      r6(4,c) =  sg * bet2 * sbx
      r6(5,c) =  bet3 / sqrtd
      r6(6,c) = -bet2 / sqrtd
      l6(c,1) = sg * 0.5_R_P * (bet3 * v2 - bet2 * v3) * sbx
      l6(c,2) = 0._R_P
      l6(c,3) = -sg * 0.5_R_P * bet3 * sbx
      l6(c,4) =  sg * 0.5_R_P * bet2 * sbx
      l6(c,5) =  0.5_R_P * bet3 * sqrtd
      l6(c,6) = -0.5_R_P * bet2 * sqrtd
      ! slow pair, eqs. 2-23 and 2-45..2-50: columns 3 (u - c_s) and 4 (u + c_s)
      c = merge(3_I4P, 4_I4P, k == 1)
      r6(1,c) = as
      r6(2,c) = as * (v1 + sg * cs)
      r6(3,c) = as * v2 + sg * af * bet2 * a * sbx
      r6(4,c) = as * v3 + sg * af * bet3 * a * sbx
      r6(5,c) = -af * bet2 * asq / (cf * sqrtd)
      r6(6,c) = -af * bet3 * asq / (cf * sqrtd)
      l6(c,1) = as * cfsq / th1 - sg * (as * ca * v1 + af * cf * vt * sbx) / th2
      l6(c,2) = sg * as * ca / th2
      l6(c,3) = sg * af * bet2 * cf * sbx / th2
      l6(c,4) = sg * af * bet3 * cf * sbx / th2
      l6(c,5) = -af * bet2 * cf * sqrtd / th1
      l6(c,6) = -af * bet3 * cf * sqrtd / th1
   enddo
   ! Kim eq. 2-53: continuity across a sign change of the transverse field
   if (asq > vaxsq) then
      r6(:,3:4) = sbt * r6(:,3:4)
      l6(3:4,:) = sbt * l6(3:4,:)
   elseif (asq < vaxsq) then
      r6(:,1) = sbt * r6(:,1)
      r6(:,6) = sbt * r6(:,6)
      l6(1,:) = sbt * l6(1,:)
      l6(6,:) = sbt * l6(6,:)
   endif
   endsubroutine ruth_mhd_baro_eigenvectors_core


   pure subroutine ruth_mhd_baro_wave_eigenvalues(d, qa, lambda)
   !< Compute the six wave speeds in direction `d`, `(u_n - c_f, u_n - c_a, u_n - c_s, u_n + c_s, u_n + c_a, u_n +
   !< c_f)`.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P),    intent(out) :: lambda(6)      !< Wave speeds.
   real(R_P)                 :: un             !< Normal velocity.
   real(R_P)                 :: cf, ca, cs     !< Fast, Alfven and slow speeds.
   !$acc routine seq
   !$omp declare target

   un = qa(RUTH_IA_U+d-1)
   cf = ruth_mhd_baro_fast_speed(d=d, qa=qa)
   ca = abs(qa(RUTH_IA_BX+d-1)) / sqrt(qa(RUTH_IA_R))
   cs = sqrt(qa(RUTH_IA_A)**2 * ca**2 / max(cf**2, tiny(1._R_P)))
   lambda(1) = un - cf
   lambda(2) = un - ca
   lambda(3) = un - cs
   lambda(4) = un + cs
   lambda(5) = un + ca
   lambda(6) = un + cf
   endsubroutine ruth_mhd_baro_wave_eigenvalues


   pure subroutine ruth_mhd_baro_llf(d, qL, qR, pL, pR, aL, aR, f)
   !< Compute the LLF flux of two states in direction `d` (no divergence control, each state's own `B_n`).
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD) !< Right state.
   real(R_P),    intent(in)  :: pL, pR         !< Pressures P(rho).
   real(R_P),    intent(in)  :: aL, aR         !< Sound speeds sqrt(dP/drho).
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)  !< Flux.
   real(R_P)                 :: wL(NW) !< Left frame primitive variables.
   real(R_P)                 :: wR(NW) !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD) !< Frame flux.
   integer(I4P)              :: pv(RUTH_NV_MHD) !< State in the frame order of direction `d`.
   integer(I4P)              :: k          !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   call frame_state(p=pL, a=aL, pv=pv, q=qL, bn=qL(pv(6)), w=wL, u=uL)
   call frame_state(p=pR, a=aR, pv=pv, q=qR, bn=qR(pv(6)), w=wR, u=uR)
   call frame_llf(wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   do k=1, RUTH_NV_MHD
      f(pv(k)) = fr(k)
   enddo
   endsubroutine ruth_mhd_baro_llf


   pure subroutine ruth_mhd_iso_llf(c02, d, qL, qR, f)
   !< Compute the LLF flux of two states in direction `d` (no divergence control, each state's own `B_n`).
   real(R_P),    intent(in)  :: c02            !< Isothermal sound speed squared c0^2.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)  !< Flux.
   real(R_P)                 :: wL(NW) !< Left frame primitive variables.
   real(R_P)                 :: wR(NW) !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD) !< Frame flux.
   integer(I4P)              :: pv(RUTH_NV_MHD) !< State in the frame order of direction `d`.
   integer(I4P)              :: k          !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   call frame_state(p=c02 * qL(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qL, bn=qL(pv(6)), w=wL, u=uL)
   call frame_state(p=c02 * qR(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qR, bn=qR(pv(6)), w=wR, u=uR)
   call frame_llf(wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   do k=1, RUTH_NV_MHD
      f(pv(k)) = fr(k)
   enddo
   endsubroutine ruth_mhd_iso_llf


   pure subroutine ruth_mhd_baro_hll(d, qL, qR, pL, pR, aL, aR, f)
   !< Compute the HLL flux of two states in direction `d` (no divergence control, each state's own `B_n`).
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD) !< Right state.
   real(R_P),    intent(in)  :: pL, pR         !< Pressures P(rho).
   real(R_P),    intent(in)  :: aL, aR         !< Sound speeds sqrt(dP/drho).
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)  !< Flux.
   real(R_P)                 :: wL(NW) !< Left frame primitive variables.
   real(R_P)                 :: wR(NW) !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD) !< Frame flux.
   integer(I4P)              :: pv(RUTH_NV_MHD) !< State in the frame order of direction `d`.
   integer(I4P)              :: k          !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   call frame_state(p=pL, a=aL, pv=pv, q=qL, bn=qL(pv(6)), w=wL, u=uL)
   call frame_state(p=pR, a=aR, pv=pv, q=qR, bn=qR(pv(6)), w=wR, u=uR)
   call frame_hll(wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   do k=1, RUTH_NV_MHD
      f(pv(k)) = fr(k)
   enddo
   endsubroutine ruth_mhd_baro_hll


   pure subroutine ruth_mhd_iso_hll(c02, d, qL, qR, f)
   !< Compute the HLL flux of two states in direction `d` (no divergence control, each state's own `B_n`).
   real(R_P),    intent(in)  :: c02            !< Isothermal sound speed squared c0^2.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)  !< Flux.
   real(R_P)                 :: wL(NW) !< Left frame primitive variables.
   real(R_P)                 :: wR(NW) !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD) !< Frame flux.
   integer(I4P)              :: pv(RUTH_NV_MHD) !< State in the frame order of direction `d`.
   integer(I4P)              :: k          !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   call frame_state(p=c02 * qL(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qL, bn=qL(pv(6)), w=wL, u=uL)
   call frame_state(p=c02 * qR(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qR, bn=qR(pv(6)), w=wR, u=uR)
   call frame_hll(wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   do k=1, RUTH_NV_MHD
      f(pv(k)) = fr(k)
   enddo
   endsubroutine ruth_mhd_iso_hll


   pure subroutine ruth_mhd_baro_hlld(d, qL, qR, pL, pR, aL, aR, f, fallback)
   !< Compute the HLLD flux of two states in direction `d` (no divergence control, `B_n` the average of the two states,
   !< its flux zero); `fallback` is set when HLL replaced HLLD.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD) !< Right state.
   real(R_P),    intent(in)  :: pL, pR         !< Pressures P(rho).
   real(R_P),    intent(in)  :: aL, aR         !< Sound speeds sqrt(dP/drho).
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)  !< Flux.
   logical,      intent(out) :: fallback   !< HLL used instead of HLLD.
   real(R_P)                 :: wL(NW) !< Left frame primitive variables.
   real(R_P)                 :: wR(NW) !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD) !< Frame flux.
   real(R_P)                 :: bn         !< Face normal field.
   integer(I4P)              :: pv(RUTH_NV_MHD) !< State in the frame order of direction `d`.
   integer(I4P)              :: k          !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   bn = 0.5_R_P * (qL(pv(6)) + qR(pv(6)))
   call frame_state(p=pL, a=aL, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(p=pR, a=aR, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_hlld(wL=wL, uL=uL, wR=wR, uR=uR, f=fr, fallback=fallback)
   do k=1, RUTH_NV_MHD
      f(pv(k)) = fr(k)
   enddo
   endsubroutine ruth_mhd_baro_hlld


   pure subroutine ruth_mhd_iso_hlld(c02, d, qL, qR, f, fallback)
   !< Compute the HLLD flux of two states in direction `d` (no divergence control, `B_n` the average of the two states,
   !< its flux zero); `fallback` is set when HLL replaced HLLD.
   real(R_P),    intent(in)  :: c02            !< Isothermal sound speed squared c0^2.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)  !< Flux.
   logical,      intent(out) :: fallback   !< HLL used instead of HLLD.
   real(R_P)                 :: wL(NW) !< Left frame primitive variables.
   real(R_P)                 :: wR(NW) !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD) !< Frame flux.
   real(R_P)                 :: bn         !< Face normal field.
   integer(I4P)              :: pv(RUTH_NV_MHD) !< State in the frame order of direction `d`.
   integer(I4P)              :: k          !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   bn = 0.5_R_P * (qL(pv(6)) + qR(pv(6)))
   call frame_state(p=c02 * qL(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(p=c02 * qR(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_hlld(wL=wL, uL=uL, wR=wR, uR=uR, f=fr, fallback=fallback)
   do k=1, RUTH_NV_MHD
      f(pv(k)) = fr(k)
   enddo
   endsubroutine ruth_mhd_iso_hlld


   pure subroutine ruth_mhd_baro_glm_llf(ch, d, qL, qR, pL, pR, aL, aR, f)
   !< Compute the LLF flux of two states in direction `d` (GLM, the `(B_n, psi)` subsystem solved exactly).
   real(R_P),    intent(in)  :: ch             !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R_P),    intent(in)  :: pL, pR         !< Pressures P(rho).
   real(R_P),    intent(in)  :: aL, aR         !< Sound speeds sqrt(dP/drho).
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)  !< Flux.
   real(R_P)                 :: wL(NW)     !< Left frame primitive variables.
   real(R_P)                 :: wR(NW)     !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)     !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)     !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)     !< Frame flux.
   real(R_P)                 :: bn, psi        !< Face normal field and GLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)     !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   call glm_face_subsystem(ch=ch, bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, &
      psi=psi)
   call frame_state(p=pL, a=aL, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(p=pR, a=aR, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_llf(wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   call scatter_glm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, f=f)
   endsubroutine ruth_mhd_baro_glm_llf


   pure subroutine ruth_mhd_iso_glm_llf(ch, c02, d, qL, qR, f)
   !< Compute the LLF flux of two states in direction `d` (GLM, the `(B_n, psi)` subsystem solved exactly).
   real(R_P),    intent(in)  :: ch             !< GLM cleaning speed.
   real(R_P),    intent(in)  :: c02            !< Isothermal sound speed squared c0^2.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)  !< Flux.
   real(R_P)                 :: wL(NW)     !< Left frame primitive variables.
   real(R_P)                 :: wR(NW)     !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)     !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)     !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)     !< Frame flux.
   real(R_P)                 :: bn, psi        !< Face normal field and GLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)     !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   call glm_face_subsystem(ch=ch, bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, &
      psi=psi)
   call frame_state(p=c02 * qL(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(p=c02 * qR(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_llf(wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   call scatter_glm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, f=f)
   endsubroutine ruth_mhd_iso_glm_llf


   pure subroutine ruth_mhd_baro_glm_hll(ch, d, qL, qR, pL, pR, aL, aR, f)
   !< Compute the HLL flux of two states in direction `d` (GLM, the `(B_n, psi)` subsystem solved exactly).
   real(R_P),    intent(in)  :: ch             !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R_P),    intent(in)  :: pL, pR         !< Pressures P(rho).
   real(R_P),    intent(in)  :: aL, aR         !< Sound speeds sqrt(dP/drho).
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)  !< Flux.
   real(R_P)                 :: wL(NW)     !< Left frame primitive variables.
   real(R_P)                 :: wR(NW)     !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)     !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)     !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)     !< Frame flux.
   real(R_P)                 :: bn, psi        !< Face normal field and GLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)     !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   call glm_face_subsystem(ch=ch, bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, &
      psi=psi)
   call frame_state(p=pL, a=aL, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(p=pR, a=aR, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_hll(wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   call scatter_glm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, f=f)
   endsubroutine ruth_mhd_baro_glm_hll


   pure subroutine ruth_mhd_iso_glm_hll(ch, c02, d, qL, qR, f)
   !< Compute the HLL flux of two states in direction `d` (GLM, the `(B_n, psi)` subsystem solved exactly).
   real(R_P),    intent(in)  :: ch             !< GLM cleaning speed.
   real(R_P),    intent(in)  :: c02            !< Isothermal sound speed squared c0^2.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)  !< Flux.
   real(R_P)                 :: wL(NW)     !< Left frame primitive variables.
   real(R_P)                 :: wR(NW)     !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)     !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)     !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)     !< Frame flux.
   real(R_P)                 :: bn, psi        !< Face normal field and GLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)     !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   call glm_face_subsystem(ch=ch, bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, &
      psi=psi)
   call frame_state(p=c02 * qL(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(p=c02 * qR(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_hll(wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   call scatter_glm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, f=f)
   endsubroutine ruth_mhd_iso_glm_hll


   pure subroutine ruth_mhd_baro_glm_hlld(ch, d, qL, qR, pL, pR, aL, aR, f, fallback)
   !< Compute the HLLD flux of two states in direction `d` (GLM, the `(B_n, psi)` subsystem solved exactly); `fallback`
   !< is set when HLL replaced HLLD.
   real(R_P),    intent(in)  :: ch             !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R_P),    intent(in)  :: pL, pR         !< Pressures P(rho).
   real(R_P),    intent(in)  :: aL, aR         !< Sound speeds sqrt(dP/drho).
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)  !< Flux.
   logical,      intent(out) :: fallback       !< HLL used instead of HLLD.
   real(R_P)                 :: wL(NW)     !< Left frame primitive variables.
   real(R_P)                 :: wR(NW)     !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)     !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)     !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)     !< Frame flux.
   real(R_P)                 :: bn, psi        !< Face normal field and GLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)     !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   call glm_face_subsystem(ch=ch, bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, &
      psi=psi)
   call frame_state(p=pL, a=aL, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(p=pR, a=aR, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_hlld(wL=wL, uL=uL, wR=wR, uR=uR, f=fr, fallback=fallback)
   call scatter_glm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, f=f)
   endsubroutine ruth_mhd_baro_glm_hlld


   pure subroutine ruth_mhd_iso_glm_hlld(ch, c02, d, qL, qR, f, fallback)
   !< Compute the HLLD flux of two states in direction `d` (GLM, the `(B_n, psi)` subsystem solved exactly); `fallback`
   !< is set when HLL replaced HLLD.
   real(R_P),    intent(in)  :: ch             !< GLM cleaning speed.
   real(R_P),    intent(in)  :: c02            !< Isothermal sound speed squared c0^2.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)  !< Flux.
   logical,      intent(out) :: fallback       !< HLL used instead of HLLD.
   real(R_P)                 :: wL(NW)     !< Left frame primitive variables.
   real(R_P)                 :: wR(NW)     !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)     !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)     !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)     !< Frame flux.
   real(R_P)                 :: bn, psi        !< Face normal field and GLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)     !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_frame_indexes(d=d, pv=pv)
   call glm_face_subsystem(ch=ch, bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, &
      psi=psi)
   call frame_state(p=c02 * qL(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(p=c02 * qR(RUTH_IQ_R), a=sqrt(c02), pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_hlld(wL=wL, uL=uL, wR=wR, uR=uR, f=fr, fallback=fallback)
   call scatter_glm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, f=f)
   endsubroutine ruth_mhd_iso_glm_hlld


   pure subroutine ruth_mhd_baro_backbone_flux(d, qL, qR, pL, pR, aL, aR, f)
   !< Compute the positivity backbone flux of two states in direction `d` (no divergence control): the Lax-Friedrichs
   !< flux with the Wu speed, as the adiabatic library.
   integer(I4P), intent(in)  :: d               !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD)      !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD)      !< Right state.
   real(R_P),    intent(in)  :: pL, pR         !< Pressures P(rho).
   real(R_P),    intent(in)  :: aL, aR         !< Sound speeds sqrt(dP/drho).
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)       !< Flux.
   real(R_P)                 :: qaL(RUTH_NA_MHD) !< Left auxiliary variables.
   real(R_P)                 :: qaR(RUTH_NA_MHD) !< Right auxiliary variables.
   real(R_P)                 :: fL(RUTH_NV_MHD)      !< Left physical flux.
   real(R_P)                 :: fR(RUTH_NV_MHD)      !< Right physical flux.
   real(R_P)                 :: sigma           !< Lax-Friedrichs speed.
   integer(I4P)              :: v               !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_baro_conservative_to_auxiliary(q=qL, p=pL, t=0._R_P, a=aL, qa=qaL)
   call ruth_mhd_baro_conservative_to_auxiliary(q=qR, p=pR, t=0._R_P, a=aR, qa=qaR)
   call ruth_mhd_baro_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_mhd_baro_flux(d=d, q=qR, qa=qaR, f=fR)
   sigma = wu_speed(d=d, qaL=qaL, qaR=qaR)
   do v=1, RUTH_NV_MHD
      f(v) = 0.5_R_P * (fL(v) + fR(v)) - 0.5_R_P * sigma * (qR(v) - qL(v))
   enddo
   endsubroutine ruth_mhd_baro_backbone_flux


   pure subroutine ruth_mhd_iso_backbone_flux(c02, d, qL, qR, f)
   !< Compute the positivity backbone flux of two states in direction `d` (no divergence control): the Lax-Friedrichs
   !< flux with the Wu speed, as the adiabatic library.
   real(R_P),    intent(in)  :: c02            !< Isothermal sound speed squared c0^2.
   integer(I4P), intent(in)  :: d               !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD)      !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD)      !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)       !< Flux.
   real(R_P)                 :: qaL(RUTH_NA_MHD) !< Left auxiliary variables.
   real(R_P)                 :: qaR(RUTH_NA_MHD) !< Right auxiliary variables.
   real(R_P)                 :: fL(RUTH_NV_MHD)      !< Left physical flux.
   real(R_P)                 :: fR(RUTH_NV_MHD)      !< Right physical flux.
   real(R_P)                 :: sigma           !< Lax-Friedrichs speed.
   integer(I4P)              :: v               !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_iso_conservative_to_auxiliary(c02=c02, R=1._R_P, q=qL, qa=qaL)
   call ruth_mhd_iso_conservative_to_auxiliary(c02=c02, R=1._R_P, q=qR, qa=qaR)
   call ruth_mhd_baro_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_mhd_baro_flux(d=d, q=qR, qa=qaR, f=fR)
   sigma = wu_speed(d=d, qaL=qaL, qaR=qaR)
   do v=1, RUTH_NV_MHD
      f(v) = 0.5_R_P * (fL(v) + fR(v)) - 0.5_R_P * sigma * (qR(v) - qL(v))
   enddo
   endsubroutine ruth_mhd_iso_backbone_flux


   pure function frame_fast_speed(w) result(cf)
   !< Return the fast magnetosonic speed along the frame normal, `a^2 = dP/drho` of the state.
   real(R_P), intent(in) :: w(NW) !< Frame primitive variables.
   real(R_P)             :: cf        !< Fast magnetosonic speed.
   real(R_P)             :: a2        !< Squared sound speed.
   real(R_P)             :: b2        !< Squared Alfven speed, |B|^2 / rho.
   real(R_P)             :: bt2       !< Transverse part of b2.
   !$acc routine seq
   !$omp declare target

   a2  = w(9)**2
   b2  = ruth_mhd_baro_sum3(w(6)**2, w(7)**2, w(8)**2) / w(1)
   bt2 = max(b2 - w(6)**2 / w(1), 0._R_P)
   cf  = sqrt(0.5_R_P * (a2 + b2 + sqrt((a2 - b2)**2 + 4._R_P * a2 * bt2)))
   endfunction frame_fast_speed


   pure subroutine frame_flux(w, u, f)
   !< Compute the physical flux along the frame normal, the energy slot and the `B_n` component zero.
   real(R_P), intent(in)  :: w(NW) !< Frame primitive variables (`w(5) = P(rho)`).
   real(R_P), intent(in)  :: u(RUTH_NV_MHD) !< Frame conservative variables.
   real(R_P), intent(out) :: f(RUTH_NV_MHD) !< Frame flux.
   real(R_P)              :: pt        !< Total pressure.
   !$acc routine seq
   !$omp declare target

   pt = w(5) + 0.5_R_P * ruth_mhd_baro_sum3(w(6)**2, w(7)**2, w(8)**2)
   f(1) = u(1) * w(2)
   f(2) = u(2) * w(2) - w(6) * w(6) + pt
   f(3) = u(3) * w(2) - w(6) * w(7)
   f(4) = u(4) * w(2) - w(6) * w(8)
   f(5) = 0._R_P
   f(6) = 0._R_P
   f(7) = w(7) * w(2) - w(3) * w(6)
   f(8) = w(8) * w(2) - w(4) * w(6)
   endsubroutine frame_flux


   pure subroutine frame_hll(wL, uL, wR, uR, f)
   !< Compute the HLL flux in the frame.
   real(R_P), intent(in)  :: wL(NW) !< Left frame primitive variables.
   real(R_P), intent(in)  :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P), intent(in)  :: wR(NW) !< Right frame primitive variables.
   real(R_P), intent(in)  :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P), intent(out) :: f(RUTH_NV_MHD)  !< Frame flux.
   real(R_P)              :: fL(RUTH_NV_MHD) !< Left physical flux.
   real(R_P)              :: fR(RUTH_NV_MHD) !< Right physical flux.
   real(R_P)              :: sL, sR     !< Outer wave speeds.
   !$acc routine seq
   !$omp declare target

   call frame_flux(w=wL, u=uL, f=fL)
   call frame_flux(w=wR, u=uR, f=fR)
   call frame_speeds(wL=wL, wR=wR, sL=sL, sR=sR)
   call hll_select(sL=sL, sR=sR, uL=uL, uR=uR, fL=fL, fR=fR, f=f)
   endsubroutine frame_hll


   pure subroutine frame_hlld(wL, uL, wR, uR, f, fallback)
   !< Compute the isothermal HLLD flux in the frame (Mignone 2007, section 3), `B_n = wL(6) = wR(6)`: the HLL averages,
   !< the advective velocity `u* = F_rho^hll / rho^hll`, the rotational speeds `u* -+ |B_n| / sqrt(rho*)`, the outer
   !< star states (eqs. 30-33) and the centre state (eqs. 34-37), sampled by eq. 38.
   real(R_P), intent(in)  :: wL(NW)     !< Left frame primitive variables.
   real(R_P), intent(in)  :: uL(RUTH_NV_MHD)     !< Left frame conservative variables.
   real(R_P), intent(in)  :: wR(NW)     !< Right frame primitive variables.
   real(R_P), intent(in)  :: uR(RUTH_NV_MHD)     !< Right frame conservative variables.
   real(R_P), intent(out) :: f(RUTH_NV_MHD)      !< Frame flux.
   logical,   intent(out) :: fallback       !< HLL used instead of HLLD.
   real(R_P)              :: fL(RUTH_NV_MHD)     !< Left physical flux.
   real(R_P)              :: fR(RUTH_NV_MHD)     !< Right physical flux.
   real(R_P)              :: usL(RUTH_NV_MHD)    !< Left star state.
   real(R_P)              :: usR(RUTH_NV_MHD)    !< Right star state.
   real(R_P)              :: sL, sR         !< Outer wave speeds.
   real(R_P)              :: ssL, ssR       !< Rotational wave speeds.
   real(R_P)              :: rs, ms         !< HLL density and normal momentum.
   real(R_P)              :: frs, fms       !< HLL mass and normal-momentum fluxes.
   real(R_P)              :: us             !< Advective velocity, F_rho^hll / rho^hll.
   real(R_P)              :: sq, x          !< sqrt(rho*), sqrt(rho*) sign(B_n).
   real(R_P)              :: ct(2), cb(2)   !< Centre transverse momentum and field.
   integer(I4P)           :: k              !< Counter.
   !$acc routine seq
   !$omp declare target

   call frame_flux(w=wL, u=uL, f=fL)
   call frame_flux(w=wR, u=uR, f=fR)
   call frame_speeds(wL=wL, wR=wR, sL=sL, sR=sR)
   fallback = .false.
   if (sL >= 0._R_P) then
      f = fL
      return
   elseif (sR <= 0._R_P) then
      f = fR
      return
   endif
   ! the flux jump grouped as one difference, so that a face and its mirror image (L <-> R, normal components negated)
   ! round alike (ADAM issue #138)
   rs  = (sR * uR(1) - sL * uL(1) + (fL(1) - fR(1))) / (sR - sL)
   ms  = (sR * uR(2) - sL * uL(2) + (fL(2) - fR(2))) / (sR - sL)
   frs = (sR * fL(1) - sL * fR(1) + sL * sR * (uR(1) - uL(1))) / (sR - sL)
   fms = (sR * fL(2) - sL * fR(2) + sL * sR * (uR(2) - uL(2))) / (sR - sL)
   if (.not.(rs > 0._R_P)) then
      fallback = .true.
      call hll_select(sL=sL, sR=sR, uL=uL, uR=uR, fL=fL, fR=fR, f=f)
      return
   endif
   us  = frs / rs
   sq  = sqrt(rs)
   ssL = us - abs(wL(6)) / sq
   ssR = us + abs(wL(6)) / sq
   if (.not.(sL < ssL .and. ssR < sR)) then
      fallback = .true.
      call hll_select(sL=sL, sR=sR, uL=uL, uR=uR, fL=fL, fR=fR, f=f)
      return
   endif
   call hlld_star(s=sL, ssL=ssL, ssR=ssR, rs=rs, ms=ms, us=us, w=wL, ust=usL)
   call hlld_star(s=sR, ssL=ssL, ssR=ssR, rs=rs, ms=ms, us=us, w=wR, ust=usR)
   ! a tie at zero (ssL = ssR = 0: B_n = 0 and u* = 0) takes the mean of the two star fluxes, equal in exact arithmetic:
   ! a face and its mirror image then round alike (-0 >= 0 would send the image to the same side; ADAM issue #138).
   ! FLUME's `x == 0` is written `x <= 0 .and. x >= 0`: the same truth for every value (+-0 true, NaN false), no equality
   ! of reals (-Wcompare-reals)
   if ((ssL <= 0._R_P .and. ssL >= 0._R_P) .and. (ssR <= 0._R_P .and. ssR >= 0._R_P)) then
      do k=1, RUTH_NV_MHD
         f(k) = 0.5_R_P * ((fL(k) + sL * (usL(k) - uL(k))) + (fR(k) + sR * (usR(k) - uR(k))))
      enddo
   elseif (ssL >= 0._R_P) then
      do k=1, RUTH_NV_MHD
         f(k) = fL(k) + sL * (usL(k) - uL(k))
      enddo
   elseif (ssR <= 0._R_P) then
      do k=1, RUTH_NV_MHD
         f(k) = fR(k) + sR * (usR(k) - uR(k))
      enddo
   else
      ! the centre state (reached only with B_n /= 0: B_n = 0 gives ssL = ssR = u*)
      x = sq * sign(1._R_P, wL(6))
      do k=1, 2
         ct(k) = 0.5_R_P * (usL(2+k) + usR(2+k)) + 0.5_R_P * x * (usR(6+k) - usL(6+k))
         cb(k) = 0.5_R_P * (usL(6+k) + usR(6+k)) + 0.5_R_P * (usR(2+k) - usL(2+k)) / x
      enddo
      f(1) = frs
      f(2) = fms
      f(3) = ct(1) * us - wL(6) * cb(1)
      f(4) = ct(2) * us - wL(6) * cb(2)
      f(5) = 0._R_P
      f(6) = 0._R_P
      f(7) = cb(1) * us - wL(6) * ct(1) / rs
      f(8) = cb(2) * us - wL(6) * ct(2) / rs
   endif
   endsubroutine frame_hlld


   pure subroutine frame_llf(wL, uL, wR, uR, f)
   !< Compute the LLF (Rusanov) flux in the frame, speed `max(|u_n| + c_f)` of the two states.
   real(R_P), intent(in)  :: wL(NW) !< Left frame primitive variables.
   real(R_P), intent(in)  :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P), intent(in)  :: wR(NW) !< Right frame primitive variables.
   real(R_P), intent(in)  :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P), intent(out) :: f(RUTH_NV_MHD)  !< Frame flux.
   real(R_P)              :: fL(RUTH_NV_MHD) !< Left physical flux.
   real(R_P)              :: fR(RUTH_NV_MHD) !< Right physical flux.
   real(R_P)              :: alpha      !< Lax-Friedrichs speed.
   integer(I4P)           :: k          !< Counter.
   !$acc routine seq
   !$omp declare target

   call frame_flux(w=wL, u=uL, f=fL)
   call frame_flux(w=wR, u=uR, f=fR)
   alpha = max(abs(wL(2)) + frame_fast_speed(w=wL), abs(wR(2)) + frame_fast_speed(w=wR))
   do k=1, RUTH_NV_MHD
      f(k) = 0.5_R_P * (fL(k) + fR(k)) - 0.5_R_P * alpha * (uR(k) - uL(k))
   enddo
   endsubroutine frame_llf


   pure subroutine frame_speeds(wL, wR, sL, sR)
   !< Compute the outer wave speeds `S_L = min(u_nL, u_nR) - max(c_fL, c_fR)`, `S_R = max(u_nL, u_nR) + max(c_fL,
   !< c_fR)`.
   real(R_P), intent(in)  :: wL(NW) !< Left frame primitive variables.
   real(R_P), intent(in)  :: wR(NW) !< Right frame primitive variables.
   real(R_P), intent(out) :: sL, sR     !< Outer wave speeds.
   real(R_P)              :: cf         !< Largest fast speed.
   !$acc routine seq
   !$omp declare target

   cf = max(frame_fast_speed(w=wL), frame_fast_speed(w=wR))
   sL = min(wL(2), wR(2)) - cf
   sR = max(wL(2), wR(2)) + cf
   endsubroutine frame_speeds


   pure subroutine frame_state(p, a, pv, q, bn, w, u)
   !< Compute the frame primitive and conservative variables of a state whose normal field is set to `bn`: `w(5) =
   !< P(rho)`,
   !< the energy slot of `u` zero (`q` may be longer than `RUTH_NV_MHD`: its leading entries).
   real(R_P),    intent(in)  :: p              !< Pressure P(rho) of the state.
   real(R_P),    intent(in)  :: a              !< Sound speed sqrt(dP/drho) of the state.
   integer(I4P), intent(in)  :: pv(RUTH_NV_MHD) !< State in the frame order.
   real(R_P),    intent(in)  :: q(RUTH_NV_MHD)  !< Conservative variables.
   real(R_P),    intent(in)  :: bn         !< Normal field of the frame state.
   real(R_P),    intent(out) :: w(NW)  !< Frame primitive variables.
   real(R_P),    intent(out) :: u(RUTH_NV_MHD)  !< Frame conservative variables.
   !$acc routine seq
   !$omp declare target

   w(1) = q(RUTH_IQ_R)
   w(2) = q(pv(2)) / q(RUTH_IQ_R)
   w(3) = q(pv(3)) / q(RUTH_IQ_R)
   w(4) = q(pv(4)) / q(RUTH_IQ_R)
   w(5) = p
   w(6) = bn
   w(7) = q(pv(7))
   w(8) = q(pv(8))
   w(9) = a
   u(1) = q(RUTH_IQ_R)
   u(2) = q(pv(2))
   u(3) = q(pv(3))
   u(4) = q(pv(4))
   u(5) = 0._R_P
   u(6) = bn
   u(7) = w(7)
   u(8) = w(8)
   endsubroutine frame_state


   pure subroutine glm_face_subsystem(ch, bnL, bnR, psiL, psiR, bn, psi)
   !< Solve the linear `(B_n, psi)` subsystem of the mixed GLM exactly at the face (Dedner et al. 2002, eq. 42).
   real(R_P), intent(in)  :: ch         !< GLM cleaning speed.
   real(R_P), intent(in)  :: bnL, bnR   !< Normal fields of the two states.
   real(R_P), intent(in)  :: psiL, psiR !< GLM scalars of the two states.
   real(R_P), intent(out) :: bn, psi    !< Face normal field and GLM scalar.
   !$acc routine seq
   !$omp declare target

   bn  = 0.5_R_P * (bnL + bnR) - 0.5_R_P * (psiR - psiL) / ch
   psi = 0.5_R_P * (psiL + psiR) - 0.5_R_P * ch * (bnR - bnL)
   endsubroutine glm_face_subsystem


   pure subroutine hll_select(sL, sR, uL, uR, fL, fR, f)
   !< Return the HLL flux of two frame states from their outer speeds and physical fluxes.
   real(R_P), intent(in)  :: sL, sR     !< Outer wave speeds.
   real(R_P), intent(in)  :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P), intent(in)  :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P), intent(in)  :: fL(RUTH_NV_MHD) !< Left physical flux.
   real(R_P), intent(in)  :: fR(RUTH_NV_MHD) !< Right physical flux.
   real(R_P), intent(out) :: f(RUTH_NV_MHD)  !< Flux.
   integer(I4P)           :: k          !< Counter.
   !$acc routine seq
   !$omp declare target

   if (sL >= 0._R_P) then
      f = fL
   elseif (sR <= 0._R_P) then
      f = fR
   else
      do k=1, RUTH_NV_MHD
         f(k) = (sR * fL(k) - sL * fR(k) + sL * sR * (uR(k) - uL(k))) / (sR - sL)
      enddo
   endif
   endsubroutine hll_select


   pure subroutine hlld_star(s, ssL, ssR, rs, ms, us, w, ust)
   !< Build the outer star state of a side (Mignone 2007, eqs. 20-21 and 30-33): the HLL density and normal momentum,
   !< the transverse momentum and field from the jump across the outer wave. Near the degeneracy `(s - S*_L)(s - S*_R)
   !< -> 0` (no transverse field, `B_n^2 > a^2 rho`) the outer transverse state is kept.
   real(R_P), intent(in)  :: s           !< Outer wave speed of the side.
   real(R_P), intent(in)  :: ssL, ssR    !< Rotational wave speeds.
   real(R_P), intent(in)  :: rs, ms      !< HLL density and normal momentum.
   real(R_P), intent(in)  :: us          !< Advective velocity.
   real(R_P), intent(in)  :: w(NW)   !< Frame primitive variables of the side.
   real(R_P), intent(out) :: ust(RUTH_NV_MHD) !< Star state.
   real(R_P)              :: den         !< (s - S*_L)(s - S*_R).
   real(R_P)              :: rdd         !< rho (s - u_n)^2.
   integer(I4P)           :: k           !< Counter.
   !$acc routine seq
   !$omp declare target

   den = (s - ssL) * (s - ssR)
   rdd = w(1) * (s - w(2))**2
   ust(1) = rs
   ust(2) = ms
   ust(5) = 0._R_P
   ust(6) = w(6)
   if (abs(den) * rs <= RUTH_MHD_EPS_HLLD * (rdd + w(6)**2)) then
      do k=1, 2
         ust(2+k) = rs * w(2+k)
         ust(6+k) = w(6+k)
      enddo
   else
      do k=1, 2
         ust(2+k) = rs * w(2+k) - w(6) * w(6+k) * (us - w(2)) / den
         ust(6+k) = w(6+k) / rs * (rdd - w(6)**2) / den
      enddo
   endif
   endsubroutine hlld_star


   pure subroutine scatter_glm_flux(ch, pv, fr, bn, psi, f)
   !< Return the GLM face flux in the global order: the frame flux scattered, the `B_n` flux `psi~`, the `psi` flux
   !< `c_h^2 B~_n`.
   real(R_P),    intent(in)  :: ch            !< GLM cleaning speed.
   integer(I4P), intent(in)  :: pv(RUTH_NV_MHD)    !< State in the frame order.
   real(R_P),    intent(in)  :: fr(RUTH_NV_MHD)    !< Frame flux.
   real(R_P),    intent(in)  :: bn, psi       !< Face normal field and GLM scalar.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM) !< Flux.
   integer(I4P)              :: k             !< Counter.
   !$acc routine seq
   !$omp declare target

   do k=1, RUTH_NV_MHD
      f(pv(k)) = fr(k)
   enddo
   f(pv(6))  = psi
   f(RUTH_IQ_PSI) = ch * ch * bn
   endsubroutine scatter_glm_flux


   pure function wu_speed(d, qaL, qaR) result(sigma)
   !< Return the Wu (2018) Lax-Friedrichs speed of two states in direction `d` (as the adiabatic library).
   integer(I4P), intent(in) :: d               !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in) :: qaL(RUTH_NA_MHD) !< Left auxiliary variables.
   real(R_P),    intent(in) :: qaR(RUTH_NA_MHD) !< Right auxiliary variables.
   real(R_P)                :: sigma           !< Speed.
   real(R_P)                :: srL, srR        !< sqrt(rho) of the two states.
   real(R_P)                :: cfL, cfR        !< Fast speeds.
   real(R_P)                :: un              !< sqrt(rho)-weighted normal velocity.
   !$acc routine seq
   !$omp declare target

   srL = sqrt(qaL(RUTH_IA_R))
   srR = sqrt(qaR(RUTH_IA_R))
   cfL = ruth_mhd_baro_fast_speed(d=d, qa=qaL)
   cfR = ruth_mhd_baro_fast_speed(d=d, qa=qaR)
   un  = (srL * qaL(RUTH_IA_U+d-1) + srR * qaR(RUTH_IA_U+d-1)) / (srL + srR)
   sigma = max(abs(qaL(RUTH_IA_U+d-1)) + cfL, abs(qaR(RUTH_IA_U+d-1)) + cfR, abs(un) + max(cfL, cfR)) + &
           sqrt(ruth_mhd_baro_sum3((qaL(RUTH_IA_BX) - qaR(RUTH_IA_BX))**2, (qaL(RUTH_IA_BY) - qaR(RUTH_IA_BY))**2, &
              (qaL(RUTH_IA_BZ) - qaR(RUTH_IA_BZ))**2)) / &
           (srL + srR)
   endfunction wu_speed
endmodule ruth_mhd_baro
