!< RUTH, the ideal MHD system layer: conversions, flux, fast speed, eigensystem, face average and frame (plan #1, step
!< 5.2).
module ruth_mhd
!< RUTH, the ideal MHD system layer: conversions, flux, fast speed, eigensystem, face average and frame (plan #1, step
!< 5.2).
!<
!< FLUME's `adam_flume_mhd_library`, operation for operation (decision D2): the routines are FLUME's with the names
!< prefixed `ruth_` and the layout constants of `ruth_parameters`; the face split, the back-projection and the WENO
!< descaler stay the caller's (decision D1: projecting a stencil is not RUTH's). Code units: `B` is rationalised
!< (`B_SI / sqrt(mu0)`), so the magnetic pressure is `|B|^2 / 2` and
!<```
!< E = p/(gamma-1) + rho |u|^2 / 2 + |B|^2 / 2,     p = (gamma-1) (E - rho |u|^2 / 2 - |B|^2 / 2),     T = p / (rho R)
!<```
!< Three variants share the layout: without divergence control (`ruth_mhd_*`, `RUTH_NV_MHD` = 8), with mixed GLM
!< cleaning (`ruth_mhd_glm_*`, `RUTH_NV_MHD_GLM` = 9, the cleaning speed `ch` an argument, `psi` not in the energy),
!< with
!< EGLM cleaning (`ruth_mhd_eglm_*`, `RUTH_NV_MHD_EGLM` = 9, Derigs et al. 2018, `psi^2 / 2` in the energy). The
!< routines
!< work on the first `RUTH_NV_MHD` components; the GLM variants pass their whole state (sequence association).
!<
!< **Eigensystem**: the 7x7 Roe-Balsara core of Stone et al. (2008, ApJS 178, appendix B), evaluated at the arithmetic
!< face average (a physical state: the Roe-matrix factors are `X = 0`, `Y = 1`); the `B_n` row decoupled at speed 0, or
!< the `(B_n, psi)` 2x2 block at `-+c_h` with GLM. The normalisation of the eigenvectors is Roe-Balsara's (the
!< Ryu-Jones vectors differ by `c / c_f`), with the cancellation-free `alpha_f`, `alpha_s` pair and the degenerate
!< values at `|B_t| <= RUTH_MHD_EPS_BT max(|B|, sqrt(rho) a)` and at the triple umbilic
!< (`c_f^2 - c_s^2 <= RUTH_MHD_EPS_FS c_f^2`).
!<
!< **Frame**: direction `d`, tangents cyclic (`ruth_mhd_frame_indexes`); every three-term sum through `ruth_mhd_sum3`,
!< a function of the set of its terms, so a problem rotated from x to y or z runs the same arithmetic and the rotated
!< results are bitwise equal (FLUME's MV-4).
use penf,                 only : I4P
use ruth_kind_parameters, only : R_P, RUTH_MHD_EPS_BT, RUTH_MHD_EPS_FS
use ruth_parameters,      only : RUTH_IA_A, RUTH_IA_BX, RUTH_IA_BY, RUTH_IA_BZ, RUTH_IA_H, RUTH_IA_P, RUTH_IA_R,     &
                                 RUTH_IA_T, RUTH_IA_U, RUTH_IA_V, RUTH_IA_W, RUTH_IQ_BX, RUTH_IQ_BY, RUTH_IQ_BZ,    &
                                 RUTH_IQ_PSI, RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_IQ_RV, RUTH_IQ_RW,            &
                                 RUTH_NA_MHD, RUTH_NV_MHD, RUTH_NV_MHD_EGLM, RUTH_NV_MHD_GLM
implicit none
private
public :: ruth_mhd_conservative_to_auxiliary, ruth_mhd_primitive_to_conservative
public :: ruth_mhd_flux, ruth_mhd_fast_speed, ruth_mhd_eigenvalues, ruth_mhd_eigenvectors
public :: ruth_mhd_face_average, ruth_mhd_frame_indexes, ruth_mhd_sum3
public :: ruth_mhd_glm_flux, ruth_mhd_glm_eigenvalues, ruth_mhd_glm_eigenvectors
public :: ruth_mhd_eglm_conservative_to_auxiliary, ruth_mhd_eglm_flux, ruth_mhd_eglm_eigenvectors

contains
   pure subroutine ruth_mhd_conservative_to_auxiliary(gamma, R, q, qa)
   !< Compute the auxiliary (primitive and derived) variables of a cell from its conservative variables.
   !<
   !< `qa(RUTH_IA_H)` is the total specific enthalpy including the magnetic pressure, `(E + p + |B|^2 / 2) / rho`; the
   !< magnetic field is copied into `qa(RUTH_IA_BX:RUTH_IA_BZ)` so the eigen-routines read one array.
   real(R_P), intent(in)  :: gamma          !< Specific heats ratio.
   real(R_P), intent(in)  :: R              !< Gas constant.
   real(R_P), intent(in)  :: q(RUTH_NV_MHD)      !< Conservative variables.
   real(R_P), intent(out) :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P)              :: pb             !< Magnetic pressure, |B|^2 / 2.
   !$acc routine seq
   !$omp declare target

   pb = 0.5_R_P * ruth_mhd_sum3(q(RUTH_IQ_BX)**2, q(RUTH_IQ_BY)**2, q(RUTH_IQ_BZ)**2)
   qa(RUTH_IA_R)  = q(RUTH_IQ_R)
   qa(RUTH_IA_U)  = q(RUTH_IQ_RU) / q(RUTH_IQ_R)
   qa(RUTH_IA_V)  = q(RUTH_IQ_RV) / q(RUTH_IQ_R)
   qa(RUTH_IA_W)  = q(RUTH_IQ_RW) / q(RUTH_IQ_R)
   qa(RUTH_IA_P)  = (gamma - 1._R_P) * (q(RUTH_IQ_RE) - 0.5_R_P * q(RUTH_IQ_R) * ruth_mhd_sum3(qa(RUTH_IA_U)**2, &
      qa(RUTH_IA_V)**2, qa(RUTH_IA_W)**2) - pb)
   qa(RUTH_IA_T)  = qa(RUTH_IA_P) / (q(RUTH_IQ_R) * R)
   qa(RUTH_IA_H)  = (q(RUTH_IQ_RE) + qa(RUTH_IA_P) + pb) / q(RUTH_IQ_R)
   qa(RUTH_IA_A)  = sqrt(gamma * qa(RUTH_IA_P) / q(RUTH_IQ_R))
   qa(RUTH_IA_BX) = q(RUTH_IQ_BX)
   qa(RUTH_IA_BY) = q(RUTH_IQ_BY)
   qa(RUTH_IA_BZ) = q(RUTH_IQ_BZ)
   endsubroutine ruth_mhd_conservative_to_auxiliary

   pure subroutine ruth_mhd_primitive_to_conservative(gamma, r, u, v, w, p, bx, by, bz, q)
   !< Compute the conservative variables of a cell from its primitive variables (`psi`, if any, is set by the caller).
   real(R_P), intent(in)  :: gamma      !< Specific heats ratio.
   real(R_P), intent(in)  :: r          !< Density.
   real(R_P), intent(in)  :: u, v, w    !< Velocity components.
   real(R_P), intent(in)  :: p          !< Pressure.
   real(R_P), intent(in)  :: bx, by, bz !< Magnetic field components.
   real(R_P), intent(out) :: q(RUTH_NV_MHD)  !< Conservative variables.
   !$acc routine seq
   !$omp declare target

   q(RUTH_IQ_R)  = r
   q(RUTH_IQ_RU) = r * u
   q(RUTH_IQ_RV) = r * v
   q(RUTH_IQ_RW) = r * w
   q(RUTH_IQ_RE) = p / (gamma - 1._R_P) + 0.5_R_P * r * ruth_mhd_sum3(u**2, v**2, w**2) + 0.5_R_P &
      * ruth_mhd_sum3(bx**2, by**2, bz**2)
   q(RUTH_IQ_BX) = bx
   q(RUTH_IQ_BY) = by
   q(RUTH_IQ_BZ) = bz
   endsubroutine ruth_mhd_primitive_to_conservative

   pure subroutine ruth_mhd_flux(d, q, qa, f)
   !< Compute the physical flux of the MHD system without divergence control in direction `d` (issue #41, section 3.1):
   !< `(rho u_n, rho u u_n + p_t n - B B_n, (E + p_t) u_n - (u.B) B_n, B u_n - u B_n)`, the `B_n` component zero
!< (induction `dB/dt = curl(u x B) = -div(u B - B u)`: the flux of `B_j` along `n` is `u_n B_j - B_n u_j`).
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: q(RUTH_NV_MHD)      !< Conservative variables.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)      !< Physical flux.
   real(R_P)                 :: un, bn         !< Normal velocity and magnetic field.
   real(R_P)                 :: pt             !< Total pressure, p + |B|^2 / 2.
   real(R_P)                 :: ub             !< u.B.
   integer(I4P)              :: c              !< Counter.
   !$acc routine seq
   !$omp declare target

   un = qa(RUTH_IA_U+d-1)
   bn = qa(RUTH_IA_BX+d-1)
   pt = qa(RUTH_IA_P) + 0.5_R_P * ruth_mhd_sum3(qa(RUTH_IA_BX)**2, qa(RUTH_IA_BY)**2, qa(RUTH_IA_BZ)**2)
   ub = ruth_mhd_sum3(qa(RUTH_IA_U) * qa(RUTH_IA_BX), qa(RUTH_IA_V) * qa(RUTH_IA_BY), qa(RUTH_IA_W) * qa(RUTH_IA_BZ))
   f(RUTH_IQ_R) = q(RUTH_IQ_R) * un
   do c=1, 3
      f(RUTH_IQ_RU+c-1) = q(RUTH_IQ_RU+c-1) * un - bn * qa(RUTH_IA_BX+c-1)
      f(RUTH_IQ_BX+c-1) = qa(RUTH_IA_BX+c-1) * un - qa(RUTH_IA_U+c-1) * bn
   enddo
   f(RUTH_IQ_RU+d-1) = f(RUTH_IQ_RU+d-1) + pt
   f(RUTH_IQ_BX+d-1) = 0._R_P
   f(RUTH_IQ_RE) = (q(RUTH_IQ_RE) + pt) * un - ub * bn
   endsubroutine ruth_mhd_flux

   pure function ruth_mhd_fast_speed(d, qa) result(cf)
   !< Return the fast magnetosonic speed of a cell along direction `d`.
   !<
   !< `cf^2 = (a^2 + b^2 + sqrt((a^2 - b^2)^2 + 4 a^2 bt^2)) / 2` with `b^2 = |B|^2 / rho` and `bt^2` its part
   !< transverse
   !< to `d`: the discriminant `(a^2 + b^2)^2 - 4 a^2 bn^2` written as a sum of non-negative terms, so round-off cannot
   !< make it negative when `B` is aligned with `d`.
   integer(I4P), intent(in) :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in) :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P)                :: cf             !< Fast magnetosonic speed.
   real(R_P)                :: a2             !< Squared sound speed.
   real(R_P)                :: b2             !< Squared Alfven speed, |B|^2 / rho.
   real(R_P)                :: bt2            !< Transverse part of b2.
   !$acc routine seq
   !$omp declare target

   a2  = qa(RUTH_IA_A)**2
   b2  = ruth_mhd_sum3(qa(RUTH_IA_BX)**2, qa(RUTH_IA_BY)**2, qa(RUTH_IA_BZ)**2) / qa(RUTH_IA_R)
   bt2 = max(b2 - qa(RUTH_IA_BX+d-1)**2 / qa(RUTH_IA_R), 0._R_P)
   cf  = sqrt(0.5_R_P * (a2 + b2 + sqrt((a2 - b2)**2 + 4._R_P * a2 * bt2)))
   endfunction ruth_mhd_fast_speed

   pure subroutine ruth_mhd_eigenvalues(d, qa, lambda)
   !< Compute the eigenvalues of the MHD system without divergence control in direction `d`:
   !< `(u_n - c_f, u_n - c_a, u_n - c_s, u_n, u_n + c_s, u_n + c_a, u_n + c_f, 0)`, the last one of the decoupled `B_n`.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P),    intent(out) :: lambda(RUTH_NV_MHD) !< Eigenvalues.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_wave_eigenvalues(d=d, qa=qa, lambda=lambda)
   lambda(8) = 0._R_P
   endsubroutine ruth_mhd_eigenvalues

   pure subroutine ruth_mhd_eigenvectors(gamma, d, qa, el, er)
   !< Compute the left (rows) and right (columns) eigenvectors of the MHD system without divergence control in
   !< direction `d` at state `qa`: the 7x7 Roe-Balsara core on `(rho, rho u_n, rho u_t1, rho u_t2, E, B_t1, B_t2)` and
   !< the decoupled `B_n` (identity row and column).
   real(R_P),    intent(in)  :: gamma             !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                 !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD)    !< Auxiliary variables (e.g. a face average).
   real(R_P),    intent(out) :: el(RUTH_NV_MHD,RUTH_NV_MHD) !< Left eigenvectors, el(k,:) = l_k.
   real(R_P),    intent(out) :: er(RUTH_NV_MHD,RUTH_NV_MHD) !< Right eigenvectors, er(:,k) = r_k.
   real(R_P)                 :: l7(7,7)           !< Core left eigenvectors.
   real(R_P)                 :: r7(7,7)           !< Core right eigenvectors.
   integer(I4P)              :: mp(7)             !< Core variables in the full state.
   integer(I4P)              :: i, k              !< Counters.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_eigenvectors_core(gamma=gamma, d=d, qa=qa, l7=l7, r7=r7, mp=mp)
   er = 0._R_P
   el = 0._R_P
   do k=1, 7
      do i=1, 7
         er(mp(i),k) = r7(i,k)
         el(k,mp(i)) = l7(k,i)
      enddo
   enddo
   er(RUTH_IQ_BX+d-1,8) = 1._R_P
   el(8,RUTH_IQ_BX+d-1) = 1._R_P
   endsubroutine ruth_mhd_eigenvectors

   pure subroutine ruth_mhd_face_average(gamma, qaL, qaR, avg)
   !< Compute the arithmetic average of two states for the face eigenvectors (issue #41, section 3.3): density,
   !< velocity, pressure and magnetic field averaged, speed of sound and total enthalpy recomputed from them, so the
   !< average is a physical state and its eigensystem is exact (no Roe-matrix `X`, `Y` factors).
   real(R_P), intent(in)  :: gamma           !< Specific heats ratio.
   real(R_P), intent(in)  :: qaL(RUTH_NA_MHD) !< Left state auxiliary variables.
   real(R_P), intent(in)  :: qaR(RUTH_NA_MHD) !< Right state auxiliary variables.
   real(R_P), intent(out) :: avg(RUTH_NA_MHD) !< Average state auxiliary variables.
   !$acc routine seq
   !$omp declare target

   avg(RUTH_IA_R)  = 0.5_R_P * (qaL(RUTH_IA_R)  + qaR(RUTH_IA_R))
   avg(RUTH_IA_U)  = 0.5_R_P * (qaL(RUTH_IA_U)  + qaR(RUTH_IA_U))
   avg(RUTH_IA_V)  = 0.5_R_P * (qaL(RUTH_IA_V)  + qaR(RUTH_IA_V))
   avg(RUTH_IA_W)  = 0.5_R_P * (qaL(RUTH_IA_W)  + qaR(RUTH_IA_W))
   avg(RUTH_IA_P)  = 0.5_R_P * (qaL(RUTH_IA_P)  + qaR(RUTH_IA_P))
   avg(RUTH_IA_T)  = 0.5_R_P * (qaL(RUTH_IA_T)  + qaR(RUTH_IA_T))
   avg(RUTH_IA_BX) = 0.5_R_P * (qaL(RUTH_IA_BX) + qaR(RUTH_IA_BX))
   avg(RUTH_IA_BY) = 0.5_R_P * (qaL(RUTH_IA_BY) + qaR(RUTH_IA_BY))
   avg(RUTH_IA_BZ) = 0.5_R_P * (qaL(RUTH_IA_BZ) + qaR(RUTH_IA_BZ))
   avg(RUTH_IA_A)  = sqrt(gamma * avg(RUTH_IA_P) / avg(RUTH_IA_R))
   avg(RUTH_IA_H)  = gamma / (gamma - 1._R_P) * avg(RUTH_IA_P) / avg(RUTH_IA_R)                        + &
                0.5_R_P * ruth_mhd_sum3(avg(RUTH_IA_U)**2, avg(RUTH_IA_V)**2, avg(RUTH_IA_W)**2)            + &
                ruth_mhd_sum3(avg(RUTH_IA_BX)**2, avg(RUTH_IA_BY)**2, avg(RUTH_IA_BZ)**2) / avg(RUTH_IA_R)
   endsubroutine ruth_mhd_face_average

   pure subroutine ruth_mhd_frame_indexes(d, pv)
   !< Return the conservative variables in the frame order of direction `d`, `(rho, rho u_n, rho u_t1, rho u_t2, E, B_n,
   !< B_t1, B_t2)`, tangents cyclic as in `ruth_mhd_eigenvectors_core`: the projections sum in this order, so a problem
   !< rotated from x to y or z sums the same terms in the same order (bitwise invariant, issue #41, MV-4).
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
   endsubroutine ruth_mhd_frame_indexes

   pure function ruth_mhd_sum3(a, b, c) result(s)
   !< Return `a + b + c` summed as (smallest + largest) + median: the result does not depend on the order of the
   !< arguments, and it is odd, `ruth_mhd_sum3(-a, -b, -c) = -ruth_mhd_sum3(a, b, c)`, both bit for bit.
   !<
   !< Why: `|u|^2`, `|B|^2`, `u.B` summed in the fixed x, y, z order round differently when the components are permuted,
   !< so a problem rotated from x to y or z (cyclic tangents) drifts at round-off (ADAM issue #41, MV-4). Sorting the three
   !< terms (branchless `min`/`max`) makes the sum a function of the set of terms: rotations are bitwise invariant.
   !< Negation swaps the smallest and the largest and keeps the median, so this order is odd too, with no exception for
   !< ties; the increasing order (smallest + median) + largest is not, and a face and its mirror image, whose `u.B` has
   !< the opposite sign, then differ by an ulp on 3-D states (ADAM issue #166, commit 26f5b089).
   real(R_P), intent(in) :: a, b, c !< Terms.
   real(R_P)             :: s       !< Sum.
   !$acc routine seq
   !$omp declare target

   s = (min(a, b, c) + max(a, b, c)) + max(min(a, b), min(max(a, b), c))
   endfunction ruth_mhd_sum3

   pure subroutine ruth_mhd_glm_flux(ch, d, q, qa, f)
   !< Compute the physical flux of the MHD system with GLM cleaning in direction `d`: the MHD flux with the `B_n`
   !< component `psi` and the `psi` component `c_h^2 B_n` (mixed GLM, issue #41, section 3.1).
   real(R_P),    intent(in)  :: ch              !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d               !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: q(RUTH_NV_MHD_GLM)   !< Conservative variables.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD)  !< Auxiliary variables.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)   !< Physical flux.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_flux(d=d, q=q, qa=qa, f=f)
   f(RUTH_IQ_BX+d-1) = q(RUTH_IQ_PSI)
   f(RUTH_IQ_PSI)    = ch * ch * q(RUTH_IQ_BX+d-1)
   endsubroutine ruth_mhd_glm_flux

   pure subroutine ruth_mhd_glm_eigenvalues(ch, d, qa, lambda)
   !< Compute the eigenvalues of the MHD system with GLM cleaning in direction `d`: the 7 MHD waves and the
   !< `(B_n, psi)` pair `-c_h, +c_h`.
   real(R_P),    intent(in)  :: ch                 !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d                  !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD)     !< Auxiliary variables.
   real(R_P),    intent(out) :: lambda(RUTH_NV_MHD_GLM) !< Eigenvalues.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_wave_eigenvalues(d=d, qa=qa, lambda=lambda)
   lambda(8) = -ch
   lambda(9) =  ch
   endsubroutine ruth_mhd_glm_eigenvalues

   pure subroutine ruth_mhd_glm_eigenvectors(ch, gamma, d, qa, el, er)
   !< Compute the left (rows) and right (columns) eigenvectors of the MHD system with GLM cleaning in direction `d`:
   !< block-diagonal, the 7x7 Roe-Balsara core and the `(B_n, psi)` pair of the flux `(psi, c_h^2 B_n)`,
   !< `r = (1, -+c_h)`, `l = (1, -+1/c_h) / 2` (issue #41, section 3.3).
   real(R_P),    intent(in)  :: ch                        !< GLM cleaning speed.
   real(R_P),    intent(in)  :: gamma                     !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                         !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD)            !< Auxiliary variables (e.g. a face average).
   real(R_P),    intent(out) :: el(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM) !< Left eigenvectors, el(k,:) = l_k.
   real(R_P),    intent(out) :: er(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM) !< Right eigenvectors, er(:,k) = r_k.
   real(R_P)                 :: l7(7,7)                   !< Core left eigenvectors.
   real(R_P)                 :: r7(7,7)                   !< Core right eigenvectors.
   integer(I4P)              :: mp(7)                     !< Core variables in the full state.
   integer(I4P)              :: i, k                      !< Counters.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_eigenvectors_core(gamma=gamma, d=d, qa=qa, l7=l7, r7=r7, mp=mp)
   er = 0._R_P
   el = 0._R_P
   do k=1, 7
      do i=1, 7
         er(mp(i),k) = r7(i,k)
         el(k,mp(i)) = l7(k,i)
      enddo
   enddo
   er(RUTH_IQ_BX+d-1,8) = 1._R_P
   er(RUTH_IQ_PSI,8)    = -ch
   er(RUTH_IQ_BX+d-1,9) = 1._R_P
   er(RUTH_IQ_PSI,9)    =  ch
   el(8,RUTH_IQ_BX+d-1) =  0.5_R_P
   el(8,RUTH_IQ_PSI)    = -0.5_R_P / ch
   el(9,RUTH_IQ_BX+d-1) =  0.5_R_P
   el(9,RUTH_IQ_PSI)    =  0.5_R_P / ch
   endsubroutine ruth_mhd_glm_eigenvectors

   pure subroutine ruth_mhd_eglm_conservative_to_auxiliary(gamma, R, q, qa)
   !< Compute the auxiliary variables of a cell of the EGLM model (Derigs et al. 2018): those of the MHD state whose
   !< energy excludes the cleaning energy `psi^2 / 2`, so `qa(RUTH_IA_P)` is the thermal pressure and `qa(RUTH_IA_H)`
   !< the MHD
   !< total specific enthalpy of the 7x7 core.
   real(R_P), intent(in)  :: gamma          !< Specific heats ratio.
   real(R_P), intent(in)  :: R              !< Gas constant.
   real(R_P), intent(in)  :: q(RUTH_NV_MHD_EGLM) !< Conservative variables.
   real(R_P), intent(out) :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P)              :: q8(RUTH_NV_MHD)     !< MHD state, energy without psi^2 / 2.
   !$acc routine seq
   !$omp declare target

   q8 = q(1:RUTH_NV_MHD)
   q8(RUTH_IQ_RE) = q(RUTH_IQ_RE) - 0.5_R_P * q(RUTH_IQ_PSI)**2
   call ruth_mhd_conservative_to_auxiliary(gamma=gamma, R=R, q=q8, qa=qa)
   endsubroutine ruth_mhd_eglm_conservative_to_auxiliary

   pure subroutine ruth_mhd_eglm_flux(ch, d, q, qa, f)
   !< Compute the physical flux of the MHD system with EGLM cleaning in direction `d` (Derigs et al. 2018, eqs.
   !< 3.16-3.18, `psi` in B units; issue #47, section 3.3): the MHD flux of the total energy `E` (which includes
   !< `psi^2 / 2`) plus `c_h psi B_n`, the `B_n` component `c_h psi` and the `psi` component `c_h B_n`. `qa` comes from
   !< `ruth_mhd_eglm_conservative_to_auxiliary` (thermal pressure).
   real(R_P),    intent(in)  :: ch              !< GLM cleaning speed.
   integer(I4P), intent(in)  :: d               !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: q(RUTH_NV_MHD_EGLM)  !< Conservative variables.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD)  !< Auxiliary variables.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_EGLM)  !< Physical flux.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_flux(d=d, q=q, qa=qa, f=f)
   f(RUTH_IQ_RE)     = f(RUTH_IQ_RE) + ch * q(RUTH_IQ_PSI) * q(RUTH_IQ_BX+d-1)
   f(RUTH_IQ_BX+d-1) = ch * q(RUTH_IQ_PSI)
   f(RUTH_IQ_PSI)    = ch * q(RUTH_IQ_BX+d-1)
   endsubroutine ruth_mhd_eglm_flux

   pure subroutine ruth_mhd_eglm_eigenvectors(gamma, d, qa, psi, el, er)
   !< Compute the left (rows) and right (columns) eigenvectors of the MHD system with EGLM cleaning in direction `d`
   !< (issue #47, section 3.3): the 7x7 Roe-Balsara core and the `(B_n, psi)` pair of the flux `(c_h psi, c_h B_n)`
   !< (`psi` in B units), `r = (1, -+1)`, `l = (1, -+1) / 2`, at speeds `-+c_h`, as GLM with `B_n` a parameter of the
   !< core. The energy includes `psi^2 / 2`: a `psi` wave carries `dE = psi dpsi`, `r(E) = -+psi`, and the core waves
   !< read the pressure from `E - psi^2 / 2`, `l_k(psi) = -psi l_k(E)`; `L R = I` holds exactly. `psi` is the face
   !< value (the arithmetic average); with `psi = 0` the core rows are those of GLM.
   real(R_P),    intent(in)  :: gamma                       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD)              !< Auxiliary variables (e.g. a face average).
   real(R_P),    intent(in)  :: psi                         !< Cleaning scalar at the face.
   real(R_P),    intent(out) :: el(RUTH_NV_MHD_EGLM,RUTH_NV_MHD_EGLM) !< Left eigenvectors, el(k,:) = l_k.
   real(R_P),    intent(out) :: er(RUTH_NV_MHD_EGLM,RUTH_NV_MHD_EGLM) !< Right eigenvectors, er(:,k) = r_k.
   real(R_P)                 :: l7(7,7)                     !< Core left eigenvectors.
   real(R_P)                 :: r7(7,7)                     !< Core right eigenvectors.
   integer(I4P)              :: mp(7)                       !< Core variables in the full state.
   integer(I4P)              :: i, k                        !< Counters.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_eigenvectors_core(gamma=gamma, d=d, qa=qa, l7=l7, r7=r7, mp=mp)
   er = 0._R_P
   el = 0._R_P
   do k=1, 7
      do i=1, 7
         er(mp(i),k) = r7(i,k)
         el(k,mp(i)) = l7(k,i)
      enddo
      el(k,RUTH_IQ_PSI) = -psi * el(k,RUTH_IQ_RE)
   enddo
   er(RUTH_IQ_BX+d-1,8) =  1._R_P
   er(RUTH_IQ_PSI,8)    = -1._R_P
   er(RUTH_IQ_RE,8)     = -psi
   er(RUTH_IQ_BX+d-1,9) =  1._R_P
   er(RUTH_IQ_PSI,9)    =  1._R_P
   er(RUTH_IQ_RE,9)     =  psi
   el(8,RUTH_IQ_BX+d-1) =  0.5_R_P
   el(8,RUTH_IQ_PSI)    = -0.5_R_P
   el(9,RUTH_IQ_BX+d-1) =  0.5_R_P
   el(9,RUTH_IQ_PSI)    =  0.5_R_P
   endsubroutine ruth_mhd_eglm_eigenvectors

   pure subroutine ruth_mhd_eigenvectors_core(gamma, d, qa, l7, r7, mp)
   !< Compute the 7x7 Roe-Balsara eigenvectors of ideal MHD in direction `d` at the physical state `qa` (Stone et al.
   !< 2008, ApJS 178, appendix B, conservative variables, with the Roe-matrix factors `X = 0`, `Y = 1` of a physical
   !< state). Core variables, in the full-state indexes returned in `mp`: `(rho, rho u_n, rho u_t1, rho u_t2, E, B_t1,
   !< B_t2)`, tangents taken cyclically as in the Euler library; `B_n` enters as a parameter. Waves ordered
   !< `(u_n - c_f, u_n - c_a, u_n - c_s, u_n, u_n + c_s, u_n + c_a, u_n + c_f)`; `l7(k,:)` is the row `l_k`, `r7(:,k)`
   !< the column `r_k`, `l7 r7 = I`.
   !<
   !< Degeneracies (named thresholds, issue #41, section 3.3): a transverse field below `RUTH_MHD_EPS_BT` of the field
   !< (or of
   !< `sqrt(rho) a`) takes the direction `(beta_t1, beta_t2) = (1, 0)`; a fast-slow separation `c_f^2 - c_s^2` below
   !< `RUTH_MHD_EPS_FS c_f^2` (triple umbilic) takes `(alpha_f, alpha_s) = (1, 0)`; `alpha_f`, `alpha_s` are clamped to
   !< [0, 1] and
   !< computed without cancellation (issue #79).
   real(R_P),    intent(in)  :: gamma          !< Specific heats ratio.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P),    intent(out) :: l7(7,7)        !< Left eigenvectors, rows.
   real(R_P),    intent(out) :: r7(7,7)        !< Right eigenvectors, columns.
   integer(I4P), intent(out) :: mp(7)          !< Full-state index of each core variable.
   real(R_P)                 :: rho, di        !< Density and its inverse.
   real(R_P)                 :: v1, v2, v3     !< Velocity: normal, tangential 1 and 2.
   real(R_P)                 :: b1, b2, b3     !< Magnetic field: normal, tangential 1 and 2.
   real(R_P)                 :: vsq, btsq, bt  !< |u|^2, |B_t|^2, |B_t|.
   real(R_P)                 :: vaxsq, vax     !< Squared normal Alfven speed and the speed.
   real(R_P)                 :: hp             !< Total enthalpy without the magnetic part, h - |B|^2 / rho.
   real(R_P)                 :: asq, a         !< Squared sound speed and the speed.
   real(R_P)                 :: ct2, tsum      !< Squared transverse Alfven speed, sum of the squared speeds.
   real(R_P)                 :: tdif, cf2_cs2  !< Difference of the squared speeds, c_f^2 - c_s^2.
   real(R_P)                 :: asq_m_cssq     !< a^2 - c_s^2, cancellation-free.
   real(R_P)                 :: cfsq_m_asq     !< c_f^2 - a^2, cancellation-free.
   real(R_P)                 :: cfsq, cf       !< Squared fast speed and the speed.
   real(R_P)                 :: cssq, cs       !< Squared slow speed and the speed.
   real(R_P)                 :: bet2, bet3     !< Transverse field direction.
   real(R_P)                 :: vbet           !< u_t . beta.
   real(R_P)                 :: alf, als       !< Fast and slow normalisation coefficients.
   real(R_P)                 :: sqrtd, isqrtd  !< sqrt(rho) and its inverse.
   real(R_P)                 :: sgn            !< Sign of B_n (+1 if zero).
   real(R_P)                 :: qf, qs         !< c_f alpha_f sgn, c_s alpha_s sgn.
   real(R_P)                 :: afp, asp       !< a alpha_f / sqrt(rho), a alpha_s / sqrt(rho).
   real(R_P)                 :: afpbb, aspbb   !< afp |B_t|, asp |B_t|.
   real(R_P)                 :: qa_, qb, qc, qd !< Row temporaries.
   real(R_P)                 :: nrm            !< Left normalisation, 1 / (2 a^2), then (gamma-1) / (2 a^2).
   real(R_P)                 :: cff, css       !< Normalised c_f alpha_f, c_s alpha_s.
   real(R_P)                 :: qfn, qsn       !< Normalised qf, qs.
   real(R_P)                 :: afr, asr       !< Normalised afp rho, asp rho.
   real(R_P)                 :: afpb, aspb     !< Normalised afp |B_t|, asp |B_t|.
   real(R_P)                 :: afb, asb       !< alpha_f, alpha_s normalised by (gamma-1) / (2 a^2).
   real(R_P)                 :: vqstr          !< u_t . beta.
   real(R_P)                 :: nrm2           !< (gamma-1) / a^2.
   integer(I4P)              :: d1, d2         !< Tangential directions.
   !$acc routine seq
   !$omp declare target

   d1 = mod(d, 3) + 1
   d2 = mod(d + 1, 3) + 1
   mp(1) = RUTH_IQ_R
   mp(2) = RUTH_IQ_RU + d  - 1
   mp(3) = RUTH_IQ_RU + d1 - 1
   mp(4) = RUTH_IQ_RU + d2 - 1
   mp(5) = RUTH_IQ_RE
   mp(6) = RUTH_IQ_BX + d1 - 1
   mp(7) = RUTH_IQ_BX + d2 - 1
   rho = qa(RUTH_IA_R)
   di  = 1._R_P / rho
   v1  = qa(RUTH_IA_U  + d  - 1)
   v2  = qa(RUTH_IA_U  + d1 - 1)
   v3  = qa(RUTH_IA_U  + d2 - 1)
   b1  = qa(RUTH_IA_BX + d  - 1)
   b2  = qa(RUTH_IA_BX + d1 - 1)
   b3  = qa(RUTH_IA_BX + d2 - 1)
   vsq   = v1 * v1 + v2 * v2 + v3 * v3
   btsq  = b2 * b2 + b3 * b3
   vaxsq = b1 * b1 * di
   hp    = qa(RUTH_IA_H) - (vaxsq + btsq * di)
   asq   = max((gamma - 1._R_P) * (hp - 0.5_R_P * vsq), tiny(1._R_P))
   a     = sqrt(asq)
   ! fast and slow speeds
   ct2     = btsq * di
   tsum    = vaxsq + ct2 + asq
   tdif    = vaxsq + ct2 - asq
   cf2_cs2 = sqrt(tdif * tdif + 4._R_P * asq * ct2)
   cfsq    = 0.5_R_P * (tsum + cf2_cs2)
   cf      = sqrt(cfsq)
   cssq    = asq * vaxsq / cfsq
   cs      = sqrt(cssq)
   ! transverse field direction
   bt = sqrt(btsq)
   if (bt <= RUTH_MHD_EPS_BT * max(sqrt(b1 * b1 + btsq), sqrt(rho) * a)) then
      bet2 = 1._R_P
      bet3 = 0._R_P
   else
      bet2 = b2 / bt
      bet3 = b3 / bt
   endif
   vbet = v2 * bet2 + v3 * bet3
   ! fast and slow normalisation, alpha_f^2 = (a^2 - c_s^2) / (c_f^2 - c_s^2), alpha_s^2 = (c_f^2 - a^2) / (c_f^2 -
   ! c_s^2),
   ! with c_f^2 - c_s^2 = cf2_cs2, a^2 - c_s^2 = (cf2_cs2 - tdif) / 2, c_f^2 - a^2 = (cf2_cs2 + tdif) / 2: the
   ! difference
   ! that cancels (the smaller one) is rationalised to 2 a^2 c_t^2 / (cf2_cs2 +- tdif), so both keep full relative
   ! accuracy
   ! (issue #79: subtracting O(a^2) speeds left alpha_s with an absolute error of ~eps^(1/2) at high beta)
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
   sqrtd  = sqrt(rho)
   isqrtd = 1._R_P / sqrtd
   sgn    = 1._R_P ; if (b1 < 0._R_P) sgn = -1._R_P
   qf     = cf * alf * sgn
   qs     = cs * als * sgn
   afp    = a * alf * isqrtd
   asp    = a * als * isqrtd
   afpbb  = afp * bt
   aspbb  = asp * bt
   vax    = sqrt(vaxsq)
   ! right eigenvectors, columns
   r7(1,1) = alf
   r7(1,2) = 0._R_P
   r7(1,3) = als
   r7(1,4) = 1._R_P
   r7(1,5) = als
   r7(1,6) = 0._R_P
   r7(1,7) = alf
   r7(2,1) = alf * (v1 - cf)
   r7(2,2) = 0._R_P
   r7(2,3) = als * (v1 - cs)
   r7(2,4) = v1
   r7(2,5) = als * (v1 + cs)
   r7(2,6) = 0._R_P
   r7(2,7) = alf * (v1 + cf)
   qa_ = alf * v2
   qb  = als * v2
   qc  = qs * bet2
   qd  = qf * bet2
   r7(3,1) = qa_ + qc
   r7(3,2) = -bet3
   r7(3,3) = qb - qd
   r7(3,4) = v2
   r7(3,5) = qb + qd
   r7(3,6) = bet3
   r7(3,7) = qa_ - qc
   qa_ = alf * v3
   qb  = als * v3
   qc  = qs * bet3
   qd  = qf * bet3
   r7(4,1) = qa_ + qc
   r7(4,2) = bet2
   r7(4,3) = qb - qd
   r7(4,4) = v3
   r7(4,5) = qb + qd
   r7(4,6) = -bet2
   r7(4,7) = qa_ - qc
   r7(5,1) = alf * (hp - v1 * cf) + qs * vbet + aspbb
   r7(5,2) = -(v2 * bet3 - v3 * bet2)
   r7(5,3) = als * (hp - v1 * cs) - qf * vbet - afpbb
   r7(5,4) = 0.5_R_P * vsq
   r7(5,5) = als * (hp + v1 * cs) + qf * vbet - afpbb
   r7(5,6) = -r7(5,2)
   r7(5,7) = alf * (hp + v1 * cf) - qs * vbet + aspbb
   r7(6,1) = asp * bet2
   r7(6,2) = -bet3 * sgn * isqrtd
   r7(6,3) = -afp * bet2
   r7(6,4) = 0._R_P
   r7(6,5) = r7(6,3)
   r7(6,6) = r7(6,2)
   r7(6,7) = r7(6,1)
   r7(7,1) = asp * bet3
   r7(7,2) = bet2 * sgn * isqrtd
   r7(7,3) = -afp * bet3
   r7(7,4) = 0._R_P
   r7(7,5) = r7(7,3)
   r7(7,6) = r7(7,2)
   r7(7,7) = r7(7,1)
   ! left eigenvectors, rows
   nrm   = 0.5_R_P / asq
   cff   = nrm * alf * cf
   css   = nrm * als * cs
   qfn   = nrm * qf
   qsn   = nrm * qs
   afr   = nrm * afp * rho
   asr   = nrm * asp * rho
   afpb  = nrm * afp * bt
   aspb  = nrm * asp * bt
   nrm   = nrm * (gamma - 1._R_P)
   afb   = alf * nrm
   asb   = als * nrm
   vqstr = v2 * bet2 + v3 * bet3
   nrm2  = 2._R_P * nrm
   ! the density entries of the fast and slow pairs are grouped, the part a wave shares with its mirror apart from the part
   ! that changes sign: left to the compiler, nvfortran rounds the slow rows 3 and 5 differently (ADAM issue #166)
   l7(1,1) = (afb * (vsq - hp) - aspb) + (cff * (cf + v1) - qsn * vqstr)
   l7(1,2) = -afb * v1 - cff
   l7(1,3) = -afb * v2 + qsn * bet2
   l7(1,4) = -afb * v3 + qsn * bet3
   l7(1,5) = afb
   l7(1,6) = asr * bet2 - afb * b2
   l7(1,7) = asr * bet3 - afb * b3
   l7(2,1) = 0.5_R_P * (v2 * bet3 - v3 * bet2)
   l7(2,2) = 0._R_P
   l7(2,3) = -0.5_R_P * bet3
   l7(2,4) = 0.5_R_P * bet2
   l7(2,5) = 0._R_P
   l7(2,6) = -0.5_R_P * sqrtd * bet3 * sgn
   l7(2,7) = 0.5_R_P * sqrtd * bet2 * sgn
   l7(3,1) = (asb * (vsq - hp) + afpb) + (css * (cs + v1) + qfn * vqstr)
   l7(3,2) = -asb * v1 - css
   l7(3,3) = -asb * v2 - qfn * bet2
   l7(3,4) = -asb * v3 - qfn * bet3
   l7(3,5) = asb
   l7(3,6) = -afr * bet2 - asb * b2
   l7(3,7) = -afr * bet3 - asb * b3
   l7(4,1) = 1._R_P - nrm2 * 0.5_R_P * vsq
   l7(4,2) = nrm2 * v1
   l7(4,3) = nrm2 * v2
   l7(4,4) = nrm2 * v3
   l7(4,5) = -nrm2
   l7(4,6) = nrm2 * b2
   l7(4,7) = nrm2 * b3
   l7(5,1) = (asb * (vsq - hp) + afpb) + (css * (cs - v1) - qfn * vqstr)
   l7(5,2) = -asb * v1 + css
   l7(5,3) = -asb * v2 + qfn * bet2
   l7(5,4) = -asb * v3 + qfn * bet3
   l7(5,5) = asb
   l7(5,6) = l7(3,6)
   l7(5,7) = l7(3,7)
   l7(6,1) = -l7(2,1)
   l7(6,2) = 0._R_P
   l7(6,3) = -l7(2,3)
   l7(6,4) = -l7(2,4)
   l7(6,5) = 0._R_P
   l7(6,6) = l7(2,6)
   l7(6,7) = l7(2,7)
   l7(7,1) = (afb * (vsq - hp) - aspb) + (cff * (cf - v1) + qsn * vqstr)
   l7(7,2) = -afb * v1 + cff
   l7(7,3) = -afb * v2 - qsn * bet2
   l7(7,4) = -afb * v3 - qsn * bet3
   l7(7,5) = afb
   l7(7,6) = l7(1,6)
   l7(7,7) = l7(1,7)
   endsubroutine ruth_mhd_eigenvectors_core

   pure subroutine ruth_mhd_wave_eigenvalues(d, qa, lambda)
   !< Compute the 7 MHD wave speeds in direction `d`, `(u_n - c_f, u_n - c_a, u_n - c_s, u_n, u_n + c_s, u_n + c_a,
   !< u_n + c_f)`, the fast speed as `ruth_mhd_fast_speed`, the slow one as `a^2 b_n^2 / (rho c_f^2)` (no cancellation).
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RUTH_NA_MHD) !< Auxiliary variables.
   real(R_P),    intent(out) :: lambda(7)      !< Wave speeds.
   real(R_P)                 :: un             !< Normal velocity.
   real(R_P)                 :: cf, ca, cs     !< Fast, Alfven and slow speeds.
   !$acc routine seq
   !$omp declare target

   un = qa(RUTH_IA_U+d-1)
   cf = ruth_mhd_fast_speed(d=d, qa=qa)
   ca = abs(qa(RUTH_IA_BX+d-1)) / sqrt(qa(RUTH_IA_R))
   cs = sqrt(qa(RUTH_IA_A)**2 * ca**2 / max(cf**2, tiny(1._R_P)))
   lambda(1) = un - cf
   lambda(2) = un - ca
   lambda(3) = un - cs
   lambda(4) = un
   lambda(5) = un + cs
   lambda(6) = un + ca
   lambda(7) = un + cf
   endsubroutine ruth_mhd_wave_eigenvalues

endmodule ruth_mhd
