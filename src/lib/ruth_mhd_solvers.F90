!< RUTH, the ideal MHD Riemann solvers: LLF, HLL, HLLD, their GLM and EGLM wrappers, the Wu backbone (plan #1, 5.3-5.4).
module ruth_mhd_solvers
!< RUTH, the ideal MHD Riemann solvers: LLF, HLL, HLLD, their GLM and EGLM wrappers, the Wu backbone (plan #1, 5.3-5.4).
!<
!< FLUME's `adam_flume_mhd_riemann_library`, operation for operation (decision D2), the routines prefixed `ruth_` and
!< the layout constants those of `ruth_parameters`; the face states of the scheme `weno-riemann` stay the caller's
!< (decision D1). The solvers and their private frame helpers share one module, as FLUME's do, so that a compiler
!< without link-time optimisation still inlines the helpers into each solver.
!<
!< **Frame.** Every solver works in the frame of direction `d`, primitive `w = (rho, u_n, u_t1, u_t2, p, B_n, B_t1,
!< B_t2)`
!< and conservative `u = (rho, rho u_n, rho u_t1, rho u_t2, E, B_n, B_t1, B_t2)`, tangents cyclic
!< (`ruth_mhd_frame_indexes`), every three-term sum through `ruth_mhd_sum3`: a problem rotated from x to y or z runs the
!< same arithmetic, so the rotated fluxes are bitwise equal (FLUME's MV-4).
!<
!< **Solvers**, outer speeds `S_L = min(u_nL, u_nR) - max(c_fL, c_fR)`, `S_R = max(u_nL, u_nR) + max(c_fL, c_fR)`
!< (Miyoshi & Kusano 2005, eq. 67):
!<
!< * LLF (Rusanov), speed `max(|u_n| + c_f)`;
!< * HLL (Harten, Lax & van Leer 1983);
!< * HLLD (Miyoshi & Kusano 2005, J. Comput. Phys. 208, 315), one normal field `B_n` for both states (their average).
!<   Degenerate cases: when `rho_a (S_a - u_na)(S_a - S_M) - B_n^2` is negligible (RUTH_MHD_EPS_HLLD) the star state
!<   takes the outer transverse velocity and field; `B_n = 0` gives `S*_L = S*_R = S_M` and no double-star region. HLL
!<   is used instead, and `fallback` set, when a star state has non-positive density or pressure or the speeds are out
!<   of order (`S_L < S*_L <= S_M <= S*_R < S_R`).
!<
!< Without divergence control LLF and HLL take each state's own `B_n` (the `B_n` flux is zero, its jump dissipated),
!< HLLD the average. The equation of state is the ideal gas, `gamma` an argument.
!<
!< **GLM and EGLM** (step 5.4): the linear `(B_n, psi)` subsystem is solved exactly at the face around any frame solver.
!< Mixed GLM (Dedner et al. 2002, eq. 42): `B~_n = (B_nL + B_nR)/2 - (psi_R - psi_L)/(2 c_h)`,
!< `psi~ = (psi_L + psi_R)/2 - c_h (B_nR - B_nL)/2`; both states take `B~_n` (pressure kept, energy recomputed: `psi` is
!< not in the energy), the `B_n` flux is `psi~` and the `psi` flux `c_h^2 B~_n`. EGLM (Derigs et al. 2018), the
!< subsystem in B units, `B~_n = (B_nL + B_nR)/2 - (psi_R - psi_L)/2`, `psi~ = (psi_L + psi_R)/2 - (B_nR - B_nL)/2`; the
!< solvers see the MHD states (energy without `psi^2 / 2`); the `B_n` flux is `c_h psi~`, the `psi` flux `c_h B~_n`, and
!< the energy flux gains `c_h psi~ B~_n` plus the advected cleaning energy `F_rho psi~^2 / (2 rho_up)`, `rho_up` the
!< upwind density of the sign of `F_rho` (Larrouturou 1991): the flux of two equal states is the physical flux.
!<
!< **Positivity backbone** (step 5.4): the first-order Lax-Friedrichs flux of the cell states,
!< `(f(qL) + f(qR)) / 2 - sigma (qR - qL) / 2`, each state with its own `B_n`, `sigma` Wu's speed (2018,
!< doi:10.1137/18M1168017, `ruth_mhd_speed_wu`) `max(s_L, s_R, |u~_n| + max(c_fL, c_fR)) + |B_L - B_R| / (sqrt(rho_L) +
!< sqrt(rho_R))`, `s = |u_n| + c_f`, `u~_n` the sqrt(rho)-weighted normal velocity (with EGLM at least `c_h`): with the
!< Godunov-Powell sources it keeps the first-order update admissible (Wu & Shu 2018, doi:10.1137/18M1168042), the
!< low-order flux of a positivity limiter.
use penf,                 only : I4P
use ruth_kind_parameters, only : R_P, RUTH_MHD_EPS_HLLD
use ruth_mhd,            only : ruth_mhd_conservative_to_auxiliary, ruth_mhd_eglm_conservative_to_auxiliary, &
                                ruth_mhd_eglm_flux, ruth_mhd_fast_speed, ruth_mhd_flux, ruth_mhd_frame_indexes, &
                                ruth_mhd_sum3
use ruth_parameters,     only : RUTH_IA_BX, RUTH_IA_BY, RUTH_IA_BZ, RUTH_IA_R, RUTH_IA_U, RUTH_IQ_PSI, RUTH_IQ_R, &
                                RUTH_IQ_RE, RUTH_NA_MHD, RUTH_NV_MHD, RUTH_NV_MHD_EGLM, RUTH_NV_MHD_GLM
implicit none
private
public :: ruth_mhd_llf, ruth_mhd_hll, ruth_mhd_hlld
public :: ruth_mhd_glm_llf, ruth_mhd_glm_hll, ruth_mhd_glm_hlld
public :: ruth_mhd_eglm_llf, ruth_mhd_eglm_hll, ruth_mhd_eglm_hlld
public :: ruth_mhd_backbone_flux, ruth_mhd_eglm_backbone_flux, ruth_mhd_speed_wu
public :: ruth_mhd_hlld_fan

contains
   pure subroutine ruth_mhd_llf(gamma, d, qL, qR, f)
   !< Compute the LLF flux of two states in direction `d` (MHD without divergence control, each state's own `B_n`).
   real(R_P),    intent(in)  :: gamma      !< Specific heats ratio.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)  !< Flux.
   real(R_P)                 :: wL(RUTH_NV_MHD) !< Left frame primitive variables.
   real(R_P)                 :: wR(RUTH_NV_MHD) !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD) !< Frame flux.
   integer(I4P)              :: pv(RUTH_NV_MHD) !< State in the frame order of direction `d`.
   integer(I4P)              :: k          !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_frame_indexes(d=d, pv=pv)
   call frame_state(gamma=gamma, pv=pv, q=qL, bn=qL(pv(6)), w=wL, u=uL)
   call frame_state(gamma=gamma, pv=pv, q=qR, bn=qR(pv(6)), w=wR, u=uR)
   call frame_llf(gamma=gamma, wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   do k=1, RUTH_NV_MHD
      f(pv(k)) = fr(k)
   enddo
   endsubroutine ruth_mhd_llf

   pure subroutine ruth_mhd_hll(gamma, d, qL, qR, f)
   !< Compute the HLL flux of two states in direction `d` (MHD without divergence control, each state's own `B_n`).
   real(R_P),    intent(in)  :: gamma      !< Specific heats ratio.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)  !< Flux.
   real(R_P)                 :: wL(RUTH_NV_MHD) !< Left frame primitive variables.
   real(R_P)                 :: wR(RUTH_NV_MHD) !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD) !< Frame flux.
   integer(I4P)              :: pv(RUTH_NV_MHD) !< State in the frame order of direction `d`.
   integer(I4P)              :: k          !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_frame_indexes(d=d, pv=pv)
   call frame_state(gamma=gamma, pv=pv, q=qL, bn=qL(pv(6)), w=wL, u=uL)
   call frame_state(gamma=gamma, pv=pv, q=qR, bn=qR(pv(6)), w=wR, u=uR)
   call frame_hll(gamma=gamma, wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   do k=1, RUTH_NV_MHD
      f(pv(k)) = fr(k)
   enddo
   endsubroutine ruth_mhd_hll

   pure subroutine ruth_mhd_hlld(gamma, d, qL, qR, f, fallback)
   !< Compute the HLLD flux of two states in direction `d` (MHD without divergence control, `B_n` the average of the two
   !< states, its flux zero); `fallback` is set when HLL replaced HLLD.
   real(R_P),    intent(in)  :: gamma      !< Specific heats ratio.
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)  !< Flux.
   logical,      intent(out) :: fallback   !< HLL used instead of HLLD.
   real(R_P)                 :: wL(RUTH_NV_MHD) !< Left frame primitive variables.
   real(R_P)                 :: wR(RUTH_NV_MHD) !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD) !< Frame flux.
   real(R_P)                 :: bn         !< Face normal field.
   integer(I4P)              :: pv(RUTH_NV_MHD) !< State in the frame order of direction `d`.
   integer(I4P)              :: k          !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_frame_indexes(d=d, pv=pv)
   bn = 0.5_R_P * (qL(pv(6)) + qR(pv(6)))
   call frame_state(gamma=gamma, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(gamma=gamma, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_hlld(gamma=gamma, wL=wL, uL=uL, wR=wR, uR=uR, f=fr, fallback=fallback)
   do k=1, RUTH_NV_MHD
      f(pv(k)) = fr(k)
   enddo
   endsubroutine ruth_mhd_hlld

   pure subroutine ruth_mhd_hlld_fan(gamma, d, qL, qR, s, us, fallback)
   !< Return the HLLD wave fan of two states in direction `d` (MHD without divergence control, `B_n` the average of the
   !< two states, as `ruth_mhd_hlld`): the five wave speeds `s = (S_L, S*_L, S_M, S*_R, S_R)` and the four intermediate
   !< states `us(:,1:4) = (U*_L, U**_L, U**_R, U*_R)`, in the state layout of `qL`. `fallback` is set when
   !< `ruth_mhd_hlld` falls back to HLL (an inadmissible star state, the speeds out of order): `s` and `us` are then
   !< undefined.
   !<
   !< A diagnostic, for tests: the fan's jump conditions and its integral, `sum_k (s(k+1) - s(k)) us(:,k) =
   !< S_R U_R - S_L U_L - (F_R - F_L)` (Miyoshi & Kusano 2005), which the flux alone cannot show (adam#176: a star energy
   !< that drops its `B_n (u.B - u*.B*)` term still gives an exact flux on every isolated discontinuity). The states come
   !< from the pieces `ruth_mhd_hlld` uses (`frame_speeds`, `hlld_star`, `double_star`); the speeds, the contact and the
   !< double-star states repeat `frame_hlld`'s formulas, and RUTH's tests check that the flux rebuilt from this fan
   !< equals `ruth_mhd_hlld`'s. Not called by any solver, no device directive.
   real(R_P),    intent(in)  :: gamma               !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                   !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD)     !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD)     !< Right state.
   real(R_P),    intent(out) :: s(5)                !< Wave speeds S_L, S*_L, S_M, S*_R, S_R.
   real(R_P),    intent(out) :: us(RUTH_NV_MHD,4)   !< Intermediate states U*_L, U**_L, U**_R, U*_R.
   logical,      intent(out) :: fallback            !< HLL used instead of HLLD: s and us undefined.
   real(R_P)                 :: wL(RUTH_NV_MHD), wR(RUTH_NV_MHD) !< Frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD), uR(RUTH_NV_MHD) !< Frame conservative variables.
   real(R_P)                 :: fus(RUTH_NV_MHD,4)  !< Intermediate states in the frame order.
   real(R_P)                 :: bn                  !< Face normal field.
   real(R_P)                 :: ptL, ptR, pts       !< Total pressures: sides and star.
   real(R_P)                 :: dL, dR, den         !< S - u_n of the sides, the denominator of S_M and p*_T.
   real(R_P)                 :: sqL, sqR, sg        !< Square roots of the star densities, sign(B_n).
   real(R_P)                 :: vss(2), bss(2)      !< Double-star tangential velocity and field.
   real(R_P)                 :: ubs, ubss           !< u.B of a star and of the double-star state.
   logical                   :: okL, okR            !< Admissible star states.
   integer(I4P)              :: pv(RUTH_NV_MHD)     !< State in the frame order of direction `d`.
   integer(I4P)              :: j, k                !< Counters.

   call ruth_mhd_frame_indexes(d=d, pv=pv)
   bn = 0.5_R_P * (qL(pv(6)) + qR(pv(6)))
   call frame_state(gamma=gamma, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(gamma=gamma, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_speeds(gamma=gamma, wL=wL, wR=wR, sL=s(1), sR=s(5))
   s(2:4) = 0._R_P
   us = 0._R_P
   ptL = wL(5) + 0.5_R_P * ruth_mhd_sum3(wL(6)**2, wL(7)**2, wL(8)**2)
   ptR = wR(5) + 0.5_R_P * ruth_mhd_sum3(wR(6)**2, wR(7)**2, wR(8)**2)
   dL  = s(1) - wL(2)
   dR  = s(5) - wR(2)
   den = dR * wR(1) - dL * wL(1)
   s(3) = (dR * wR(1) * wR(2) - dL * wL(1) * wL(2) + (ptL - ptR)) / den
   pts  = (dR * wR(1) * ptL - dL * wL(1) * ptR + wL(1) * wR(1) * (dR * dL) * (wR(2) - wL(2))) / den
   call hlld_star(s=s(1), sM=s(3), pts=pts, w=wL, u=uL, us=fus(:,1), ok=okL)
   call hlld_star(s=s(5), sM=s(3), pts=pts, w=wR, u=uR, us=fus(:,4), ok=okR)
   fallback = .not.(okL .and. okR)
   if (fallback) return
   s(2) = s(3) - abs(wL(6)) / sqrt(fus(1,1))
   s(4) = s(3) + abs(wL(6)) / sqrt(fus(1,4))
   fallback = .not.(s(1) < s(2) .and. s(2) <= s(3) .and. s(3) <= s(4) .and. s(4) < s(5))
   if (fallback) return
   sqL = sqrt(fus(1,1))
   sqR = sqrt(fus(1,4))
   sg  = sign(1._R_P, wL(6))
   do k=1, 2
      vss(k) = (sqL * fus(2+k,1) / fus(1,1) + sqR * fus(2+k,4) / fus(1,4) + (fus(6+k,4) - fus(6+k,1)) * sg) / (sqL + sqR)
      bss(k) = (sqL * fus(6+k,4) + sqR * fus(6+k,1) + sqL * sqR * (fus(2+k,4) / fus(1,4) - fus(2+k,1) / fus(1,1)) * sg) / &
               (sqL + sqR)
   enddo
   ubss = ruth_mhd_sum3(s(3) * wL(6), vss(1) * bss(1), vss(2) * bss(2))
   ubs = ruth_mhd_sum3(s(3) * wL(6), fus(3,1) / fus(1,1) * fus(7,1), fus(4,1) / fus(1,1) * fus(8,1))
   call double_star(us=fus(:,1), vss=vss, bss=bss, e=fus(5,1) - sqL * (ubs - ubss) * sg, uss=fus(:,2))
   ubs = ruth_mhd_sum3(s(3) * wL(6), fus(3,4) / fus(1,4) * fus(7,4), fus(4,4) / fus(1,4) * fus(8,4))
   call double_star(us=fus(:,4), vss=vss, bss=bss, e=fus(5,4) + sqR * (ubs - ubss) * sg, uss=fus(:,3))
   do j=1, 4
      do k=1, RUTH_NV_MHD
         us(pv(k),j) = fus(k,j)
      enddo
   enddo
   endsubroutine ruth_mhd_hlld_fan

   pure subroutine frame_state(gamma, pv, q, bn, w, u)
   !< Compute the frame primitive and conservative variables of a state whose normal field is set to `bn`: the pressure
   !< of the state is kept, the energy recomputed with `bn` (`q` may be longer than `RUTH_NV_MHD`: its leading entries).
   real(R_P),    intent(in)  :: gamma      !< Specific heats ratio.
   integer(I4P), intent(in)  :: pv(RUTH_NV_MHD) !< State in the frame order.
   real(R_P),    intent(in)  :: q(RUTH_NV_MHD)  !< Conservative variables.
   real(R_P),    intent(in)  :: bn         !< Normal field of the frame state.
   real(R_P),    intent(out) :: w(RUTH_NV_MHD)  !< Frame primitive variables.
   real(R_P),    intent(out) :: u(RUTH_NV_MHD)  !< Frame conservative variables.
   real(R_P)                 :: ek         !< Squared velocity, |u|^2.
   !$acc routine seq
   !$omp declare target

   w(1) = q(RUTH_IQ_R)
   w(2) = q(pv(2)) / q(RUTH_IQ_R)
   w(3) = q(pv(3)) / q(RUTH_IQ_R)
   w(4) = q(pv(4)) / q(RUTH_IQ_R)
   ek   = ruth_mhd_sum3(w(2)**2, w(3)**2, w(4)**2)
   w(5) = (gamma - 1._R_P) * (q(RUTH_IQ_RE) - 0.5_R_P * q(RUTH_IQ_R) * ek - 0.5_R_P * ruth_mhd_sum3(q(pv(6))**2, &
      q(pv(7))**2, q(pv(8))**2))
   w(6) = bn
   w(7) = q(pv(7))
   w(8) = q(pv(8))
   u(1) = q(RUTH_IQ_R)
   u(2) = q(pv(2))
   u(3) = q(pv(3))
   u(4) = q(pv(4))
   u(5) = w(5) / (gamma - 1._R_P) + 0.5_R_P * q(RUTH_IQ_R) * ek + 0.5_R_P * ruth_mhd_sum3(bn**2, w(7)**2, w(8)**2)
   u(6) = bn
   u(7) = w(7)
   u(8) = w(8)
   endsubroutine frame_state

   pure function frame_fast_speed(gamma, w) result(cf)
   !< Return the fast magnetosonic speed along the frame normal (as `ruth_mhd_fast_speed`, from the frame primitive
   !< state).
   real(R_P), intent(in) :: gamma     !< Specific heats ratio.
   real(R_P), intent(in) :: w(RUTH_NV_MHD) !< Frame primitive variables.
   real(R_P)             :: cf        !< Fast magnetosonic speed.
   real(R_P)             :: a2        !< Squared sound speed.
   real(R_P)             :: b2        !< Squared Alfven speed, |B|^2 / rho.
   real(R_P)             :: bt2       !< Transverse part of b2.
   !$acc routine seq
   !$omp declare target

   a2  = gamma * w(5) / w(1)
   b2  = ruth_mhd_sum3(w(6)**2, w(7)**2, w(8)**2) / w(1)
   bt2 = max(b2 - w(6)**2 / w(1), 0._R_P)
   cf  = sqrt(0.5_R_P * (a2 + b2 + sqrt((a2 - b2)**2 + 4._R_P * a2 * bt2)))
   endfunction frame_fast_speed

   pure subroutine frame_flux(w, u, f)
   !< Compute the physical flux along the frame normal: `(rho u_n, rho u u_n + p_t n - B B_n, (E + p_t) u_n - (u.B) B_n,
   !< B u_n - u B_n)`, the `B_n` component zero.
   real(R_P), intent(in)  :: w(RUTH_NV_MHD) !< Frame primitive variables.
   real(R_P), intent(in)  :: u(RUTH_NV_MHD) !< Frame conservative variables.
   real(R_P), intent(out) :: f(RUTH_NV_MHD) !< Frame flux.
   real(R_P)              :: pt        !< Total pressure.
   real(R_P)              :: ub        !< u.B.
   !$acc routine seq
   !$omp declare target

   pt = w(5) + 0.5_R_P * ruth_mhd_sum3(w(6)**2, w(7)**2, w(8)**2)
   ub = ruth_mhd_sum3(w(2) * w(6), w(3) * w(7), w(4) * w(8))
   f(1) = u(1) * w(2)
   f(2) = u(2) * w(2) - w(6) * w(6) + pt
   f(3) = u(3) * w(2) - w(6) * w(7)
   f(4) = u(4) * w(2) - w(6) * w(8)
   f(5) = (u(5) + pt) * w(2) - ub * w(6)
   f(6) = 0._R_P
   f(7) = w(7) * w(2) - w(3) * w(6)
   f(8) = w(8) * w(2) - w(4) * w(6)
   endsubroutine frame_flux

   pure subroutine frame_speeds(gamma, wL, wR, sL, sR)
   !< Compute the outer wave speeds `S_L = min(u_nL, u_nR) - max(c_fL, c_fR)`, `S_R = max(u_nL, u_nR) + max(c_fL,
   !< c_fR)`.
   real(R_P), intent(in)  :: gamma      !< Specific heats ratio.
   real(R_P), intent(in)  :: wL(RUTH_NV_MHD) !< Left frame primitive variables.
   real(R_P), intent(in)  :: wR(RUTH_NV_MHD) !< Right frame primitive variables.
   real(R_P), intent(out) :: sL, sR     !< Outer wave speeds.
   real(R_P)              :: cf         !< Largest fast speed.
   !$acc routine seq
   !$omp declare target

   cf = max(frame_fast_speed(gamma=gamma, w=wL), frame_fast_speed(gamma=gamma, w=wR))
   sL = min(wL(2), wR(2)) - cf
   sR = max(wL(2), wR(2)) + cf
   endsubroutine frame_speeds

   pure subroutine frame_llf(gamma, wL, uL, wR, uR, f)
   !< Compute the LLF (Rusanov) flux in the frame, speed `max(|u_n| + c_f)` of the two states.
   real(R_P), intent(in)  :: gamma      !< Specific heats ratio.
   real(R_P), intent(in)  :: wL(RUTH_NV_MHD) !< Left frame primitive variables.
   real(R_P), intent(in)  :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P), intent(in)  :: wR(RUTH_NV_MHD) !< Right frame primitive variables.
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
   alpha = max(abs(wL(2)) + frame_fast_speed(gamma=gamma, w=wL), abs(wR(2)) + frame_fast_speed(gamma=gamma, w=wR))
   do k=1, RUTH_NV_MHD
      f(k) = 0.5_R_P * (fL(k) + fR(k)) - 0.5_R_P * alpha * (uR(k) - uL(k))
   enddo
   endsubroutine frame_llf

   pure subroutine frame_hll(gamma, wL, uL, wR, uR, f)
   !< Compute the HLL flux in the frame.
   real(R_P), intent(in)  :: gamma      !< Specific heats ratio.
   real(R_P), intent(in)  :: wL(RUTH_NV_MHD) !< Left frame primitive variables.
   real(R_P), intent(in)  :: uL(RUTH_NV_MHD) !< Left frame conservative variables.
   real(R_P), intent(in)  :: wR(RUTH_NV_MHD) !< Right frame primitive variables.
   real(R_P), intent(in)  :: uR(RUTH_NV_MHD) !< Right frame conservative variables.
   real(R_P), intent(out) :: f(RUTH_NV_MHD)  !< Frame flux.
   real(R_P)              :: fL(RUTH_NV_MHD) !< Left physical flux.
   real(R_P)              :: fR(RUTH_NV_MHD) !< Right physical flux.
   real(R_P)              :: sL, sR     !< Outer wave speeds.
   !$acc routine seq
   !$omp declare target

   call frame_flux(w=wL, u=uL, f=fL)
   call frame_flux(w=wR, u=uR, f=fR)
   call frame_speeds(gamma=gamma, wL=wL, wR=wR, sL=sL, sR=sR)
   call hll_select(sL=sL, sR=sR, uL=uL, uR=uR, fL=fL, fR=fR, f=f)
   endsubroutine frame_hll

   pure subroutine frame_hlld(gamma, wL, uL, wR, uR, f, fallback)
   !< Compute the HLLD flux in the frame (Miyoshi & Kusano 2005, section 5), `B_n = wL(6) = wR(6)`.
   real(R_P), intent(in)  :: gamma          !< Specific heats ratio.
   real(R_P), intent(in)  :: wL(RUTH_NV_MHD)     !< Left frame primitive variables.
   real(R_P), intent(in)  :: uL(RUTH_NV_MHD)     !< Left frame conservative variables.
   real(R_P), intent(in)  :: wR(RUTH_NV_MHD)     !< Right frame primitive variables.
   real(R_P), intent(in)  :: uR(RUTH_NV_MHD)     !< Right frame conservative variables.
   real(R_P), intent(out) :: f(RUTH_NV_MHD)      !< Frame flux.
   logical,   intent(out) :: fallback       !< HLL used instead of HLLD.
   real(R_P)              :: fL(RUTH_NV_MHD)     !< Left physical flux.
   real(R_P)              :: fR(RUTH_NV_MHD)     !< Right physical flux.
   real(R_P)              :: usL(RUTH_NV_MHD)    !< Left star state.
   real(R_P)              :: usR(RUTH_NV_MHD)    !< Right star state.
   real(R_P)              :: uss(RUTH_NV_MHD)    !< Double-star state of the side of the face.
   real(R_P)              :: sL, sR, sM     !< Outer and contact wave speeds.
   real(R_P)              :: ssL, ssR       !< Alfven wave speeds.
   real(R_P)              :: dL, dR         !< S - u_n of the two states.
   real(R_P)              :: den            !< Denominator of the contact speed and star pressure.
   real(R_P)              :: ptL, ptR       !< Total pressures.
   real(R_P)              :: pts            !< Star total pressure.
   real(R_P)              :: sqL, sqR       !< Square roots of the star densities.
   real(R_P)              :: sg             !< sign(B_n).
   real(R_P)              :: vss(2), bss(2) !< Double-star tangential velocity and field.
   real(R_P)              :: ubs, ubss      !< u.B of a star and of the double-star state.
   logical                :: okL, okR       !< Admissible star states.
   integer(I4P)           :: k              !< Counter.
   !$acc routine seq
   !$omp declare target

   call frame_flux(w=wL, u=uL, f=fL)
   call frame_flux(w=wR, u=uR, f=fR)
   call frame_speeds(gamma=gamma, wL=wL, wR=wR, sL=sL, sR=sR)
   fallback = .false.
   if (sL >= 0._R_P) then
      f = fL
      return
   elseif (sR <= 0._R_P) then
      f = fR
      return
   endif
   ptL = wL(5) + 0.5_R_P * ruth_mhd_sum3(wL(6)**2, wL(7)**2, wL(8)**2)
   ptR = wR(5) + 0.5_R_P * ruth_mhd_sum3(wR(6)**2, wR(7)**2, wR(8)**2)
   dL  = sL - wL(2)
   dR  = sR - wR(2)
   den = dR * wR(1) - dL * wL(1)
   ! grouped so that a face and its mirror image (L <-> R, normal components negated) round alike (ADAM issue #138): the
   ! pressure jump as one difference, the product of the two dS as one factor
   sM  = (dR * wR(1) * wR(2) - dL * wL(1) * wL(2) + (ptL - ptR)) / den
   pts = (dR * wR(1) * ptL - dL * wL(1) * ptR + wL(1) * wR(1) * (dR * dL) * (wR(2) - wL(2))) / den
   call hlld_star(s=sL, sM=sM, pts=pts, w=wL, u=uL, us=usL, ok=okL)
   call hlld_star(s=sR, sM=sM, pts=pts, w=wR, u=uR, us=usR, ok=okR)
   if (okL .and. okR) then
      ssL = sM - abs(wL(6)) / sqrt(usL(1))
      ssR = sM + abs(wL(6)) / sqrt(usR(1))
      if (.not.(sL < ssL .and. ssL <= sM .and. sM <= ssR .and. ssR < sR)) okL = .false.
   endif
   if (.not.(okL .and. okR)) then
      fallback = .true.
      call hll_select(sL=sL, sR=sR, uL=uL, uR=uR, fL=fL, fR=fR, f=f)
      return
   endif
   ! a face and its mirror image (L <-> R, the speeds negated) must take mirrored branches (ADAM issue #138): where the
   ! choice is a tie at zero (ssL = ssR = 0, i.e. B_n = 0 and S_M = 0; S_M = 0 between the double-star states) the two
   ! candidate fluxes agree in exact arithmetic, and their mean is taken, which is mirror-exact (-0 >= 0 would send the
   ! image to the same side). FLUME's `x == 0` is written `x <= 0 .and. x >= 0`: the same truth for every value (+-0 true,
   ! NaN false), no equality of reals (-Wcompare-reals)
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
      ! double-star states (reached only with B_n /= 0: B_n = 0 gives ssL = sM = ssR)
      sqL = sqrt(usL(1))
      sqR = sqrt(usR(1))
      sg  = sign(1._R_P, wL(6))
      do k=1, 2
         vss(k) = (sqL * usL(2+k) / usL(1) + sqR * usR(2+k) / usR(1) + (usR(6+k) - usL(6+k)) * sg) / (sqL + sqR)
         bss(k) = (sqL * usR(6+k) + sqR * usL(6+k) + sqL * sqR * (usR(2+k) / usR(1) - usL(2+k) / usL(1)) * sg) / &
                  (sqL + sqR)
      enddo
      ubss = ruth_mhd_sum3(sM * wL(6), vss(1) * bss(1), vss(2) * bss(2))
      if (sM >= 0._R_P) then
         ubs = ruth_mhd_sum3(sM * wL(6), usL(3) / usL(1) * usL(7), usL(4) / usL(1) * usL(8))
         call double_star(us=usL, vss=vss, bss=bss, e=usL(5) - sqL * (ubs - ubss) * sg, uss=uss)
         do k=1, RUTH_NV_MHD
            f(k) = fL(k) + sL * (usL(k) - uL(k)) + ssL * (uss(k) - usL(k))
         enddo
      endif
      if (sM <= 0._R_P) then
         ubs = ruth_mhd_sum3(sM * wL(6), usR(3) / usR(1) * usR(7), usR(4) / usR(1) * usR(8))
         call double_star(us=usR, vss=vss, bss=bss, e=usR(5) + sqR * (ubs - ubss) * sg, uss=uss)
         if (sM >= 0._R_P) then ! sM = 0, the tie: the mean of the two double-star fluxes (mirror-exact, see above)
            do k=1, RUTH_NV_MHD
               f(k) = 0.5_R_P * (f(k) + (fR(k) + sR * (usR(k) - uR(k)) + ssR * (uss(k) - usR(k))))
            enddo
         else
            do k=1, RUTH_NV_MHD
               f(k) = fR(k) + sR * (usR(k) - uR(k)) + ssR * (uss(k) - usR(k))
            enddo
         endif
      endif
   endif
   endsubroutine frame_hlld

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

   pure subroutine hlld_star(s, sM, pts, w, u, us, ok)
   !< Build the HLLD star state of a side (Miyoshi & Kusano 2005, eqs. 43-48); `ok` is false when its density or
   !< pressure (from its energy) is not positive. Near the degeneracy `rho d (s - S_M) = B_n^2` the outer transverse
   !< state is kept.
   real(R_P), intent(in)  :: s            !< Outer wave speed of the side.
   real(R_P), intent(in)  :: sM           !< Contact wave speed.
   real(R_P), intent(in)  :: pts          !< Star total pressure.
   real(R_P), intent(in)  :: w(RUTH_NV_MHD)    !< Frame primitive variables of the side.
   real(R_P), intent(in)  :: u(RUTH_NV_MHD)    !< Frame conservative variables of the side.
   real(R_P), intent(out) :: us(RUTH_NV_MHD)   !< Star state.
   logical,   intent(out) :: ok           !< Admissible star state.
   real(R_P)              :: d            !< s - u_n.
   real(R_P)              :: rs           !< Star density.
   real(R_P)              :: e            !< rho d (s - S_M) - B_n^2.
   real(R_P)              :: rdd          !< rho d (s - S_M).
   real(R_P)              :: vs(2), bs(2) !< Star tangential velocity and field.
   real(R_P)              :: pt           !< Total pressure of the side.
   real(R_P)              :: ub, ubs      !< u.B of the side and of the star state.
   integer(I4P)           :: k            !< Counter.
   !$acc routine seq
   !$omp declare target

   d   = s - w(2)
   rs  = w(1) * d / (s - sM)
   rdd = w(1) * d * (s - sM)
   e   = rdd - w(6)**2
   if (abs(e) <= RUTH_MHD_EPS_HLLD * (abs(rdd) + w(6)**2)) then
      do k=1, 2
         vs(k) = w(2+k)
         bs(k) = w(6+k)
      enddo
   else
      do k=1, 2
         vs(k) = w(2+k) - w(6) * w(6+k) * (sM - w(2)) / e
         bs(k) = w(6+k) * (w(1) * d**2 - w(6)**2) / e
      enddo
   endif
   pt  = w(5) + 0.5_R_P * ruth_mhd_sum3(w(6)**2, w(7)**2, w(8)**2)
   ub  = ruth_mhd_sum3(w(2) * w(6), w(3) * w(7), w(4) * w(8))
   ubs = ruth_mhd_sum3(sM * w(6), vs(1) * bs(1), vs(2) * bs(2))
   us(1) = rs
   us(2) = rs * sM
   us(3) = rs * vs(1)
   us(4) = rs * vs(2)
   us(5) = (d * u(5) - pt * w(2) + pts * sM + w(6) * (ub - ubs)) / (s - sM)
   us(6) = w(6)
   us(7) = bs(1)
   us(8) = bs(2)
   ! the pressure of the conservative star state (from its energy), not pts - |B*|^2/2: the two differ in the
   ! approximate solver, and the admissibility of the flux F + S (U* - U) depends on U*
   ok = rs > 0._R_P
   if (ok) ok = us(5) - 0.5_R_P * rs * ruth_mhd_sum3(sM**2, vs(1)**2, vs(2)**2) - &
                0.5_R_P * ruth_mhd_sum3(w(6)**2, bs(1)**2, bs(2)**2) > 0._R_P
   endsubroutine hlld_star

   pure subroutine double_star(us, vss, bss, e, uss)
   !< Build the HLLD double-star state of a side from its star state (density, normal velocity and `B_n` unchanged).
   real(R_P), intent(in)  :: us(RUTH_NV_MHD)  !< Star state of the side.
   real(R_P), intent(in)  :: vss(2)      !< Double-star tangential velocity.
   real(R_P), intent(in)  :: bss(2)      !< Double-star tangential field.
   real(R_P), intent(in)  :: e           !< Double-star energy.
   real(R_P), intent(out) :: uss(RUTH_NV_MHD) !< Double-star state.
   !$acc routine seq
   !$omp declare target

   uss(1) = us(1)
   uss(2) = us(2)
   uss(3) = us(1) * vss(1)
   uss(4) = us(1) * vss(2)
   uss(5) = e
   uss(6) = us(6)
   uss(7) = bss(1)
   uss(8) = bss(2)
   endsubroutine double_star

   pure subroutine ruth_mhd_glm_llf(ch, gamma, d, qL, qR, f)
   !< Compute the LLF flux of two states in direction `d` (MHD with GLM, the `(B_n, psi)` subsystem solved exactly).
   real(R_P),    intent(in)  :: ch             !< GLM cleaning speed.
   real(R_P),    intent(in)  :: gamma          !< Specific heats ratio.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)  !< Flux.
   real(R_P)                 :: wL(RUTH_NV_MHD)     !< Left frame primitive variables.
   real(R_P)                 :: wR(RUTH_NV_MHD)     !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)     !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)     !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)     !< Frame flux.
   real(R_P)                 :: bn, psi        !< Face normal field and GLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)     !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_frame_indexes(d=d, pv=pv)
   call glm_face_subsystem(ch=ch, bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, &
      psi=psi)
   call frame_state(gamma=gamma, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(gamma=gamma, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_llf(gamma=gamma, wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   call scatter_glm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, f=f)
   endsubroutine ruth_mhd_glm_llf

   pure subroutine ruth_mhd_glm_hll(ch, gamma, d, qL, qR, f)
   !< Compute the HLL flux of two states in direction `d` (MHD with GLM, the `(B_n, psi)` subsystem solved exactly).
   real(R_P),    intent(in)  :: ch             !< GLM cleaning speed.
   real(R_P),    intent(in)  :: gamma          !< Specific heats ratio.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)  !< Flux.
   real(R_P)                 :: wL(RUTH_NV_MHD)     !< Left frame primitive variables.
   real(R_P)                 :: wR(RUTH_NV_MHD)     !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)     !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)     !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)     !< Frame flux.
   real(R_P)                 :: bn, psi        !< Face normal field and GLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)     !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_frame_indexes(d=d, pv=pv)
   call glm_face_subsystem(ch=ch, bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, &
      psi=psi)
   call frame_state(gamma=gamma, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(gamma=gamma, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_hll(gamma=gamma, wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   call scatter_glm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, f=f)
   endsubroutine ruth_mhd_glm_hll

   pure subroutine ruth_mhd_glm_hlld(ch, gamma, d, qL, qR, f, fallback)
   !< Compute the HLLD flux of two states in direction `d` (MHD with GLM, the `(B_n, psi)` subsystem solved exactly);
   !< `fallback` is set when HLL replaced HLLD.
   real(R_P),    intent(in)  :: ch             !< GLM cleaning speed.
   real(R_P),    intent(in)  :: gamma          !< Specific heats ratio.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)  !< Flux.
   logical,      intent(out) :: fallback       !< HLL used instead of HLLD.
   real(R_P)                 :: wL(RUTH_NV_MHD)     !< Left frame primitive variables.
   real(R_P)                 :: wR(RUTH_NV_MHD)     !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)     !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)     !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)     !< Frame flux.
   real(R_P)                 :: bn, psi        !< Face normal field and GLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)     !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_frame_indexes(d=d, pv=pv)
   call glm_face_subsystem(ch=ch, bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, &
      psi=psi)
   call frame_state(gamma=gamma, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(gamma=gamma, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_hlld(gamma=gamma, wL=wL, uL=uL, wR=wR, uR=uR, f=fr, fallback=fallback)
   call scatter_glm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, f=f)
   endsubroutine ruth_mhd_glm_hlld

   pure subroutine ruth_mhd_eglm_llf(ch, gamma, d, qL, qR, f)
   !< Compute the LLF flux of two states in direction `d` (MHD with EGLM, the `(B_n, psi)` subsystem solved exactly).
   real(R_P),    intent(in)  :: ch              !< GLM cleaning speed.
   real(R_P),    intent(in)  :: gamma           !< Specific heats ratio.
   integer(I4P), intent(in)  :: d               !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_EGLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_EGLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_EGLM)  !< Flux.
   real(R_P)                 :: wL(RUTH_NV_MHD)      !< Left frame primitive variables.
   real(R_P)                 :: wR(RUTH_NV_MHD)      !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)      !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)      !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)      !< Frame flux.
   real(R_P)                 :: bn, psi         !< Face normal field and EGLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)      !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_frame_indexes(d=d, pv=pv)
   call eglm_face_subsystem(bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, psi=psi)
   call eglm_frame_state(gamma=gamma, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call eglm_frame_state(gamma=gamma, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_llf(gamma=gamma, wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   call scatter_eglm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, rhoL=qL(RUTH_IQ_R), rhoR=qR(RUTH_IQ_R), f=f)
   endsubroutine ruth_mhd_eglm_llf

   pure subroutine ruth_mhd_eglm_hll(ch, gamma, d, qL, qR, f)
   !< Compute the HLL flux of two states in direction `d` (MHD with EGLM, the `(B_n, psi)` subsystem solved exactly).
   real(R_P),    intent(in)  :: ch              !< GLM cleaning speed.
   real(R_P),    intent(in)  :: gamma           !< Specific heats ratio.
   integer(I4P), intent(in)  :: d               !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_EGLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_EGLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_EGLM)  !< Flux.
   real(R_P)                 :: wL(RUTH_NV_MHD)      !< Left frame primitive variables.
   real(R_P)                 :: wR(RUTH_NV_MHD)      !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)      !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)      !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)      !< Frame flux.
   real(R_P)                 :: bn, psi         !< Face normal field and EGLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)      !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_frame_indexes(d=d, pv=pv)
   call eglm_face_subsystem(bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, psi=psi)
   call eglm_frame_state(gamma=gamma, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call eglm_frame_state(gamma=gamma, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_hll(gamma=gamma, wL=wL, uL=uL, wR=wR, uR=uR, f=fr)
   call scatter_eglm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, rhoL=qL(RUTH_IQ_R), rhoR=qR(RUTH_IQ_R), f=f)
   endsubroutine ruth_mhd_eglm_hll

   pure subroutine ruth_mhd_eglm_hlld(ch, gamma, d, qL, qR, f, fallback)
   !< Compute the HLLD flux of two states in direction `d` (MHD with EGLM, the `(B_n, psi)` subsystem solved exactly);
   !< `fallback` is set when HLL replaced HLLD.
   real(R_P),    intent(in)  :: ch              !< GLM cleaning speed.
   real(R_P),    intent(in)  :: gamma           !< Specific heats ratio.
   integer(I4P), intent(in)  :: d               !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_EGLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_EGLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_EGLM)  !< Flux.
   logical,      intent(out) :: fallback        !< HLL used instead of HLLD.
   real(R_P)                 :: wL(RUTH_NV_MHD)      !< Left frame primitive variables.
   real(R_P)                 :: wR(RUTH_NV_MHD)      !< Right frame primitive variables.
   real(R_P)                 :: uL(RUTH_NV_MHD)      !< Left frame conservative variables.
   real(R_P)                 :: uR(RUTH_NV_MHD)      !< Right frame conservative variables.
   real(R_P)                 :: fr(RUTH_NV_MHD)      !< Frame flux.
   real(R_P)                 :: bn, psi         !< Face normal field and EGLM scalar.
   integer(I4P)              :: pv(RUTH_NV_MHD)      !< State in the frame order of direction `d`.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_frame_indexes(d=d, pv=pv)
   call eglm_face_subsystem(bnL=qL(pv(6)), bnR=qR(pv(6)), psiL=qL(RUTH_IQ_PSI), psiR=qR(RUTH_IQ_PSI), bn=bn, psi=psi)
   call eglm_frame_state(gamma=gamma, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call eglm_frame_state(gamma=gamma, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_hlld(gamma=gamma, wL=wL, uL=uL, wR=wR, uR=uR, f=fr, fallback=fallback)
   call scatter_eglm_flux(ch=ch, pv=pv, fr=fr, bn=bn, psi=psi, rhoL=qL(RUTH_IQ_R), rhoR=qR(RUTH_IQ_R), f=f)
   endsubroutine ruth_mhd_eglm_hlld

   pure subroutine ruth_mhd_backbone_flux(gamma, d, qL, qR, f)
   !< Compute the positivity backbone flux of two states in direction `d` (MHD without divergence control): the
   !< Lax-Friedrichs flux with the Wu speed.
   real(R_P),    intent(in)  :: gamma          !< Specific heats ratio.
   integer(I4P), intent(in)  :: d              !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD)     !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD)     !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)      !< Flux.
   real(R_P)                 :: qaL(RUTH_NA_MHD) !< Left auxiliary variables.
   real(R_P)                 :: qaR(RUTH_NA_MHD) !< Right auxiliary variables.
   real(R_P)                 :: fL(RUTH_NV_MHD)     !< Left physical flux.
   real(R_P)                 :: fR(RUTH_NV_MHD)     !< Right physical flux.
   real(R_P)                 :: sigma          !< Lax-Friedrichs speed.
   integer(I4P)              :: v              !< Counter.
   !$acc routine seq
   !$omp declare target

   ! the gas constant only sets the temperature, which the flux does not use
   call ruth_mhd_conservative_to_auxiliary(gamma=gamma, R=1._R_P, q=qL, qa=qaL)
   call ruth_mhd_conservative_to_auxiliary(gamma=gamma, R=1._R_P, q=qR, qa=qaR)
   call ruth_mhd_flux(d=d, q=qL, qa=qaL, f=fL)
   call ruth_mhd_flux(d=d, q=qR, qa=qaR, f=fR)
   sigma = ruth_mhd_speed_wu(d=d, qaL=qaL, qaR=qaR)
   do v=1, RUTH_NV_MHD
      f(v) = 0.5_R_P * (fL(v) + fR(v)) - 0.5_R_P * sigma * (qR(v) - qL(v))
   enddo
   endsubroutine ruth_mhd_backbone_flux

   pure subroutine ruth_mhd_eglm_backbone_flux(ch, gamma, d, qL, qR, f)
   !< Compute the positivity backbone flux of two states in direction `d` (MHD with EGLM): the Lax-Friedrichs flux of
   !< the
   !< EGLM physical fluxes with the Wu speed, at least `c_h`.
   real(R_P),    intent(in)  :: ch              !< GLM cleaning speed.
   real(R_P),    intent(in)  :: gamma           !< Specific heats ratio.
   integer(I4P), intent(in)  :: d               !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_EGLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_EGLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_EGLM)  !< Flux.
   real(R_P)                 :: qaL(RUTH_NA_MHD) !< Left auxiliary variables.
   real(R_P)                 :: qaR(RUTH_NA_MHD) !< Right auxiliary variables.
   real(R_P)                 :: fL(RUTH_NV_MHD_EGLM) !< Left physical flux.
   real(R_P)                 :: fR(RUTH_NV_MHD_EGLM) !< Right physical flux.
   real(R_P)                 :: sigma           !< Lax-Friedrichs speed.
   integer(I4P)              :: v               !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_mhd_eglm_conservative_to_auxiliary(gamma=gamma, R=1._R_P, q=qL, qa=qaL)
   call ruth_mhd_eglm_conservative_to_auxiliary(gamma=gamma, R=1._R_P, q=qR, qa=qaR)
   call ruth_mhd_eglm_flux(ch=ch, d=d, q=qL, qa=qaL, f=fL)
   call ruth_mhd_eglm_flux(ch=ch, d=d, q=qR, qa=qaR, f=fR)
   sigma = max(ruth_mhd_speed_wu(d=d, qaL=qaL, qaR=qaR), ch)
   do v=1, RUTH_NV_MHD_EGLM
      f(v) = 0.5_R_P * (fL(v) + fR(v)) - 0.5_R_P * sigma * (qR(v) - qL(v))
   enddo
   endsubroutine ruth_mhd_eglm_backbone_flux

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

   pure subroutine eglm_face_subsystem(bnL, bnR, psiL, psiR, bn, psi)
   !< Solve the linear `(B_n, psi)` subsystem of EGLM (flux `c_h (psi, B_n)`, `psi` in B units) exactly at the face:
   !< the characteristic fields `B_n + psi` (speed `+c_h`, from the left) and `B_n - psi` (`-c_h`, from the right).
   real(R_P), intent(in)  :: bnL, bnR   !< Normal fields of the two states.
   real(R_P), intent(in)  :: psiL, psiR !< EGLM scalars of the two states.
   real(R_P), intent(out) :: bn, psi    !< Face normal field and EGLM scalar.
   !$acc routine seq
   !$omp declare target

   bn  = 0.5_R_P * (bnL + bnR) - 0.5_R_P * (psiR - psiL)
   psi = 0.5_R_P * (psiL + psiR) - 0.5_R_P * (bnR - bnL)
   endsubroutine eglm_face_subsystem

   pure subroutine eglm_frame_state(gamma, pv, q, bn, w, u)
   !< Compute the frame primitive and conservative variables of an EGLM state whose normal field is set to `bn`: the
   !< MHD state, the energy without the cleaning energy `psi^2 / 2` (as `frame_state`).
   real(R_P),    intent(in)  :: gamma           !< Specific heats ratio.
   integer(I4P), intent(in)  :: pv(RUTH_NV_MHD)      !< State in the frame order.
   real(R_P),    intent(in)  :: q(RUTH_NV_MHD_EGLM)  !< Conservative variables.
   real(R_P),    intent(in)  :: bn              !< Normal field of the frame state.
   real(R_P),    intent(out) :: w(RUTH_NV_MHD)       !< Frame primitive variables.
   real(R_P),    intent(out) :: u(RUTH_NV_MHD)       !< Frame conservative variables.
   real(R_P)                 :: q8(RUTH_NV_MHD)      !< MHD state.
   !$acc routine seq
   !$omp declare target

   q8 = q(1:RUTH_NV_MHD)
   q8(RUTH_IQ_RE) = q(RUTH_IQ_RE) - 0.5_R_P * q(RUTH_IQ_PSI)**2
   call frame_state(gamma=gamma, pv=pv, q=q8, bn=bn, w=w, u=u)
   endsubroutine eglm_frame_state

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

   pure subroutine scatter_eglm_flux(ch, pv, fr, bn, psi, rhoL, rhoR, f)
   !< Return the EGLM face flux in the global order: the frame flux scattered, the `B_n` flux `c_h psi~`, the `psi`
   !< flux `c_h B~_n`, the energy flux plus `c_h psi~ B~_n` and the cleaning energy carried by the mass flux,
   !< `F_rho psi~^2 / (2 rho_up)`, `rho_up` the density of the side the mass flows from.
   real(R_P),    intent(in)  :: ch             !< GLM cleaning speed.
   integer(I4P), intent(in)  :: pv(RUTH_NV_MHD)     !< State in the frame order.
   real(R_P),    intent(in)  :: fr(RUTH_NV_MHD)     !< Frame flux.
   real(R_P),    intent(in)  :: bn, psi        !< Face normal field and EGLM scalar.
   real(R_P),    intent(in)  :: rhoL, rhoR     !< Densities of the two states.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_EGLM) !< Flux.
   real(R_P)                 :: rho_up         !< Upwind density.
   integer(I4P)              :: k              !< Counter.
   !$acc routine seq
   !$omp declare target

   do k=1, RUTH_NV_MHD
      f(pv(k)) = fr(k)
   enddo
   rho_up = merge(rhoL, rhoR, fr(1) >= 0._R_P)
   f(pv(6))  = ch * psi
   f(RUTH_IQ_PSI) = ch * bn
   f(RUTH_IQ_RE)  = f(RUTH_IQ_RE) + ch * psi * bn + fr(1) * (0.5_R_P * psi**2 / rho_up)
   endsubroutine scatter_eglm_flux

   pure function ruth_mhd_speed_wu(d, qaL, qaR) result(sigma)
   !< Return the Wu (2018) Lax-Friedrichs speed of two states in direction `d` (see the module header).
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
   cfL = ruth_mhd_fast_speed(d=d, qa=qaL)
   cfR = ruth_mhd_fast_speed(d=d, qa=qaR)
   un  = (srL * qaL(RUTH_IA_U+d-1) + srR * qaR(RUTH_IA_U+d-1)) / (srL + srR)
   sigma = max(abs(qaL(RUTH_IA_U+d-1)) + cfL, abs(qaR(RUTH_IA_U+d-1)) + cfR, abs(un) + max(cfL, cfR)) + &
           sqrt(ruth_mhd_sum3((qaL(RUTH_IA_BX) - qaR(RUTH_IA_BX))**2, (qaL(RUTH_IA_BY) - qaR(RUTH_IA_BY))**2, &
              (qaL(RUTH_IA_BZ) - qaR(RUTH_IA_BZ))**2)) / &
           (srL + srR)
   endfunction ruth_mhd_speed_wu

endmodule ruth_mhd_solvers
