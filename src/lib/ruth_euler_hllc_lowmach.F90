!< RUTH, low-Mach corrections of the ideal-gas HLLC flux: Thornber et al.'s and Chen et al.'s (plan #1, step 6.3).
module ruth_euler_hllc_lowmach
!< RUTH, low-Mach corrections of the ideal-gas HLLC flux: Thornber et al.'s and Chen et al.'s (plan #1, step 6.3).
!<
!< A Godunov-type flux dissipates normal momentum like `rho a |Delta u|`, where the physical flux varies like
!< `rho u |Delta u|`: its dissipation swamps the flow as the Mach number goes to zero (wiki
!< `high-order-capturing-schemes/methods/low-mach-number-fluxes`). Both corrections scale that dissipation by the local
!< Mach number `z = min(1, max(|v_L|/a_L, |v_R|/a_R))`, so they leave HLLC unchanged for `z = 1`. Their formulas are
!< taken from Wilfong et al. (2026, Comput. Phys. Commun., section 4.2.4, the MFC 5.0 implementation; wiki
!< `weno-teno/definitions/numerical-dissipation`), the primary papers not being compiled in the wiki:
!<
!< * `ruth_euler_hllc_thornber` (Thornber, Mosedale, Drikakis, Youngs & Williams 2008, J. Comput. Phys. 227, 4873):
!<   the two velocities are replaced by `v*_L = (v_L + v_R)/2 + z (v_L - v_R)/2`, `v*_R = (v_L + v_R)/2 + z (v_R -
!<   v_L)/2` before the solver, density and pressure kept, the total energy recomputed; then HLLC (RUTH's, with
!<   Einfeldt's and Batten's speeds). All three velocity components are corrected and `|v|` is the velocity magnitude,
!<   the original's choice as Kokkinakis & Drikakis (2025) describe it; Wilfong et al. write the normal component;
!< * `ruth_euler_hllc_apc` (Chen, Li, Li, Yuan & Gao 2022, J. Comput. Phys. 456, 111027): the anti-dissipation
!<   pressure correction. With `p_d = rho_L rho_R (S_L - u_L)(S_R - u_R)(u_R - u_L) / (rho_R (S_R - u_R) - rho_L (S_L -
!<   u_L))` (normal velocities), the star fluxes gain `(z - 1) p_d` in the normal momentum and `(z - 1) p_d S_M` in the
!<   energy, `S_M` the contact speed; the outer fluxes are HLLC's.
!<
!< Neither correction is tested on shocks in its sources, nor here (`docs/reference/low-mach.md`). The width is a dummy
!< (`5 <= nv <= RUTH_NV_MAX`); every routine is `pure`, `!$acc routine seq` and `!$omp declare target`.
use penf,                 only : I4P
use ruth_euler,           only : ruth_euler_conservative_to_auxiliary
use ruth_euler_solvers,   only : ruth_euler_hllc, ruth_euler_hllc_waves
use ruth_kind_parameters, only : R_P
use ruth_parameters,      only : RUTH_IA_A, RUTH_IA_P, RUTH_IA_U, RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_NA_MAX, &
                                 RUTH_NV_MAX
implicit none
private
public :: ruth_euler_hllc_thornber, ruth_euler_hllc_apc

contains
   pure subroutine ruth_euler_hllc_thornber(nv, gamma, d, qL, qR, f)
   !< HLLC of the two states with Thornber et al.'s low-Mach velocity correction.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P)                 :: qaL(RUTH_NA_MAX), qaR(RUTH_NA_MAX) !< Auxiliary states.
   real(R_P)                 :: mL(RUTH_NV_MAX), mR(RUTH_NV_MAX)   !< Corrected states.
   real(R_P)                 :: z                                  !< Local Mach number.
   real(R_P)                 :: vL, vR, vm, vd                     !< A velocity component: sides, mean, half jump.
   integer(I4P)              :: c                                  !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:nv+3))
   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:nv+3))
   z = local_mach(qaL, qaR)
   mL(1:nv) = qL
   mR(1:nv) = qR
   do c=0, 2
      vL = qaL(RUTH_IA_U+c)
      vR = qaR(RUTH_IA_U+c)
      vm = 0.5_R_P * (vL + vR)
      vd = 0.5_R_P * z * (vL - vR)
      mL(RUTH_IQ_RU+c) = qL(RUTH_IQ_R) * (vm + vd)
      mR(RUTH_IQ_RU+c) = qR(RUTH_IQ_R) * (vm - vd)
   enddo
   mL(RUTH_IQ_RE) = qaL(RUTH_IA_P) / (gamma - 1._R_P) + 0.5_R_P * (mL(RUTH_IQ_RU)**2 + mL(RUTH_IQ_RU+1)**2 + &
                                                                    mL(RUTH_IQ_RU+2)**2) / qL(RUTH_IQ_R)
   mR(RUTH_IQ_RE) = qaR(RUTH_IA_P) / (gamma - 1._R_P) + 0.5_R_P * (mR(RUTH_IQ_RU)**2 + mR(RUTH_IQ_RU+1)**2 + &
                                                                    mR(RUTH_IQ_RU+2)**2) / qR(RUTH_IQ_R)
   call ruth_euler_hllc(nv=nv, gamma=gamma, d=d, qL=mL(1:nv), qR=mR(1:nv), f=f)
   endsubroutine ruth_euler_hllc_thornber

   pure subroutine ruth_euler_hllc_apc(nv, gamma, d, qL, qR, f)
   !< HLLC of the two states with Chen et al.'s anti-dissipation pressure correction.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P)                 :: qaL(RUTH_NA_MAX), qaR(RUTH_NA_MAX) !< Auxiliary states.
   real(R_P)                 :: sL, sR, sM  !< Outer and contact speeds.
   real(R_P)                 :: uL, uR      !< Normal velocities.
   real(R_P)                 :: pd          !< Chen et al.'s pressure-dissipation term.
   real(R_P)                 :: z           !< Local Mach number.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_hllc_waves(nv=nv, gamma=gamma, d=d, qL=qL, qR=qR, f=f, sL=sL, sR=sR, sM=sM)
   if (.not.(sL < 0._R_P .and. sR > 0._R_P)) return ! an outer flux: HLLC's
   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:nv+3))
   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:nv+3))
   z = local_mach(qaL, qaR)
   uL = qaL(RUTH_IA_U+d-1)
   uR = qaR(RUTH_IA_U+d-1)
   pd = qL(RUTH_IQ_R) * qR(RUTH_IQ_R) * (sL - uL) * (sR - uR) * (uR - uL) / &
        (qR(RUTH_IQ_R) * (sR - uR) - qL(RUTH_IQ_R) * (sL - uL))
   f(RUTH_IQ_RU+d-1) = f(RUTH_IQ_RU+d-1) + (z - 1._R_P) * pd
   f(RUTH_IQ_RE)     = f(RUTH_IQ_RE) + (z - 1._R_P) * pd * sM
   endsubroutine ruth_euler_hllc_apc

   ! private procedures
   pure function local_mach(qaL, qaR) result(z)
   !< `min(1, max(|v_L|/a_L, |v_R|/a_R))`, `|v|` the velocity magnitude.
   real(R_P), intent(in) :: qaL(RUTH_NA_MAX), qaR(RUTH_NA_MAX) !< Auxiliary states (the Euler part read).
   real(R_P)             :: z              !< Local Mach number.
   !$acc routine seq
   !$omp declare target

   z = min(1._R_P, max(sqrt(qaL(RUTH_IA_U)**2 + qaL(RUTH_IA_U+1)**2 + qaL(RUTH_IA_U+2)**2) / qaL(RUTH_IA_A), &
                       sqrt(qaR(RUTH_IA_U)**2 + qaR(RUTH_IA_U+1)**2 + qaR(RUTH_IA_U+2)**2) / qaR(RUTH_IA_A)))
   endfunction local_mach
endmodule ruth_euler_hllc_lowmach
