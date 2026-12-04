!< RUTH, the HLLEM flux of the ideal-gas Euler equations (plan #1, step 6.1).
module ruth_euler_solver_hllem
!< RUTH, the HLLEM flux of the ideal-gas Euler equations (plan #1, step 6.1).
!<
!< Einfeldt's HLLEM (Einfeldt 1988) in the form of Dumbser & Balsara (2016, J. Comput. Phys. 304, 275, section 2.2,
!< eqs. 26-30), as compiled in the wiki page `high-order-capturing-schemes/methods/hllem-riemann-solver`: the HLL flux
!< with the speeds clipped at zero, `S_L^- = min(S_L, 0)`, `S_R^+ = max(S_R, 0)`, minus an anti-diffusive term on the
!< intermediate fields `p` (the contact, the two shear waves and the advected components: every linearly degenerate
!< field, all moving with `u_n`):
!<
!< `F = (S_R^+ f_L - S_L^- f_R)/(S_R^+ - S_L^-) + c (q_R - q_L) - c sum_p delta_p r_p (l_p . (q_R - q_L))`,
!< `c = S_L^- S_R^+ / (S_R^+ - S_L^-)`, `delta_p = 1 - min(lambda_p, 0)/S_L^- - max(lambda_p, 0)/S_R^+`,
!<
!< the eigenvalues `lambda_p` and eigenvectors `l_p`, `r_p` at the Roe average. `delta_p` is the bound Einfeldt's
!< stability condition allows: each intermediate field then gets Roe's upwind dissipation `|lambda_p|`, so the flux is
!< exact on an isolated contact or shear wave, and equals Roe's flux when the outer speeds are the Roe average's
!< `u_n -+ a` (Xie et al. 2021, section 3.3.1, as compiled on the same wiki page). The outer speeds of the entry point
!< are Einfeldt's on the Roe average (`ruth_euler_speeds_einfeldt`), as RUTH's HLL and HLLC.
!<
!< This is not ADAM's `compute_riemann_euler_hllem` (`lib/common`, never called): that routine assigns arrays of
!< different shapes, builds wrong left eigenvectors and evaluates them with Einfeldt's `d~` instead of the Roe sound
!< speed (defects G, H of `notes/adam-riemann-audit.md`); nothing in ADAM tests it. HLLEM resolves the contact and
!< shear waves, so it is unstable at strong grid-aligned shocks like HLLC (the wiki page's shock-instability section).
!<
!< The width is a dummy (`5 <= nv <= RUTH_NV_MAX`), the locals sized by RUTH_NV_MAX: there is no FLUME kernel to match
!< (decision D3's per-width instances answer a performance gate against FLUME). Every routine is `pure`,
!< `!$acc routine seq` and `!$omp declare target`.
use penf,                 only : I4P
use ruth_euler,           only : ruth_euler_conservative_to_auxiliary, ruth_euler_eigenvalues, ruth_euler_eigenvectors, &
                                 ruth_euler_flux, ruth_euler_roe_average
use ruth_euler_speeds,    only : ruth_euler_speeds_einfeldt
use ruth_kind_parameters, only : R_P
use ruth_parameters,      only : RUTH_NA_MAX, RUTH_NV_EULER, RUTH_NV_MAX
implicit none
private
public :: ruth_euler_hllem, ruth_euler_hllem_speeds

contains
   pure subroutine ruth_euler_hllem(nv, gamma, d, qL, qR, f)
   !< The HLLEM flux of two ideal-gas states with Einfeldt's outer speeds.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P)                 :: qaL(RUTH_NA_MAX), qaR(RUTH_NA_MAX) !< Auxiliary states.
   real(R_P)                 :: sL, sR      !< Outer speeds.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:nv+3))
   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:nv+3))
   call ruth_euler_speeds_einfeldt(nv=nv, gamma=gamma, d=d, qaL=qaL(1:nv+3), qaR=qaR(1:nv+3), sL=sL, sR=sR)
   call ruth_euler_hllem_speeds(nv=nv, gamma=gamma, d=d, qL=qL, qaL=qaL(1:nv+3), qR=qR, qaR=qaR(1:nv+3), sL=sL, sR=sR, &
                                f=f)
   endsubroutine ruth_euler_hllem

   pure subroutine ruth_euler_hllem_speeds(nv, gamma, d, qL, qaL, qR, qaR, sL, sR, f)
   !< The HLLEM flux for the given outer speeds (`gamma` for the eigenvectors at the Roe average).
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qaL(nv+3)   !< Left auxiliary state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(in)  :: qaR(nv+3)   !< Right auxiliary state.
   real(R_P),    intent(in)  :: sL, sR      !< Outer speeds.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P)                 :: fL(RUTH_NV_MAX), fR(RUTH_NV_MAX) !< Physical fluxes.
   real(R_P)                 :: roe(RUTH_NA_MAX)                 !< Roe average.
   real(R_P)                 :: lambda(RUTH_NV_MAX)              !< Eigenvalues at the Roe average.
   real(R_P)                 :: el(RUTH_NV_MAX*RUTH_NV_MAX)      !< Left eigenvectors, el(k + (v-1) nv) = l_k(v).
   real(R_P)                 :: er(RUTH_NV_MAX*RUTH_NV_MAX)      !< Right eigenvectors, er(v + (k-1) nv) = r_k(v).
   real(R_P)                 :: dq(RUTH_NV_MAX)                  !< State jump.
   real(R_P)                 :: bL, bR      !< Outer speeds clipped at zero.
   real(R_P)                 :: c           !< `bL bR / (bR - bL)`.
   real(R_P)                 :: delta       !< Anti-diffusion coefficient of a field.
   real(R_P)                 :: alpha       !< Strength of a field.
   integer(I4P)              :: p, v        !< Counters.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_flux(nv=nv, d=d, q=qL, qa=qaL, f=fL(1:nv))
   call ruth_euler_flux(nv=nv, d=d, q=qR, qa=qaR, f=fR(1:nv))
   bL = min(sL, 0._R_P)
   bR = max(sR, 0._R_P)
   if (.not.(bR - bL > 0._R_P)) then ! both speeds zero: the two states do not move, the flux is their mean
      do v=1, nv
         f(v) = 0.5_R_P * (fL(v) + fR(v))
      enddo
      return
   endif
   c = bL * bR / (bR - bL)
   do v=1, nv
      dq(v) = qR(v) - qL(v)
      f(v) = (bR * fL(v) - bL * fR(v)) / (bR - bL) + c * dq(v)
   enddo
   if (.not.(c < 0._R_P)) return ! supersonic: the upwind flux, no fan to restore
   call ruth_euler_roe_average(nv=nv, gamma=gamma, qaL=qaL, qaR=qaR, roe=roe(1:nv+3))
   call ruth_euler_eigenvalues(nv=nv, d=d, qa=roe(1:nv+3), lambda=lambda(1:nv))
   ! the eigenvectors by sequence association from the first element of a contiguous work array: an nv x nv section of a
   ! larger 2D array is a non-contiguous actual, copied through the device heap (which overflows on a GPU)
   call ruth_euler_eigenvectors(nv=nv, gamma=gamma, d=d, qa=roe(1:nv+3), el=el(1), er=er(1))
   do p=2, nv ! the intermediate fields: 2 (contact), 3, 4 (shear), RUTH_NV_EULER+1..nv (advected)
      if (p == RUTH_NV_EULER) cycle ! the right acoustic wave
      delta = 1._R_P
      if (lambda(p) < 0._R_P) delta = delta - lambda(p) / bL
      if (lambda(p) > 0._R_P) delta = delta - lambda(p) / bR
      alpha = 0._R_P
      do v=1, nv
         alpha = alpha + el(p+(v-1)*nv) * dq(v)
      enddo
      do v=1, nv
         f(v) = f(v) - c * delta * alpha * er(v+(p-1)*nv)
      enddo
   enddo
   endsubroutine ruth_euler_hllem_speeds
endmodule ruth_euler_solver_hllem
