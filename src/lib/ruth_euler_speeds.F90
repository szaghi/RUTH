!< RUTH, the wave-speed estimates of the Euler solvers: Einfeldt's, Davis's and Batten's contact speed.
module ruth_euler_speeds
!< RUTH, the wave-speed estimates of the Euler solvers: Einfeldt's, Davis's and Batten's contact speed.
!<
!< The speeds are kernels of their own (plan step 3.1), so a solver takes them as inputs (the `_speeds` variants of
!< step 3.2) and a caller can price or replace them:
!<
!< * Einfeldt (1988), Einfeldt et al. (1991), on the Roe average (FLUME's): `S_L = min(u_nL - a_L, u~_n - a~)`,
!<   `S_R = max(u_nR + a_R, u~_n + a~)`; the ideal-gas Roe average, so this kernel belongs to the equation of state
!<   (decision D5, layer 2). Bitwise FLUME's `compute_einfeldt_speeds` in R8P.
!< * Davis (1988): `S_L = min(u_nL - a_L, u_nR - a_R)`, `S_R = max(u_nL + a_L, u_nR + a_R)`; no equation of state.
!< * Batten et al. (1997), the contact speed of HLLC from the outer speeds:
!<   `S_M = (p_R - p_L + rho_L u_nL (S_L - u_nL) - rho_R u_nR (S_R - u_nR)) / (rho_L (S_L - u_nL) - rho_R (S_R - u_nR))`,
!<   FLUME's operations; no equation of state.
!<
!< None of the estimates bounds the exact wave fan in general (Toro's test 1: Einfeldt's `S_R` = 1.15 against a shock
!< at 1.75); `src/tests/ruth_test_speeds.F90` tabulates which of Toro's five tests each one bounds.
use penf,                 only : I4P
use ruth_euler,           only : ruth_euler_roe_average
use ruth_kind_parameters, only : R_P
use ruth_parameters,      only : RUTH_IA_A, RUTH_IA_U, RUTH_NA_MAX
implicit none
private
public :: ruth_euler_speeds_davis
public :: ruth_euler_speeds_einfeldt
public :: ruth_euler_speed_contact

contains
   pure subroutine ruth_euler_speeds_einfeldt(nv, gamma, d, qaL, qaR, sL, sR)
   !< Einfeldt's outer speeds on the Roe average of the two auxiliary states.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qaL(nv+3)   !< Left auxiliary variables.
   real(R_P),    intent(in)  :: qaR(nv+3)   !< Right auxiliary variables.
   real(R_P),    intent(out) :: sL, sR      !< Left and right wave speeds.
   real(R_P)                 :: roe(RUTH_NA_MAX) !< Roe average (no automatic array: device code).
   !$acc routine seq
   !$omp declare target

   call ruth_euler_roe_average(nv=nv, gamma=gamma, qaL=qaL, qaR=qaR, roe=roe(1:nv+3))
   sL = min(qaL(RUTH_IA_U+d-1) - qaL(RUTH_IA_A), roe(RUTH_IA_U+d-1) - roe(RUTH_IA_A))
   sR = max(qaR(RUTH_IA_U+d-1) + qaR(RUTH_IA_A), roe(RUTH_IA_U+d-1) + roe(RUTH_IA_A))
   endsubroutine ruth_euler_speeds_einfeldt

   pure subroutine ruth_euler_speeds_davis(unL, aL, unR, aR, sL, sR)
   !< Davis's outer speeds from each side's normal velocity and speed of sound.
   real(R_P), intent(in)  :: unL, aL !< Left normal velocity and speed of sound.
   real(R_P), intent(in)  :: unR, aR !< Right normal velocity and speed of sound.
   real(R_P), intent(out) :: sL, sR  !< Left and right wave speeds.
   !$acc routine seq
   !$omp declare target

   sL = min(unL - aL, unR - aR)
   sR = max(unL + aL, unR + aR)
   endsubroutine ruth_euler_speeds_davis

   pure subroutine ruth_euler_speed_contact(rL, unL, pL, rR, unR, pR, sL, sR, sM)
   !< Batten's contact speed from each side's density, normal velocity, pressure and the outer speeds.
   real(R_P), intent(in)  :: rL, unL, pL !< Left density, normal velocity, pressure.
   real(R_P), intent(in)  :: rR, unR, pR !< Right density, normal velocity, pressure.
   real(R_P), intent(in)  :: sL, sR      !< Outer wave speeds.
   real(R_P), intent(out) :: sM          !< Contact speed.
   !$acc routine seq
   !$omp declare target

   sM = (pR - pL + rL * unL * (sL - unL) - rR * unR * (sR - unR)) / &
        (rL * (sL - unL) - rR * (sR - unR))
   endsubroutine ruth_euler_speed_contact
endmodule ruth_euler_speeds
