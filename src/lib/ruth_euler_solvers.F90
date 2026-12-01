!< RUTH, the LLF, HLL and HLLC fluxes of the ideal-gas Euler equations: FLUME's, bit for bit (plan #1, step 3.2).
module ruth_euler_solvers
!< RUTH, the LLF, HLL and HLLC fluxes of the ideal-gas Euler equations: FLUME's, bit for bit (plan #1, step 3.2).
!<
!< Three layers (decision D5):
!<
!< 1. **core kernels**, `ruth_euler_<solver>_speeds`: the two conservative states, each side's auxiliary state `qa`
!<    and the wave speeds as inputs, no equation of state inside: any gas whose caller fills `qa` (the core reads the
!<    velocities and the pressure there, as FLUME's kernels do: decision D3 amended, A+, plan step 3.7) and supplies
!<    the speeds;
!< 2. the **speeds** of the ideal gas, `ruth_euler_speeds` (Einfeldt's on the Roe average; LLF's Rusanov speed here);
!< 3. **entry points**, `ruth_euler_<solver>`: the ideal gas, computing `p` and `a` with `ruth_euler_conservative_to_
!<    auxiliary` and the speeds with FLUME's operations, then calling the core; their `_waves` twins also return the
!<    speeds they used.
!<
!< Every kernel is FLUME's (`adam_flume_euler_library_body.INC`, ADAM 3532240738) operation for operation, with the
!< width a dummy `nv` (D3): the entry points equal FLUME's `compute_riemann_llf`, `_hll`, `_hllc` bitwise in R8P
!< (`src/tests/ruth_test_adam.F90`). The formulas:
!<
!< * LLF (Rusanov): `F = (f_L + f_R)/2 - s (q_R - q_L)/2`, `s = max(|u_nL| + a_L, |u_nR| + a_R)`;
!< * HLL (Harten, Lax & van Leer 1983): `f_L` if `S_L >= 0`, `f_R` if `S_R <= 0`, else
!<   `(S_R f_L - S_L f_R + S_L S_R (q_R - q_L)) / (S_R - S_L)`;
!< * HLLC (Toro, Spruce & Speares 1994) with Batten's contact speed `S_M` (`ruth_euler_speed_contact`): `f_L`,
!<   `f_L + S_L (q*_L - q_L)`, `f_R + S_R (q*_R - q_R)`, `f_R` by the signs of `S_L`, `S_M`, `S_R`; the star state
!<   `q*_K = c_K (1, u with u_n replaced by S_M, E_K/rho_K + (S_M - u_nK)(S_M + p_K/(rho_K (S_K - u_nK))), s_K)`,
!<   `c_K = rho_K (S_K - u_nK)/(S_K - S_M)`.
!<
!< Every routine is `pure`, `!$acc routine seq` and `!$omp declare target`; the locals are sized by RUTH_NV_MAX (no
!< automatic arrays in device code).
use penf,                 only : I4P
use ruth_euler,           only : ruth_euler_conservative_to_auxiliary, ruth_euler_flux
use ruth_euler_speeds,    only : ruth_euler_speed_contact, ruth_euler_speeds_einfeldt
use ruth_kind_parameters, only : R_P
use ruth_parameters,      only : RUTH_IA_A, RUTH_IA_P, RUTH_IA_U, RUTH_IA_V, RUTH_IA_W, RUTH_IQ_R, RUTH_IQ_RE,  &
                                 RUTH_IQ_RU, RUTH_IQ_RV, RUTH_IQ_RW, RUTH_NA_MAX, RUTH_NV_EULER, RUTH_NV_MAX
implicit none
private
public :: ruth_euler_llf, ruth_euler_llf_speeds, ruth_euler_llf_waves
public :: ruth_euler_hll, ruth_euler_hll_speeds, ruth_euler_hll_waves
public :: ruth_euler_hllc, ruth_euler_hllc_speeds, ruth_euler_hllc_waves

contains
   ! core kernels: states, auxiliary states and speeds in, no equation of state
   pure subroutine ruth_euler_llf_speeds(nv, d, qL, qaL, qR, qaR, s, f)
   !< The LLF flux for the given Rusanov speed `s`.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qaL(nv+3)   !< Left auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(in)  :: qaR(nv+3)   !< Right auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: s           !< Rusanov speed.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P)                 :: fL(RUTH_NV_MAX), fR(RUTH_NV_MAX) !< Physical fluxes.
   integer(I4P)              :: v           !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_flux(nv=nv, d=d, q=qL, qa=qaL, f=fL(1:nv))
   call ruth_euler_flux(nv=nv, d=d, q=qR, qa=qaR, f=fR(1:nv))
   do v=1, nv
      f(v) = 0.5_R_P * (fL(v) + fR(v)) - 0.5_R_P * s * (qR(v) - qL(v))
   enddo
   endsubroutine ruth_euler_llf_speeds

   pure subroutine ruth_euler_hll_speeds(nv, d, qL, qaL, qR, qaR, sL, sR, f)
   !< The HLL flux for the given outer speeds.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qaL(nv+3)   !< Left auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(in)  :: qaR(nv+3)   !< Right auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: sL, sR      !< Outer wave speeds.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P)                 :: fL(RUTH_NV_MAX), fR(RUTH_NV_MAX) !< Physical fluxes.
   integer(I4P)              :: v           !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_flux(nv=nv, d=d, q=qL, qa=qaL, f=fL(1:nv))
   call ruth_euler_flux(nv=nv, d=d, q=qR, qa=qaR, f=fR(1:nv))
   if (sL >= 0._R_P) then
      f = fL(1:nv)
   elseif (sR <= 0._R_P) then
      f = fR(1:nv)
   else
      do v=1, nv
         f(v) = (sR * fL(v) - sL * fR(v) + sL * sR * (qR(v) - qL(v))) / (sR - sL)
      enddo
   endif
   endsubroutine ruth_euler_hll_speeds

   pure subroutine ruth_euler_hllc_speeds(nv, d, qL, qaL, qR, qaR, sL, sR, f, sM)
   !< The HLLC flux for the given outer speeds; Batten's contact speed `sM` is computed and returned.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qaL(nv+3)   !< Left auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(in)  :: qaR(nv+3)   !< Right auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: sL, sR      !< Outer wave speeds.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P),    intent(out) :: sM          !< Contact speed.
   real(R_P)                 :: fL(RUTH_NV_MAX), fR(RUTH_NV_MAX) !< Physical fluxes.
   real(R_P)                 :: unL, unR    !< Normal velocities.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_flux(nv=nv, d=d, q=qL, qa=qaL, f=fL(1:nv))
   call ruth_euler_flux(nv=nv, d=d, q=qR, qa=qaR, f=fR(1:nv))
   unL = qaL(RUTH_IA_U+d-1)
   unR = qaR(RUTH_IA_U+d-1)
   call ruth_euler_speed_contact(rL=qL(RUTH_IQ_R), unL=unL, pL=qaL(RUTH_IA_P), rR=qR(RUTH_IQ_R), unR=unR,         &
                                 pR=qaR(RUTH_IA_P), sL=sL, sR=sR, sM=sM)
   if (sL >= 0._R_P) then
      f = fL(1:nv)
   elseif (sM >= 0._R_P) then
      call star_flux(nv=nv, d=d, s=sL, sM=sM, q=qL, qa=qaL, fK=fL(1:nv), f=f)
   elseif (sR > 0._R_P) then
      call star_flux(nv=nv, d=d, s=sR, sM=sM, q=qR, qa=qaR, fK=fR(1:nv), f=f)
   else
      f = fR(1:nv)
   endif
   endsubroutine ruth_euler_hllc_speeds

   ! entry points: the ideal gas
   pure subroutine ruth_euler_llf(nv, gamma, d, qL, qR, f)
   !< The LLF flux of two ideal-gas states, Rusanov's speed `max(|u_n| + a)`.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P)                 :: s           !< Rusanov speed.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_llf_waves(nv=nv, gamma=gamma, d=d, qL=qL, qR=qR, f=f, s=s)
   endsubroutine ruth_euler_llf

   pure subroutine ruth_euler_llf_waves(nv, gamma, d, qL, qR, f, s)
   !< The LLF flux of two ideal-gas states, and the Rusanov speed it used.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P),    intent(out) :: s           !< Rusanov speed.
   real(R_P)                 :: qaL(RUTH_NA_MAX), qaR(RUTH_NA_MAX) !< Auxiliary states.
   !$acc routine seq
   !$omp declare target

   ! the gas constant only sets the temperature, which the flux does not use
   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:nv+3))
   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:nv+3))
   s = max(abs(qaL(RUTH_IA_U+d-1)) + qaL(RUTH_IA_A), abs(qaR(RUTH_IA_U+d-1)) + qaR(RUTH_IA_A))
   call ruth_euler_llf_speeds(nv=nv, d=d, qL=qL, qaL=qaL(1:nv+3), qR=qR, qaR=qaR(1:nv+3), s=s, f=f)
   endsubroutine ruth_euler_llf_waves

   pure subroutine ruth_euler_hll(nv, gamma, d, qL, qR, f)
   !< The HLL flux of two ideal-gas states with Einfeldt's speeds.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P)                 :: sL, sR      !< Outer wave speeds.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_hll_waves(nv=nv, gamma=gamma, d=d, qL=qL, qR=qR, f=f, sL=sL, sR=sR)
   endsubroutine ruth_euler_hll

   pure subroutine ruth_euler_hll_waves(nv, gamma, d, qL, qR, f, sL, sR)
   !< The HLL flux of two ideal-gas states with Einfeldt's speeds, and the speeds.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P),    intent(out) :: sL, sR      !< Outer wave speeds.
   real(R_P)                 :: qaL(RUTH_NA_MAX), qaR(RUTH_NA_MAX) !< Auxiliary states.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:nv+3))
   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:nv+3))
   call ruth_euler_speeds_einfeldt(nv=nv, gamma=gamma, d=d, qaL=qaL(1:nv+3), qaR=qaR(1:nv+3), sL=sL, sR=sR)
   call ruth_euler_hll_speeds(nv=nv, d=d, qL=qL, qaL=qaL(1:nv+3), qR=qR, qaR=qaR(1:nv+3), sL=sL, sR=sR, f=f)
   endsubroutine ruth_euler_hll_waves

   pure subroutine ruth_euler_hllc(nv, gamma, d, qL, qR, f)
   !< The HLLC flux of two ideal-gas states with Einfeldt's outer speeds and Batten's contact speed.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P)                 :: sL, sR, sM  !< Wave speeds.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_hllc_waves(nv=nv, gamma=gamma, d=d, qL=qL, qR=qR, f=f, sL=sL, sR=sR, sM=sM)
   endsubroutine ruth_euler_hllc

   pure subroutine ruth_euler_hllc_waves(nv, gamma, d, qL, qR, f, sL, sR, sM)
   !< The HLLC flux of two ideal-gas states, and the outer and contact speeds it used.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P),    intent(out) :: sL, sR, sM  !< Outer and contact wave speeds.
   real(R_P)                 :: qaL(RUTH_NA_MAX), qaR(RUTH_NA_MAX) !< Auxiliary states.
   !$acc routine seq
   !$omp declare target

   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:nv+3))
   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:nv+3))
   call ruth_euler_speeds_einfeldt(nv=nv, gamma=gamma, d=d, qaL=qaL(1:nv+3), qaR=qaR(1:nv+3), sL=sL, sR=sR)
   call ruth_euler_hllc_speeds(nv=nv, d=d, qL=qL, qaL=qaL(1:nv+3), qR=qR, qaR=qaR(1:nv+3), sL=sL, sR=sR, f=f, &
                               sM=sM)
   endsubroutine ruth_euler_hllc_waves

   ! private procedures
   pure subroutine star_flux(nv, d, s, sM, q, qa, fK, f)
   !< The HLLC star-region flux `f_K + S_K (q*_K - q_K)` of the side `K` with outer speed `s` (FLUME's
   !< `compute_hllc_star_flux`, its operations: the velocities and the pressure read from `qa`). The star state is held
   !< in a local array, as FLUME holds it: forming each flux component at once, without the array, was faster on an A30
   !< at nv = 9 and 10 (step 3.6) but is bitwise FLUME only without FMA contraction (nvfortran `-fast`: 12,928,653 of
   !< 822,000,000 values differ, 2.0e-12), so decision D2 keeps the array.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: s           !< Outer wave speed of the side.
   real(R_P),    intent(in)  :: sM          !< Contact speed.
   real(R_P),    intent(in)  :: q(nv)       !< Conservative variables of the side.
   real(R_P),    intent(in)  :: qa(nv+3)    !< Auxiliary state of the side (velocities and pressure read).
   real(R_P),    intent(in)  :: fK(nv)      !< Physical flux of the side.
   real(R_P),    intent(out) :: f(nv)       !< Star-region flux.
   real(R_P)                 :: qs(RUTH_NV_MAX) !< Star state.
   real(R_P)                 :: un, c       !< Normal velocity, star density.
   integer(I4P)              :: v           !< Counter.
   !$acc routine seq
   !$omp declare target

   un = qa(RUTH_IA_U+d-1)
   c = q(RUTH_IQ_R) * (s - un) / (s - sM)
   qs(RUTH_IQ_R)  = c
   qs(RUTH_IQ_RU) = c * qa(RUTH_IA_U)
   qs(RUTH_IQ_RV) = c * qa(RUTH_IA_V)
   qs(RUTH_IQ_RW) = c * qa(RUTH_IA_W)
   qs(RUTH_IQ_RU+d-1) = c * sM
   qs(RUTH_IQ_RE) = c * (q(RUTH_IQ_RE) / q(RUTH_IQ_R) + (sM - un) * (sM + qa(RUTH_IA_P) / (q(RUTH_IQ_R) * (s - un))))
   do v=RUTH_NV_EULER+1, nv ! advected components, the specific value carried across the contact
      qs(v) = c * q(v) / q(RUTH_IQ_R)
   enddo
   do v=1, nv
      f(v) = fK(v) + s * (qs(v) - q(v))
   enddo
   endsubroutine star_flux
endmodule ruth_euler_solvers
