!< RUTH, the two-shock Riemann solver of the ideal-gas Euler equations (plan #1, step 6.1).
module ruth_euler_solver_two_shock
!< RUTH, the two-shock Riemann solver of the ideal-gas Euler equations (plan #1, step 6.1).
!<
!< Toro's TSRS (Toro 2009, section 9.4.2), whose chapter 4 the wiki compiles in
!< `high-order-capturing-schemes/methods/exact-riemann-solver`: both nonlinear waves taken as shocks, the shock functions
!< `g_K(p) = sqrt(A_K / (p + B_K))`, `A_K = 2/((gamma+1) rho_K)`, `B_K = (gamma-1)/(gamma+1) p_K`, frozen at the
!< estimate `p_0 = max(0, p_PVRS)` (eq. 9.45; `p_PVRS = (p_L + p_R)/2 + (u_L - u_R) rho_bar a_bar / 2` with arithmetic
!< means, eq. 9.20), give the star pressure in closed form (eq. 9.42):
!<
!< `p* = (g_L(p_0) p_L + g_R(p_0) p_R - (u_R - u_L)) / (g_L(p_0) + g_R(p_0))`.
!<
!< The star velocity and the solution then come from the exact wave relations at that `p*`, the improvement Toro
!< recommends at the end of section 9.4.2: `u* = (u_L + u_R)/2 + (f_R(p*) - f_L(p*))/2` (eq. 9.38), each `f_K` the shock
!< branch where `p* > p_K` and the rarefaction branch otherwise (eq. 9.30), and the solution sampled at `x/t = 0` with
!< those relations (`ruth_euler_exact_sample`). Toro's closed form for the velocity, eq. 9.43 (the shock functions frozen
!< at `p_0` on both sides), was measured first and rejected: across a rarefaction it misses the velocity (Sod's problem:
!< 0.738 against the exact 0.927), and the sampled fan, built from an inconsistent pair, missed the exact flux by 0.22 of
!< its size against the budget of 0.05 frozen before this kernel was written. Godunov's flux is the physical flux of the
!< sampled state; the tangential velocity and the
!< advected components are the upwind side's (section 9.2.1). A non-positive `p*` (strong rarefactions, where the
!< two-shock assumption fails) is floored at RUTH_EXACT_TOLERANCE times the smaller data pressure, as the exact
!< solver's initial guess; the vacuum cases are the sampler's closed forms.
!<
!< This is not ADAM's `compute_riemann_euler_ts` (`lib/common`, never called), which never assigns its contact speed
!< (defect F of `notes/adam-riemann-audit.md`). Every routine is `pure`, `!$acc routine seq` and `!$omp declare target`.
use penf,                 only : I4P
use ruth_euler_exact,     only : ruth_euler_exact_sample
use ruth_kind_parameters, only : R_P, RUTH_EXACT_TOLERANCE
use ruth_parameters,      only : RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_NV_EULER
implicit none
private
public :: ruth_euler_two_shock, ruth_euler_two_shock_star

contains
   pure subroutine ruth_euler_two_shock_star(gamma, rL, uL, pL, rR, uR, pR, p_star, u_star)
   !< The two-shock estimate of the star pressure (Toro 2009, eqs. 9.42, 9.45) and the star velocity of the exact wave
   !< relations at it (eq. 9.38); zero for a vacuum
   !< side or a generated vacuum (the sampler's closed forms then ignore them).
   real(R_P), intent(in)  :: gamma          !< Specific heats ratio.
   real(R_P), intent(in)  :: rL, uL, pL     !< Left density, normal velocity, pressure.
   real(R_P), intent(in)  :: rR, uR, pR     !< Right density, normal velocity, pressure.
   real(R_P), intent(out) :: p_star         !< Star pressure.
   real(R_P), intent(out) :: u_star         !< Star velocity.
   real(R_P)              :: cL, cR         !< Speeds of sound.
   real(R_P)              :: p0             !< Pressure estimate.
   real(R_P)              :: gL, gR         !< Shock functions at the estimate.
   !$acc routine seq
   !$omp declare target

   p_star = 0._R_P
   u_star = 0._R_P
   if (.not.(rL > 0._R_P .and. rR > 0._R_P)) return ! a vacuum side
   cL = sqrt(gamma * pL / rL)
   cR = sqrt(gamma * pR / rR)
   if (2._R_P / (gamma - 1._R_P) * (cL + cR) <= uR - uL) return ! vacuum generated
   p0 = max(0._R_P, 0.5_R_P * (pL + pR) + 0.125_R_P * (uL - uR) * (rL + rR) * (cL + cR))
   gL = sqrt((2._R_P / ((gamma + 1._R_P) * rL)) / (p0 + (gamma - 1._R_P) / (gamma + 1._R_P) * pL))
   gR = sqrt((2._R_P / ((gamma + 1._R_P) * rR)) / (p0 + (gamma - 1._R_P) / (gamma + 1._R_P) * pR))
   p_star = (gL * pL + gR * pR - (uR - uL)) / (gL + gR)
   if (.not.(p_star > 0._R_P)) p_star = RUTH_EXACT_TOLERANCE * min(pL, pR)
   u_star = 0.5_R_P * (uL + uR) + 0.5_R_P * (wave_function(gamma, p_star, rR, pR, cR) - &
                                             wave_function(gamma, p_star, rL, pL, cL))
   endsubroutine ruth_euler_two_shock_star

   pure subroutine ruth_euler_two_shock(nv, gamma, d, qL, qR, f)
   !< Godunov's flux of the two-shock solution in direction `d`.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P)                 :: rL, uL, pL  !< Left density, normal velocity, pressure.
   real(R_P)                 :: rR, uR, pR  !< Right density, normal velocity, pressure.
   real(R_P)                 :: p_star, u_star !< Star values.
   real(R_P)                 :: r, un, p    !< Solution at x/t = 0.
   real(R_P)                 :: ut1, ut2    !< Tangential velocity of the upwind side.
   real(R_P)                 :: e           !< Total energy per unit volume at x/t = 0.
   integer(I4P)              :: d1, d2      !< Tangential directions.
   integer(I4P)              :: side        !< Side of the contact.
   integer(I4P)              :: v           !< Counter.
   !$acc routine seq
   !$omp declare target

   d1 = mod(d, 3) + 1
   d2 = mod(d + 1, 3) + 1
   call primitive_1d(gamma=gamma, d=d, q=qL(1:RUTH_NV_EULER), r=rL, un=uL, p=pL)
   call primitive_1d(gamma=gamma, d=d, q=qR(1:RUTH_NV_EULER), r=rR, un=uR, p=pR)
   call ruth_euler_two_shock_star(gamma=gamma, rL=rL, uL=uL, pL=pL, rR=rR, uR=uR, pR=pR, p_star=p_star, u_star=u_star)
   call ruth_euler_exact_sample(gamma=gamma, rL=rL, uL=uL, pL=pL, rR=rR, uR=uR, pR=pR, &
                                p_star=p_star, u_star=u_star, s=0._R_P, r=r, u=un, p=p, side=side)
   f = 0._R_P
   if (side == 0_I4P) return ! vacuum
   if (side < 0_I4P) then
      ut1 = qL(RUTH_IQ_RU+d1-1) / qL(RUTH_IQ_R)
      ut2 = qL(RUTH_IQ_RU+d2-1) / qL(RUTH_IQ_R)
   else
      ut1 = qR(RUTH_IQ_RU+d1-1) / qR(RUTH_IQ_R)
      ut2 = qR(RUTH_IQ_RU+d2-1) / qR(RUTH_IQ_R)
   endif
   e = p / (gamma - 1._R_P) + 0.5_R_P * r * (un**2 + ut1**2 + ut2**2)
   f(RUTH_IQ_R)        = r * un
   f(RUTH_IQ_RU+d-1)   = r * un * un + p
   f(RUTH_IQ_RU+d1-1)  = r * un * ut1
   f(RUTH_IQ_RU+d2-1)  = r * un * ut2
   f(RUTH_IQ_RE)       = un * (e + p)
   do v=RUTH_NV_EULER+1, nv ! advected components, the upwind side's specific value
      if (side < 0_I4P) then
         f(v) = r * un * qL(v) / qL(RUTH_IQ_R)
      else
         f(v) = r * un * qR(v) / qR(RUTH_IQ_R)
      endif
   enddo
   endsubroutine ruth_euler_two_shock

   ! private procedures
   pure function wave_function(gamma, p, rK, pK, cK) result(f)
   !< Toro's `f_K(p)` (2009, eq. 9.30): the shock branch for `p > p_K`, the rarefaction branch otherwise.
   real(R_P), intent(in) :: gamma      !< Specific heats ratio.
   real(R_P), intent(in) :: p          !< Pressure.
   real(R_P), intent(in) :: rK, pK, cK !< Density, pressure, speed of sound of the side.
   real(R_P)             :: f          !< Velocity change across the wave.
   !$acc routine seq
   !$omp declare target

   if (p > pK) then
      f = (p - pK) * sqrt((2._R_P / ((gamma + 1._R_P) * rK)) / (p + (gamma - 1._R_P) / (gamma + 1._R_P) * pK))
   else
      f = 2._R_P * cK / (gamma - 1._R_P) * ((p / pK)**((gamma - 1._R_P) / (2._R_P * gamma)) - 1._R_P)
   endif
   endfunction wave_function

   pure subroutine primitive_1d(gamma, d, q, r, un, p)
   !< Density, normal velocity and pressure of a conservative state; a state with `rho <= 0` is vacuum, all zero
   !< (the exact solver's private routine of the same name).
   real(R_P),    intent(in)  :: gamma   !< Specific heats ratio.
   integer(I4P), intent(in)  :: d       !< Direction.
   real(R_P),    intent(in)  :: q(RUTH_NV_EULER) !< Euler components of the state.
   real(R_P),    intent(out) :: r, un, p !< Density, normal velocity, pressure.
   !$acc routine seq
   !$omp declare target

   r = 0._R_P ; un = 0._R_P ; p = 0._R_P
   if (.not.(q(RUTH_IQ_R) > 0._R_P)) return
   r = q(RUTH_IQ_R)
   un = q(RUTH_IQ_RU+d-1) / r
   p = (gamma - 1._R_P) * (q(RUTH_IQ_RE) - 0.5_R_P * (q(RUTH_IQ_RU)**2 + q(RUTH_IQ_RU+1)**2 + q(RUTH_IQ_RU+2)**2) / r)
   endsubroutine primitive_1d
endmodule ruth_euler_solver_two_shock
