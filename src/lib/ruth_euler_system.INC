!< RUTH, the Euler system routines the solvers call: one body (plan #1, step 3.8, decision D3 fallback C).
!<
!< Compiled with a run-time width (`nv` a dummy, the locals sized by the largest width) and once per fixed width (the
!< loops and locals of constant size, as FLUME's instances): the including module defines the width and routine-name
!< macros first (`ruth_euler_solvers_nv5.F90` lists them). The arithmetic is FLUME's, operation for operation (D2).
   pure subroutine RK_C2A(RK_NV_DUMMY gamma, R, q, qa)
   !< The auxiliary variables of a state from its conservative variables.
   RK_NV_DECL
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   real(R_P),    intent(in)  :: R           !< Gas constant (the temperature only).
   real(R_P),    intent(in)  :: q(RK_NV)       !< Conservative variables.
   real(R_P),    intent(out) :: qa(RK_NA)    !< Auxiliary variables.
#if RK_SCALARS
   integer(I4P)              :: v           !< Counter.
#endif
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
#if RK_SCALARS
   do v=RUTH_NV_EULER+1, RK_NV ! advected components, specific
      qa(RUTH_IA_S+v-RUTH_NV_EULER-1) = q(v) / q(RUTH_IQ_R)
   enddo
#endif
   endsubroutine RK_C2A

   pure subroutine RK_FLUX(RK_NV_DUMMY d, q, qa, f)
   !< The physical flux in direction `d`: `rho u_d (1, u, v, w, H, s) + p (0, e_d, 0, 0)`.
   RK_NV_DECL
   integer(I4P), intent(in)  :: d         !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: q(RK_NV)     !< Conservative variables.
   real(R_P),    intent(in)  :: qa(RK_NA)  !< Auxiliary variables.
   real(R_P),    intent(out) :: f(RK_NV)     !< Physical flux.
   real(R_P)                 :: un        !< Normal velocity.
#if RK_SCALARS
   integer(I4P)              :: v         !< Counter.
#endif
   !$acc routine seq
   !$omp declare target

   un = qa(RUTH_IA_U+d-1)
   f(RUTH_IQ_R)  = q(RUTH_IQ_R)  * un
   f(RUTH_IQ_RU) = q(RUTH_IQ_RU) * un
   f(RUTH_IQ_RV) = q(RUTH_IQ_RV) * un
   f(RUTH_IQ_RW) = q(RUTH_IQ_RW) * un
   f(RUTH_IQ_RU+d-1) = f(RUTH_IQ_RU+d-1) + qa(RUTH_IA_P)
   f(RUTH_IQ_RE) = (q(RUTH_IQ_RE) + qa(RUTH_IA_P)) * un
#if RK_SCALARS
   do v=RUTH_NV_EULER+1, RK_NV ! advected components
      f(v) = q(v) * un
   enddo
#endif
   endsubroutine RK_FLUX

   pure subroutine RK_ROE(RK_NV_DUMMY gamma, qaL, qaR, roe)
   !< The Roe average of two states: `sqrt(rho)`-weighted velocity, total enthalpy and specific advected components.
   !<
   !< The average holds the density `sqrt(rho_L rho_R)`, the velocity, the total enthalpy, the speed of sound
   !< `sqrt((gamma-1)(H - |u|^2/2))` and the matching pressure `rho a^2 / gamma`; the temperature is not defined for the
   !< average and is set to zero.
   RK_NV_DECL
   real(R_P),    intent(in)  :: gamma     !< Specific heats ratio.
   real(R_P),    intent(in)  :: qaL(RK_NA) !< Left auxiliary variables.
   real(R_P),    intent(in)  :: qaR(RK_NA) !< Right auxiliary variables.
   real(R_P),    intent(out) :: roe(RK_NA) !< Roe average.
   real(R_P)                 :: wL, wR    !< Square roots of the densities.
   real(R_P)                 :: cL, cR    !< Normalised weights.
#if RK_SCALARS
   integer(I4P)              :: v         !< Counter.
#endif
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
#if RK_SCALARS
   do v=RUTH_NA_EULER+1, RK_NA ! advected components, sqrt(rho)-weighted like the velocity
      roe(v) = cL * qaL(v) + cR * qaR(v)
   enddo
#endif
   endsubroutine RK_ROE
