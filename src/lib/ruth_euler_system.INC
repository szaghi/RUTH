!< RUTH, the Euler system layer: one body (plan #1, step 3.8, decision D3 fallback C; the eigensystem and the
!< primitive conversion joined it for szaghi/adam#167 step 0.1).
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

   pure subroutine RK_EIGVAL(RK_NV_DUMMY d, qa, lambda)
   !< The eigenvalues of the flux Jacobian in direction `d`: `(u_n - a, u_n, u_n, u_n, u_n + a, u_n, ...)`.
   RK_NV_DECL
   integer(I4P), intent(in)  :: d          !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RK_NA)   !< Auxiliary variables.
   real(R_P),    intent(out) :: lambda(RK_NV) !< Eigenvalues.
   real(R_P)                 :: un         !< Normal velocity.
#if RK_SCALARS
   integer(I4P)              :: v          !< Counter.
#endif
   !$acc routine seq
   !$omp declare target

   un = qa(RUTH_IA_U+d-1)
   lambda(1) = un - qa(RUTH_IA_A)
   lambda(2) = un
   lambda(3) = un
   lambda(4) = un
   lambda(5) = un + qa(RUTH_IA_A)
#if RK_SCALARS
   do v=RUTH_NV_EULER+1, RK_NV ! advected components
      lambda(v) = un
   enddo
#endif
   endsubroutine RK_EIGVAL

   pure subroutine RK_EIGVEC(RK_NV_DUMMY gamma, d, qa, el, er)
   !< The left (rows) and right (columns) eigenvectors of the flux Jacobian in direction `d` at the state `qa`.
   RK_NV_DECL
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qa(RK_NA)    !< Auxiliary variables (e.g. a Roe average).
   real(R_P),    intent(out) :: el(RK_NV,RK_NV)   !< Left eigenvectors, el(k,:) = l_k.
   real(R_P),    intent(out) :: er(RK_NV,RK_NV)   !< Right eigenvectors, er(:,k) = r_k.
   real(R_P)                 :: u(3)        !< Velocity.
   real(R_P)                 :: a, H        !< Speed of sound, total specific enthalpy.
   real(R_P)                 :: b1, b2      !< Eigenvector coefficients.
#if RK_SCALARS
   real(R_P)                 :: sc          !< Specific advected component.
#endif
   integer(I4P)              :: d1, d2      !< Tangential directions.
   integer(I4P)              :: c           !< Counter.
#if RK_SCALARS
   integer(I4P)              :: v           !< Counter.
#endif
   !$acc routine seq
   !$omp declare target

   d1 = mod(d, 3) + 1
   d2 = mod(d + 1, 3) + 1
   u(1) = qa(RUTH_IA_U) ; u(2) = qa(RUTH_IA_V) ; u(3) = qa(RUTH_IA_W)
   a  = qa(RUTH_IA_A)
   H  = qa(RUTH_IA_H)
   b2 = (gamma - 1._R_P) / (a * a)
   b1 = 0.5_R_P * b2 * (u(1)**2 + u(2)**2 + u(3)**2)
   er = 0._R_P
   el = 0._R_P
   ! right eigenvectors (columns)
   er(1,1) = 1._R_P
   er(1,2) = 1._R_P
   er(1,5) = 1._R_P
   do c=1, 3
      er(1+c,1) = u(c)
      er(1+c,2) = u(c)
      er(1+c,5) = u(c)
   enddo
   er(1+d,1)  = u(d) - a
   er(1+d,5)  = u(d) + a
   er(1+d1,3) = 1._R_P
   er(1+d2,4) = 1._R_P
   er(5,1)    = H - a * u(d)
   er(5,2)    = 0.5_R_P * (u(1)**2 + u(2)**2 + u(3)**2)
   er(5,3)    = u(d1)
   er(5,4)    = u(d2)
   er(5,5)    = H + a * u(d)
   ! left eigenvectors (rows)
   el(1,1) = 0.5_R_P * (b1 + u(d) / a)
   el(2,1) = 1._R_P - b1
   el(3,1) = -u(d1)
   el(4,1) = -u(d2)
   el(5,1) = 0.5_R_P * (b1 - u(d) / a)
   do c=1, 3
      el(1,1+c) = -0.5_R_P * b2 * u(c)
      el(2,1+c) = b2 * u(c)
      el(5,1+c) = -0.5_R_P * b2 * u(c)
   enddo
   el(1,1+d)  = el(1,1+d) - 0.5_R_P / a
   el(5,1+d)  = el(5,1+d) + 0.5_R_P / a
   el(3,1+d1) = 1._R_P
   el(4,1+d2) = 1._R_P
   el(1,5)    = 0.5_R_P * b2
   el(2,5)    = -b2
   el(5,5)    = 0.5_R_P * b2
#if RK_SCALARS
   do v=RUTH_NV_EULER+1, RK_NV ! advected components: s rides the acoustic and entropy waves, its own wave is e_v
      sc = qa(RUTH_IA_S+v-RUTH_NV_EULER-1)
      er(v,1) = sc
      er(v,2) = sc
      er(v,5) = sc
      er(v,v) = 1._R_P
      el(v,1) = -sc
      el(v,v) = 1._R_P
   enddo
#endif
   endsubroutine RK_EIGVEC

   pure subroutine RK_P2C(RK_NV_DUMMY gamma, r, u, v, w, p, q)
   !< The Euler components of the conservative variables from the primitive ones; the advected components `q(6:nv)`
   !< are the caller's (they have no primitive argument here) and are left as they are.
   RK_NV_DECL
   real(R_P),    intent(in)    :: gamma   !< Specific heats ratio.
   real(R_P),    intent(in)    :: r       !< Density.
   real(R_P),    intent(in)    :: u, v, w !< Velocity components.
   real(R_P),    intent(in)    :: p       !< Pressure.
   real(R_P),    intent(inout) :: q(RK_NV)   !< Conservative variables.
   !$acc routine seq
   !$omp declare target

   q(RUTH_IQ_R)  = r
   q(RUTH_IQ_RU) = r * u
   q(RUTH_IQ_RV) = r * v
   q(RUTH_IQ_RW) = r * w
   q(RUTH_IQ_RE) = p / (gamma - 1._R_P) + 0.5_R_P * r * (u**2 + v**2 + w**2)
   endsubroutine RK_P2C
