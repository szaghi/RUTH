!< RUTH, the tuned HLLC twin: one body compiled per width like the verbatim chain (plan #1, step 6.4).
!<
!< The same flux as the verbatim HLLC (Einfeldt's outer speeds on the Roe average, Batten's contact speed, the HLLC star flux of
!< Toro, Spruce & Speares) in fewer operations: one division per side (the reciprocal of the density, which gives the
!< velocities, the sound speed and the enthalpy), one reciprocal for the Roe weights, one for the star state
!< (`c p / (rho (S - u_n)) = p / (S - S_M)`), and the physical flux of the upwind side only. It is not FLUME's arithmetic
!< (decision D2 holds for the verbatim HLLC, not for this twin): it agrees with it to roundoff, not bit
!< for bit.
   pure subroutine RK_HLLC_FAST(RK_NV_DUMMY gamma, d, qL, qR, f)
   !< The HLLC flux of two ideal-gas states with Einfeldt's outer speeds and Batten's contact speed, tuned.
   RK_NV_DECL
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RK_NV)   !< Left state.
   real(R_P),    intent(in)  :: qR(RK_NV)   !< Right state.
   real(R_P),    intent(out) :: f(RK_NV)    !< Flux.
   real(R_P)                 :: riL, riR    !< Reciprocal densities.
   real(R_P)                 :: uL(3), uR(3) !< Velocities.
   real(R_P)                 :: pL, pR      !< Pressures.
   real(R_P)                 :: aL, aR      !< Sound speeds.
   real(R_P)                 :: hL, hR      !< Total specific enthalpies.
   real(R_P)                 :: wL, wR, w   !< Square roots of the densities, reciprocal of their sum.
   real(R_P)                 :: ua(3), ha, aa !< Roe average: velocity, enthalpy, sound speed.
   real(R_P)                 :: sL, sR, sM  !< Wave speeds.
   real(R_P)                 :: s, un, ri, p, c, rs !< The upwind side: outer speed, u_n, 1/rho, p; star density, 1/(S-S_M).
   real(R_P)                 :: qk(RK_NVL)  !< The upwind side's state.
   real(R_P)                 :: uk(3)       !< Its velocity.
   real(R_P)                 :: fk(RK_NVL)  !< Its physical flux.
   real(R_P)                 :: qs(RK_NVL)  !< Star state.
   logical                   :: star        !< The face lies in a star region.
   integer(I4P)              :: v           !< Counter.
   !$acc routine seq
   !$omp declare target

   riL = 1._R_P / qL(RUTH_IQ_R)
   riR = 1._R_P / qR(RUTH_IQ_R)
   uL(1) = qL(RUTH_IQ_RU) * riL ; uL(2) = qL(RUTH_IQ_RV) * riL ; uL(3) = qL(RUTH_IQ_RW) * riL
   uR(1) = qR(RUTH_IQ_RU) * riR ; uR(2) = qR(RUTH_IQ_RV) * riR ; uR(3) = qR(RUTH_IQ_RW) * riR
   pL = (gamma - 1._R_P) * (qL(RUTH_IQ_RE) - 0.5_R_P * qL(RUTH_IQ_R) * (uL(1)**2 + uL(2)**2 + uL(3)**2))
   pR = (gamma - 1._R_P) * (qR(RUTH_IQ_RE) - 0.5_R_P * qR(RUTH_IQ_R) * (uR(1)**2 + uR(2)**2 + uR(3)**2))
   aL = sqrt(gamma * pL * riL)
   aR = sqrt(gamma * pR * riR)
   hL = (qL(RUTH_IQ_RE) + pL) * riL
   hR = (qR(RUTH_IQ_RE) + pR) * riR
   ! Einfeldt's outer speeds on the Roe average
   wL = sqrt(qL(RUTH_IQ_R))
   wR = sqrt(qR(RUTH_IQ_R))
   w = 1._R_P / (wL + wR)
   ua(1) = (wL * uL(1) + wR * uR(1)) * w
   ua(2) = (wL * uL(2) + wR * uR(2)) * w
   ua(3) = (wL * uL(3) + wR * uR(3)) * w
   ha = (wL * hL + wR * hR) * w
   aa = sqrt((gamma - 1._R_P) * (ha - 0.5_R_P * (ua(1)**2 + ua(2)**2 + ua(3)**2)))
   sL = min(uL(d) - aL, ua(d) - aa)
   sR = max(uR(d) + aR, ua(d) + aa)
   ! Batten's contact speed
   sM = (pR - pL + qL(RUTH_IQ_R) * uL(d) * (sL - uL(d)) - qR(RUTH_IQ_R) * uR(d) * (sR - uR(d))) / &
        (qL(RUTH_IQ_R) * (sL - uL(d)) - qR(RUTH_IQ_R) * (sR - uR(d)))
   ! the upwind side, and whether the face lies in its star region
   if (sL >= 0._R_P .or. sM >= 0._R_P) then
      qk(1:RK_NV) = qL ; uk = uL ; ri = riL ; p = pL ; s = sL ; star = sL < 0._R_P
   else
      qk(1:RK_NV) = qR ; uk = uR ; ri = riR ; p = pR ; s = sR ; star = sR > 0._R_P
   endif
   un = uk(d)
   ! its physical flux
   fk(RUTH_IQ_R)  = qk(RUTH_IQ_R)  * un
   fk(RUTH_IQ_RU) = qk(RUTH_IQ_RU) * un
   fk(RUTH_IQ_RV) = qk(RUTH_IQ_RV) * un
   fk(RUTH_IQ_RW) = qk(RUTH_IQ_RW) * un
   fk(RUTH_IQ_RU+d-1) = fk(RUTH_IQ_RU+d-1) + p
   fk(RUTH_IQ_RE) = (qk(RUTH_IQ_RE) + p) * un
#if RK_SCALARS
   do v=RUTH_NV_EULER+1, RK_NV ! advected components
      fk(v) = qk(v) * un
   enddo
#endif
   if (.not.star) then
      f = fk(1:RK_NV)
      return
   endif
   ! its star state and the star flux f_K + S_K (q*_K - q_K)
   rs = 1._R_P / (s - sM)
   c = qk(RUTH_IQ_R) * (s - un) * rs
   qs(RUTH_IQ_R)  = c
   qs(RUTH_IQ_RU) = c * uk(1)
   qs(RUTH_IQ_RV) = c * uk(2)
   qs(RUTH_IQ_RW) = c * uk(3)
   qs(RUTH_IQ_RU+d-1) = c * sM
   qs(RUTH_IQ_RE) = c * qk(RUTH_IQ_RE) * ri + (sM - un) * (c * sM + p * rs)
#if RK_SCALARS
   do v=RUTH_NV_EULER+1, RK_NV ! advected components, the specific value carried across the contact
      qs(v) = c * qk(v) * ri
   enddo
#endif
   do v=1, RK_NV
      f(v) = fk(v) + s * (qs(v) - qk(v))
   enddo
   endsubroutine RK_HLLC_FAST
