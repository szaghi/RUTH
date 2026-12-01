!< RUTH, the LLF, HLL and HLLC solvers: one body (plan #1, step 3.8, decision D3 fallback C).
!<
!< Compiled with a run-time width (`nv` a dummy, the locals sized by the largest width) and once per fixed width (the
!< loops and locals of constant size, as FLUME's instances): the including module defines the width and routine-name
!< macros first (`ruth_euler_solvers_nv5.F90` lists them). The arithmetic is FLUME's, operation for operation (D2).
   pure subroutine RK_LLF_SPEEDS(RK_NV_DUMMY d, qL, qaL, qR, qaR, s, f)
   !< The LLF flux for the given Rusanov speed `s`.
   RK_NV_DECL
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RK_NV)   !< Left state.
   real(R_P),    intent(in)  :: qaL(RK_NA)  !< Left auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: qR(RK_NV)   !< Right state.
   real(R_P),    intent(in)  :: qaR(RK_NA)  !< Right auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: s           !< Rusanov speed.
   real(R_P),    intent(out) :: f(RK_NV)    !< Flux.
   real(R_P)                 :: fL(RK_NVL), fR(RK_NVL) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   call RK_FLUX(RK_NV_PASS d=d, q=qL, qa=qaL, f=fL(1:RK_NV))
   call RK_FLUX(RK_NV_PASS d=d, q=qR, qa=qaR, f=fR(1:RK_NV))
   call RK_LLF_CORE(RK_NV_PASS qL=qL, qR=qR, fL=fL(1:RK_NV), fR=fR(1:RK_NV), s=s, f=f)
   endsubroutine RK_LLF_SPEEDS

   pure subroutine RK_LLF_CORE(RK_NV_DUMMY qL, qR, fL, fR, s, f)
   !< The LLF flux from the two states, their physical fluxes and the Rusanov speed (private: the entry points compute
   !< the fluxes before the speed, FLUME's order, which a compiler may schedule faster).
   RK_NV_DECL
   real(R_P),    intent(in)  :: qL(RK_NV)   !< Left state.
   real(R_P),    intent(in)  :: qR(RK_NV)   !< Right state.
   real(R_P),    intent(in)  :: fL(RK_NV), fR(RK_NV) !< Physical fluxes of the two states.
   real(R_P),    intent(in)  :: s           !< Rusanov speed.
   real(R_P),    intent(out) :: f(RK_NV)    !< Flux.
   integer(I4P)              :: v           !< Counter.
   !$acc routine seq
   !$omp declare target

   do v=1, RK_NV
      f(v) = 0.5_R_P * (fL(v) + fR(v)) - 0.5_R_P * s * (qR(v) - qL(v))
   enddo
   endsubroutine RK_LLF_CORE

   pure subroutine RK_HLL_SPEEDS(RK_NV_DUMMY d, qL, qaL, qR, qaR, sL, sR, f)
   !< The HLL flux for the given outer speeds.
   RK_NV_DECL
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RK_NV)   !< Left state.
   real(R_P),    intent(in)  :: qaL(RK_NA)  !< Left auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: qR(RK_NV)   !< Right state.
   real(R_P),    intent(in)  :: qaR(RK_NA)  !< Right auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: sL, sR      !< Outer wave speeds.
   real(R_P),    intent(out) :: f(RK_NV)    !< Flux.
   real(R_P)                 :: fL(RK_NVL), fR(RK_NVL) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   call RK_FLUX(RK_NV_PASS d=d, q=qL, qa=qaL, f=fL(1:RK_NV))
   call RK_FLUX(RK_NV_PASS d=d, q=qR, qa=qaR, f=fR(1:RK_NV))
   call RK_HLL_CORE(RK_NV_PASS qL=qL, qR=qR, fL=fL(1:RK_NV), fR=fR(1:RK_NV), sL=sL, sR=sR, f=f)
   endsubroutine RK_HLL_SPEEDS

   pure subroutine RK_HLL_CORE(RK_NV_DUMMY qL, qR, fL, fR, sL, sR, f)
   !< The HLL flux from the two states, their physical fluxes and the outer speeds (private, as the LLF one).
   RK_NV_DECL
   real(R_P),    intent(in)  :: qL(RK_NV)   !< Left state.
   real(R_P),    intent(in)  :: qR(RK_NV)   !< Right state.
   real(R_P),    intent(in)  :: fL(RK_NV), fR(RK_NV) !< Physical fluxes of the two states.
   real(R_P),    intent(in)  :: sL, sR      !< Outer wave speeds.
   real(R_P),    intent(out) :: f(RK_NV)    !< Flux.
   integer(I4P)              :: v           !< Counter.
   !$acc routine seq
   !$omp declare target

   if (sL >= 0._R_P) then
      f = fL
   elseif (sR <= 0._R_P) then
      f = fR
   else
      do v=1, RK_NV
         f(v) = (sR * fL(v) - sL * fR(v) + sL * sR * (qR(v) - qL(v))) / (sR - sL)
      enddo
   endif
   endsubroutine RK_HLL_CORE

   pure subroutine RK_HLLC_SPEEDS(RK_NV_DUMMY d, qL, qaL, qR, qaR, sL, sR, f, sM)
   !< The HLLC flux for the given outer speeds; Batten's contact speed `sM` is computed and returned.
   RK_NV_DECL
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RK_NV)   !< Left state.
   real(R_P),    intent(in)  :: qaL(RK_NA)  !< Left auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: qR(RK_NV)   !< Right state.
   real(R_P),    intent(in)  :: qaR(RK_NA)  !< Right auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: sL, sR      !< Outer wave speeds.
   real(R_P),    intent(out) :: f(RK_NV)    !< Flux.
   real(R_P),    intent(out) :: sM          !< Contact speed.
   real(R_P)                 :: fL(RK_NVL), fR(RK_NVL) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   call RK_FLUX(RK_NV_PASS d=d, q=qL, qa=qaL, f=fL(1:RK_NV))
   call RK_FLUX(RK_NV_PASS d=d, q=qR, qa=qaR, f=fR(1:RK_NV))
   call RK_HLLC_CORE(RK_NV_PASS d=d, qL=qL, qaL=qaL, qR=qR, qaR=qaR, fL=fL(1:RK_NV), fR=fR(1:RK_NV), sL=sL, sR=sR, &
                     f=f, sM=sM)
   endsubroutine RK_HLLC_SPEEDS

   pure subroutine RK_HLLC_CORE(RK_NV_DUMMY d, qL, qaL, qR, qaR, fL, fR, sL, sR, f, sM)
   !< The HLLC flux from the two states, their auxiliary states, physical fluxes and outer speeds (private, as the LLF
   !< one: with the fluxes computed after Einfeldt's speeds FLUME's own HLLC runs 6 % slower on an A30 at nv 9 and 10).
   RK_NV_DECL
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RK_NV)   !< Left state.
   real(R_P),    intent(in)  :: qaL(RK_NA)  !< Left auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: qR(RK_NV)   !< Right state.
   real(R_P),    intent(in)  :: qaR(RK_NA)  !< Right auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: fL(RK_NV), fR(RK_NV) !< Physical fluxes of the two states.
   real(R_P),    intent(in)  :: sL, sR      !< Outer wave speeds.
   real(R_P),    intent(out) :: f(RK_NV)    !< Flux.
   real(R_P),    intent(out) :: sM          !< Contact speed.
   real(R_P)                 :: unL, unR    !< Normal velocities.
   !$acc routine seq
   !$omp declare target

   unL = qaL(RUTH_IA_U+d-1)
   unR = qaR(RUTH_IA_U+d-1)
   call RK_CONTACT(rL=qL(RUTH_IQ_R), unL=unL, pL=qaL(RUTH_IA_P), rR=qR(RUTH_IQ_R), unR=unR, pR=qaR(RUTH_IA_P), &
                   sL=sL, sR=sR, sM=sM)
   if (sL >= 0._R_P) then
      f = fL
   elseif (sM >= 0._R_P) then
      call RK_STAR(RK_NV_PASS d=d, s=sL, sM=sM, q=qL, qa=qaL, fK=fL, f=f)
   elseif (sR > 0._R_P) then
      call RK_STAR(RK_NV_PASS d=d, s=sR, sM=sM, q=qR, qa=qaR, fK=fR, f=f)
   else
      f = fR
   endif
   endsubroutine RK_HLLC_CORE

   ! entry points: the ideal gas
   pure subroutine RK_LLF(RK_NV_DUMMY gamma, d, qL, qR, f)
   !< The LLF flux of two ideal-gas states, Rusanov's speed `max(|u_n| + a)`.
   RK_NV_DECL
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RK_NV)      !< Left state.
   real(R_P),    intent(in)  :: qR(RK_NV)      !< Right state.
   real(R_P),    intent(out) :: f(RK_NV)       !< Flux.
   real(R_P)                 :: s           !< Rusanov speed.
   real(R_P)                 :: qaL(RK_NAL), qaR(RK_NAL) !< Auxiliary states.
   real(R_P)                 :: fL(RK_NVL), fR(RK_NVL) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   ! the sequence of the waves twin written out, not called: one call level less, so a compiler that inlines to a
   ! fixed depth (nvfortran -O4 on a CPU) still inlines the Roe average, as in FLUME's kernels (step 3.8)
   ! the gas constant only sets the temperature, which the flux does not use
   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:RK_NA))
   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:RK_NA))
   call RK_FLUX(RK_NV_PASS d=d, q=qL, qa=qaL(1:RK_NA), f=fL(1:RK_NV))
   call RK_FLUX(RK_NV_PASS d=d, q=qR, qa=qaR(1:RK_NA), f=fR(1:RK_NV))
   s = max(abs(qaL(RUTH_IA_U+d-1)) + qaL(RUTH_IA_A), abs(qaR(RUTH_IA_U+d-1)) + qaR(RUTH_IA_A))
   call RK_LLF_CORE(RK_NV_PASS qL=qL, qR=qR, fL=fL(1:RK_NV), fR=fR(1:RK_NV), s=s, f=f)
   endsubroutine RK_LLF

   pure subroutine RK_LLF_WAVES(RK_NV_DUMMY gamma, d, qL, qR, f, s)
   !< The LLF flux of two ideal-gas states, and the Rusanov speed it used.
   RK_NV_DECL
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RK_NV)      !< Left state.
   real(R_P),    intent(in)  :: qR(RK_NV)      !< Right state.
   real(R_P),    intent(out) :: f(RK_NV)       !< Flux.
   real(R_P),    intent(out) :: s           !< Rusanov speed.
   real(R_P)                 :: qaL(RK_NAL), qaR(RK_NAL) !< Auxiliary states.
   real(R_P)                 :: fL(RK_NVL), fR(RK_NVL) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   ! the gas constant only sets the temperature, which the flux does not use
   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:RK_NA))
   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:RK_NA))
   call RK_FLUX(RK_NV_PASS d=d, q=qL, qa=qaL(1:RK_NA), f=fL(1:RK_NV))
   call RK_FLUX(RK_NV_PASS d=d, q=qR, qa=qaR(1:RK_NA), f=fR(1:RK_NV))
   s = max(abs(qaL(RUTH_IA_U+d-1)) + qaL(RUTH_IA_A), abs(qaR(RUTH_IA_U+d-1)) + qaR(RUTH_IA_A))
   call RK_LLF_CORE(RK_NV_PASS qL=qL, qR=qR, fL=fL(1:RK_NV), fR=fR(1:RK_NV), s=s, f=f)
   endsubroutine RK_LLF_WAVES

   pure subroutine RK_HLL(RK_NV_DUMMY gamma, d, qL, qR, f)
   !< The HLL flux of two ideal-gas states with Einfeldt's speeds.
   RK_NV_DECL
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RK_NV)      !< Left state.
   real(R_P),    intent(in)  :: qR(RK_NV)      !< Right state.
   real(R_P),    intent(out) :: f(RK_NV)       !< Flux.
   real(R_P)                 :: sL, sR      !< Outer wave speeds.
   real(R_P)                 :: qaL(RK_NAL), qaR(RK_NAL) !< Auxiliary states.
   real(R_P)                 :: fL(RK_NVL), fR(RK_NVL) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   ! the sequence of the waves twin written out, not called: one call level less, so a compiler that inlines to a
   ! fixed depth (nvfortran -O4 on a CPU) still inlines the Roe average, as in FLUME's kernels (step 3.8)
   ! the gas constant only sets the temperature, which the flux does not use
   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:RK_NA))
   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:RK_NA))
   call RK_FLUX(RK_NV_PASS d=d, q=qL, qa=qaL(1:RK_NA), f=fL(1:RK_NV))
   call RK_FLUX(RK_NV_PASS d=d, q=qR, qa=qaR(1:RK_NA), f=fR(1:RK_NV))
   call RK_EINFELDT(RK_NV_PASS gamma=gamma, d=d, qaL=qaL(1:RK_NA), qaR=qaR(1:RK_NA), sL=sL, sR=sR)
   call RK_HLL_CORE(RK_NV_PASS qL=qL, qR=qR, fL=fL(1:RK_NV), fR=fR(1:RK_NV), sL=sL, sR=sR, f=f)
   endsubroutine RK_HLL

   pure subroutine RK_HLL_WAVES(RK_NV_DUMMY gamma, d, qL, qR, f, sL, sR)
   !< The HLL flux of two ideal-gas states with Einfeldt's speeds, and the speeds.
   RK_NV_DECL
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RK_NV)      !< Left state.
   real(R_P),    intent(in)  :: qR(RK_NV)      !< Right state.
   real(R_P),    intent(out) :: f(RK_NV)       !< Flux.
   real(R_P),    intent(out) :: sL, sR      !< Outer wave speeds.
   real(R_P)                 :: qaL(RK_NAL), qaR(RK_NAL) !< Auxiliary states.
   real(R_P)                 :: fL(RK_NVL), fR(RK_NVL) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:RK_NA))
   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:RK_NA))
   call RK_FLUX(RK_NV_PASS d=d, q=qL, qa=qaL(1:RK_NA), f=fL(1:RK_NV))
   call RK_FLUX(RK_NV_PASS d=d, q=qR, qa=qaR(1:RK_NA), f=fR(1:RK_NV))
   call RK_EINFELDT(RK_NV_PASS gamma=gamma, d=d, qaL=qaL(1:RK_NA), qaR=qaR(1:RK_NA), sL=sL, sR=sR)
   call RK_HLL_CORE(RK_NV_PASS qL=qL, qR=qR, fL=fL(1:RK_NV), fR=fR(1:RK_NV), sL=sL, sR=sR, f=f)
   endsubroutine RK_HLL_WAVES

   pure subroutine RK_HLLC(RK_NV_DUMMY gamma, d, qL, qR, f)
   !< The HLLC flux of two ideal-gas states with Einfeldt's outer speeds and Batten's contact speed.
   RK_NV_DECL
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RK_NV)      !< Left state.
   real(R_P),    intent(in)  :: qR(RK_NV)      !< Right state.
   real(R_P),    intent(out) :: f(RK_NV)       !< Flux.
   real(R_P)                 :: sL, sR, sM  !< Wave speeds.
   real(R_P)                 :: qaL(RK_NAL), qaR(RK_NAL) !< Auxiliary states.
   real(R_P)                 :: fL(RK_NVL), fR(RK_NVL) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   ! the sequence of the waves twin written out, not called: one call level less, so a compiler that inlines to a
   ! fixed depth (nvfortran -O4 on a CPU) still inlines the Roe average, as in FLUME's kernels (step 3.8)
   ! the gas constant only sets the temperature, which the flux does not use
   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:RK_NA))
   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:RK_NA))
   call RK_FLUX(RK_NV_PASS d=d, q=qL, qa=qaL(1:RK_NA), f=fL(1:RK_NV))
   call RK_FLUX(RK_NV_PASS d=d, q=qR, qa=qaR(1:RK_NA), f=fR(1:RK_NV))
   call RK_EINFELDT(RK_NV_PASS gamma=gamma, d=d, qaL=qaL(1:RK_NA), qaR=qaR(1:RK_NA), sL=sL, sR=sR)
   call RK_HLLC_CORE(RK_NV_PASS d=d, qL=qL, qaL=qaL(1:RK_NA), qR=qR, qaR=qaR(1:RK_NA), fL=fL(1:RK_NV), &
                     fR=fR(1:RK_NV), sL=sL, sR=sR, f=f, sM=sM)
   endsubroutine RK_HLLC

   pure subroutine RK_HLLC_WAVES(RK_NV_DUMMY gamma, d, qL, qR, f, sL, sR, sM)
   !< The HLLC flux of two ideal-gas states, and the outer and contact speeds it used.
   RK_NV_DECL
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RK_NV)      !< Left state.
   real(R_P),    intent(in)  :: qR(RK_NV)      !< Right state.
   real(R_P),    intent(out) :: f(RK_NV)       !< Flux.
   real(R_P),    intent(out) :: sL, sR, sM  !< Outer and contact wave speeds.
   real(R_P)                 :: qaL(RK_NAL), qaR(RK_NAL) !< Auxiliary states.
   real(R_P)                 :: fL(RK_NVL), fR(RK_NVL) !< Physical fluxes.
   !$acc routine seq
   !$omp declare target

   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:RK_NA))
   call RK_C2A(RK_NV_PASS gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:RK_NA))
   call RK_FLUX(RK_NV_PASS d=d, q=qL, qa=qaL(1:RK_NA), f=fL(1:RK_NV))
   call RK_FLUX(RK_NV_PASS d=d, q=qR, qa=qaR(1:RK_NA), f=fR(1:RK_NV))
   call RK_EINFELDT(RK_NV_PASS gamma=gamma, d=d, qaL=qaL(1:RK_NA), qaR=qaR(1:RK_NA), sL=sL, sR=sR)
   call RK_HLLC_CORE(RK_NV_PASS d=d, qL=qL, qaL=qaL(1:RK_NA), qR=qR, qaR=qaR(1:RK_NA), fL=fL(1:RK_NV), &
                     fR=fR(1:RK_NV), sL=sL, sR=sR, f=f, sM=sM)
   endsubroutine RK_HLLC_WAVES

   ! private procedures
   pure subroutine RK_STAR(RK_NV_DUMMY d, s, sM, q, qa, fK, f)
   !< The HLLC star-region flux `f_K + S_K (q*_K - q_K)` of the side `K` with outer speed `s` (FLUME's
   !< `compute_hllc_star_flux`, its operations: the velocities and the pressure read from `qa`). The star state is held
   !< in a local array, as FLUME holds it: forming each flux component at once, without the array, was faster on an A30
   !< at nv = 9 and 10 (step 3.6) but is bitwise FLUME only without FMA contraction (nvfortran `-fast`: 12,928,653 of
   !< 822,000,000 values differ, 2.0e-12), so decision D2 keeps the array.
   RK_NV_DECL
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: s           !< Outer wave speed of the side.
   real(R_P),    intent(in)  :: sM          !< Contact speed.
   real(R_P),    intent(in)  :: q(RK_NV)       !< Conservative variables of the side.
   real(R_P),    intent(in)  :: qa(RK_NA)    !< Auxiliary state of the side (velocities and pressure read).
   real(R_P),    intent(in)  :: fK(RK_NV)      !< Physical flux of the side.
   real(R_P),    intent(out) :: f(RK_NV)       !< Star-region flux.
   real(R_P)                 :: qs(RK_NVL) !< Star state.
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
#if RK_SCALARS
   do v=RUTH_NV_EULER+1, RK_NV ! advected components, the specific value carried across the contact
      qs(v) = c * q(v) / q(RUTH_IQ_R)
   enddo
#endif
   do v=1, RK_NV
      f(v) = fK(v) + s * (qs(v) - q(v))
   enddo
   endsubroutine RK_STAR
