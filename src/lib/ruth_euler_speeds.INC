!< RUTH, the wave speeds the solvers call: one body (plan #1, step 3.8, decision D3 fallback C).
!<
!< Compiled with a run-time width (`nv` a dummy, the locals sized by the largest width) and once per fixed width (the
!< loops and locals of constant size, as FLUME's instances): the including module defines the width and routine-name
!< macros first (`ruth_euler_solvers_nv5.F90` lists them). The arithmetic is FLUME's, operation for operation (D2).
   pure subroutine RK_EINFELDT(RK_NV_DUMMY gamma, d, qaL, qaR, sL, sR)
   !< Einfeldt's outer speeds on the Roe average of the two auxiliary states.
   RK_NV_DECL
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qaL(RK_NA)   !< Left auxiliary variables.
   real(R_P),    intent(in)  :: qaR(RK_NA)   !< Right auxiliary variables.
   real(R_P),    intent(out) :: sL, sR      !< Left and right wave speeds.
   real(R_P)                 :: roe(RK_NAL) !< Roe average (no automatic array: device code).
   !$acc routine seq
   !$omp declare target

   call RK_ROE(RK_NV_PASS gamma=gamma, qaL=qaL, qaR=qaR, roe=roe(1:RK_NA))
   sL = min(qaL(RUTH_IA_U+d-1) - qaL(RUTH_IA_A), roe(RUTH_IA_U+d-1) - roe(RUTH_IA_A))
   sR = max(qaR(RUTH_IA_U+d-1) + qaR(RUTH_IA_A), roe(RUTH_IA_U+d-1) + roe(RUTH_IA_A))
   endsubroutine RK_EINFELDT

   pure subroutine RK_CONTACT(rL, unL, pL, rR, unR, pR, sL, sR, sM)
   !< Batten's contact speed from each side's density, normal velocity, pressure and the outer speeds.
   real(R_P), intent(in)  :: rL, unL, pL !< Left density, normal velocity, pressure.
   real(R_P), intent(in)  :: rR, unR, pR !< Right density, normal velocity, pressure.
   real(R_P), intent(in)  :: sL, sR      !< Outer wave speeds.
   real(R_P), intent(out) :: sM          !< Contact speed.
   !$acc routine seq
   !$omp declare target

   sM = (pR - pL + rL * unL * (sL - unL) - rR * unR * (sR - unR)) / &
        (rL * (sL - unL) - rR * (sR - unR))
   endsubroutine RK_CONTACT
