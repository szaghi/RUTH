!< RUTH, the MHD solver chosen by id at run time, inside a device kernel (plan #1, steps 5.3, 5.4; decision D4).
module ruth_mhd_dispatch
!< RUTH, the MHD solver chosen by id at run time, inside a device kernel (plan #1, steps 5.3, 5.4; decision D4).
!<
!< One dispatcher per system (D4), so an Euler run never pays the register budget of HLLD: `ruth_mhd_riemann` for MHD
!< without divergence control (ids `RUTH_MHD_SOLVER_LLF`, `_HLL`, `_HLLD`). The signature carries HLLD's fallback flag
!< for every id: LLF and HLL return it `.false.`. An unknown id returns a NaN flux and the flag `.false.`: `error stop`
!< is not device code.
use penf,                 only : I4P
use ruth_kind_parameters, only : R_P, RUTH_NAN
use ruth_mhd_solvers,     only : ruth_mhd_eglm_hll, ruth_mhd_eglm_hlld, ruth_mhd_eglm_llf, ruth_mhd_glm_hll,          &
                                 ruth_mhd_glm_hlld, ruth_mhd_glm_llf, ruth_mhd_hll, ruth_mhd_hlld, ruth_mhd_llf
use ruth_parameters,      only : RUTH_MHD_SOLVER_HLL, RUTH_MHD_SOLVER_HLLD, RUTH_MHD_SOLVER_LLF, RUTH_NV_MHD, &
                                 RUTH_NV_MHD_EGLM, RUTH_NV_MHD_GLM
implicit none
private
public :: ruth_mhd_riemann, ruth_mhd_glm_riemann, ruth_mhd_eglm_riemann

contains
   pure subroutine ruth_mhd_riemann(id, gamma, d, qL, qR, f, fallback)
   !< The flux of the MHD solver `id`; a NaN flux for an unknown id.
   integer(I4P), intent(in)  :: id              !< Solver id (RUTH_MHD_SOLVER_*).
   real(R_P),    intent(in)  :: gamma           !< Specific heats ratio.
   integer(I4P), intent(in)  :: d               !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD)  !< Flux.
   logical,      intent(out) :: fallback        !< HLLD fell back to HLL (always `.false.` for LLF and HLL).
   !$acc routine seq
   !$omp declare target

   fallback = .false.
   select case(id)
   case(RUTH_MHD_SOLVER_LLF)  ; call ruth_mhd_llf(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_MHD_SOLVER_HLL)  ; call ruth_mhd_hll(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_MHD_SOLVER_HLLD) ; call ruth_mhd_hlld(gamma=gamma, d=d, qL=qL, qR=qR, f=f, fallback=fallback)
   case default ; f = RUTH_NAN
   endselect
   endsubroutine ruth_mhd_riemann

   pure subroutine ruth_mhd_glm_riemann(id, ch, gamma, d, qL, qR, f, fallback)
   !< The flux of the MHD solver `id` with mixed GLM cleaning; a NaN flux for an unknown id.
   integer(I4P), intent(in)  :: id                   !< Solver id (RUTH_MHD_SOLVER_*).
   real(R_P),    intent(in)  :: ch                   !< Cleaning speed.
   real(R_P),    intent(in)  :: gamma                !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                    !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_GLM)  !< Flux.
   logical,      intent(out) :: fallback             !< HLLD fell back to HLL (always `.false.` for LLF and HLL).
   !$acc routine seq
   !$omp declare target

   fallback = .false.
   select case(id)
   case(RUTH_MHD_SOLVER_LLF)  ; call ruth_mhd_glm_llf(ch=ch, gamma=gamma, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_MHD_SOLVER_HLL)  ; call ruth_mhd_glm_hll(ch=ch, gamma=gamma, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_MHD_SOLVER_HLLD) ; call ruth_mhd_glm_hlld(ch=ch, gamma=gamma, d=d, qL=qL, qR=qR, f=f, fallback=fallback)
   case default ; f = RUTH_NAN
   endselect
   endsubroutine ruth_mhd_glm_riemann

   pure subroutine ruth_mhd_eglm_riemann(id, ch, gamma, d, qL, qR, f, fallback)
   !< The flux of the MHD solver `id` with EGLM cleaning; a NaN flux for an unknown id.
   integer(I4P), intent(in)  :: id                   !< Solver id (RUTH_MHD_SOLVER_*).
   real(R_P),    intent(in)  :: ch                   !< Cleaning speed.
   real(R_P),    intent(in)  :: gamma                !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                    !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD_EGLM) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD_EGLM) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MHD_EGLM)  !< Flux.
   logical,      intent(out) :: fallback             !< HLLD fell back to HLL (always `.false.` for LLF and HLL).
   !$acc routine seq
   !$omp declare target

   fallback = .false.
   select case(id)
   case(RUTH_MHD_SOLVER_LLF)  ; call ruth_mhd_eglm_llf(ch=ch, gamma=gamma, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_MHD_SOLVER_HLL)  ; call ruth_mhd_eglm_hll(ch=ch, gamma=gamma, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_MHD_SOLVER_HLLD) ; call ruth_mhd_eglm_hlld(ch=ch, gamma=gamma, d=d, qL=qL, qR=qR, f=f, fallback=fallback)
   case default ; f = RUTH_NAN
   endselect
   endsubroutine ruth_mhd_eglm_riemann
endmodule ruth_mhd_dispatch
