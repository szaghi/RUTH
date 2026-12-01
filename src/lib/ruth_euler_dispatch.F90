!< RUTH, the Euler solver chosen by id at run time, inside a device kernel (plan #1, step 3.3; decision D4).
module ruth_euler_dispatch
!< RUTH, the Euler solver chosen by id at run time, inside a device kernel (plan #1, step 3.3; decision D4).
!<
!< `ruth_euler_riemann(id, nv, gamma, d, qL, qR, f)` calls the entry point of the ideal-gas Euler solver `id`
!< (`RUTH_EULER_SOLVER_LLF`, `_HLL`, `_HLLC` of `ruth_parameters`): one dispatcher per system, never one across systems
!< (D4), so an Euler run never pays the register budget of HLLD. An unknown id returns a NaN flux: `error stop` is not
!< device code (GIDEON's rule). The plan named it `ruth_euler_flux(id, ...)`; that name is the physical flux of step 2.2.
!<
!< Whether a caller should select inside its face loop or hoist the choice out of it is measured in step 3.6 (the
!< dispatcher against static binding) and, inside FLUME's fused face kernel, in step 4.2: see
!< docs/cookbook/run-time-solver.md.
use penf,                 only : I4P
use ruth_euler_solvers,   only : ruth_euler_hll, ruth_euler_hllc, ruth_euler_llf, ruth_euler_hll_nv5,          &
                                 ruth_euler_hll_nv6, ruth_euler_hll_nv9, ruth_euler_hll_nv10, ruth_euler_hllc_nv5,  &
                                 ruth_euler_hllc_nv6, ruth_euler_hllc_nv9, ruth_euler_hllc_nv10, ruth_euler_llf_nv5, &
                                 ruth_euler_llf_nv6, ruth_euler_llf_nv9, ruth_euler_llf_nv10
use ruth_kind_parameters, only : R_P, RUTH_NAN
use ruth_parameters,      only : RUTH_EULER_SOLVER_HLL, RUTH_EULER_SOLVER_HLLC, RUTH_EULER_SOLVER_LLF
implicit none
private
public :: ruth_euler_riemann

contains
   pure subroutine ruth_euler_riemann(id, nv, gamma, d, qL, qR, f)
   !< The flux of the ideal-gas Euler solver `id`; a NaN flux for an unknown id.
   integer(I4P), intent(in)  :: id          !< Solver id (RUTH_EULER_SOLVER_*).
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   !$acc routine seq
   !$omp declare target

   ! the width first, then the solver: one selection level per instance (with the solvers' own selection by `nv`
   ! nested inside the choice of solver, the dispatcher cost 4.8 % over static binding at nv = 5 on an A30, step 3.8)
   select case(nv)
   case(5_I4P)
      select case(id)
      case(RUTH_EULER_SOLVER_LLF)  ; call ruth_euler_llf_nv5(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case(RUTH_EULER_SOLVER_HLL)  ; call ruth_euler_hll_nv5(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case(RUTH_EULER_SOLVER_HLLC) ; call ruth_euler_hllc_nv5(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case default ; f = RUTH_NAN
      endselect
   case(6_I4P)
      select case(id)
      case(RUTH_EULER_SOLVER_LLF)  ; call ruth_euler_llf_nv6(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case(RUTH_EULER_SOLVER_HLL)  ; call ruth_euler_hll_nv6(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case(RUTH_EULER_SOLVER_HLLC) ; call ruth_euler_hllc_nv6(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case default ; f = RUTH_NAN
      endselect
   case(9_I4P)
      select case(id)
      case(RUTH_EULER_SOLVER_LLF)  ; call ruth_euler_llf_nv9(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case(RUTH_EULER_SOLVER_HLL)  ; call ruth_euler_hll_nv9(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case(RUTH_EULER_SOLVER_HLLC) ; call ruth_euler_hllc_nv9(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case default ; f = RUTH_NAN
      endselect
   case(10_I4P)
      select case(id)
      case(RUTH_EULER_SOLVER_LLF)  ; call ruth_euler_llf_nv10(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case(RUTH_EULER_SOLVER_HLL)  ; call ruth_euler_hll_nv10(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case(RUTH_EULER_SOLVER_HLLC) ; call ruth_euler_hllc_nv10(gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case default ; f = RUTH_NAN
      endselect
   case default
      select case(id)
      case(RUTH_EULER_SOLVER_LLF)  ; call ruth_euler_llf(nv=nv, gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case(RUTH_EULER_SOLVER_HLL)  ; call ruth_euler_hll(nv=nv, gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case(RUTH_EULER_SOLVER_HLLC) ; call ruth_euler_hllc(nv=nv, gamma=gamma, d=d, qL=qL, qR=qR, f=f)
      case default ; f = RUTH_NAN
      endselect
   endselect
   endsubroutine ruth_euler_riemann
endmodule ruth_euler_dispatch
