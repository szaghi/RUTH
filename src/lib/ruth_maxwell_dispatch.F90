!< RUTH, the Maxwell solver chosen by id at run time, inside a device kernel (decision D4).
module ruth_maxwell_dispatch
!< RUTH, the Maxwell solver chosen by id at run time, inside a device kernel (decision D4).
!<
!< One dispatcher per system (D4): Maxwell's equations have their own, never shared with Euler's or MHD's. The ids are
!< `RUTH_MAXWELL_SOLVER_LLF` and `RUTH_MAXWELL_SOLVER_HLL`, both on the caller's speed `c`. An unknown id returns a NaN
!< flux: `error stop` is not device code.
use penf,                 only : I4P
use ruth_kind_parameters, only : R_P, RUTH_NAN
use ruth_maxwell,         only : ruth_maxwell_hll, ruth_maxwell_llf
use ruth_parameters,      only : RUTH_MAXWELL_SOLVER_HLL, RUTH_MAXWELL_SOLVER_LLF, RUTH_NV_MAXWELL
implicit none
private
public :: ruth_maxwell_riemann

contains
   pure subroutine ruth_maxwell_riemann(id, eps, mu, c, d, qL, qR, f)
   !< The flux of the Maxwell solver `id`; a NaN flux for an unknown id.
   integer(I4P), intent(in)  :: id                  !< Solver id (RUTH_MAXWELL_SOLVER_*).
   real(R_P),    intent(in)  :: eps                 !< Permittivity.
   real(R_P),    intent(in)  :: mu                  !< Permeability.
   real(R_P),    intent(in)  :: c                   !< Speed of the solver (the light speed, or larger).
   integer(I4P), intent(in)  :: d                   !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MAXWELL) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MAXWELL) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_MAXWELL)  !< Flux.
   !$acc routine seq
   !$omp declare target

   select case(id)
   case(RUTH_MAXWELL_SOLVER_LLF) ; call ruth_maxwell_llf(eps=eps, mu=mu, c=c, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_MAXWELL_SOLVER_HLL) ; call ruth_maxwell_hll(eps=eps, mu=mu, c=c, d=d, qL=qL, qR=qR, f=f)
   case default ; f = RUTH_NAN
   endselect
   endsubroutine ruth_maxwell_riemann
endmodule ruth_maxwell_dispatch
