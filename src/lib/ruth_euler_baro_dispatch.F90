!< RUTH, the barotropic Euler solver chosen by id at run time, inside a device kernel (plan #1, step 5.1; decision D4).
module ruth_euler_baro_dispatch
!< RUTH, the barotropic Euler solver chosen by id at run time, inside a device kernel (plan #1, step 5.1; decision D4).
!<
!< One dispatcher per system (D4): the barotropic gas has its own, never shared with the ideal gas's
!< (`ruth_euler_riemann`). The ids are the Euler ones (`RUTH_EULER_SOLVER_LLF`, `_HLL`, `_HLLC`): the same three
!< solvers. `ruth_euler_baro_riemann` takes the caller's pressures and sound speeds (and the Roe sound speed, read by
!< HLL and HLLC only), `ruth_euler_iso_riemann` the isothermal `c0^2`. An unknown id returns a NaN flux: `error stop`
!< is not device code.
use penf,                 only : I4P
use ruth_euler_baro,      only : ruth_euler_baro_hll, ruth_euler_baro_hllc, ruth_euler_baro_llf, ruth_euler_iso_hll, &
                                 ruth_euler_iso_hllc, ruth_euler_iso_llf
use ruth_kind_parameters, only : R_P, RUTH_NAN
use ruth_parameters,      only : RUTH_EULER_SOLVER_HLL, RUTH_EULER_SOLVER_HLLC, RUTH_EULER_SOLVER_LLF, RUTH_NV_EULER
implicit none
private
public :: ruth_euler_baro_riemann, ruth_euler_iso_riemann

contains
   pure subroutine ruth_euler_baro_riemann(id, d, qL, qR, pL, pR, aL, aR, aRoe, f)
   !< The flux of the barotropic solver `id`, the equation of state the caller's; a NaN flux for an unknown id.
   integer(I4P), intent(in)  :: id                !< Solver id (RUTH_EULER_SOLVER_*).
   integer(I4P), intent(in)  :: d                 !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_EULER) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_EULER) !< Right state.
   real(R_P),    intent(in)  :: pL, pR            !< Pressures P(rho).
   real(R_P),    intent(in)  :: aL, aR            !< Sound speeds sqrt(dP/drho).
   real(R_P),    intent(in)  :: aRoe              !< Sound speed of the Roe average (not read by LLF).
   real(R_P),    intent(out) :: f(RUTH_NV_EULER)  !< Flux.
   !$acc routine seq
   !$omp declare target

   select case(id)
   case(RUTH_EULER_SOLVER_LLF)
      call ruth_euler_baro_llf(d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, f=f)
   case(RUTH_EULER_SOLVER_HLL)
      call ruth_euler_baro_hll(d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, aRoe=aRoe, f=f)
   case(RUTH_EULER_SOLVER_HLLC)
      call ruth_euler_baro_hllc(d=d, qL=qL, qR=qR, pL=pL, pR=pR, aL=aL, aR=aR, aRoe=aRoe, f=f)
   case default
      f = RUTH_NAN
   endselect
   endsubroutine ruth_euler_baro_riemann

   pure subroutine ruth_euler_iso_riemann(id, c02, d, qL, qR, f)
   !< The flux of the isothermal solver `id`; a NaN flux for an unknown id.
   integer(I4P), intent(in)  :: id                !< Solver id (RUTH_EULER_SOLVER_*).
   real(R_P),    intent(in)  :: c02               !< Isothermal sound speed squared c0^2.
   integer(I4P), intent(in)  :: d                 !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(RUTH_NV_EULER) !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_EULER) !< Right state.
   real(R_P),    intent(out) :: f(RUTH_NV_EULER)  !< Flux.
   !$acc routine seq
   !$omp declare target

   select case(id)
   case(RUTH_EULER_SOLVER_LLF)  ; call ruth_euler_iso_llf(c02=c02, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_EULER_SOLVER_HLL)  ; call ruth_euler_iso_hll(c02=c02, d=d, qL=qL, qR=qR, f=f)
   case(RUTH_EULER_SOLVER_HLLC) ; call ruth_euler_iso_hllc(c02=c02, d=d, qL=qL, qR=qR, f=f)
   case default ; f = RUTH_NAN
   endselect
   endsubroutine ruth_euler_iso_riemann
endmodule ruth_euler_baro_dispatch
