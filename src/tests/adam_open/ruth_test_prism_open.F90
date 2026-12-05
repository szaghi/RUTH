!< RUTH test support: ADAM's PRISM Maxwell flux and LLF, transcribed from the frozen record (R8P, FoBiS-only).
module ruth_test_prism_open
!< RUTH test support: ADAM's PRISM Maxwell flux and LLF, transcribed from the frozen record (R8P, FoBiS-only).
!<
!< The record is `notes/adam-reference/prism/` (ADAM e47afa81, `SHA256SUMS`). Its `adam_prism_riemann_library.F90` cannot
!< be compiled by RUTH's test modes unchanged: eight of its lines add a term with a leading unary minus, `a + -b * c`, a
!< compiler extension that `gfortran -std=f2018` rejects ("Unary operator following arithmetic operator"), and the module
!< uses `adam_prism_physics_object`, whose own dependencies (ADAM's INI parser and MPI handler, FiNeR, PRISM's numerics)
!< RUTH cannot build. The three routines the bitwise test needs are therefore copied here from the record line for line,
!< with one change: each of those eight terms is put in parentheses, `a + (-b * c)`, which is how the extension parses
!< it (the unary minus applies to the whole term), so the arithmetic is ADAM's. `diff` of these routines against the
!< record shows those eight lines and nothing else. The six state indices are copied from the record's
!< `adam_prism_physics_object.F90`; `EPS0` and `MU0` come from the frozen `adam_prism_parameters` itself
!< (`src/tests/adam_reference/prism/`, byte for byte). ADAM's HLL is not copied: see `ruth_test_adam_maxwell`.
use :: adam_prism_parameters, only : EPS0, MU0
use :: penf,                  only : I4P, R8P

implicit none
private
public :: compute_riemann_maxwell_llf
public :: compute_convective_fluxes_maxwell
public :: compute_convective_fluxes_maxwell_adim

integer(I4P),  parameter, public :: VAR_DX = 1_I4P !< Conservative variable 1, Dx.
integer(I4P),  parameter, public :: VAR_DY = 2_I4P !< Conservative variable 2, Dy.
integer(I4P),  parameter, public :: VAR_DZ = 3_I4P !< Conservative variable 3, Dz.
integer(I4P),  parameter, public :: VAR_BX = 4_I4P !< Conservative variable 4, Bx.
integer(I4P),  parameter, public :: VAR_BY = 5_I4P !< Conservative variable 5, By.
integer(I4P),  parameter, public :: VAR_BZ = 6_I4P !< Conservative variable 6, Bz.

contains
   subroutine compute_riemann_maxwell_llf(sir, nv, q1, q4, chi, f, lmax)
   !< Solve the Riemann problem between the state 1 (left) and 4 (right) using the Local-Lax-Friedrichs (LLF, Rusanov) solver.
   real(R8P),    intent(in)            :: sir(3)   !< Directional (1=x,2=y,3=z) increment.
   integer(I4P), intent(in)            :: nv       !< Number of conservative varibales.
   real(R8P),    intent(in)            :: q1(1:)   !< Left state.
   real(R8P),    intent(in)            :: q4(1:)   !< Right state.
   real(R8P),    intent(in)            :: chi      !< Coefficiente velocità trasporto errori divergenza campi (non usato)
   real(R8P),    intent(inout)         :: f(1:)    !< Resulting fluxes.
   real(R8P),    intent(out), optional :: lmax     !< Maximum wave speed estimation.
   real(R8P)                           :: F1(1:nv) !< State 1 fluxes.
   real(R8P)                           :: F4(1:nv) !< State 4 fluxes.

   lmax = sqrt(1._R8P/(EPS0*MU0))
   call compute_convective_fluxes_maxwell(sir=sir,q=q1,f=F1,chi=chi)
   call compute_convective_fluxes_maxwell(sir=sir,q=q4,f=F4,chi=chi)
   f(1) = 0.5_R8P*(F1(1)+F4(1)-lmax*(q4(1)-q1(1)))
   f(2) = 0.5_R8P*(F1(2)+F4(2)-lmax*(q4(2)-q1(2)))
   f(3) = 0.5_R8P*(F1(3)+F4(3)-lmax*(q4(3)-q1(3)))
   f(4) = 0.5_R8P*(F1(4)+F4(4)-lmax*(q4(4)-q1(4)))
   f(5) = 0.5_R8P*(F1(5)+F4(5)-lmax*(q4(5)-q1(5)))
   f(6) = 0.5_R8P*(F1(6)+F4(6)-lmax*(q4(6)-q1(6)))
   endsubroutine compute_riemann_maxwell_llf

   subroutine compute_convective_fluxes_maxwell(sir,q,f,chi)
   !< Compute convective fluxes.
   !<
   !<```
   !< Fx(1) =  0       Fy(1) = -Bz/muz  Fz(1) =  By/muy
   !< Fx(2) =  Bz/muz  Fy(2) =  0       Fz(2) = -Bx/mux
   !< Fx(3) = -By/muy  Fy(3) =  Bx/mux  Fz(3) =  0
   !< Fx(4) =  0       Fy(4) =  Dz/epsz Fz(4) = -Dy/epsy
   !< Fx(5) = -Dz/epsz Fy(5) =  0       Fz(5) =  Dx/epsx
   !< Fx(6) =  Dy/epsy Fy(6) = -Dx/epsx Fz(6) =  0
   !<```
   real(R8P), intent(in)    :: sir(3) !< Direction array
   real(R8P), intent(in)    :: q(1:)  !< Auxiliary variables.
   real(R8P), intent(inout) :: f(1:)  !< Conservative fluxes.
   real(R8P), intent(in)    :: chi    !< Coefficiente velocità trasporto errori divergenza campi (non usato)
   !$acc routine seq
   !$omp declare target

   f(VAR_DX) =  0.0_R8P        * sir(1) + (-q(VAR_BZ)/MU0  * sir(2)) +  q(VAR_BY)/MU0  * sir(3)
   f(VAR_DY) =  q(VAR_BZ)/MU0  * sir(1) +  0.0_R8P        * sir(2) + (-q(VAR_BX)/MU0  * sir(3))
   f(VAR_DZ) = -q(VAR_BY)/MU0  * sir(1) +  q(VAR_BX)/MU0  * sir(2) +  0.0_R8P        * sir(3)
   f(VAR_BX) =  0.0_R8P        * sir(1) +  q(VAR_DZ)/EPS0 * sir(2) + (-q(VAR_DY)/EPS0 * sir(3))
   f(VAR_BY) = -q(VAR_DZ)/EPS0 * sir(1) +  0.0_R8P        * sir(2) +  q(VAR_DX)/EPS0 * sir(3)
   f(VAR_BZ) =  q(VAR_DY)/EPS0 * sir(1) + (-q(VAR_DX)/EPS0 * sir(2)) +  0.0_R8P        * sir(3)
   ! if (sir(1).eq.1._R8P) then !X
   !    f(VAR_DX) =  0.0_R8P
   !    f(VAR_DY) =  q(6)/MU0
   !    f(VAR_DZ) = -q(5)/MU0
   !    f(VAR_BX) =  0.0_R8P
   !    f(VAR_BY) = -q(3)/EPS0
   !    f(VAR_BZ) =  q(2)/EPS0
   ! elseif(sir(2).eq.1._R8P) then !Y
   !    f(VAR_DX) = -q(6)/MU0
   !    f(VAR_DY) =  0.0_R8P
   !    f(VAR_DZ) =  q(4)/MU0
   !    f(VAR_BX) =  q(3)/EPS0
   !    f(VAR_BY) =  0.0_R8P
   !    f(VAR_BZ) = -q(1)/EPS0
   ! elseif(sir(3).eq.1._R8P) then  !Z
   !    f(VAR_DX) =  q(5)/MU0
   !    f(VAR_DY) = -q(4)/MU0
   !    f(VAR_DZ) =  0.0_R8P
   !    f(VAR_BX) = -q(2)/EPS0
   !    f(VAR_BY) =  q(1)/EPS0
   !    f(VAR_BZ) =  0.0_R8P
   ! endif
   endsubroutine compute_convective_fluxes_maxwell

   subroutine compute_convective_fluxes_maxwell_adim(sir,q,f,chi)
   !< Compute convective fluxes for the adimensional Maxwell system.
   real(R8P), intent(in)    :: sir(3) !< Direction array
   real(R8P), intent(in)    :: q(1:)  !< Auxiliary variables.
   real(R8P), intent(inout) :: f(1:)  !< Conservative fluxes.
   real(R8P), intent(in)    :: chi    !< Coefficiente velocità trasporto errori divergenza campi (non usato)
   !$acc routine seq
   !$omp declare target

   f(VAR_DX) =  0.0_R8P      * sir(1) + (-q(VAR_BZ) * sir(2)) +  q(VAR_BY) * sir(3)
   f(VAR_DY) =  q(VAR_BZ)    * sir(1) +  0.0_R8P   * sir(2) + (-q(VAR_BX) * sir(3))
   f(VAR_DZ) = -q(VAR_BY)    * sir(1) +  q(VAR_BX) * sir(2) +  0.0_R8P   * sir(3)
   f(VAR_BX) =  0.0_R8P      * sir(1) +  q(VAR_DZ) * sir(2) + (-q(VAR_DY) * sir(3))
   f(VAR_BY) = -q(VAR_DZ)    * sir(1) +  0.0_R8P   * sir(2) +  q(VAR_DX) * sir(3)
   f(VAR_BZ) =  q(VAR_DY)    * sir(1) + (-q(VAR_DX) * sir(2)) +  0.0_R8P   * sir(3)
   endsubroutine compute_convective_fluxes_maxwell_adim
endmodule ruth_test_prism_open
