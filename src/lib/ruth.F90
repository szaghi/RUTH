!< RUTH, Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems: the library's entry point.
module ruth
!< RUTH, Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems: the library's entry point.
!<
!< A client needs `use ruth` only: it re-exports the working kinds, the state layout and every kernel. The Riemann solvers
!< (the single source of truth for those of ADAM) are added behind this module, each a `pure`, device-callable kernel
!< that takes the two states at a face and returns the flux between them.
use penf, only : I4P, I8P, R4P, R8P
use ruth_euler
use ruth_euler_exact
use ruth_euler_speeds
use ruth_kind_parameters, only : R_P, RUTH_EXACT_TOLERANCE
use ruth_parameters
implicit none
private
public :: I4P, I8P, R4P, R8P, R_P
! state layout, widths and solver ids (ruth_parameters)
public :: RUTH_IQ_R, RUTH_IQ_RU, RUTH_IQ_RV, RUTH_IQ_RW, RUTH_IQ_RE
public :: RUTH_IA_R, RUTH_IA_U, RUTH_IA_V, RUTH_IA_W, RUTH_IA_P, RUTH_IA_T, RUTH_IA_H, RUTH_IA_A, RUTH_IA_S
public :: RUTH_NV_EULER, RUTH_NA_EULER, RUTH_NV_MAX, RUTH_NA_MAX
public :: RUTH_EULER_LLF, RUTH_EULER_HLL, RUTH_EULER_HLLC
public :: RUTH_EXACT_ITERATIONS_MAX, RUTH_EXACT_TOLERANCE
! the Euler system layer (ruth_euler)
public :: ruth_euler_conservative_to_auxiliary, ruth_euler_primitive_to_conservative, ruth_euler_flux
public :: ruth_euler_eigenvalues, ruth_euler_eigenvectors, ruth_euler_roe_average
! the exact Riemann solver (ruth_euler_exact)
public :: ruth_euler_exact_star, ruth_euler_exact_sample, ruth_euler_exact_flux
! the wave-speed estimates (ruth_euler_speeds)
public :: ruth_euler_speeds_einfeldt, ruth_euler_speeds_davis, ruth_euler_speed_contact
endmodule ruth
