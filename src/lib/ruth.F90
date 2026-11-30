!< RUTH, Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems: the library's entry point.
module ruth
!< RUTH, Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems: the library's entry point.
!<
!< Seed of the repository: it re-exports the working kinds, so a client needs `use ruth` only. The Riemann solvers
!< (the single source of truth for those of ADAM) are added behind this module, each a `pure`, device-callable kernel
!< that takes the two states at a face and returns the flux between them.
use penf, only : I4P, I8P, R4P, R8P
use ruth_kind_parameters
implicit none
private
public :: I4P, I8P, R4P, R8P, R_P
endmodule ruth
