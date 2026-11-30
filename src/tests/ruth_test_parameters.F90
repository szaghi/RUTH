!< RUTH tests: the tolerances and budgets of the tests, one set per working kind, fixed before the kernels they judge.
module ruth_test_parameters
!< RUTH tests: the tolerances and budgets of the tests, one set per working kind, fixed before the kernels they judge.
!<
!< The plan states its gates in R8P (1e-12, 1e-6, ...). A test that also runs in R4P takes the R4P twin of each value:
!< the same number of units of roundoff where the error is roundoff, and the value where truncation dominates
!< measured once and recorded here with its reason. A tolerance is never widened to make a test pass: a change of one
!< of these numbers is a change of the gate, and goes in its own commit.
use ruth_kind_parameters, only : R_P
implicit none
private
public :: TOL_EIGEN, TOL_JACOBIAN, TOL_EXACT_RESIDUAL, TOL_EXACT_CROSS, TOL_EXACT_VACUUM

#if defined _R_P_IS_R4P
! R4P: epsilon 1.2e-7; the R8P gates of 1e-12 are 4500 epsilon, and their R4P twins the same multiple.
real(R_P), parameter :: TOL_EIGEN          = 5.e-4_R_P !< L R = I and L F = Lambda L q, relative to the summands.
real(R_P), parameter :: TOL_JACOBIAN       = 2.e-2_R_P !< Central differences in R4P: truncation and cancellation are
                                                       !< both near eps^(2/3) = 2.4e-5 per entry, times the scale of
                                                       !< the entries of A over its largest one; measured 2.4e-3
                                                       !< (2026-11-30, 360,000 Jacobians), R8P 3.6e-9.
real(R_P), parameter :: TOL_EXACT_RESIDUAL = 5.e-4_R_P !< Residual of the pressure function, relative to the speeds.
real(R_P), parameter :: TOL_EXACT_CROSS    = 1.e-3_R_P !< Exact solver against the contact-velocity iteration.
real(R_P), parameter :: TOL_EXACT_VACUUM   = 5.e-4_R_P !< Vacuum states against their closed form.
#else
real(R_P), parameter :: TOL_EIGEN          = 1.e-12_R_P !< L R = I and L F = Lambda L q, relative to the summands.
real(R_P), parameter :: TOL_JACOBIAN       = 1.e-6_R_P  !< Flux Jacobian R Lambda L against central differences.
real(R_P), parameter :: TOL_EXACT_RESIDUAL = 1.e-12_R_P !< Residual of the pressure function, relative to the speeds.
real(R_P), parameter :: TOL_EXACT_CROSS    = 1.e-10_R_P !< Exact solver against the contact-velocity iteration.
real(R_P), parameter :: TOL_EXACT_VACUUM   = 1.e-12_R_P !< Vacuum states against their closed form.
#endif
endmodule ruth_test_parameters
