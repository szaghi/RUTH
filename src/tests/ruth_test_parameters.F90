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
public :: TOL_EIGEN, TOL_JACOBIAN, TOL_EXACT_RESIDUAL, TOL_EXACT_CROSS, TOL_EXACT_VACUUM, TOL_EXACT_FLUX
public :: TOL_ROE_SHOCK, ULPS_EQUAL_STATES, TOL_MIRROR_HLLC
public :: BUDGET_TORO_LLF, BUDGET_TORO_HLL, BUDGET_TORO_HLLC, BUDGET_TORO_HLLEM, BUDGET_TORO_TS, BUDGET_ROE_SONIC
public :: TOL_GOLDEN

! Units of roundoff within which the Einfeldt speeds and Batten's contact speed of two equal states are u_n -+ a and
! u_n. The Roe-average sound speed sqrt((gamma-1)(H - |u|^2/2)) and sqrt(gamma p/rho) agree only to the roundoff of the
! former, whose difference cancels when |u| >> a: its unit is eps (gamma-1)(H + |u|^2/2)/a, and Einfeldt's min/max take
! the larger of the two. Measured 2.3 of these units (14.7 ulps of |u_n| + a) on 600,000 states, 2026-11-30. Plan step
! 3.1 asked "exactly": Davis's speeds are, Einfeldt's cannot be.
real(R_P), parameter :: ULPS_EQUAL_STATES = 4._R_P

! Budgets of plan step 3.2, frozen before its kernels were written (2026-11-30, in the commit of step 3.1): the largest
! difference between an approximate flux and the exact solver's Godunov flux at the initial discontinuity of each of
! Toro's five tests, over the components, relative to the largest component of the exact flux. A priori and loose: a
! formula defect (a sign, a side, a missing term) moves the flux by O(1) of itself; the approximate solvers' own error
! is smaller, LLF's the largest (it smears the contact). Kind-independent: these are truncation errors, not roundoff.
real(R_P), parameter :: BUDGET_TORO_LLF  = 1.0_R_P !< LLF against the exact flux.
real(R_P), parameter :: BUDGET_TORO_HLL  = 0.5_R_P !< HLL against the exact flux.
real(R_P), parameter :: BUDGET_TORO_HLLC = 0.5_R_P !< HLLC against the exact flux.

! Budgets of plan step 6.1, frozen before its kernels were written (2026-12-04, night 2026-12-04-ci-phase5-phase6, ahead
! of ruth_euler_hllem.F90 and ruth_euler_two_shock.F90), on check 5's normalisation (the larger of the exact flux's and
! the data fluxes' largest components). HLLEM is HLL with the linearly degenerate fields restored: HLL's budget. The
! two-shock solver's star values are approximate but its waves are sampled with the exact relations: a tenth of it.
real(R_P), parameter :: BUDGET_TORO_HLLEM = 0.5_R_P  !< HLLEM against the exact flux.
real(R_P), parameter :: BUDGET_TORO_TS    = 0.05_R_P !< The two-shock solver against the exact flux.

! Budget of plan step 6.2, frozen before ruth_euler_solver_roe.F90 was written (2026-12-04): on three pairs of states of
! one left rarefaction straddling its sonic point (u - a = -+0.25 a, -+0.5 a, -+0.75 a of the sonic sound speed), the
! largest component of |F - F_exact| relative to the largest component of the sonic defect of the central average,
! |(f_L + f_R)/2 - F_exact|. A fixed Roe flux must remove at least half of that defect; Roe without a fix, whose sonic
! wave speed is near zero, keeps most of it (ruth_xfail_roe_nofix).
real(R_P), parameter :: BUDGET_ROE_SONIC = 0.5_R_P !< Roe with an entropy fix at a sonic point, of the central defect.

! HLLC's mirror symmetry (check 4 of ruth_test_euler_fluxes, and LLF's and HLL's where FMA contraction is on): FLUME's
! arithmetic of Batten's contact speed adds `(p_R - p_L) + A - B` in one order and its mirror in the other, so the two
! differ by the roundoff of that sum, amplified where it cancels. The error has a long tail: over 5000 seeds of 10,000
! pairs (2026-12-03) the largest was 3.4e-12 (gfortran; nvfortran 8.5e-13, ifx 7.3e-13) and 129 seeds exceeded the
! former 1e-13; in R4P 9.2e-4, at the same seed. The R8P value is the plan's 1e-12 and the R4P one its twin (4500 eps):
! 2 of the 5000 gfortran seeds and 1 of the 5000 R4P seeds still exceed them, so the suite's fixed seed
! (ruth_test_random) is what keeps the check deterministic. A bound scaled by the conditioning of the sum would not
! have that tail.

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
real(R_P), parameter :: TOL_EXACT_FLUX     = 5.e-4_R_P !< Godunov's flux against the flux it must equal.
real(R_P), parameter :: TOL_ROE_SHOCK      = 5.e-4_R_P !< Roe's property: the Roe speed of a shock is its speed.
real(R_P), parameter :: TOL_GOLDEN         = 1.e-4_R_P !< The R8P golden values recomputed in R4P (and its exact
                                                       !< solver's Newton tolerance of 1e-5).
real(R_P), parameter :: TOL_MIRROR_HLLC    = 5.e-4_R_P !< HLLC's mirror symmetry, relative to the flux (see above).
#else
real(R_P), parameter :: TOL_EIGEN          = 1.e-12_R_P !< L R = I and L F = Lambda L q, relative to the summands.
real(R_P), parameter :: TOL_JACOBIAN       = 1.e-6_R_P  !< Flux Jacobian R Lambda L against central differences.
real(R_P), parameter :: TOL_EXACT_RESIDUAL = 1.e-12_R_P !< Residual of the pressure function, relative to the speeds.
real(R_P), parameter :: TOL_EXACT_CROSS    = 1.e-10_R_P !< Exact solver against the contact-velocity iteration.
real(R_P), parameter :: TOL_EXACT_VACUUM   = 1.e-12_R_P !< Vacuum states against their closed form.
real(R_P), parameter :: TOL_EXACT_FLUX     = 1.e-12_R_P !< Godunov's flux against the flux it must equal.
real(R_P), parameter :: TOL_ROE_SHOCK      = 1.e-12_R_P !< Roe's property: the Roe speed of a shock is its speed.
real(R_P), parameter :: TOL_GOLDEN         = 1.e-13_R_P !< The golden values, any compiler, of the flux's size.
real(R_P), parameter :: TOL_MIRROR_HLLC    = 1.e-12_R_P !< HLLC's mirror symmetry, relative to the flux (see above).
#endif
endmodule ruth_test_parameters
