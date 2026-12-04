!< RUTH, the working real kind of the solvers.
module ruth_kind_parameters
!< RUTH, the working real kind of the solvers.
!<
!< Every kernel computes in PENF's R_P, chosen when RUTH (and PENF, compiled from its sources by the same build mode)
!< is built: -D_R_P_IS_R4P, -D_R_P_IS_R8P, or nothing (R8P, PENF's default). One precision per build, no generic
!< interfaces: the kernels are compiled once, for that kind. A literal whose meaning depends on the kind lives here,
!< one set per kind behind the same macros, never in a kernel (SETH's convention).
!<
!< A compile-time check ties the macro to PENF's R_P: a build that defines it for RUTH but not for PENF (or the
!< reverse) stops with a division by zero in a constant expression.
use penf, only : I4P, I8P, R_P, R4P, R8P
implicit none
private
public :: R_P
public :: RUTH_BARO_SECANT_MIN
public :: RUTH_MHD_EPS_BT, RUTH_MHD_EPS_FS, RUTH_MHD_EPS_HLLD
public :: RUTH_EXACT_TOLERANCE
public :: RUTH_NAN

#if defined _R_P_IS_R4P
integer, parameter :: KIND_CHECK = 1/merge(1, 0, R_P == R4P) !< Stops the build if PENF's R_P is not R4P.
real(R_P), parameter :: RUTH_NAN = transfer(-1_I4P, 1._R4P) !< A quiet NaN (all bits set): the result of an invalid
                                                          !< input, where device code cannot stop.
real(R_P), parameter :: RUTH_EXACT_TOLERANCE = 1.e-5_R_P !< Newton of the exact solver stops when the relative change
                                                         !< of the pressure is below it: about 80 epsilon of R4P, so
                                                         !< the quadratic step after it is at roundoff.
real(R_P), parameter :: RUTH_BARO_SECANT_MIN = 5.e-3_R_P !< Relative density gap below which the barotropic Roe sound
                                                         !< speed is c(rho mean), not the secant: eps^(1/3) of R4P,
                                                         !< where the secant's cancellation error eps / gap equals the
                                                         !< mean's O(gap^2) (FLUME's rule, R8P only, gives 1e-6).
real(R_P), parameter :: RUTH_MHD_EPS_BT = 5.e-4_R_P   !< MHD degenerate thresholds: FLUME's 1e-12 of R8P is about
real(R_P), parameter :: RUTH_MHD_EPS_FS = 5.e-4_R_P   !< 4500 epsilon; the same multiple of R4P's epsilon.
real(R_P), parameter :: RUTH_MHD_EPS_HLLD = 5.e-4_R_P !<
#elif defined _R_P_IS_R16P
#error "RUTH: R16P is not supported (no device code, no caller)"
#else
integer, parameter :: KIND_CHECK = 1/merge(1, 0, R_P == R8P) !< Stops the build if PENF's R_P is not R8P.
real(R_P), parameter :: RUTH_NAN = transfer(-1_I8P, 1._R8P) !< A quiet NaN (all bits set): the result of an invalid
                                                          !< input, where device code cannot stop.
real(R_P), parameter :: RUTH_EXACT_TOLERANCE = 1.e-12_R_P !< Newton of the exact solver stops when the relative change
                                                          !< of the pressure is below it: Newton converges
                                                          !< quadratically, so the last iterate is at roundoff.
real(R_P), parameter :: RUTH_BARO_SECANT_MIN = 1.e-6_R_P !< Relative density gap below which the barotropic Roe sound
                                                         !< speed is c(rho mean), not the secant (FLUME's
                                                         !< ROE_SECANT_MIN: both errors below 2e-10).
real(R_P), parameter :: RUTH_MHD_EPS_BT = 1.e-12_R_P   !< Degenerate transverse field: |B_t| <= EPS_BT max(|B|,
                                                       !< sqrt(rho) a) (FLUME's EPS_BT).
real(R_P), parameter :: RUTH_MHD_EPS_FS = 1.e-12_R_P   !< Degenerate fast-slow pair (triple umbilic): c_f^2 - c_s^2
                                                       !< <= EPS_FS c_f^2 (FLUME's EPS_FS).
real(R_P), parameter :: RUTH_MHD_EPS_HLLD = 1.e-12_R_P !< Degenerate HLLD star: |rho d (S - S_M) - B_n^2| <= EPS_HLLD
                                                       !< (|rho d (S - S_M)| + B_n^2) (FLUME's EPS_HLLD).
#endif
endmodule ruth_kind_parameters
