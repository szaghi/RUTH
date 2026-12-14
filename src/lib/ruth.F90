!< RUTH, Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems: the library's entry point.
module ruth
!< RUTH, Riemann solvers and Upwind fluxes for Two-state Hyperbolic problems: the library's entry point.
!<
!< A client needs `use ruth` only: it re-exports the working kinds, the state layout and every kernel. The Riemann solvers
!< (the single source of truth for those of ADAM) are added behind this module, each a `pure`, device-callable kernel
!< that takes the two states at a face and returns the flux between them.
use penf, only : I4P, I8P, R4P, R8P
use ruth_euler
use ruth_euler_baro
use ruth_euler_baro_dispatch
use ruth_euler_dispatch
use ruth_euler_exact
use ruth_euler_hllc_lowmach
use ruth_euler_solver_hllem
use ruth_euler_solver_roe
use ruth_euler_solvers
use ruth_euler_speeds
use ruth_euler_solver_two_shock
use ruth_mhd
use ruth_mhd_baro
use ruth_mhd_dispatch
use ruth_mhd_solvers
use ruth_euler_solvers_nv5, only : ruth_euler_conservative_to_auxiliary_nv5, ruth_euler_eigenvalues_nv5, &
                                   ruth_euler_eigenvectors_nv5, ruth_euler_flux_nv5, &
                                   ruth_euler_primitive_to_conservative_nv5, ruth_euler_roe_average_nv5
use ruth_euler_solvers_nv6, only : ruth_euler_conservative_to_auxiliary_nv6, ruth_euler_eigenvalues_nv6, &
                                   ruth_euler_eigenvectors_nv6, ruth_euler_flux_nv6, &
                                   ruth_euler_primitive_to_conservative_nv6, ruth_euler_roe_average_nv6
use ruth_euler_solvers_nv9, only : ruth_euler_conservative_to_auxiliary_nv9, ruth_euler_eigenvalues_nv9, &
                                   ruth_euler_eigenvectors_nv9, ruth_euler_flux_nv9, &
                                   ruth_euler_primitive_to_conservative_nv9, ruth_euler_roe_average_nv9
use ruth_euler_solvers_nv10, only : ruth_euler_conservative_to_auxiliary_nv10, ruth_euler_eigenvalues_nv10, &
                                    ruth_euler_eigenvectors_nv10, ruth_euler_flux_nv10, &
                                    ruth_euler_primitive_to_conservative_nv10, ruth_euler_roe_average_nv10
use ruth_maxwell
use ruth_maxwell_dispatch
use ruth_kind_parameters, only : R_P, RUTH_BARO_SECANT_MIN, RUTH_EXACT_TOLERANCE, RUTH_MHD_EPS_BT, RUTH_MHD_EPS_FS, &
                                 RUTH_MHD_EPS_HLLD, RUTH_NAN
use ruth_parameters
implicit none
private
public :: I4P, I8P, R4P, R8P, R_P
! state layout, widths and solver ids (ruth_parameters)
public :: RUTH_IQ_R, RUTH_IQ_RU, RUTH_IQ_RV, RUTH_IQ_RW, RUTH_IQ_RE
public :: RUTH_IA_R, RUTH_IA_U, RUTH_IA_V, RUTH_IA_W, RUTH_IA_P, RUTH_IA_T, RUTH_IA_H, RUTH_IA_A, RUTH_IA_S
public :: RUTH_NV_EULER, RUTH_NA_EULER, RUTH_NV_MAX, RUTH_NA_MAX
public :: RUTH_EULER_SOLVER_LLF, RUTH_EULER_SOLVER_HLL, RUTH_EULER_SOLVER_HLLC
public :: RUTH_EXACT_ITERATIONS_MAX, RUTH_EXACT_TOLERANCE, RUTH_NAN, RUTH_BARO_SECANT_MIN
! the Euler system layer (ruth_euler)
public :: ruth_euler_conservative_to_auxiliary, ruth_euler_primitive_to_conservative, ruth_euler_flux
public :: ruth_euler_eigenvalues, ruth_euler_eigenvectors, ruth_euler_roe_average
! the system layer of FLUME's widths, for a caller that knows its width at compile time (szaghi/adam#167)
public :: ruth_euler_conservative_to_auxiliary_nv5, ruth_euler_conservative_to_auxiliary_nv6
public :: ruth_euler_conservative_to_auxiliary_nv9, ruth_euler_conservative_to_auxiliary_nv10
public :: ruth_euler_primitive_to_conservative_nv5, ruth_euler_primitive_to_conservative_nv6
public :: ruth_euler_primitive_to_conservative_nv9, ruth_euler_primitive_to_conservative_nv10
public :: ruth_euler_flux_nv5, ruth_euler_flux_nv6, ruth_euler_flux_nv9, ruth_euler_flux_nv10
public :: ruth_euler_eigenvalues_nv5, ruth_euler_eigenvalues_nv6
public :: ruth_euler_eigenvalues_nv9, ruth_euler_eigenvalues_nv10
public :: ruth_euler_eigenvectors_nv5, ruth_euler_eigenvectors_nv6
public :: ruth_euler_eigenvectors_nv9, ruth_euler_eigenvectors_nv10
public :: ruth_euler_roe_average_nv5, ruth_euler_roe_average_nv6
public :: ruth_euler_roe_average_nv9, ruth_euler_roe_average_nv10
! the exact Riemann solver (ruth_euler_exact)
public :: ruth_euler_exact_star, ruth_euler_exact_sample, ruth_euler_exact_flux
! the wave-speed estimates (ruth_euler_speeds)
public :: ruth_euler_speeds_einfeldt, ruth_euler_speeds_davis, ruth_euler_speed_contact
! LLF, HLL and HLLC (ruth_euler_solvers): entry points, core kernels (_speeds), wave-returning twins (_waves)
public :: ruth_euler_llf, ruth_euler_llf_speeds, ruth_euler_llf_waves
public :: ruth_euler_hll, ruth_euler_hll_speeds, ruth_euler_hll_waves
public :: ruth_euler_hllc, ruth_euler_hllc_speeds, ruth_euler_hllc_waves
! the instances of FLUME's widths, for a caller that knows its width at compile time (ruth_euler_solvers, step 3.8)
public :: ruth_euler_llf_nv5, ruth_euler_llf_nv6, ruth_euler_llf_nv9, ruth_euler_llf_nv10
public :: ruth_euler_hll_nv5, ruth_euler_hll_nv6, ruth_euler_hll_nv9, ruth_euler_hll_nv10
public :: ruth_euler_hllc_nv5, ruth_euler_hllc_nv6, ruth_euler_hllc_nv9, ruth_euler_hllc_nv10
! the run-time dispatcher (ruth_euler_dispatch)
public :: ruth_euler_riemann
public :: ruth_euler_hllem, ruth_euler_hllem_speeds, ruth_euler_two_shock, ruth_euler_two_shock_star
public :: ruth_euler_roe
public :: ruth_euler_hllc_thornber, ruth_euler_hllc_apc
public :: ruth_euler_hllc_fast, ruth_euler_hllc_fast_nv5, ruth_euler_hllc_fast_nv6, ruth_euler_hllc_fast_nv9
public :: ruth_euler_hllc_fast_nv10
public :: RUTH_ROE_FIX_NONE, RUTH_ROE_FIX_HARTEN, RUTH_ROE_FIX_HARTEN_HYMAN
! the barotropic Euler system: system layer, speeds, solvers (ruth_euler_baro), dispatchers (ruth_euler_baro_dispatch)
public :: ruth_euler_baro_conservative_to_auxiliary, ruth_euler_iso_conservative_to_auxiliary
public :: ruth_euler_baro_primitive_to_conservative
public :: ruth_euler_baro_flux, ruth_euler_baro_eigenvalues, ruth_euler_baro_eigenvectors
public :: ruth_euler_baro_roe_average, ruth_euler_iso_roe_average
public :: ruth_euler_baro_speed_rusanov, ruth_euler_baro_speeds_einfeldt
public :: ruth_euler_baro_mean_density, ruth_euler_baro_secant_ok, ruth_euler_baro_secant, ruth_euler_baro_roe_sound_speed
public :: ruth_euler_baro_llf_speeds, ruth_euler_baro_hll_speeds, ruth_euler_baro_hllc_speeds
public :: ruth_euler_baro_llf, ruth_euler_baro_hll, ruth_euler_baro_hllc
public :: ruth_euler_iso_llf, ruth_euler_iso_hll, ruth_euler_iso_hllc
public :: ruth_euler_baro_riemann, ruth_euler_iso_riemann
! MHD: layout and solver ids (ruth_parameters), the system layer (ruth_mhd)
public :: RUTH_IQ_BX, RUTH_IQ_BY, RUTH_IQ_BZ, RUTH_IQ_PSI, RUTH_IA_BX, RUTH_IA_BY, RUTH_IA_BZ
public :: RUTH_NV_MHD, RUTH_NV_MHD_GLM, RUTH_NV_MHD_EGLM, RUTH_NA_MHD
public :: RUTH_MHD_SOLVER_LLF, RUTH_MHD_SOLVER_HLL, RUTH_MHD_SOLVER_HLLD
public :: RUTH_MHD_EPS_BT, RUTH_MHD_EPS_FS, RUTH_MHD_EPS_HLLD
public :: ruth_mhd_conservative_to_auxiliary, ruth_mhd_primitive_to_conservative
public :: ruth_mhd_flux, ruth_mhd_fast_speed, ruth_mhd_eigenvalues, ruth_mhd_eigenvectors
public :: ruth_mhd_face_average, ruth_mhd_frame_indexes, ruth_mhd_sum3
public :: ruth_mhd_glm_flux, ruth_mhd_glm_eigenvalues, ruth_mhd_glm_eigenvectors
public :: ruth_mhd_eglm_conservative_to_auxiliary, ruth_mhd_eglm_flux, ruth_mhd_eglm_eigenvectors
! MHD solvers (ruth_mhd_solvers) and their dispatcher (ruth_mhd_dispatch)
public :: ruth_mhd_llf, ruth_mhd_hll, ruth_mhd_hlld
public :: ruth_mhd_glm_llf, ruth_mhd_glm_hll, ruth_mhd_glm_hlld
public :: ruth_mhd_eglm_llf, ruth_mhd_eglm_hll, ruth_mhd_eglm_hlld
public :: ruth_mhd_backbone_flux, ruth_mhd_eglm_backbone_flux, ruth_mhd_speed_wu, ruth_mhd_hlld_fan
public :: ruth_mhd_riemann, ruth_mhd_glm_riemann, ruth_mhd_eglm_riemann
! barotropic MHD (ruth_mhd_baro) and its dispatchers (ruth_mhd_dispatch)
public :: ruth_mhd_baro_conservative_to_auxiliary, ruth_mhd_iso_conservative_to_auxiliary
public :: ruth_mhd_baro_primitive_to_conservative
public :: ruth_mhd_baro_flux, ruth_mhd_baro_glm_flux, ruth_mhd_baro_fast_speed
public :: ruth_mhd_baro_eigenvalues, ruth_mhd_baro_glm_eigenvalues
public :: ruth_mhd_baro_eigenvectors, ruth_mhd_baro_glm_eigenvectors
public :: ruth_mhd_baro_face_average, ruth_mhd_iso_face_average
public :: ruth_mhd_baro_llf, ruth_mhd_baro_hll, ruth_mhd_baro_hlld
public :: ruth_mhd_baro_glm_llf, ruth_mhd_baro_glm_hll, ruth_mhd_baro_glm_hlld, ruth_mhd_baro_backbone_flux
public :: ruth_mhd_iso_llf, ruth_mhd_iso_hll, ruth_mhd_iso_hlld
public :: ruth_mhd_iso_glm_llf, ruth_mhd_iso_glm_hll, ruth_mhd_iso_glm_hlld, ruth_mhd_iso_backbone_flux
public :: ruth_mhd_baro_riemann, ruth_mhd_baro_glm_riemann, ruth_mhd_iso_riemann, ruth_mhd_iso_glm_riemann
! Maxwell's equations: layout and solver ids (ruth_parameters), system layer and solvers (ruth_maxwell), dispatcher
public :: RUTH_IM_DX, RUTH_IM_DY, RUTH_IM_DZ, RUTH_IM_BX, RUTH_IM_BY, RUTH_IM_BZ, RUTH_NV_MAXWELL
public :: RUTH_MAXWELL_SOLVER_LLF, RUTH_MAXWELL_SOLVER_HLL
public :: ruth_maxwell_light_speed, ruth_maxwell_flux, ruth_maxwell_eigenvalues, ruth_maxwell_eigenvectors
public :: ruth_maxwell_llf, ruth_maxwell_hll, ruth_maxwell_hll_speeds
public :: ruth_maxwell_riemann
endmodule ruth
