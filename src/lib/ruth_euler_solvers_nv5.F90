!< RUTH, the LLF, HLL and HLLC solvers of width 5: the bodies `ruth_euler_*.INC` with a constant width (plan #1, step 3.8).
module ruth_euler_solvers_nv5
!< RUTH, the LLF, HLL and HLLC solvers of width 5: the bodies `ruth_euler_*.INC` with a constant width (plan #1, step 3.8).
!<
!< Decision D3, fallback C: FLUME's instances have constant loops and locals; with `nv` a dummy RUTH's kernels measured
!< up to 1.35 of FLUME's on a CPU core and 1.17 on an A30 (steps 3.6, 3.7). This module compiles the same bodies as
!< `ruth_euler_solvers_any` with the width 5, bitwise the same arithmetic (`src/tests/ruth_test_adam.F90`).
!<
!< The macros the bodies read (the same in every width's module, the width aside):
!<
!< * the width: the `nv` dummy, its declaration and its keyword pass are empty; the conservative and auxiliary widths
!<   and the local sizes are constants; the loops over the advected components are compiled out where there are none
!<   (width 5: a loop that never runs is a warning of gfortran's debug flags);
!< * the names: the solvers are public, `ruth_euler_<solver>[_speeds|_waves]_nv<width>`, and so is the system layer of
!<   the width, `ruth_euler_<routine>_nv<width>` (the conversions, physical flux, eigenvalues, eigenvectors, Roe
!<   average: for a caller whose width is a compile-time constant, such as FLUME's face kernels, szaghi/adam#167); the
!<   speed routines (Einfeldt's speeds, Batten's contact speed) and the HLLC star flux are private copies of the width.
!<   The solvers call the system routines of their own module, so a compiler inlines and unrolls the whole face as it
!<   does FLUME's instances.
use penf,                 only : I4P
use ruth_kind_parameters, only : R_P
use ruth_parameters,      only : RUTH_IA_A, RUTH_IA_H, RUTH_IA_P, RUTH_IA_R, RUTH_IA_S, RUTH_IA_T, RUTH_IA_U,      &
                                 RUTH_IA_V, RUTH_IA_W, RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_IQ_RV, RUTH_IQ_RW, &
                                 RUTH_NA_EULER, RUTH_NV_EULER
implicit none
private
public :: ruth_euler_llf_nv5, ruth_euler_llf_speeds_nv5, ruth_euler_llf_waves_nv5
public :: ruth_euler_hll_nv5, ruth_euler_hll_speeds_nv5, ruth_euler_hll_waves_nv5
public :: ruth_euler_hllc_nv5, ruth_euler_hllc_speeds_nv5, ruth_euler_hllc_waves_nv5
public :: ruth_euler_hllc_fast_nv5
public :: ruth_euler_conservative_to_auxiliary_nv5, ruth_euler_primitive_to_conservative_nv5
public :: ruth_euler_flux_nv5, ruth_euler_eigenvalues_nv5, ruth_euler_eigenvectors_nv5
public :: ruth_euler_roe_average_nv5

contains
#define RK_NV_DUMMY
#define RK_NV_DECL
#define RK_NV_PASS
#define RK_NV 5_I4P
#define RK_NA 8_I4P
#define RK_NVL 5_I4P
#define RK_NAL 8_I4P
#define RK_SCALARS 0
#define RK_C2A ruth_euler_conservative_to_auxiliary_nv5
#define RK_FLUX ruth_euler_flux_nv5
#define RK_ROE ruth_euler_roe_average_nv5
#define RK_EIGVAL ruth_euler_eigenvalues_nv5
#define RK_EIGVEC ruth_euler_eigenvectors_nv5
#define RK_P2C ruth_euler_primitive_to_conservative_nv5
#define RK_EINFELDT speeds_einfeldt
#define RK_CONTACT speed_contact
#define RK_LLF_SPEEDS ruth_euler_llf_speeds_nv5
#define RK_LLF_WAVES ruth_euler_llf_waves_nv5
#define RK_LLF ruth_euler_llf_nv5
#define RK_HLL_SPEEDS ruth_euler_hll_speeds_nv5
#define RK_HLL_WAVES ruth_euler_hll_waves_nv5
#define RK_HLL ruth_euler_hll_nv5
#define RK_HLLC_SPEEDS ruth_euler_hllc_speeds_nv5
#define RK_HLLC_WAVES ruth_euler_hllc_waves_nv5
#define RK_HLLC ruth_euler_hllc_nv5
#define RK_HLLC_FAST ruth_euler_hllc_fast_nv5
#define RK_LLF_CORE llf_core
#define RK_HLL_CORE hll_core
#define RK_HLLC_CORE hllc_core
#define RK_STAR star_flux
#include "ruth_euler_system.INC"
#include "ruth_euler_speeds.INC"
#include "ruth_euler_solvers.INC"
#include "ruth_euler_hllc_fast.INC"
endmodule ruth_euler_solvers_nv5
