!< RUTH, the LLF, HLL and HLLC solvers with a run-time width `nv`: the body `ruth_euler_solvers.INC` (plan #1, step 3.8).
module ruth_euler_solvers_any
!< RUTH, the LLF, HLL and HLLC solvers with a run-time width `nv`: the body `ruth_euler_solvers.INC` (plan #1, step 3.8).
!<
!< The width a dummy `nv`, the locals sized by RUTH_NV_MAX: what `ruth_euler_solvers` calls for a width other than FLUME's
!< 5, 6, 9, 10. The system and speed routines are the public ones of `ruth_euler` and `ruth_euler_speeds`.
use penf,                 only : I4P
use ruth_euler,           only : ruth_euler_conservative_to_auxiliary, ruth_euler_flux
use ruth_euler_speeds,    only : ruth_euler_speed_contact, ruth_euler_speeds_einfeldt
use ruth_kind_parameters, only : R_P
use ruth_parameters,      only : RUTH_IA_A, RUTH_IA_P, RUTH_IA_U, RUTH_IA_V, RUTH_IA_W, RUTH_IQ_R, RUTH_IQ_RE,  &
                                 RUTH_IQ_RU, RUTH_IQ_RV, RUTH_IQ_RW, RUTH_NA_MAX, RUTH_NV_EULER, RUTH_NV_MAX
implicit none
private
public :: ruth_euler_llf_any, ruth_euler_llf_speeds_any, ruth_euler_llf_waves_any
public :: ruth_euler_hll_any, ruth_euler_hll_speeds_any, ruth_euler_hll_waves_any
public :: ruth_euler_hllc_any, ruth_euler_hllc_speeds_any, ruth_euler_hllc_waves_any
public :: ruth_euler_hllc_fast_any

contains
#include "ruth_euler_any.INC"
#include "ruth_euler_solvers.INC"
#include "ruth_euler_hllc_fast.INC"
endmodule ruth_euler_solvers_any
