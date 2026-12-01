!< RUTH test support: FLUME's Euler body of width 10 with its private speed routine opened (R8P, FoBiS-only).
module ruth_test_flume_open10
!< RUTH test support: FLUME's Euler body of width 10 with its private speed routine opened (R8P, FoBiS-only).
!<
!< `compute_einfeldt_speeds` is private in the frozen `adam_flume_euler*_library` modules; the bitwise tests of the
!< speed kernels (plan step 3.1) need it. This module includes the frozen body unchanged, with the use lines of the frozen
!< module of width 10, and makes the routine public: the frozen bytes are untouched (`notes/adam-reference/SHA256SUMS`).
use :: adam_flume_parameters, only : IA_A, IA_H, IA_P, IA_R, IA_S, IA_T, IA_U, IA_V, IA_W, IQ_R, IQ_RE, IQ_RU, IQ_RV, &
                                     IQ_RW, NV_AUX_K=>NV_AUX_DE_PS, NV_AUX_BASE=>NV_AUX, NV_BASE=>NV_EULER, NV_K=>NV_EULER_DE_PS, &
                                     NV_POSITIVE=>NV_EULER_DE, S_MAX
use :: penf,                  only : I4P, R8P

implicit none
private
public :: compute_einfeldt_speeds
public :: compute_riemann_hll
public :: compute_riemann_hllc
public :: compute_riemann_llf

contains
#include "../adam_reference/adam_flume_euler_library_body.INC"
endmodule ruth_test_flume_open10
