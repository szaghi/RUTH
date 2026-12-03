!< RUTH, the system layer of the ideal-gas Euler equations: conversions, physical flux, eigensystem, Roe average.
module ruth_euler
!< RUTH, the system layer of the ideal-gas Euler equations: conversions, physical flux, eigensystem, Roe average.
!<
!< Calorically perfect ideal gas: `p = (gamma - 1) (E - rho |u|^2 / 2)`, `T = p / (rho R)`, `a = sqrt(gamma p / rho)`,
!< with `nv - 5` advected components `rho s` (layout: `ruth_parameters`). Every routine is FLUME's
!< (`adam_flume_euler_library_body.INC`, ADAM 3532240738) operation for operation, with the width a dummy `nv` instead
!< of a module constant (decisions D2, D3): in R8P the results are bitwise FLUME's
!< (`src/tests/ruth_test_adam_euler_system.F90`).
!<
!< Eigensystem in direction `d`: normal `n = e_d`, tangents `t1 = e_{mod(d,3)+1}`, `t2 = e_{mod(d+1,3)+1}`; with
!< `b2 = (gamma-1)/a^2`, `b1 = b2 |u|^2 / 2`, `u_n = u.n`:
!<```
!< r1 = (1, u - a n, H - a u_n)        l1 = (b1 + u_n/a, -b2 u - n/a, b2) / 2
!< r2 = (1, u, |u|^2 / 2)              l2 = (1 - b1, b2 u, -b2)
!< r3 = (0, t1, u.t1)                  l3 = (-u.t1, t1, 0)
!< r4 = (0, t2, u.t2)                  l4 = (-u.t2, t2, 0)
!< r5 = (1, u + a n, H + a u_n)        l5 = (b1 - u_n/a, -b2 u + n/a, b2) / 2
!<```
!< eigenvalues `(u_n - a, u_n, u_n, u_n, u_n + a)`; an advected component `s` rides the acoustic and entropy waves
!< (`r_k(v) = s` for k = 1, 2, 5) and has its own wave `e_v` at speed `u_n`. Storage: `el(k,:)` is the row `l_k`,
!< `er(:,k)` the column `r_k`; projection `w_k = sum_v el(k,v) q_v`, back-projection `q_v = sum_k er(v,k) w_k`.
use penf,                 only : I4P
use ruth_kind_parameters, only : R_P
use ruth_parameters,      only : RUTH_IA_A, RUTH_IA_H, RUTH_IA_P, RUTH_IA_R, RUTH_IA_S, RUTH_IA_T, RUTH_IA_U, &
                                 RUTH_IA_V, RUTH_IA_W, RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_IQ_RV,        &
                                 RUTH_IQ_RW, RUTH_NA_EULER, RUTH_NV_EULER
implicit none
private
public :: ruth_euler_conservative_to_auxiliary
public :: ruth_euler_eigenvalues
public :: ruth_euler_eigenvectors
public :: ruth_euler_flux
public :: ruth_euler_primitive_to_conservative
public :: ruth_euler_roe_average

contains
#include "ruth_euler_any.INC"
#include "ruth_euler_system.INC"

endmodule ruth_euler
