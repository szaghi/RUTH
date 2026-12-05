!< RUTH, the state layout every kernel obeys: indices, widths and solver ids.
module ruth_parameters
!< RUTH, the state layout every kernel obeys: indices, widths and solver ids.
!<
!< A state is FLUME's state (plan #1, step 2.1), so that ADAM passes its arrays to RUTH without a copy:
!<
!< * conservative variables `q(nv)`: `rho`, the three momentum components, the total energy per unit volume, then
!<   `nv - 5` advected components `rho s` (the entropy of the dual-energy model, passive scalars);
!< * auxiliary variables `qa(nv + 3)`: `rho`, the velocity, the pressure, the temperature, the total specific
!<   enthalpy, the speed of sound, then the specific values `s` of the advected components.
!<
!< The widths FLUME uses are 5, 6, 9 and 10; a kernel takes `nv` as a dummy and works for any `5 <= nv <= RUTH_NV_MAX`.
!< RUTH_NV_MAX sizes the local arrays of the kernels that need them (a device routine has no automatic arrays): it is
!< FLUME's widest state, and raising it costs registers in every such kernel. Directions are `d = 1, 2, 3` (x, y, z);
!< the tangents of direction `d` are taken cyclically, `mod(d, 3) + 1` and `mod(d + 1, 3) + 1`.
use penf, only : I4P
implicit none
private
public :: RUTH_IQ_R, RUTH_IQ_RU, RUTH_IQ_RV, RUTH_IQ_RW, RUTH_IQ_RE
public :: RUTH_IA_R, RUTH_IA_U, RUTH_IA_V, RUTH_IA_W, RUTH_IA_P, RUTH_IA_T, RUTH_IA_H, RUTH_IA_A, RUTH_IA_S
public :: RUTH_NV_EULER, RUTH_NA_EULER, RUTH_NV_MAX, RUTH_NA_MAX
public :: RUTH_EULER_SOLVER_LLF, RUTH_EULER_SOLVER_HLL, RUTH_EULER_SOLVER_HLLC
public :: RUTH_ROE_FIX_NONE, RUTH_ROE_FIX_HARTEN, RUTH_ROE_FIX_HARTEN_HYMAN
public :: RUTH_EXACT_ITERATIONS_MAX
public :: RUTH_IQ_BX, RUTH_IQ_BY, RUTH_IQ_BZ, RUTH_IQ_PSI, RUTH_IA_BX, RUTH_IA_BY, RUTH_IA_BZ
public :: RUTH_NV_MHD, RUTH_NV_MHD_GLM, RUTH_NV_MHD_EGLM, RUTH_NA_MHD
public :: RUTH_MHD_SOLVER_LLF, RUTH_MHD_SOLVER_HLL, RUTH_MHD_SOLVER_HLLD
public :: RUTH_IM_DX, RUTH_IM_DY, RUTH_IM_DZ, RUTH_IM_BX, RUTH_IM_BY, RUTH_IM_BZ, RUTH_NV_MAXWELL
public :: RUTH_MAXWELL_SOLVER_LLF, RUTH_MAXWELL_SOLVER_HLL

! conservative variables
integer(I4P), parameter :: RUTH_IQ_R  = 1_I4P !< Density.
integer(I4P), parameter :: RUTH_IQ_RU = 2_I4P !< Momentum, x component.
integer(I4P), parameter :: RUTH_IQ_RV = 3_I4P !< Momentum, y component.
integer(I4P), parameter :: RUTH_IQ_RW = 4_I4P !< Momentum, z component.
integer(I4P), parameter :: RUTH_IQ_RE = 5_I4P !< Total energy per unit volume.
! auxiliary variables
integer(I4P), parameter :: RUTH_IA_R = 1_I4P !< Density.
integer(I4P), parameter :: RUTH_IA_U = 2_I4P !< Velocity, x component.
integer(I4P), parameter :: RUTH_IA_V = 3_I4P !< Velocity, y component.
integer(I4P), parameter :: RUTH_IA_W = 4_I4P !< Velocity, z component.
integer(I4P), parameter :: RUTH_IA_P = 5_I4P !< Pressure.
integer(I4P), parameter :: RUTH_IA_T = 6_I4P !< Temperature.
integer(I4P), parameter :: RUTH_IA_H = 7_I4P !< Total specific enthalpy.
integer(I4P), parameter :: RUTH_IA_A = 8_I4P !< Speed of sound.
integer(I4P), parameter :: RUTH_IA_S = 9_I4P !< First specific advected component (`s` of `q(RUTH_NV_EULER+1)`).
! widths
integer(I4P), parameter :: RUTH_NV_EULER = 5_I4P                         !< Conservative variables of Euler.
integer(I4P), parameter :: RUTH_NA_EULER = 8_I4P                         !< Auxiliary variables of Euler.
integer(I4P), parameter :: RUTH_NV_MAX   = 10_I4P                        !< Largest `nv` (FLUME's widest state).
integer(I4P), parameter :: RUTH_NA_MAX   = RUTH_NV_MAX + RUTH_NA_EULER - RUTH_NV_EULER !< Largest auxiliary width.
! solver ids of the Euler dispatcher (plan step 3.3)
integer(I4P), parameter :: RUTH_EULER_SOLVER_LLF  = 1_I4P !< Local Lax-Friedrichs (Rusanov).
integer(I4P), parameter :: RUTH_EULER_SOLVER_HLL  = 2_I4P !< HLL with Einfeldt's speeds.
integer(I4P), parameter :: RUTH_EULER_SOLVER_HLLC = 3_I4P !< HLLC with Einfeldt's outer and Batten's contact speeds.

integer(I4P), parameter :: RUTH_ROE_FIX_NONE         = 0_I4P !< Roe's flux without an entropy fix.
integer(I4P), parameter :: RUTH_ROE_FIX_HARTEN       = 1_I4P !< Harten's (1983, eq. 5.4) on the acoustic fields.
integer(I4P), parameter :: RUTH_ROE_FIX_HARTEN_HYMAN = 2_I4P !< Harten and Hyman's (Toro 2009, section 11.4.2).
! exact Riemann solver (plan step 2.3)
integer(I4P), parameter :: RUTH_EXACT_ITERATIONS_MAX = 50_I4P !< Cap on the Newton iterations of the star pressure: a
                                                              !< device routine needs a bound; from Toro's guess the
                                                              !< iteration takes a handful.
! MHD (plan #1, phase 5): FLUME's layout, the field after the Euler components
integer(I4P), parameter :: RUTH_IQ_BX  = 6_I4P !< Magnetic field, x component.
integer(I4P), parameter :: RUTH_IQ_BY  = 7_I4P !< Magnetic field, y component.
integer(I4P), parameter :: RUTH_IQ_BZ  = 8_I4P !< Magnetic field, z component.
integer(I4P), parameter :: RUTH_IQ_PSI = 9_I4P !< GLM divergence-cleaning scalar (GLM and EGLM).
integer(I4P), parameter :: RUTH_IA_BX  = 9_I4P  !< Magnetic field, x component, in the auxiliary state.
integer(I4P), parameter :: RUTH_IA_BY  = 10_I4P !< Magnetic field, y component, in the auxiliary state.
integer(I4P), parameter :: RUTH_IA_BZ  = 11_I4P !< Magnetic field, z component, in the auxiliary state.
integer(I4P), parameter :: RUTH_NV_MHD      = 8_I4P  !< Conservative variables of MHD without divergence control.
integer(I4P), parameter :: RUTH_NV_MHD_GLM  = 9_I4P  !< Conservative variables of MHD with GLM cleaning.
integer(I4P), parameter :: RUTH_NV_MHD_EGLM = 9_I4P  !< Conservative variables of MHD with EGLM cleaning.
integer(I4P), parameter :: RUTH_NA_MHD      = 11_I4P !< Auxiliary variables of MHD (every variant).
! solver ids of the MHD dispatcher (plan step 5.3)
integer(I4P), parameter :: RUTH_MHD_SOLVER_LLF  = 1_I4P !< Local Lax-Friedrichs (Rusanov).
integer(I4P), parameter :: RUTH_MHD_SOLVER_HLL  = 2_I4P !< HLL with Miyoshi & Kusano's speeds.
integer(I4P), parameter :: RUTH_MHD_SOLVER_HLLD = 3_I4P !< HLLD (Miyoshi & Kusano 2005), HLL fallback flagged.
! Maxwell (PRISM's layout, ADAM e47afa81 adam_prism_physics_object): the electric displacement D, then the magnetic
! induction B; RUTH_IM_* (index of the Maxwell state), since RUTH_IQ_B* are MHD's
integer(I4P), parameter :: RUTH_IM_DX = 1_I4P !< Electric displacement, x component.
integer(I4P), parameter :: RUTH_IM_DY = 2_I4P !< Electric displacement, y component.
integer(I4P), parameter :: RUTH_IM_DZ = 3_I4P !< Electric displacement, z component.
integer(I4P), parameter :: RUTH_IM_BX = 4_I4P !< Magnetic induction, x component.
integer(I4P), parameter :: RUTH_IM_BY = 5_I4P !< Magnetic induction, y component.
integer(I4P), parameter :: RUTH_IM_BZ = 6_I4P !< Magnetic induction, z component.
integer(I4P), parameter :: RUTH_NV_MAXWELL = 6_I4P !< Conservative variables of Maxwell's equations.
! solver ids of the Maxwell dispatcher
integer(I4P), parameter :: RUTH_MAXWELL_SOLVER_LLF = 1_I4P !< Local Lax-Friedrichs (Rusanov) with the caller's speed.
integer(I4P), parameter :: RUTH_MAXWELL_SOLVER_HLL = 2_I4P !< HLL with the outer speeds -c and +c.
endmodule ruth_parameters
