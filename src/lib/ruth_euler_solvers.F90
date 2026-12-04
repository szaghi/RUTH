!< RUTH, the LLF, HLL and HLLC fluxes of the ideal-gas Euler equations: FLUME's, bit for bit (plan #1, step 3.2).
module ruth_euler_solvers
!< RUTH, the LLF, HLL and HLLC fluxes of the ideal-gas Euler equations: FLUME's, bit for bit (plan #1, step 3.2).
!<
!< Three layers (decision D5):
!<
!< 1. **core kernels**, `ruth_euler_<solver>_speeds`: the two conservative states, each side's auxiliary state `qa`
!<    and the wave speeds as inputs, no equation of state inside: any gas whose caller fills `qa` (the core reads the
!<    velocities and the pressure there, as FLUME's kernels do: decision D3 amended, A+, plan step 3.7) and supplies
!<    the speeds;
!< 2. the **speeds** of the ideal gas, `ruth_euler_speeds` (Einfeldt's on the Roe average; LLF's Rusanov speed here);
!< 3. **entry points**, `ruth_euler_<solver>`: the ideal gas, computing `p` and `a` with `ruth_euler_conservative_to_
!<    auxiliary` and the speeds with FLUME's operations, then calling the core; their `_waves` twins also return the
!<    speeds they used.
!<
!< Every kernel is FLUME's (`adam_flume_euler_library_body.INC`, ADAM 3532240738) operation for operation: the entry
!< points equal FLUME's `compute_riemann_llf`, `_hll`, `_hllc` bitwise in R8P (`src/tests/ruth_test_adam.F90`).
!<
!< The width (decision D3, fallback C, plan step 3.8): one body per routine group (`ruth_euler_system.INC`,
!< `ruth_euler_speeds.INC`, `ruth_euler_solvers.INC`) compiled once per width FLUME uses, 5, 6, 9 and 10
!< (`ruth_euler_solvers_nv<width>`: constant loops and locals, the whole face in one module, as FLUME's instances), and
!< once with `nv` a dummy (`ruth_euler_solvers_any`). The routines here keep the `nv` argument and select the instance
!< of the width, the run-time body for any other; a caller that knows its width at compile time may call the instance by
!< name, `ruth_euler_<solver>_nv<width>`. With the width a dummy throughout, RUTH's kernels measured up to 1.37 of
!< FLUME's on a CPU core and 1.17 on an A30 (steps 3.6 and 3.7). The formulas:
!<
!< * LLF (Rusanov): `F = (f_L + f_R)/2 - s (q_R - q_L)/2`, `s = max(|u_nL| + a_L, |u_nR| + a_R)`;
!< * HLL (Harten, Lax & van Leer 1983): `f_L` if `S_L >= 0`, `f_R` if `S_R <= 0`, else
!<   `(S_R f_L - S_L f_R + S_L S_R (q_R - q_L)) / (S_R - S_L)`;
!< * HLLC (Toro, Spruce & Speares 1994) with Batten's contact speed `S_M` (`ruth_euler_speed_contact`): `f_L`,
!<   `f_L + S_L (q*_L - q_L)`, `f_R + S_R (q*_R - q_R)`, `f_R` by the signs of `S_L`, `S_M`, `S_R`; the star state
!<   `q*_K = c_K (1, u with u_n replaced by S_M, E_K/rho_K + (S_M - u_nK)(S_M + p_K/(rho_K (S_K - u_nK))), s_K)`,
!<   `c_K = rho_K (S_K - u_nK)/(S_K - S_M)`.
!<
!< Every routine is `pure`, `!$acc routine seq` and `!$omp declare target`; the locals of the run-time body are sized by
!< RUTH_NV_MAX (no automatic arrays in device code).
use penf,                    only : I4P
use ruth_kind_parameters,    only : R_P
use ruth_euler_solvers_any, only : ruth_euler_llf_any, ruth_euler_hll_any, ruth_euler_hllc_any, &
                                 ruth_euler_llf_waves_any, ruth_euler_hll_waves_any, ruth_euler_hllc_waves_any, &
                                 ruth_euler_llf_speeds_any, ruth_euler_hll_speeds_any, ruth_euler_hllc_speeds_any, &
                                 ruth_euler_hllc_fast_any
use ruth_euler_solvers_nv5, only : ruth_euler_llf_nv5, ruth_euler_hll_nv5, ruth_euler_hllc_nv5, &
                                 ruth_euler_llf_waves_nv5, ruth_euler_hll_waves_nv5, ruth_euler_hllc_waves_nv5, &
                                 ruth_euler_llf_speeds_nv5, ruth_euler_hll_speeds_nv5, ruth_euler_hllc_speeds_nv5, &
                                 ruth_euler_hllc_fast_nv5
use ruth_euler_solvers_nv6, only : ruth_euler_llf_nv6, ruth_euler_hll_nv6, ruth_euler_hllc_nv6, &
                                 ruth_euler_llf_waves_nv6, ruth_euler_hll_waves_nv6, ruth_euler_hllc_waves_nv6, &
                                 ruth_euler_llf_speeds_nv6, ruth_euler_hll_speeds_nv6, ruth_euler_hllc_speeds_nv6, &
                                 ruth_euler_hllc_fast_nv6
use ruth_euler_solvers_nv9, only : ruth_euler_llf_nv9, ruth_euler_hll_nv9, ruth_euler_hllc_nv9, &
                                 ruth_euler_llf_waves_nv9, ruth_euler_hll_waves_nv9, ruth_euler_hllc_waves_nv9, &
                                 ruth_euler_llf_speeds_nv9, ruth_euler_hll_speeds_nv9, ruth_euler_hllc_speeds_nv9, &
                                 ruth_euler_hllc_fast_nv9
use ruth_euler_solvers_nv10, only : ruth_euler_llf_nv10, ruth_euler_hll_nv10, ruth_euler_hllc_nv10, &
                                 ruth_euler_llf_waves_nv10, ruth_euler_hll_waves_nv10, ruth_euler_hllc_waves_nv10, &
                                 ruth_euler_llf_speeds_nv10, ruth_euler_hll_speeds_nv10, ruth_euler_hllc_speeds_nv10, &
                                 ruth_euler_hllc_fast_nv10
implicit none
private
public :: ruth_euler_llf, ruth_euler_llf_speeds, ruth_euler_llf_waves
public :: ruth_euler_hll, ruth_euler_hll_speeds, ruth_euler_hll_waves
public :: ruth_euler_hllc, ruth_euler_hllc_speeds, ruth_euler_hllc_waves
public :: ruth_euler_llf_nv5, ruth_euler_llf_nv6, ruth_euler_llf_nv9, ruth_euler_llf_nv10
public :: ruth_euler_hll_nv5, ruth_euler_hll_nv6, ruth_euler_hll_nv9, ruth_euler_hll_nv10
public :: ruth_euler_hllc_nv5, ruth_euler_hllc_nv6, ruth_euler_hllc_nv9, ruth_euler_hllc_nv10
public :: ruth_euler_hllc_fast, ruth_euler_hllc_fast_nv5, ruth_euler_hllc_fast_nv6, ruth_euler_hllc_fast_nv9
public :: ruth_euler_hllc_fast_nv10

contains
   pure subroutine ruth_euler_llf(nv, gamma, d, qL, qR, f)
   !< The LLF flux of two ideal-gas states, any width. Width 5, 6, 9 or 10: the instance of that width; any other: the
   !< run-time-width body.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   !$acc routine seq
   !$omp declare target

   select case(nv)
   case(5_I4P) ; call ruth_euler_llf_nv5(gamma, d, qL, qR, f)
   case(6_I4P) ; call ruth_euler_llf_nv6(gamma, d, qL, qR, f)
   case(9_I4P) ; call ruth_euler_llf_nv9(gamma, d, qL, qR, f)
   case(10_I4P) ; call ruth_euler_llf_nv10(gamma, d, qL, qR, f)
   case default ; call ruth_euler_llf_any(nv, gamma, d, qL, qR, f)
   endselect
   endsubroutine ruth_euler_llf

   pure subroutine ruth_euler_hll(nv, gamma, d, qL, qR, f)
   !< The HLL flux of two ideal-gas states, any width. Width 5, 6, 9 or 10: the instance of that width; any other: the
   !< run-time-width body.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   !$acc routine seq
   !$omp declare target

   select case(nv)
   case(5_I4P) ; call ruth_euler_hll_nv5(gamma, d, qL, qR, f)
   case(6_I4P) ; call ruth_euler_hll_nv6(gamma, d, qL, qR, f)
   case(9_I4P) ; call ruth_euler_hll_nv9(gamma, d, qL, qR, f)
   case(10_I4P) ; call ruth_euler_hll_nv10(gamma, d, qL, qR, f)
   case default ; call ruth_euler_hll_any(nv, gamma, d, qL, qR, f)
   endselect
   endsubroutine ruth_euler_hll

   pure subroutine ruth_euler_hllc(nv, gamma, d, qL, qR, f)
   !< The HLLC flux of two ideal-gas states, any width. Width 5, 6, 9 or 10: the instance of that width; any other: the
   !< run-time-width body.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   !$acc routine seq
   !$omp declare target

   select case(nv)
   case(5_I4P) ; call ruth_euler_hllc_nv5(gamma, d, qL, qR, f)
   case(6_I4P) ; call ruth_euler_hllc_nv6(gamma, d, qL, qR, f)
   case(9_I4P) ; call ruth_euler_hllc_nv9(gamma, d, qL, qR, f)
   case(10_I4P) ; call ruth_euler_hllc_nv10(gamma, d, qL, qR, f)
   case default ; call ruth_euler_hllc_any(nv, gamma, d, qL, qR, f)
   endselect
   endsubroutine ruth_euler_hllc

   pure subroutine ruth_euler_hllc_fast(nv, gamma, d, qL, qR, f)
   !< The tuned HLLC twin (plan step 6.4, `ruth_euler_hllc_fast.INC`): the flux of `ruth_euler_hllc` in fewer operations,
   !< equal to it to roundoff, not bit for bit. Width 5, 6, 9 or 10: the instance of that width; any other: the
   !< run-time-width body.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   !$acc routine seq
   !$omp declare target

   select case(nv)
   case(5_I4P) ; call ruth_euler_hllc_fast_nv5(gamma, d, qL, qR, f)
   case(6_I4P) ; call ruth_euler_hllc_fast_nv6(gamma, d, qL, qR, f)
   case(9_I4P) ; call ruth_euler_hllc_fast_nv9(gamma, d, qL, qR, f)
   case(10_I4P) ; call ruth_euler_hllc_fast_nv10(gamma, d, qL, qR, f)
   case default ; call ruth_euler_hllc_fast_any(nv, gamma, d, qL, qR, f)
   endselect
   endsubroutine ruth_euler_hllc_fast

   pure subroutine ruth_euler_llf_waves(nv, gamma, d, qL, qR, f, s)
   !< The LLF flux of two ideal-gas states and the speeds it used, any width. Width 5, 6, 9 or 10: the instance of
   !< that width; any other: the
   !< run-time-width body.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P),    intent(out) :: s           !< Rusanov speed.
   !$acc routine seq
   !$omp declare target

   select case(nv)
   case(5_I4P) ; call ruth_euler_llf_waves_nv5(gamma, d, qL, qR, f, s)
   case(6_I4P) ; call ruth_euler_llf_waves_nv6(gamma, d, qL, qR, f, s)
   case(9_I4P) ; call ruth_euler_llf_waves_nv9(gamma, d, qL, qR, f, s)
   case(10_I4P) ; call ruth_euler_llf_waves_nv10(gamma, d, qL, qR, f, s)
   case default ; call ruth_euler_llf_waves_any(nv, gamma, d, qL, qR, f, s)
   endselect
   endsubroutine ruth_euler_llf_waves

   pure subroutine ruth_euler_hll_waves(nv, gamma, d, qL, qR, f, sL, sR)
   !< The HLL flux of two ideal-gas states and the speeds it used, any width. Width 5, 6, 9 or 10: the instance of
   !< that width; any other: the
   !< run-time-width body.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P),    intent(out) :: sL, sR      !< Outer wave speeds.
   !$acc routine seq
   !$omp declare target

   select case(nv)
   case(5_I4P) ; call ruth_euler_hll_waves_nv5(gamma, d, qL, qR, f, sL, sR)
   case(6_I4P) ; call ruth_euler_hll_waves_nv6(gamma, d, qL, qR, f, sL, sR)
   case(9_I4P) ; call ruth_euler_hll_waves_nv9(gamma, d, qL, qR, f, sL, sR)
   case(10_I4P) ; call ruth_euler_hll_waves_nv10(gamma, d, qL, qR, f, sL, sR)
   case default ; call ruth_euler_hll_waves_any(nv, gamma, d, qL, qR, f, sL, sR)
   endselect
   endsubroutine ruth_euler_hll_waves

   pure subroutine ruth_euler_hllc_waves(nv, gamma, d, qL, qR, f, sL, sR, sM)
   !< The HLLC flux of two ideal-gas states and the speeds it used, any width. Width 5, 6, 9 or 10: the instance of
   !< that width; any other: the
   !< run-time-width body.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P),    intent(out) :: sL, sR      !< Outer wave speeds.
   real(R_P),    intent(out) :: sM          !< Contact speed.
   !$acc routine seq
   !$omp declare target

   select case(nv)
   case(5_I4P) ; call ruth_euler_hllc_waves_nv5(gamma, d, qL, qR, f, sL, sR, sM)
   case(6_I4P) ; call ruth_euler_hllc_waves_nv6(gamma, d, qL, qR, f, sL, sR, sM)
   case(9_I4P) ; call ruth_euler_hllc_waves_nv9(gamma, d, qL, qR, f, sL, sR, sM)
   case(10_I4P) ; call ruth_euler_hllc_waves_nv10(gamma, d, qL, qR, f, sL, sR, sM)
   case default ; call ruth_euler_hllc_waves_any(nv, gamma, d, qL, qR, f, sL, sR, sM)
   endselect
   endsubroutine ruth_euler_hllc_waves

   pure subroutine ruth_euler_llf_speeds(nv, d, qL, qaL, qR, qaR, s, f)
   !< The LLF flux for the given speeds (core kernel, no equation of state), any width. Width 5, 6, 9 or 10: the
   !< instance of that width; any other: the
   !< run-time-width body.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qaL(nv+3)   !< Left auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(in)  :: qaR(nv+3)   !< Right auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: s           !< Rusanov speed.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   !$acc routine seq
   !$omp declare target

   select case(nv)
   case(5_I4P) ; call ruth_euler_llf_speeds_nv5(d, qL, qaL, qR, qaR, s, f)
   case(6_I4P) ; call ruth_euler_llf_speeds_nv6(d, qL, qaL, qR, qaR, s, f)
   case(9_I4P) ; call ruth_euler_llf_speeds_nv9(d, qL, qaL, qR, qaR, s, f)
   case(10_I4P) ; call ruth_euler_llf_speeds_nv10(d, qL, qaL, qR, qaR, s, f)
   case default ; call ruth_euler_llf_speeds_any(nv, d, qL, qaL, qR, qaR, s, f)
   endselect
   endsubroutine ruth_euler_llf_speeds

   pure subroutine ruth_euler_hll_speeds(nv, d, qL, qaL, qR, qaR, sL, sR, f)
   !< The HLL flux for the given speeds (core kernel, no equation of state), any width. Width 5, 6, 9 or 10: the
   !< instance of that width; any other: the
   !< run-time-width body.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qaL(nv+3)   !< Left auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(in)  :: qaR(nv+3)   !< Right auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: sL, sR      !< Outer wave speeds.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   !$acc routine seq
   !$omp declare target

   select case(nv)
   case(5_I4P) ; call ruth_euler_hll_speeds_nv5(d, qL, qaL, qR, qaR, sL, sR, f)
   case(6_I4P) ; call ruth_euler_hll_speeds_nv6(d, qL, qaL, qR, qaR, sL, sR, f)
   case(9_I4P) ; call ruth_euler_hll_speeds_nv9(d, qL, qaL, qR, qaR, sL, sR, f)
   case(10_I4P) ; call ruth_euler_hll_speeds_nv10(d, qL, qaL, qR, qaR, sL, sR, f)
   case default ; call ruth_euler_hll_speeds_any(nv, d, qL, qaL, qR, qaR, sL, sR, f)
   endselect
   endsubroutine ruth_euler_hll_speeds

   pure subroutine ruth_euler_hllc_speeds(nv, d, qL, qaL, qR, qaR, sL, sR, f, sM)
   !< The HLLC flux for the given speeds (core kernel, no equation of state), any width. Width 5, 6, 9 or 10: the
   !< instance of that width; any other: the
   !< run-time-width body.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qaL(nv+3)   !< Left auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(in)  :: qaR(nv+3)   !< Right auxiliary state (velocities and pressure read).
   real(R_P),    intent(in)  :: sL, sR      !< Outer wave speeds.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   real(R_P),    intent(out) :: sM          !< Contact speed.
   !$acc routine seq
   !$omp declare target

   select case(nv)
   case(5_I4P) ; call ruth_euler_hllc_speeds_nv5(d, qL, qaL, qR, qaR, sL, sR, f, sM)
   case(6_I4P) ; call ruth_euler_hllc_speeds_nv6(d, qL, qaL, qR, qaR, sL, sR, f, sM)
   case(9_I4P) ; call ruth_euler_hllc_speeds_nv9(d, qL, qaL, qR, qaR, sL, sR, f, sM)
   case(10_I4P) ; call ruth_euler_hllc_speeds_nv10(d, qL, qaL, qR, qaR, sL, sR, f, sM)
   case default ; call ruth_euler_hllc_speeds_any(nv, d, qL, qaL, qR, qaR, sL, sR, f, sM)
   endselect
   endsubroutine ruth_euler_hllc_speeds
endmodule ruth_euler_solvers
