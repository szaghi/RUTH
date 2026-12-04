!< RUTH test support: the sonic-rarefaction pairs of plan step 6.2, shared by ruth_test_roe and ruth_xfail_roe_nofix.
module ruth_test_roe_cases
!< RUTH test support: the sonic-rarefaction pairs of plan step 6.2, shared by ruth_test_roe and ruth_xfail_roe_nofix.
!<
!< Three pairs of states of one left (u - a) rarefaction, `gamma = 1.4`, which straddle its sonic point: the sonic state
!< `rho = 1`, `p = 1`, `u = a`; along the wave `p / rho^gamma` and `u + 2 a/(gamma - 1)` are constant, and the two states
!< have `u - a = -theta a_s` (left) and `+theta a_s` (right), `theta = 0.25, 0.5, 0.75` (pre-registered with the budget,
!< before the Roe kernel was written). The exact Godunov flux at the face is the sonic state's. Each pair also comes
!< mirrored (`mirror = .true.`: the states swapped, their velocities reversed), a right (u + a) rarefaction, so that
!< both acoustic fields' fixes are exercised (added with G6's mutation run: a sign defect in Harten and Hyman's 5-wave
!< survived the left pairs).
!<
!< Two measures of a flux `F` there:
!<
!< * `sonic_error`, the pre-registered one: the largest component of `|F - F_exact|` relative to the largest component
!<   of the central average's defect `|(f_L + f_R)/2 - F_exact|`. Measured, it cannot tell an entropy fix from none:
!<   Harten and Hyman's flux lies about as far from Godunov's as Roe's unfixed one, on the other side (the scalar
!<   analogue, Burgers' equation with `u_L = -u_R`: Roe gives the central `u_L^2/2`, Harten and Hyman `-u_L^2/2`, Godunov
!<   0);
!< * `sonic_entropy`, the entropy property itself: on the sonic wave's component (the left eigenvector `l_1` of the sonic
!<   state), the flux error `l_1 . (F - F_exact)` must not have the sign of the central defect `l_1 . ((f_L + f_R)/2 -
!<   F_exact)`: the flux is at least as dissipative as Godunov's on that wave (the scalar E-flux condition of Osher,
!<   `F <= f(u_sonic)` across a rarefaction, reduced to the system along `l_1`: the test's reduction, not a theorem of
!<   the sources). The result is the ratio of the two, which must be `<= 0`; Roe's flux without a fix gives about 1.
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use penf,                 only : I4P
use ruth,                 only : R_P, ruth_euler_conservative_to_auxiliary, ruth_euler_eigenvectors, ruth_euler_exact_flux, &
                                 ruth_euler_roe
implicit none
private
public :: GAMMA, NSONIC, sonic_pair, sonic_error, sonic_entropy

real(R_P),    parameter :: GAMMA = 1.4_R_P  !< Specific heats ratio.
integer(I4P), parameter :: NSONIC = 3_I4P   !< Sonic pairs of each wave (left rarefaction; its mirror, the right one).

contains
   subroutine sonic_pair(k, qL, qR, mirror)
   !< The pair `k` (1 to 3) of states straddling the sonic point of a left rarefaction along x, or its mirror.
   integer(I4P), intent(in)  :: k        !< Pair.
   real(R_P),    intent(out) :: qL(5)    !< Left state.
   real(R_P),    intent(out) :: qR(5)    !< Right state.
   logical,      intent(in)  :: mirror   !< The mirror pair: a right rarefaction.
   real(R_P)                 :: as, j, theta !< Sonic sound speed, Riemann invariant, straddle.
   real(R_P)                 :: swap(5)  !< Swap buffer.

   theta = 0.25_R_P * real(k, R_P)
   as = sqrt(GAMMA)
   j = as + 2._R_P * as / (GAMMA - 1._R_P)
   call on_wave(as * (j / as + theta) / (j / as), qL) ! u - a = j - (j/as) a = -theta as
   call on_wave(as * (j / as - theta) / (j / as), qR)
   if (mirror) then
      swap = qL ; qL = qR ; qR = swap
      qL(2) = -qL(2) ; qR(2) = -qR(2)
   endif

   contains
      subroutine on_wave(a, q)
      !< The state of the wave with sound speed `a`: `u = J - 2 a/(gamma-1)`, `p/rho^gamma` of the sonic state.
      real(R_P), intent(in)  :: a    !< Sound speed.
      real(R_P), intent(out) :: q(5) !< State.
      real(R_P)              :: r, u, p !< Density, velocity, pressure.

      r = (a / as)**(2._R_P / (GAMMA - 1._R_P))
      p = r**GAMMA
      u = j - 2._R_P * a / (GAMMA - 1._R_P)
      q = [r, r * u, 0._R_P, 0._R_P, p / (GAMMA - 1._R_P) + 0.5_R_P * r * u**2]
      endsubroutine on_wave
   endsubroutine sonic_pair

   function sonic_error(fix, k, mirror) result(e)
   !< The largest component of |F - F_exact| of Roe's flux with `fix` (Harten's width 0.1) on the pair `k`, relative to
   !< the largest component of the central average's defect |(f_L + f_R)/2 - F_exact|.
   integer(I4P), intent(in) :: fix   !< Entropy fix.
   integer(I4P), intent(in) :: k     !< Pair.
   logical,      intent(in) :: mirror !< The mirror pair.
   real(R_P)                :: e     !< Relative error.
   real(R_P)                :: qL(5), qR(5), f(5), g(5), fl(5), fr(5) !< States, fluxes.
   logical                  :: fallback                              !< HLL used.

   call sonic_pair(k, qL, qR, mirror)
   call ruth_euler_roe(5_I4P, GAMMA, 1_I4P, fix, 0.1_R_P, qL, qR, f, fallback)
   call ruth_euler_exact_flux(5_I4P, GAMMA, 1_I4P, qL, qR, g)
   call ruth_euler_exact_flux(5_I4P, GAMMA, 1_I4P, qL, qL, fl)
   call ruth_euler_exact_flux(5_I4P, GAMMA, 1_I4P, qR, qR, fr)
   e = maxval(abs(f - g)) / maxval(abs(0.5_R_P * (fl + fr) - g))
   if (fallback .or. any(ieee_is_nan(f))) e = huge(1._R_P)
   endfunction sonic_error

   function sonic_entropy(fix, k, mirror) result(e)
   !< `l_1 . (F - F_exact) / l_1 . ((f_L + f_R)/2 - F_exact)` of Roe's flux with `fix` (Harten's width 0.1) on the pair
   !< `k`, `l_1` the sonic state's left eigenvector of the u - a wave: `<= 0` when the flux is an entropy flux there.
   integer(I4P), intent(in) :: fix   !< Entropy fix.
   integer(I4P), intent(in) :: k     !< Pair.
   logical,      intent(in) :: mirror !< The mirror pair (the sonic wave is then the u + a one).
   real(R_P)                :: e     !< Ratio.
   real(R_P)                :: qL(5), qR(5), f(5), g(5), fl(5), fr(5), qs(5), qa(8), el(5,5), er(5,5) !< Data.
   real(R_P)                :: as    !< Sonic sound speed.
   logical                  :: fallback !< HLL used.
   integer(I4P)             :: w     !< The sonic wave's field.

   call sonic_pair(k, qL, qR, mirror)
   call ruth_euler_roe(5_I4P, GAMMA, 1_I4P, fix, 0.1_R_P, qL, qR, f, fallback)
   call ruth_euler_exact_flux(5_I4P, GAMMA, 1_I4P, qL, qR, g)
   call ruth_euler_exact_flux(5_I4P, GAMMA, 1_I4P, qL, qL, fl)
   call ruth_euler_exact_flux(5_I4P, GAMMA, 1_I4P, qR, qR, fr)
   as = merge(-1._R_P, 1._R_P, mirror) * sqrt(GAMMA)
   qs = [1._R_P, as, 0._R_P, 0._R_P, 1._R_P / (GAMMA - 1._R_P) + 0.5_R_P * as**2] ! the sonic state
   call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qs, qa)
   call ruth_euler_eigenvectors(5_I4P, GAMMA, 1_I4P, qa, el, er)
   w = merge(5_I4P, 1_I4P, mirror)
   e = dot_product(el(w,:), f - g) / dot_product(el(w,:), 0.5_R_P * (fl + fr) - g)
   if (fallback .or. any(ieee_is_nan(f))) e = huge(1._R_P)
   endfunction sonic_entropy
endmodule ruth_test_roe_cases
