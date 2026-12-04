!< RUTH, Roe's flux of the ideal-gas Euler equations with the Harten and Harten-Hyman entropy fixes (plan #1, step 6.2).
module ruth_euler_solver_roe
!< RUTH, Roe's flux of the ideal-gas Euler equations with the Harten and Harten-Hyman entropy fixes (plan #1, step 6.2).
!<
!< Roe's flux (Roe 1981; Toro 2009, section 11.2, the centred form 11.29), as compiled in the wiki page
!< `div-free-amr/methods/roe-solver`:
!<
!< `F = (f_L + f_R)/2 - (1/2) sum_k Q_k alpha_k r_k`, `alpha_k = l_k . (q_R - q_L)`,
!<
!< the eigenvalues `lambda_k`, eigenvectors `l_k`, `r_k` at the Roe average, and `Q_k = |lambda_k|` unless a fix changes
!< it on the acoustic fields `k = 1` (`u_n - a`) and `k = 5` (`u_n + a`); the linearly degenerate fields keep
!< `|lambda_k|` (Harten's choice of a zero width there). The fix is chosen by `fix`:
!<
!< * `RUTH_ROE_FIX_NONE`: Roe's flux; it admits entropy-violating stationary expansion shocks (Roe 1981, pp. 370-371);
!< * `RUTH_ROE_FIX_HARTEN`: Harten's parabola (1983, eq. 5.4), `Q(x) = x^2/(4 delta) + delta` for `|x| < 2 delta`,
!<   `|x|` otherwise. Harten's width `epsilon` (0.1 for genuinely nonlinear fields, his choice) acts on the Courant
!<   number, which a face kernel does not know: here `delta = eps (|u_n| + a)` at the Roe average, Harten's width at
!<   a Courant number of 1 (a RUTH adaptation, stated as such). It also widens the dissipation of shocks slower than
!<   `2 delta`;
!< * `RUTH_ROE_FIX_HARTEN_HYMAN`: Harten and Hyman's, as Toro presents it (2009, section 11.4.2, eqs. 11.119-11.139):
!<   the star states of the linearised solution, `q*_L = q_L + alpha_1 r_1` and `q*_R = q_R - alpha_5 r_5`, give the
!<   speeds `lambda_1^L = u_nL - a_L`, `lambda_1^R = u*_nL - a*_L` (and the mirror for the 5-wave); a transonic wave,
!<   `lambda^L < 0 < lambda^R`, is split in two and the flux takes the speed
!<   `lambda_1^L (lambda_1^R - lambda_1)/(lambda_1^R - lambda_1^L)` in Toro's one-sided formula (11.129, 11.134),
!<   written here in the centred form with the same value (`Q_1 = lambda_1 - 2 lambda_bar_1`,
!<   `Q_5 = 2 lambda_bar_5 - lambda_5`); `eps` is not used.
!<
!< A linearised solver cannot be positively conservative (Einfeldt et al. 1991): when a star state `q*_L` or `q*_R` has
!< `rho <= 0` or `p <= 0`, the flux is HLL's with Einfeldt's speeds and `fallback` is set.
!<
!< The width is a dummy (`5 <= nv <= RUTH_NV_MAX`), the locals sized by RUTH_NV_MAX; the advected components are fields
!< of the contact family, upwinded with `|u_n|` like it. Every routine is `pure`, `!$acc routine seq` and
!< `!$omp declare target`; an unknown `fix` returns a NaN flux.
use penf,                 only : I4P
use ruth_euler,           only : ruth_euler_conservative_to_auxiliary, ruth_euler_eigenvalues, ruth_euler_eigenvectors, &
                                 ruth_euler_flux, ruth_euler_roe_average
use ruth_euler_solvers,   only : ruth_euler_hll_speeds
use ruth_euler_speeds,    only : ruth_euler_speeds_einfeldt
use ruth_kind_parameters, only : R_P, RUTH_NAN
use ruth_parameters,      only : RUTH_IA_A, RUTH_IA_U, RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_NA_MAX, RUTH_NV_EULER, &
                                 RUTH_NV_MAX, RUTH_ROE_FIX_HARTEN, RUTH_ROE_FIX_HARTEN_HYMAN, RUTH_ROE_FIX_NONE
implicit none
private
public :: ruth_euler_roe

contains
   pure subroutine ruth_euler_roe(nv, gamma, d, fix, eps, qL, qR, f, fallback)
   !< Roe's flux of two ideal-gas states with the entropy fix `fix` (RUTH_ROE_FIX_*), Harten's width `eps`.
   integer(I4P), intent(in)  :: nv          !< Conservative variables.
   real(R_P),    intent(in)  :: gamma       !< Specific heats ratio.
   integer(I4P), intent(in)  :: d           !< Direction, 1=x, 2=y, 3=z.
   integer(I4P), intent(in)  :: fix         !< Entropy fix (RUTH_ROE_FIX_*).
   real(R_P),    intent(in)  :: eps         !< Harten's width, relative to |u_n| + a (RUTH_ROE_FIX_HARTEN only).
   real(R_P),    intent(in)  :: qL(nv)      !< Left state.
   real(R_P),    intent(in)  :: qR(nv)      !< Right state.
   real(R_P),    intent(out) :: f(nv)       !< Flux.
   logical,      intent(out) :: fallback    !< HLL used: a star state of the linearisation is not admissible.
   real(R_P)                 :: qaL(RUTH_NA_MAX), qaR(RUTH_NA_MAX) !< Auxiliary states.
   real(R_P)                 :: fL(RUTH_NV_MAX), fR(RUTH_NV_MAX)   !< Physical fluxes.
   real(R_P)                 :: roe(RUTH_NA_MAX)                   !< Roe average.
   real(R_P)                 :: lambda(RUTH_NV_MAX)                !< Eigenvalues at the Roe average.
   real(R_P)                 :: el(RUTH_NV_MAX*RUTH_NV_MAX)        !< Left eigenvectors, el(k + (v-1) nv) = l_k(v).
   real(R_P)                 :: er(RUTH_NV_MAX*RUTH_NV_MAX)        !< Right eigenvectors, er(v + (k-1) nv) = r_k(v).
   real(R_P)                 :: alpha(RUTH_NV_MAX)                 !< Wave strengths.
   real(R_P)                 :: q(RUTH_NV_MAX)                     !< Dissipation coefficients.
   real(R_P)                 :: qsL(RUTH_NV_EULER), qsR(RUTH_NV_EULER) !< Star states of the linearisation.
   real(R_P)                 :: rs, us, ps, as                     !< A star state's density, u_n, pressure, sound speed.
   real(R_P)                 :: delta                              !< Harten's width, as a speed.
   real(R_P)                 :: sl, sr                             !< Speeds on either side of a transonic wave.
   real(R_P)                 :: sL_hll, sR_hll                     !< Einfeldt's speeds (fallback).
   logical                   :: ok_L, ok_R                         !< Star states admissible.
   integer(I4P)              :: k, v                               !< Counters.
   !$acc routine seq
   !$omp declare target

   fallback = .false.
   if (fix /= RUTH_ROE_FIX_NONE .and. fix /= RUTH_ROE_FIX_HARTEN .and. fix /= RUTH_ROE_FIX_HARTEN_HYMAN) then
      f = RUTH_NAN
      return
   endif
   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qL, qa=qaL(1:nv+3))
   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=gamma, R=1._R_P, q=qR, qa=qaR(1:nv+3))
   call ruth_euler_flux(nv=nv, d=d, q=qL, qa=qaL(1:nv+3), f=fL(1:nv))
   call ruth_euler_flux(nv=nv, d=d, q=qR, qa=qaR(1:nv+3), f=fR(1:nv))
   call ruth_euler_roe_average(nv=nv, gamma=gamma, qaL=qaL(1:nv+3), qaR=qaR(1:nv+3), roe=roe(1:nv+3))
   call ruth_euler_eigenvalues(nv=nv, d=d, qa=roe(1:nv+3), lambda=lambda(1:nv))
   ! the eigenvectors by sequence association from the first element of a contiguous work array: an nv x nv section of a
   ! larger 2D array is a non-contiguous actual, copied through the device heap (which overflows on a GPU)
   call ruth_euler_eigenvectors(nv=nv, gamma=gamma, d=d, qa=roe(1:nv+3), el=el(1), er=er(1))
   do k=1, nv
      alpha(k) = 0._R_P
      do v=1, nv
         alpha(k) = alpha(k) + el(k+(v-1)*nv) * (qR(v) - qL(v))
      enddo
      q(k) = abs(lambda(k))
   enddo
   ! the star states of the linearisation: their admissibility, and the speeds of Harten and Hyman's fix
   do v=1, RUTH_NV_EULER
      qsL(v) = qL(v) + alpha(1) * er(v)
      qsR(v) = qR(v) - alpha(5) * er(v+4*nv)
   enddo
   call star(gamma, d, qsL, rs, us, ps, as, ok_L)
   if (ok_L .and. fix == RUTH_ROE_FIX_HARTEN_HYMAN) then
      sl = qaL(RUTH_IA_U+d-1) - qaL(RUTH_IA_A)
      sr = us - as
      if (sl < 0._R_P .and. sr > 0._R_P) q(1) = lambda(1) - 2._R_P * sl * (sr - lambda(1)) / (sr - sl)
   endif
   call star(gamma, d, qsR, rs, us, ps, as, ok_R)
   if (ok_R .and. fix == RUTH_ROE_FIX_HARTEN_HYMAN) then
      sl = us + as
      sr = qaR(RUTH_IA_U+d-1) + qaR(RUTH_IA_A)
      if (sl < 0._R_P .and. sr > 0._R_P) q(5) = 2._R_P * sr * (lambda(5) - sl) / (sr - sl) - lambda(5)
   endif
   if (.not.(ok_L .and. ok_R)) then ! not positively conservative: HLL
      fallback = .true.
      call ruth_euler_speeds_einfeldt(nv=nv, gamma=gamma, d=d, qaL=qaL(1:nv+3), qaR=qaR(1:nv+3), sL=sL_hll, sR=sR_hll)
      call ruth_euler_hll_speeds(nv=nv, d=d, qL=qL, qaL=qaL(1:nv+3), qR=qR, qaR=qaR(1:nv+3), sL=sL_hll, sR=sR_hll, f=f)
      return
   endif
   if (fix == RUTH_ROE_FIX_HARTEN) then
      delta = eps * (abs(roe(RUTH_IA_U+d-1)) + roe(RUTH_IA_A))
      if (delta > 0._R_P) then
         if (abs(lambda(1)) < 2._R_P * delta) q(1) = lambda(1)**2 / (4._R_P * delta) + delta
         if (abs(lambda(5)) < 2._R_P * delta) q(5) = lambda(5)**2 / (4._R_P * delta) + delta
      endif
   endif
   do v=1, nv
      f(v) = 0.5_R_P * (fL(v) + fR(v))
   enddo
   do k=1, nv
      do v=1, nv
         f(v) = f(v) - 0.5_R_P * q(k) * alpha(k) * er(v+(k-1)*nv)
      enddo
   enddo

   endsubroutine ruth_euler_roe

   ! private procedures
   pure subroutine star(gamma, d, qs, rs, us, ps, as, ok)
   !< Density, normal velocity, pressure and sound speed of a star state; `ok` if density and pressure are positive.
   real(R_P),    intent(in)  :: gamma             !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                 !< Direction.
   real(R_P),    intent(in)  :: qs(RUTH_NV_EULER) !< Star state.
   real(R_P),    intent(out) :: rs, us, ps, as    !< Density, normal velocity, pressure, sound speed.
   logical,      intent(out) :: ok                !< Admissible.
   !$acc routine seq
   !$omp declare target

   rs = qs(RUTH_IQ_R)
   us = 0._R_P ; ps = 0._R_P ; as = 0._R_P
   ok = rs > 0._R_P
   if (.not.ok) return
   us = qs(RUTH_IQ_RU+d-1) / rs
   ps = (gamma - 1._R_P) * (qs(RUTH_IQ_RE) - 0.5_R_P * (qs(RUTH_IQ_RU)**2 + qs(RUTH_IQ_RU+1)**2 + qs(RUTH_IQ_RU+2)**2) / rs)
   ok = ps > 0._R_P
   if (ok) as = sqrt(gamma * ps / rs)
   endsubroutine star
endmodule ruth_euler_solver_roe
