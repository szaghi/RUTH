!< RUTH test: Roe's flux, its entropy fixes and its fallback (plan #1, step 6.2), and HLLEM against it (step 6.1).
program ruth_test_roe
!< RUTH test: Roe's flux, its entropy fixes and its fallback (plan #1, step 6.2), and HLLEM against it (step 6.1).
!<
!< In the working precision:
!<
!< 1. consistency: `F(q, q) = f(q)` for each fix, 10,000 random states, nv = 5, 6, 9, 10, three directions, to
!<    TOL_EXACT_FLUX of the flux and state sizes;
!< 2. exact on an isolated shock: Roe's flux without a fix and with Harten and Hyman's equals the upwind data flux to
!<    TOL_ROE_SHOCK of the flux size, on 10,000 shocks of either family (Mach 1.1 to 5 in the shock frame, the frame
!<    moving at -3 to 3 times the upstream sound speed, three directions). Harten's fix is not exact on shocks slower than
!<    its width (it raises their dissipation by construction) and is not checked here;
!< 3. at a sonic point, on the three pairs of ruth_test_roe_cases and their mirrors: Harten and Hyman's flux is an
!<    entropy flux on the sonic wave (`sonic_entropy <= 0`; the same check without a fix is ruth_xfail_roe_nofix) on
!<    every pair; Harten's
!<    (width 0.1) on the pairs whose straddle fits its band, `theta a_s <= 2 delta`, `delta = 0.1 (|u_n| + a)` at the Roe
!<    average. That condition is the scalar one (Burgers, `u_L = -u_R = -theta`: the parabola's flux `theta^2/2 - delta
!<    theta` is below Godunov's 0 iff `theta <= 2 delta`), stated after the measurement showed Harten's flux an entropy
!<    flux on the first pair only (-0.59; +0.16, +0.27 on the wider two): a wider straddle needs a wider width. The
!<    pre-registered measure, `sonic_error` against BUDGET_ROE_SONIC, is printed and not checked: measured, Harten and
!<    Hyman's flux misses it on every pair (1.06, 1.04, 0.91) by construction (see ruth_test_roe_cases), so it cannot be
!<    plan step 6.2's gate. Step 6.2's gate is amended to the entropy check above (owner, 2026-12-13, szaghi/adam#167
!<    D8 A); the budget stays printed as the record;
!< 4. the fallback: on Einfeldt et al.'s low-density pair (two strong rarefactions, `u = -+3`, `rho = 1`, `p = 0.4`), the
!<    linearisation's star state has a negative density, `fallback` is set and the flux is HLL's (to TOL_EXACT_FLUX);
!<    on 10,000 random pairs of weak waves (density and pressure within 10 %, velocity jumps within 0.1 of the sound
!<    speed) it is never set. (A first draft said "moderate" for ratios up to 4 and velocity jumps up to the sound
!<    speed: there 22 of 10,000 linearised star states had a negative pressure or density, Einfeldt et al.'s failure,
!<    not a defect);
!< 5. HLLEM given the Roe average's outer speeds `u_n -+ a` is Roe's flux (step 6.1's gate), to TOL_EXACT_FLUX of the
!<    flux and state sizes, on 10,000 random pairs, nv = 10, three directions;
!< 6. an unknown fix gives a NaN flux.
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use penf,                 only : I4P
use ruth,                 only : R_P, RUTH_ROE_FIX_HARTEN, RUTH_ROE_FIX_HARTEN_HYMAN, RUTH_ROE_FIX_NONE,         &
                                 ruth_euler_conservative_to_auxiliary, ruth_euler_eigenvalues, ruth_euler_flux, &
                                 ruth_euler_hll, ruth_euler_hllem_speeds, ruth_euler_roe, ruth_euler_roe_average
use ruth_test_parameters, only : TOL_EXACT_FLUX, TOL_ROE_SHOCK
use ruth_test_random,     only : ruth_test_seed
use ruth_test_roe_cases,  only : GAMMA, NSONIC, sonic_entropy, sonic_error, sonic_pair
implicit none

integer(I4P), parameter :: FIXES(3) = [RUTH_ROE_FIX_NONE, RUTH_ROE_FIX_HARTEN, RUTH_ROE_FIX_HARTEN_HYMAN] !< Fixes.
character(12), parameter :: NAMES(3) = ['none        ', 'harten      ', 'harten-hyman'] !< Their names.
integer(I4P)             :: failures, checks !< Checks failed, checks made.

call ruth_test_seed('ruth_test_roe')
failures = 0_I4P
checks = 0_I4P
call consistency
call shocks
call sonic
call fallback_pair
call hllem
call unknown
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_test_roe: ', failures, ' of ', checks, ' checks failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_roe: ok (', checks, ' checks)'

contains
   subroutine check(condition, label)
   !< Count one check.
   logical,      intent(in) :: condition !< Passed.
   character(*), intent(in) :: label     !< What.

   checks = checks + 1_I4P
   if (.not.condition) then
      failures = failures + 1_I4P
      print '(A,A)', 'FAILED: ', label
   endif
   endsubroutine check

   subroutine state(x, nv, q, lo, hi)
   !< A random admissible state: density and pressure log-uniform in [lo, hi], velocity in [-2, 2], scalars rho s.
   real(R_P),    intent(in)  :: x(:)    !< Deviates (5 + nv).
   integer(I4P), intent(in)  :: nv      !< Conservative variables.
   real(R_P),    intent(out) :: q(nv)   !< Conservative variables.
   real(R_P),    intent(in)  :: lo, hi  !< Range of density and pressure.
   real(R_P)                 :: r, p    !< Density, pressure.

   r = lo * (hi / lo)**x(1)
   p = lo * (hi / lo)**x(2)
   q(1) = r
   q(2:4) = r * (4._R_P * x(3:5) - 2._R_P)
   q(5) = p / (GAMMA - 1._R_P) + 0.5_R_P * (q(2)**2 + q(3)**2 + q(4)**2) / r
   if (nv > 5) q(6:nv) = r * (0.1_R_P + 0.9_R_P * x(6:nv))
   endsubroutine state

   subroutine consistency
   !< 1: F(q, q) = f(q).
   integer(I4P), parameter :: WIDTHS(4) = [5_I4P, 6_I4P, 9_I4P, 10_I4P] !< Widths.
   real(R_P)    :: x(15), q(10), qa(13), f(10), g(10), worst(3) !< Deviates, state, fluxes, errors.
   integer(I4P) :: n, w, nv, d, k                               !< Counters.
   logical      :: fb                                           !< Fallback.

   worst = 0._R_P
   do w=1, 4
      nv = WIDTHS(w)
      do n=1, 10000
         call random_number(x)
         call state(x, nv, q(1:nv), 0.1_R_P, 10._R_P)
         call ruth_euler_conservative_to_auxiliary(nv, GAMMA, 1._R_P, q(1:nv), qa(1:nv+3))
         do d=1, 3
            call ruth_euler_flux(nv, d, q(1:nv), qa(1:nv+3), g(1:nv))
            do k=1, 3
               call ruth_euler_roe(nv, GAMMA, d, FIXES(k), 0.1_R_P, q(1:nv), q(1:nv), f(1:nv), fb)
               worst(k) = max(worst(k), maxval(abs(f(1:nv) - g(1:nv))) / (maxval(abs(g(1:nv))) + maxval(abs(q(1:nv)))))
               if (any(ieee_is_nan(f(1:nv))) .or. fb) worst(k) = huge(1._R_P)
            enddo
         enddo
      enddo
   enddo
   print '(A,3ES10.2)', '# consistency (none, harten, harten-hyman): ', worst
   do k=1, 3
      call check(worst(k) <= TOL_EXACT_FLUX, '1. consistency, fix '//trim(NAMES(k)))
   enddo
   endsubroutine consistency

   subroutine shocks
   !< 2: Roe's flux is the upwind flux of an isolated shock, without a fix and with Harten and Hyman's.
   real(R_P)    :: x(4), qL(5), qR(5), f(5), g(5), qa(8), worst(3) !< Deviates, states, fluxes, errors.
   real(R_P)    :: m, w, a1, u1, r2, p2, u2, s                     !< Mach, frame speed, shock-frame states, speed.
   integer(I4P) :: n, d, k, family                                 !< Counters, direction, wave family.
   logical      :: fb                                              !< Fallback.

   worst = 0._R_P
   do n=1, 10000
      call random_number(x)
      d = 1_I4P + mod(n, 3_I4P)
      family = merge(1_I4P, 5_I4P, x(4) < 0.5_R_P)
      m = 1.1_R_P + 3.9_R_P * x(1)
      a1 = sqrt(GAMMA)                                     ! upstream: rho = 1, p = 1
      u1 = m * a1
      r2 = (GAMMA + 1._R_P) * m**2 / ((GAMMA - 1._R_P) * m**2 + 2._R_P)
      p2 = 1._R_P + 2._R_P * GAMMA / (GAMMA + 1._R_P) * (m**2 - 1._R_P)
      u2 = u1 / r2
      w = a1 * (6._R_P * x(2) - 3._R_P)                    ! the shock's speed in the lab frame
      if (family == 1_I4P) then                            ! upstream on the left, flowing into a left-facing shock
         call put(d, 1._R_P, u1 + w, 1._R_P, x(3), qL)
         call put(d, r2, u2 + w, p2, x(3), qR)
      else                                                 ! the mirror: upstream on the right
         call put(d, r2, -u2 + w, p2, x(3), qL)
         call put(d, 1._R_P, -u1 + w, 1._R_P, x(3), qR)
      endif
      s = w
      if (s > 0._R_P) then
         call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qL, qa)
         call ruth_euler_flux(5_I4P, d, qL, qa, g)
      else
         call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qR, qa)
         call ruth_euler_flux(5_I4P, d, qR, qa, g)
      endif
      do k=1, 3, 2
         call ruth_euler_roe(5_I4P, GAMMA, d, FIXES(k), 0.1_R_P, qL, qR, f, fb)
         worst(k) = max(worst(k), maxval(abs(f - g)) / max(maxval(abs(g)), tiny(1._R_P)))
         if (any(ieee_is_nan(f)) .or. fb) worst(k) = huge(1._R_P)
      enddo
   enddo
   print '(A,2ES10.2)', '# isolated shocks against the upwind flux (none, harten-hyman): ', worst(1), worst(3)
   call check(worst(1) <= TOL_ROE_SHOCK, '2. exact on an isolated shock, fix none')
   call check(worst(3) <= TOL_ROE_SHOCK, '2. exact on an isolated shock, fix harten-hyman')
   endsubroutine shocks

   pure subroutine put(d, r, un, p, t, q)
   !< A state of density `r`, normal velocity `un`, pressure `p` and a tangential velocity `t - 0.5` in direction `d`.
   integer(I4P), intent(in)  :: d       !< Direction.
   real(R_P),    intent(in)  :: r, un, p, t !< Density, normal velocity, pressure, tangential deviate.
   real(R_P),    intent(out) :: q(5)    !< State.
   real(R_P)                 :: u(3)    !< Velocity.

   u = 0._R_P ; u(d) = un ; u(mod(d, 3) + 1) = t - 0.5_R_P
   q = [r, r * u(1), r * u(2), r * u(3), p / (GAMMA - 1._R_P) + 0.5_R_P * r * sum(u**2)]
   endsubroutine put

   subroutine sonic
   !< 3: Harten's and Harten and Hyman's fixes are entropy fluxes at a sonic point, on both acoustic fields; the
   !< pre-registered measure printed.
   real(R_P)    :: e(NSONIC, 3), h(NSONIC, 3, 2) !< Pre-registered errors, entropy ratios (fix; left, mirrored pair).
   real(R_P)    :: qL(5), qR(5), qaL(8), qaR(8), roe(8), delta !< A pair, its Roe average, Harten's width.
   logical      :: inside(NSONIC)             !< The straddle fits Harten's band.
   integer(I4P) :: k, j, m                    !< Counters.

   do k=1, NSONIC
      do j=1, 3
         e(k,j) = sonic_error(FIXES(j), k, .false.)
         do m=1, 2
            h(k,j,m) = sonic_entropy(FIXES(j), k, m == 2)
         enddo
      enddo
      call sonic_pair(k, qL, qR, .false.)
      call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qL, qaL)
      call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qR, qaR)
      call ruth_euler_roe_average(5_I4P, GAMMA, qaL, qaR, roe)
      delta = 0.1_R_P * (abs(roe(2)) + roe(8))
      inside(k) = 0.25_R_P * real(k, R_P) * sqrt(GAMMA) <= 2._R_P * delta
   enddo
   print '(A,3(A,3F8.4))', '# sonic pairs, pre-registered |F - F_exact| of the central defect (not checked):', &
                           ' none', e(:,1), ', harten', e(:,2), ', harten-hyman', e(:,3)
   print '(A,3(A,3F8.4))', '# sonic pairs, l_1 . (F - F_exact) over the central defect (<= 0 is an entropy flux):', &
                           ' none', h(:,1,1), ', harten', h(:,2,1), ', harten-hyman', h(:,3,1)
   print '(A,3(A,3F8.4))', '# mirrored pairs (right rarefaction), along l_5:', &
                           ' none', h(:,1,2), ', harten', h(:,2,2), ', harten-hyman', h(:,3,2)
   print '(A,3L2)', '# sonic pairs inside Harten''s band: ', inside
   do m=1, 2
      call check(any(inside) .and. all(h(:,2,m) <= 0._R_P .or. .not.inside), &
                 '3. entropy flux at the sonic point within its band, fix harten, '//trim(merge('right', 'left ', m == 2)))
      call check(all(h(:,3,m) <= 0._R_P), '3. entropy flux at the sonic point, fix harten-hyman, '// &
                 trim(merge('right', 'left ', m == 2)))
   enddo
   endsubroutine sonic

   subroutine fallback_pair
   !< 4: the fallback on Einfeldt et al.'s low-density pair, and never on moderate states.
   real(R_P)    :: qL(5), qR(5), f(5), g(5), x(15), worst !< States, fluxes, deviates, error.
   integer(I4P) :: n, k, d, nfb                           !< Counters, direction, fallbacks.
   logical      :: fb, all_fb                             !< Fallback.

   call put(1_I4P, 1._R_P, -3._R_P, 0.4_R_P, 0.5_R_P, qL)
   call put(1_I4P, 1._R_P,  3._R_P, 0.4_R_P, 0.5_R_P, qR)
   call ruth_euler_hll(5_I4P, GAMMA, 1_I4P, qL, qR, g)
   worst = 0._R_P
   all_fb = .true.
   do k=1, 3
      call ruth_euler_roe(5_I4P, GAMMA, 1_I4P, FIXES(k), 0.1_R_P, qL, qR, f, fb)
      all_fb = all_fb .and. fb
      worst = max(worst, maxval(abs(f - g)) / (maxval(abs(g)) + maxval(abs(qL))))
   enddo
   print '(A,L1,A,ES10.2)', '# low-density pair: fallback ', all_fb, ', HLL flux to ', worst
   call check(all_fb .and. worst <= TOL_EXACT_FLUX, '4. fallback to HLL on the low-density pair')
   nfb = 0_I4P
   do n=1, 10000
      d = 1_I4P + mod(n, 3_I4P)
      call random_number(x) ; call state(x, 5_I4P, qL, 1._R_P, 1.1_R_P)
      qR(1) = qL(1) * (0.95_R_P + 0.1_R_P * x(6))                          ! weak waves: rho, p within 10 %
      qR(2:4) = qR(1) * (qL(2:4) / qL(1) + 0.1_R_P * (x(7:9) - 0.5_R_P))  ! velocity jumps within 0.05 (a ~ 1.2)
      qR(5) = (GAMMA - 1._R_P) * (qL(5) - 0.5_R_P * sum(qL(2:4)**2) / qL(1)) * (0.95_R_P + 0.1_R_P * x(10)) / &
              (GAMMA - 1._R_P) + 0.5_R_P * sum(qR(2:4)**2) / qR(1)
      call ruth_euler_roe(5_I4P, GAMMA, d, RUTH_ROE_FIX_NONE, 0.1_R_P, qL, qR, f, fb)
      if (fb) nfb = nfb + 1_I4P
   enddo
   print '(A,I0,A)', '# weak-wave pairs that fell back: ', nfb, ' of 10000'
   call check(nfb == 0_I4P, '4. no fallback on weak waves')
   endsubroutine fallback_pair

   subroutine hllem
   !< 5: HLLEM given the Roe average's u_n -+ a is Roe's flux.
   real(R_P)    :: x(15), qL(10), qR(10), qaL(13), qaR(13), roe(13), lam(10), f(10), g(10), worst !< Data, error.
   integer(I4P) :: n, d, used                                                                  !< Counters.
   logical      :: fb                                                                          !< Fallback.

   worst = 0._R_P
   used = 0_I4P
   do n=1, 10000
      call random_number(x) ; call state(x, 10_I4P, qL, 0.1_R_P, 10._R_P)
      call random_number(x) ; call state(x, 10_I4P, qR, 0.1_R_P, 10._R_P)
      call ruth_euler_conservative_to_auxiliary(10_I4P, GAMMA, 1._R_P, qL, qaL)
      call ruth_euler_conservative_to_auxiliary(10_I4P, GAMMA, 1._R_P, qR, qaR)
      call ruth_euler_roe_average(10_I4P, GAMMA, qaL, qaR, roe)
      do d=1, 3
         call ruth_euler_roe(10_I4P, GAMMA, d, RUTH_ROE_FIX_NONE, 0.1_R_P, qL, qR, g, fb)
         if (fb) cycle
         used = used + 1_I4P
         call ruth_euler_eigenvalues(10_I4P, d, roe, lam)
         call ruth_euler_hllem_speeds(10_I4P, GAMMA, d, qL, qaL, qR, qaR, lam(1), lam(5), f)
         worst = max(worst, maxval(abs(f - g)) / (maxval(abs(g)) + max(maxval(abs(qL)), maxval(abs(qR)))))
         if (any(ieee_is_nan(f))) worst = huge(1._R_P)
      enddo
   enddo
   print '(A,ES10.2,A,I0,A)', '# HLLEM with the Roe speeds against Roe: ', worst, ' (', used, ' faces)'
   call check(worst <= TOL_EXACT_FLUX .and. used > 20000_I4P, '5. HLLEM with the Roe speeds is Roe''s flux')
   endsubroutine hllem

   subroutine unknown
   !< 6: an unknown fix gives a NaN flux.
   real(R_P) :: q(5), f(5) !< State, flux.
   logical   :: fb         !< Fallback.

   call put(1_I4P, 1._R_P, 0._R_P, 1._R_P, 0.5_R_P, q)
   call ruth_euler_roe(5_I4P, GAMMA, 1_I4P, 99_I4P, 0.1_R_P, q, q, f, fb)
   call check(all(ieee_is_nan(f)), '6. an unknown fix gives a NaN flux')
   endsubroutine unknown
endprogram ruth_test_roe
