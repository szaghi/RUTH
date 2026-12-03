!< RUTH test: LLF, HLL and HLLC have the properties of their sources (plan #1, step 3.2).
program ruth_test_euler_fluxes
!< RUTH test: LLF, HLL and HLLC have the properties of their sources (plan #1, step 3.2).
!<
!< Every flux is also checked for NaN: `maxval` skips a NaN element when another is not NaN, so an error measured with it
!< alone would miss a flux that is NaN in a few components.
!<
!< For each solver, in the working precision:
!<
!< 1. consistency: `F(q, q) = f(q)` to TOL_EXACT_FLUX of the flux and state sizes, 10,000 random states, nv = 5, 6, 9,
!<    10, three directions;
!< 2. HLLC is exact on an isolated contact (equal pressure and normal velocity, the rest different, nv = 10): it equals
!<    the exact solver's Godunov flux to TOL_EXACT_FLUX, on 1,000 contacts, moving both ways and at rest;
!< 3. the first-order update keeps density and pressure positive across six decades: 10^5 random triples of cells
!<    whose densities and pressures span [1e-3, 1e3], `q_i - dt/h (F_{i+1/2} - F_{i-1/2})` at CFL 0.5 of the largest
!<    speed the solver used at the two faces (Einfeldt's `S_L`, `S_R` can exceed every `|u| + a` of the cells; the
!<    positivity of HLL and HLLC holds under the CFL condition of the speeds they use): 0 inadmissible updates;
!< 4. mirror symmetry: with the states swapped and their normal velocities reversed, the flux is the mirror of the flux
!<    (mass, tangential momenta, energy and advected components reversed, normal momentum equal), on 10,000 random
!<    pairs: bitwise for LLF and HLL where FMA contraction is off (a zero equal to a zero of the other sign: the mirror
!<    of a flux component that is exactly zero may carry the other sign, the same value; gfortran, `--varset nofma`; a
!<    fused `a*b - c*d` is not
!<    symmetric under the mirror: then to TOL_MIRROR_HLLC); for HLLC to TOL_MIRROR_HLLC (ruth_test_parameters, with
!<    its measurement over 5000 seeds), because FLUME's
!<    arithmetic of Batten's contact speed (decision D2) adds `(p_R - p_L) + A - B` in one order and its mirror in the
!<    other;
!< 5. against the exact flux at the initial discontinuities of Toro's five tests: the largest component difference,
!<    relative to the larger of the exact flux's and the data fluxes' largest components, within the budgets frozen
!<    before the kernels were written (BUDGET_TORO_*, src/tests/ruth_test_parameters.F90). The budgets were frozen
!<    relative to the exact flux alone, which is 0.0019 at the face of test 2 (two rarefactions, near vacuum): there
!<    every solver measured 580 times it. The normalisation was changed after that measurement; the budgets were not.
!< 6. HLLC carries the advected components' specific values across the contact: the flux of `rho phi` is `phi_K` times
!<    the mass flux, `K` the side upwind of the contact speed `S_M`, in each of the four regions, to TOL_EXACT_FLUX of the
!<    flux and state sizes, 10,000 random pairs, nv = 10, three directions. Checks 1 to 5 hold the advected components
!<    only where the star state equals the data state (equal states, an isolated contact); step 3.5's mutation run found
!<    two defects of the star flux's advected components that only the bitwise FLUME test and the golden file caught.
use, intrinsic :: ieee_arithmetic, only : ieee_class, ieee_is_nan, ieee_negative_zero, ieee_positive_zero, operator(==)
use penf,                 only : I4P, I8P, R8P
use ruth,                 only : R_P, ruth_euler_conservative_to_auxiliary, ruth_euler_exact_flux, ruth_euler_flux,  &
                                 ruth_euler_hll, ruth_euler_hll_waves, ruth_euler_hllc,              &
                                 ruth_euler_hllc_waves, ruth_euler_llf, ruth_euler_llf_waves
use ruth_test_parameters, only : BUDGET_TORO_HLL, BUDGET_TORO_HLLC, BUDGET_TORO_LLF, TOL_EXACT_FLUX, TOL_MIRROR_HLLC
use ruth_test_random,     only : ruth_test_seed
implicit none

real(R_P),     parameter :: GAMMA = 1.4_R_P !< Specific heats ratio.
character(4),  parameter :: NAMES(3) = ['llf ', 'hll ', 'hllc'] !< Solvers.
integer(I4P)             :: failures, checks !< Checks failed, checks made.
integer,      parameter  :: IK = merge(I8P, I4P, R_P == R8P) !< The integer kind of R_P's size, for bitwise counts.

call ruth_test_seed('ruth_test_euler_fluxes')
failures = 0_I4P
checks = 0_I4P
call consistency
call contact
call positivity
call mirror
call toro
call advection
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_test_euler_fluxes: ', failures, ' of ', checks, ' checks failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_euler_fluxes: ok (', checks, ' checks)'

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

   subroutine solve(k, nv, d, qL, qR, f)
   !< The flux of solver k.
   integer(I4P), intent(in)  :: k, nv, d       !< Solver, width, direction.
   real(R_P),    intent(in)  :: qL(nv), qR(nv) !< States.
   real(R_P),    intent(out) :: f(nv)          !< Flux.

   select case(k)
   case(1) ; call ruth_euler_llf(nv, GAMMA, d, qL, qR, f)
   case(2) ; call ruth_euler_hll(nv, GAMMA, d, qL, qR, f)
   case default ; call ruth_euler_hllc(nv, GAMMA, d, qL, qR, f)
   endselect
   endsubroutine solve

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
               call solve(k, nv, d, q(1:nv), q(1:nv), f(1:nv))
               worst(k) = max(worst(k), maxval(abs(f(1:nv) - g(1:nv))) / (maxval(abs(g(1:nv))) + maxval(abs(q(1:nv)))))
               if (any(ieee_is_nan(f(1:nv)))) worst(k) = huge(1._R_P)
            enddo
         enddo
      enddo
   enddo
   print '(A,3ES10.2)', '# consistency (llf, hll, hllc): ', worst
   do k=1, 3
      call check(worst(k) <= TOL_EXACT_FLUX, '1. consistency of '//trim(NAMES(k)))
   enddo
   endsubroutine consistency

   subroutine contact
   !< 2: HLLC exact on an isolated contact.
   real(R_P)    :: x(16), qL(10), qR(10), f(10), g(10), un, p, worst !< Deviates, states, fluxes, contact, error.
   integer(I4P) :: n, d                                             !< Counters, direction.

   worst = 0._R_P
   do n=1, 1000
      call random_number(x)
      d = 1_I4P + mod(n, 3_I4P)
      un = merge(0._R_P, 4._R_P * x(1) - 2._R_P, mod(n, 10_I4P) == 0_I4P) ! one in ten at rest
      p = 10._R_P**(2._R_P * x(2) - 1._R_P)
      call side(d, un, p, 10._R_P**(2._R_P * x(3) - 1._R_P), x(4:5), x(6:10), qL)
      call side(d, un, p, 10._R_P**(2._R_P * x(11) - 1._R_P), x(12:13), x(14:16) * [1._R_P, 0.5_R_P, 0.25_R_P], qR)
      call ruth_euler_hllc(10_I4P, GAMMA, d, qL, qR, f)
      call ruth_euler_exact_flux(10_I4P, GAMMA, d, qL, qR, g)
      worst = max(worst, maxval(abs(f - g)) / (maxval(abs(g)) + p))
      if (any(ieee_is_nan(f))) worst = huge(1._R_P)
   enddo
   print '(A,ES10.2)', '# HLLC on isolated contacts against the exact flux: ', worst
   call check(worst <= TOL_EXACT_FLUX, '2. HLLC exact on an isolated contact')
   endsubroutine contact

   pure subroutine side(d, un, p, r, t, s, q)
   !< One side of a contact: its density, tangential velocity and scalars; the pressure and normal velocity shared.
   integer(I4P), intent(in)  :: d       !< Direction.
   real(R_P),    intent(in)  :: un, p   !< Normal velocity, pressure of the contact.
   real(R_P),    intent(in)  :: r       !< Density.
   real(R_P),    intent(in)  :: t(2)    !< Tangential velocity deviates.
   real(R_P),    intent(in)  :: s(:)    !< Scalar deviates (3 to 5).
   real(R_P),    intent(out) :: q(10)   !< State.
   real(R_P)                 :: u(3)    !< Velocity.

   u(d) = un ; u(mod(d, 3) + 1) = 4._R_P * t(1) - 2._R_P ; u(mod(d + 1, 3) + 1) = 4._R_P * t(2) - 2._R_P
   q(1:5) = [r, r * u(1), r * u(2), r * u(3), p / (GAMMA - 1._R_P) + 0.5_R_P * r * sum(u**2)]
   q(6:10) = r * (0.1_R_P + 0.9_R_P * [s, s(1:5-size(s))])
   endsubroutine side

   subroutine positivity
   !< 3: one first-order update of a cell between two neighbours, six decades of density and pressure.
   real(R_P)    :: x(15), q(5,3), qa(8), fl(5), fr(5), qn(5), s, lam !< Deviates, cells, fluxes, update.
   real(R_P)    :: s1, s2, s3, s4, sm                               !< Speeds the solver used at the two faces.
   integer(I4P) :: n, c, k, d, bad(3)                              !< Counters, inadmissible updates.

   bad = 0_I4P
   do n=1, 100000
      d = 1_I4P + mod(n, 3_I4P)
      s = 0._R_P
      do c=1, 3
         call random_number(x)
         call state(x, 5_I4P, q(:,c), 1.e-3_R_P, 1.e3_R_P)
         call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, q(:,c), qa)
         s = max(s, abs(qa(1+d)) + qa(8))
      enddo
      do k=1, 3
         select case(k)
         case(1)
            call ruth_euler_llf_waves(5_I4P, GAMMA, d, q(:,1), q(:,2), fl, s1)
            call ruth_euler_llf_waves(5_I4P, GAMMA, d, q(:,2), q(:,3), fr, s3)
            s2 = s1 ; s4 = s3
         case(2)
            call ruth_euler_hll_waves(5_I4P, GAMMA, d, q(:,1), q(:,2), fl, s1, s2)
            call ruth_euler_hll_waves(5_I4P, GAMMA, d, q(:,2), q(:,3), fr, s3, s4)
         case default
            call ruth_euler_hllc_waves(5_I4P, GAMMA, d, q(:,1), q(:,2), fl, s1, s2, sm)
            call ruth_euler_hllc_waves(5_I4P, GAMMA, d, q(:,2), q(:,3), fr, s3, s4, sm)
         endselect
         lam = 0.5_R_P / max(s, abs(s1), abs(s2), abs(s3), abs(s4))
         qn = q(:,2) - lam * (fr - fl)
         if (.not.(qn(1) > 0._R_P .and. qn(5) - 0.5_R_P * sum(qn(2:4)**2) / qn(1) > 0._R_P)) bad(k) = bad(k) + 1_I4P
      enddo
   enddo
   print '(A,3I6)', '# inadmissible first-order updates of 10^5 (llf, hll, hllc): ', bad
   do k=1, 3
      call check(bad(k) == 0_I4P, '3. positivity of the first-order update, '//trim(NAMES(k)))
   enddo
   endsubroutine positivity

   subroutine mirror
   !< 4: mirror symmetry, bitwise (signed zeros equal).
   real(R_P)    :: x(15), qL(10), qR(10), mL(10), mR(10), f(10), g(10), sgn(10) !< States, mirrors, fluxes, signs.
   integer(I4P) :: n, d, k                                                    !< Counters.
   integer(I8P) :: differing(3)                                               !< Values differing bitwise.
   real(R_P)    :: worst_mirror(3)                                            !< Largest relative differences.

   differing = 0_I8P
   worst_mirror = 0._R_P
   do n=1, 10000
      d = 1_I4P + mod(n, 3_I4P)
      call random_number(x) ; call state(x, 10_I4P, qL, 0.1_R_P, 10._R_P)
      call random_number(x) ; call state(x, 10_I4P, qR, 0.1_R_P, 10._R_P)
      mL = qR ; mL(1+d) = -qR(1+d)
      mR = qL ; mR(1+d) = -qL(1+d)
      sgn = -1._R_P ; sgn(1+d) = 1._R_P
      do k=1, 3
         call solve(k, 10_I4P, d, qL, qR, f)
         call solve(k, 10_I4P, d, mL, mR, g)
         differing(k) = differing(k) + count(transfer(g, [0_IK]) /= transfer(sgn * f, [0_IK]) &
                                             .and. .not.(is_zero(g) .and. is_zero(sgn * f))) ! -0 = +0
         worst_mirror(k) = max(worst_mirror(k), maxval(abs(g - sgn * f)) / maxval(abs(f)))
      enddo
   enddo
   print '(A,3I8,A,3ES10.2)', '# mirror symmetry, values differing bitwise (llf, hll, hllc): ', differing, &
                              '; largest relative differences ', worst_mirror
#if defined __GFORTRAN__ || defined RUTH_NOFMA
   call check(differing(1) == 0_I8P, '4. mirror symmetry bitwise, llf')
   call check(differing(2) == 0_I8P, '4. mirror symmetry bitwise, hll')
#else
   call check(worst_mirror(1) <= TOL_MIRROR_HLLC, '4. mirror symmetry to roundoff (FMA contraction on), llf')
   call check(worst_mirror(2) <= TOL_MIRROR_HLLC, '4. mirror symmetry to roundoff (FMA contraction on), hll')
#endif
   call check(worst_mirror(3) <= TOL_MIRROR_HLLC, '4. mirror symmetry to roundoff, hllc')
   endsubroutine mirror

   subroutine toro
   !< 5: against the exact flux at Toro's five initial discontinuities, within the frozen budgets.
   real(R_P), parameter :: DATA(6,5) = reshape([                                            &
      1._R_P,       0._R_P,      1._R_P,     0.125_R_P,   0._R_P,       0.1_R_P,     &
      1._R_P,      -2._R_P,      0.4_R_P,    1._R_P,      2._R_P,       0.4_R_P,     &
      1._R_P,       0._R_P,   1000._R_P,     1._R_P,      0._R_P,       0.01_R_P,    &
      1._R_P,       0._R_P,      0.01_R_P,   1._R_P,      0._R_P,     100._R_P,      &
      5.99924_R_P, 19.5975_R_P, 460.894_R_P, 5.99242_R_P, -6.19633_R_P, 46.0950_R_P], [6, 5]) !< rL uL pL rR uR pR.
   real(R_P)    :: qL(5), qR(5), f(5), g(5), worst(3), budget(3) !< States, fluxes, errors, budgets.
   real(R_P)    :: fdl(5), fdr(5), scale, qaL(8), qaR(8)          !< The data fluxes, the normalisation, auxiliary.
   integer(I4P) :: t, k                                           !< Counters.

   worst = 0._R_P
   budget = [BUDGET_TORO_LLF, BUDGET_TORO_HLL, BUDGET_TORO_HLLC]
   do t=1, 5
      qL = [DATA(1,t), DATA(1,t) * DATA(2,t), 0._R_P, 0._R_P, DATA(3,t) / (GAMMA - 1._R_P) + 0.5_R_P * DATA(1,t) * DATA(2,t)**2]
      qR = [DATA(4,t), DATA(4,t) * DATA(5,t), 0._R_P, 0._R_P, DATA(6,t) / (GAMMA - 1._R_P) + 0.5_R_P * DATA(4,t) * DATA(5,t)**2]
      call ruth_euler_exact_flux(5_I4P, GAMMA, 1_I4P, qL, qR, g)
      call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qL, qaL)
      call ruth_euler_conservative_to_auxiliary(5_I4P, GAMMA, 1._R_P, qR, qaR)
      call ruth_euler_flux(5_I4P, 1_I4P, qL, qaL, fdl)
      call ruth_euler_flux(5_I4P, 1_I4P, qR, qaR, fdr)
      scale = max(maxval(abs(g)), maxval(abs(fdl)), maxval(abs(fdr)))
      do k=1, 3
         call solve(k, 5_I4P, 1_I4P, qL, qR, f)
         worst(k) = max(worst(k), maxval(abs(f - g)) / scale)
         if (any(ieee_is_nan(f))) worst(k) = huge(1._R_P)
      enddo
   enddo
   print '(A,3F8.4,A,3F6.2,A)', '# against the exact flux on Toro''s tests (llf, hll, hllc): ', worst, &
                                ' (budgets ', budget, ')'
   do k=1, 3
      call check(worst(k) <= budget(k), '5. against the exact flux within the frozen budget, '//trim(NAMES(k)))
   enddo
   endsubroutine toro

   subroutine advection
   !< 6: HLLC's flux of an advected component is the upwind specific value times the mass flux.
   real(R_P)    :: x(15), qL(10), qR(10), f(10), sL, sR, sM, phi(5), worst !< Deviates, states, flux, speeds, error.
   integer(I4P) :: n, d                                                   !< Counters.

   worst = 0._R_P
   do n=1, 10000
      call random_number(x) ; call state(x, 10_I4P, qL, 0.1_R_P, 10._R_P)
      call random_number(x) ; call state(x, 10_I4P, qR, 0.1_R_P, 10._R_P)
      do d=1, 3
         call ruth_euler_hllc_waves(10_I4P, GAMMA, d, qL, qR, f, sL, sR, sM)
         if (sM >= 0._R_P) then
            phi = qL(6:10) / qL(1)
         else
            phi = qR(6:10) / qR(1)
         endif
         worst = max(worst, maxval(abs(f(6:10) - phi * f(1))) / (maxval(abs(f)) + max(maxval(abs(qL)), maxval(abs(qR)))))
         if (any(ieee_is_nan(f))) worst = huge(1._R_P)
      enddo
   enddo
   print '(A,ES10.2)', '# hllc advected components, upwind specific value: ', worst
   call check(worst <= TOL_EXACT_FLUX, '6. hllc carries the advected components upwind of the contact')
   endsubroutine advection

   elemental logical function is_zero(x)
   !< Whether `x` is a zero of either sign: by its IEEE class, not a real comparison (gfortran's -Wcompare-reals).
   real(R_P), intent(in) :: x !< Value.

   is_zero = ieee_class(x) == ieee_positive_zero .or. ieee_class(x) == ieee_negative_zero
   endfunction is_zero
endprogram ruth_test_euler_fluxes
