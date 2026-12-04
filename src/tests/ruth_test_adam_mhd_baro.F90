!< RUTH test: the isothermal and barotropic MHD kernels are FLUME's, bit for bit (plan #1, step 5.5; decisions D2, D5).
program ruth_test_adam_mhd_baro
!< RUTH test: the isothermal and barotropic MHD kernels are FLUME's, bit for bit (plan #1, step 5.5; decisions D2, D5).
!<
!< On 10^6 random pairs and in the three directions:
!<
!< 1. **isothermal gas** against the frozen `adam_flume_mhd_iso_library` (`eos_arg = c0^2`): the system layer (auxiliary
!<    state, conversion back, flux, GLM flux, fast speed, eigenvalues and eigenvectors with and without GLM on the face
!<    average, the face average) and LLF, HLL, HLLD, their GLM wrappers and the Wu backbone through the isothermal entry
!<    points, the caller-EOS entry points (fed `p = c0^2 rho`, `a = c0`) and the four dispatchers; HLLD's fallback flag
!<    equal on every pair;
!< 2. **a piecewise polytrope** against the frozen `adam_flume_mhd_baro_library` (three segments registered in the frozen
!<    table library): the auxiliary state, the face average and the seven solvers through the caller-EOS entry points,
!<    the pressures and sound speeds computed by the test from the table, as a caller would.
!<
!< States: density log-uniform in [0.1, 10], velocity and field components in [-2, 2], `psi` in [-1, 1], `c0` in
!< [0.3, 3], the cleaning speed in [0.5, 4], the inert slot random in [-1, 1]; one pair in ten two equal states with a
!< field `(B_x, B_t, 0)`, `B_x^2 > rho c0^2`, `B_t ~ 1e-7`, where the isothermal HLLD's star is degenerate in x (without
!< them the mutant that removes that branch survived, G5; with `B_t = 0` exactly it still did: both branches agree).
!< R8P, FoBiS-only (frozen modules). With
!< nvfortran `-fast` and ifx, FMA contraction may make values differ by roundoff: the plan's envelope there is 1e-13
!< relative, and the fallback flags must still be equal.
use adam_flume_eos_tables_library, only : barotropic_c2, barotropic_pressure, register_barotropic_table
use adam_flume_mhd_iso_library,    only : fi_c2a=>mhd_conservative_to_auxiliary, fi_p2c=>mhd_primitive_to_conservative,  &
                                          fi_flux=>mhd_flux, fi_glm_flux=>mhd_glm_flux, fi_cf=>mhd_fast_speed,       &
                                          fi_eigval=>mhd_eigenvalues, fi_glm_eigval=>mhd_glm_eigenvalues,           &
                                          fi_eigvec=>mhd_eigenvectors, fi_glm_eigvec=>mhd_glm_eigenvectors,         &
                                          fi_avg=>mhd_face_average, fi_llf=>mhd_riemann_llf, fi_hll=>mhd_riemann_hll, &
                                          fi_hlld=>mhd_riemann_hlld, fi_glm_llf=>mhd_glm_riemann_llf,               &
                                          fi_glm_hll=>mhd_glm_riemann_hll, fi_glm_hlld=>mhd_glm_riemann_hlld,       &
                                          fi_bb=>mhd_backbone_flux
use adam_flume_mhd_baro_library,   only : fb_c2a=>mhd_conservative_to_auxiliary, fb_avg=>mhd_face_average,              &
                                          fb_llf=>mhd_riemann_llf, fb_hll=>mhd_riemann_hll, fb_hlld=>mhd_riemann_hlld, &
                                          fb_glm_llf=>mhd_glm_riemann_llf, fb_glm_hll=>mhd_glm_riemann_hll,         &
                                          fb_glm_hlld=>mhd_glm_riemann_hlld, fb_bb=>mhd_backbone_flux
use penf,                          only : I4P, I8P, R8P
use ruth
use ruth_test_random,              only : ruth_test_seed
implicit none

integer(I4P), parameter :: N_PAIRS = 1000000_I4P !< Random pairs.
real(R8P),    parameter :: R_GAS = 287._R8P      !< Gas constant (only the temperature reads it).
integer(I8P)            :: compared, differing   !< Values compared, differing bitwise.
integer(I8P)            :: flags_bad, fallbacks  !< Fallback flags differing; fallbacks taken.
real(R8P)               :: worst                 !< Largest relative difference (envelope of FMA compilers).
integer(I4P)            :: table                 !< Id of the registered table.
integer(I4P)            :: n                     !< Counter.

call ruth_test_seed('ruth_test_adam_mhd_baro')
compared = 0_I8P ; differing = 0_I8P ; flags_bad = 0_I8P ; fallbacks = 0_I8P ; worst = 0._R8P
table = register_barotropic_table(c0=1._R8P, rho_ref=1._R8P, breaks=[0.5_R8P, 3._R8P], &
                                  exponents=[1._R8P, 1.4_R8P, 2._R8P])
if (table < 1_I4P) error stop 'ruth_test_adam_mhd_baro: the table was not registered'
do n=1, N_PAIRS
   call pair
enddo
print '(A,ES10.2)', '# largest relative difference: ', worst
print '(A,I0)', '# HLLD fallbacks: ', fallbacks
if (flags_bad > 0_I8P) then
   print '(A,I0,A)', 'ruth_test_adam_mhd_baro: ', flags_bad, ' fallback flags differ'
   error stop 1
endif
if (differing > 0_I8P) then
   print '(A,I0,A,I0,A)', 'ruth_test_adam_mhd_baro: ', differing, ' of ', compared, ' values differ bitwise'
#if defined __GFORTRAN__
   error stop 1
#else
   if (worst > 1.e-13_R8P) error stop 1 ! FMA contraction: the envelope of the plan
#endif
endif
print '(A,I0,A)', 'ruth_test_adam_mhd_baro: ok (', compared, ' values)'

contains
   subroutine compare(a, b)
   !< Count the values of `a` that differ bitwise from `b`, and the largest relative difference.
   real(R8P), intent(in) :: a(:), b(:) !< RUTH's, FLUME's.
   integer(I4P)          :: i          !< Counter.

   do i=1, size(a)
      compared = compared + 1_I8P
      if (transfer(a(i), 0_I8P) /= transfer(b(i), 0_I8P)) then
         differing = differing + 1_I8P
         worst = max(worst, abs(a(i) - b(i)) / max(maxval(abs(b)), tiny(1._R8P)))
      endif
   enddo
   endsubroutine compare

   subroutine flag(a, b)
   !< Count the fallback flags that differ.
   logical, intent(in) :: a, b !< RUTH's, FLUME's.

   if (a .neqv. b) flags_bad = flags_bad + 1_I8P
   endsubroutine flag

   subroutine state(x, q)
   !< A random state from deviates (`psi` last).
   real(R8P), intent(in)  :: x(:) !< Deviates.
   real(R8P), intent(out) :: q(9) !< Conservative variables.

   q(1) = 10._R8P**(2._R8P * x(1) - 1._R8P)
   q(2:4) = q(1) * (4._R8P * x(2:4) - 2._R8P)
   q(5) = 2._R8P * x(5) - 1._R8P
   q(6:8) = 4._R8P * x(6:8) - 2._R8P
   q(9) = 2._R8P * x(9) - 1._R8P
   endsubroutine state

   subroutine pair
   !< One random pair: the isothermal gas and the table, every routine, the three directions.
   real(R8P)    :: x(20), qL(9), qR(9), c02, c0, ch                !< Deviates, states, speeds.
   real(R8P)    :: qaL(11), qaR(11), qa(11), qf(11), avg(11), avgf(11) !< Auxiliary states.
   real(R8P)    :: f(9), ff(9), lam(9), lamf(9), q8(8), q8f(8)      !< Fluxes, eigenvalues, conversions.
   real(R8P)    :: el(9,9), er(9,9), elf(9,9), erf(9,9)            !< Eigenvectors (GLM).
   real(R8P)    :: e8l(8,8), e8r(8,8), e8lf(8,8), e8rf(8,8)        !< Eigenvectors.
   real(R8P)    :: pL, pR, aL, aR, pI, aI, gt                      !< Pressures, sound speeds, table id as a real.
   real(R8P)    :: y                                               !< Deviate of the pair's kind.
   logical      :: fb, fbf                                         !< Fallback flags.
   integer(I4P) :: d                                               !< Direction.

   call random_number(x)
   call state(x(1:9), qL)
   call state(x(10:18), qR)
   c0 = 0.3_R8P * 10._R8P**x(19)
   c02 = c0 * c0
   call random_number(y)
   if (y < 0.1_R8P) then ! equal states, B = (B_x, B_t, 0), B_x^2 > rho c0^2 and B_t ~ 1e-7: the fast wave is nearly the
      qR = qL            ! Alfven wave, the isothermal star denominator (S - S*_L)(S - S*_R) within FLUME's threshold
      qR(6) = sqrt(c02 * qL(1)) * (1.5_R8P + x(6)) ! in x: the degenerate star, where (with B_t /= 0, unlike B_t = 0)
      qR(7) = 1.e-7_R8P * (1._R8P + x(7))          ! the general formulas would give other transverse values
      qR(8) = 0._R8P
      qL = qR
   endif
   ch = 0.5_R8P + 3.5_R8P * x(20)
   ! isothermal: system layer
   call ruth_mhd_iso_conservative_to_auxiliary(c02, R_GAS, qL(1:8), qaL)
   call fi_c2a(c02, R_GAS, qL(1:8), qf) ; call compare(qaL, qf)
   call ruth_mhd_iso_conservative_to_auxiliary(c02, R_GAS, qR(1:8), qaR)
   call fi_c2a(c02, R_GAS, qR(1:8), qf) ; call compare(qaR, qf)
   call ruth_mhd_baro_conservative_to_auxiliary(qL(1:8), c02 * qL(1), c02 / R_GAS, sqrt(c02), qa) ; call compare(qa, qaL)
   call ruth_mhd_baro_primitive_to_conservative(qaL(1), qaL(2), qaL(3), qaL(4), qaL(9), qaL(10), qaL(11), q8)
   call fi_p2c(c02, qaL(1), qaL(2), qaL(3), qaL(4), qaL(5), qaL(9), qaL(10), qaL(11), q8f) ; call compare(q8, q8f)
   call ruth_mhd_iso_face_average(c02, qaL, qaR, avg) ; call fi_avg(c02, qaL, qaR, avgf) ; call compare(avg, avgf)
   pI = c02 * (0.5_R8P * (qaL(1) + qaR(1))) ; aI = sqrt(c02)
   call ruth_mhd_baro_face_average(qaL, qaR, pI, aI, qa) ; call compare(qa, avgf)
   do d=1, 3
      call ruth_mhd_baro_flux(d, qL(1:8), qaL, f(1:8)) ; call fi_flux(d, qL(1:8), qaL, ff(1:8))
      call compare(f(1:8), ff(1:8))
      call ruth_mhd_baro_glm_flux(ch, d, qL, qaL, f) ; call fi_glm_flux(ch, d, qL, qaL, ff) ; call compare(f, ff)
      call compare([ruth_mhd_baro_fast_speed(d, qaL)], [fi_cf(d, qaL)])
      call ruth_mhd_baro_eigenvalues(d, avg, lam(1:8)) ; call fi_eigval(d, avg, lamf(1:8))
      call compare(lam(1:8), lamf(1:8))
      call ruth_mhd_baro_glm_eigenvalues(ch, d, avg, lam) ; call fi_glm_eigval(ch, d, avg, lamf) ; call compare(lam, lamf)
      call ruth_mhd_baro_eigenvectors(d, avg, e8l, e8r) ; call fi_eigvec(c02, d, avg, e8lf, e8rf)
      call compare(reshape(e8l, [64]), reshape(e8lf, [64])) ; call compare(reshape(e8r, [64]), reshape(e8rf, [64]))
      call ruth_mhd_baro_glm_eigenvectors(ch, d, avg, el, er) ; call fi_glm_eigvec(ch, c02, d, avg, elf, erf)
      call compare(reshape(el, [81]), reshape(elf, [81])) ; call compare(reshape(er, [81]), reshape(erf, [81]))
      ! isothermal: solvers, caller-EOS twins, dispatchers
      call fi_llf(c02, d, qL(1:8), qR(1:8), ff(1:8))
      call ruth_mhd_iso_llf(c02, d, qL(1:8), qR(1:8), f(1:8)) ; call compare(f(1:8), ff(1:8))
      call ruth_mhd_baro_llf(d, qL(1:8), qR(1:8), c02 * qL(1), c02 * qR(1), sqrt(c02), sqrt(c02), f(1:8))
      call compare(f(1:8), ff(1:8))
      call ruth_mhd_iso_riemann(RUTH_MHD_SOLVER_LLF, c02, d, qL(1:8), qR(1:8), f(1:8), fb)
      call compare(f(1:8), ff(1:8)) ; call flag(fb, .false.)
      call fi_hll(c02, d, qL(1:8), qR(1:8), ff(1:8))
      call ruth_mhd_iso_hll(c02, d, qL(1:8), qR(1:8), f(1:8)) ; call compare(f(1:8), ff(1:8))
      call ruth_mhd_baro_hll(d, qL(1:8), qR(1:8), c02 * qL(1), c02 * qR(1), sqrt(c02), sqrt(c02), f(1:8))
      call compare(f(1:8), ff(1:8))
      call fi_hlld(c02, d, qL(1:8), qR(1:8), ff(1:8), fbf)
      if (fbf) fallbacks = fallbacks + 1_I8P
      call ruth_mhd_iso_hlld(c02, d, qL(1:8), qR(1:8), f(1:8), fb) ; call compare(f(1:8), ff(1:8)) ; call flag(fb, fbf)
      call ruth_mhd_baro_hlld(d, qL(1:8), qR(1:8), c02 * qL(1), c02 * qR(1), sqrt(c02), sqrt(c02), f(1:8), fb)
      call compare(f(1:8), ff(1:8)) ; call flag(fb, fbf)
      call ruth_mhd_iso_riemann(RUTH_MHD_SOLVER_HLLD, c02, d, qL(1:8), qR(1:8), f(1:8), fb)
      call compare(f(1:8), ff(1:8)) ; call flag(fb, fbf)
      call ruth_mhd_baro_riemann(RUTH_MHD_SOLVER_HLLD, d, qL(1:8), qR(1:8), c02 * qL(1), c02 * qR(1), sqrt(c02), &
                                 sqrt(c02), f(1:8), fb)
      call compare(f(1:8), ff(1:8)) ; call flag(fb, fbf)
      call fi_glm_llf(ch, c02, d, qL, qR, ff)
      call ruth_mhd_iso_glm_llf(ch, c02, d, qL, qR, f) ; call compare(f, ff)
      call ruth_mhd_baro_glm_llf(ch, d, qL, qR, c02 * qL(1), c02 * qR(1), sqrt(c02), sqrt(c02), f) ; call compare(f, ff)
      call fi_glm_hll(ch, c02, d, qL, qR, ff)
      call ruth_mhd_iso_glm_hll(ch, c02, d, qL, qR, f) ; call compare(f, ff)
      call ruth_mhd_iso_glm_riemann(RUTH_MHD_SOLVER_HLL, ch, c02, d, qL, qR, f, fb) ; call compare(f, ff)
      call flag(fb, .false.)
      call fi_glm_hlld(ch, c02, d, qL, qR, ff, fbf)
      call ruth_mhd_iso_glm_hlld(ch, c02, d, qL, qR, f, fb) ; call compare(f, ff) ; call flag(fb, fbf)
      call ruth_mhd_baro_glm_riemann(RUTH_MHD_SOLVER_HLLD, ch, d, qL, qR, c02 * qL(1), c02 * qR(1), sqrt(c02), &
                                     sqrt(c02), f, fb)
      call compare(f, ff) ; call flag(fb, fbf)
      call fi_bb(c02, d, qL(1:8), qR(1:8), ff(1:8))
      call ruth_mhd_iso_backbone_flux(c02, d, qL(1:8), qR(1:8), f(1:8)) ; call compare(f(1:8), ff(1:8))
      call ruth_mhd_baro_backbone_flux(d, qL(1:8), qR(1:8), c02 * qL(1), c02 * qR(1), sqrt(c02), sqrt(c02), f(1:8))
      call compare(f(1:8), ff(1:8))
   enddo
   ! the table, as a caller computes its pressures and sound speeds
   gt = real(table, R8P)
   pL = barotropic_pressure(table, qL(1)) ; aL = sqrt(barotropic_c2(table, qL(1)))
   pR = barotropic_pressure(table, qR(1)) ; aR = sqrt(barotropic_c2(table, qR(1)))
   call ruth_mhd_baro_conservative_to_auxiliary(qL(1:8), pL, pL / (qL(1) * R_GAS), aL, qaL)
   call fb_c2a(gt, R_GAS, qL(1:8), qf) ; call compare(qaL, qf)
   call ruth_mhd_baro_conservative_to_auxiliary(qR(1:8), pR, pR / (qR(1) * R_GAS), aR, qaR)
   call fb_c2a(gt, R_GAS, qR(1:8), qf) ; call compare(qaR, qf)
   pI = barotropic_pressure(table, 0.5_R8P * (qaL(1) + qaR(1)))
   aI = sqrt(barotropic_c2(table, 0.5_R8P * (qaL(1) + qaR(1))))
   call ruth_mhd_baro_face_average(qaL, qaR, pI, aI, avg) ; call fb_avg(gt, qaL, qaR, avgf) ; call compare(avg, avgf)
   do d=1, 3
      call fb_llf(gt, d, qL(1:8), qR(1:8), ff(1:8))
      call ruth_mhd_baro_llf(d, qL(1:8), qR(1:8), pL, pR, aL, aR, f(1:8)) ; call compare(f(1:8), ff(1:8))
      call fb_hll(gt, d, qL(1:8), qR(1:8), ff(1:8))
      call ruth_mhd_baro_hll(d, qL(1:8), qR(1:8), pL, pR, aL, aR, f(1:8)) ; call compare(f(1:8), ff(1:8))
      call fb_hlld(gt, d, qL(1:8), qR(1:8), ff(1:8), fbf)
      call ruth_mhd_baro_hlld(d, qL(1:8), qR(1:8), pL, pR, aL, aR, f(1:8), fb) ; call compare(f(1:8), ff(1:8))
      call flag(fb, fbf)
      call fb_glm_llf(ch, gt, d, qL, qR, ff)
      call ruth_mhd_baro_glm_llf(ch, d, qL, qR, pL, pR, aL, aR, f) ; call compare(f, ff)
      call fb_glm_hll(ch, gt, d, qL, qR, ff)
      call ruth_mhd_baro_glm_hll(ch, d, qL, qR, pL, pR, aL, aR, f) ; call compare(f, ff)
      call fb_glm_hlld(ch, gt, d, qL, qR, ff, fbf)
      call ruth_mhd_baro_glm_hlld(ch, d, qL, qR, pL, pR, aL, aR, f, fb) ; call compare(f, ff) ; call flag(fb, fbf)
      call fb_bb(gt, d, qL(1:8), qR(1:8), ff(1:8))
      call ruth_mhd_baro_backbone_flux(d, qL(1:8), qR(1:8), pL, pR, aL, aR, f(1:8)) ; call compare(f(1:8), ff(1:8))
   enddo
   endsubroutine pair
endprogram ruth_test_adam_mhd_baro
