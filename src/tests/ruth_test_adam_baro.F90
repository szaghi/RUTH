!< RUTH test: the barotropic Euler kernels are FLUME's, bit for bit (plan #1, step 5.1; decisions D2, D5).
program ruth_test_adam_baro
!< RUTH test: the barotropic Euler kernels are FLUME's, bit for bit (plan #1, step 5.1; decisions D2, D5).
!<
!< On 10^6 random pairs of states and in the three directions:
!<
!< 1. **isothermal gas** against the frozen `adam_flume_euler_iso_library` (`eos_arg = c0^2`): the system layer
!<    (auxiliary state, flux, eigenvalues, eigenvectors, Roe average) and LLF, HLL, HLLC through the isothermal entry
!<    points, the caller-EOS entry points (fed `p = c0^2 rho`, `a = c0`), the core kernels (fed the speed kernels'
!<    speeds) and both dispatchers;
!< 2. **a piecewise polytrope** against the frozen `adam_flume_euler_baro_library` (three segments registered in the
!<    frozen `adam_flume_eos_tables_library`): the auxiliary state, the Roe average and the three solvers through the
!<    caller-EOS entry points, the pressure, sound speed and Roe sound speed computed by the test from the table, as a
!<    caller would. One pair in eight has a relative density gap below 1e-7, so FLUME's `c(rho mean)` branch is taken
!<    (counted, must be > 0, and so must the secant branch).
!<
!< Every solver's energy-slot flux is `+0` bit for bit. States: density log-uniform in [0.1, 10], velocities in
!< [-2, 2], `c0` in [0.3, 3] (subsonic and supersonic faces), the inert slot random in [-1, 1] (its flux must not see
!< it). R8P, FoBiS-only (frozen modules). With nvfortran `-fast` and ifx, FMA contraction may make values differ by
!< roundoff: the plan's envelope there is 1e-13 relative.
use adam_flume_eos_tables_library, only : barotropic_c2, barotropic_pressure, register_barotropic_table
use adam_flume_euler_iso_library,  only : fi_c2a=>conservative_to_auxiliary, fi_flux=>compute_flux,                   &
                                          fi_eigval=>compute_eigenvalues, fi_eigvec=>compute_eigenvectors,         &
                                          fi_roe=>compute_roe_average, fi_llf=>compute_riemann_llf,                &
                                          fi_hll=>compute_riemann_hll, fi_hllc=>compute_riemann_hllc
use adam_flume_euler_baro_library, only : fb_c2a=>conservative_to_auxiliary, fb_roe=>compute_roe_average,            &
                                          fb_llf=>compute_riemann_llf, fb_hll=>compute_riemann_hll,                 &
                                          fb_hllc=>compute_riemann_hllc
use penf,                          only : I4P, I8P, R8P
use ruth,                          only : RUTH_EULER_SOLVER_HLL, RUTH_EULER_SOLVER_HLLC, RUTH_EULER_SOLVER_LLF,       &
                                          ruth_euler_baro_conservative_to_auxiliary, ruth_euler_baro_eigenvalues,  &
                                          ruth_euler_baro_eigenvectors, ruth_euler_baro_flux, ruth_euler_baro_hll, &
                                          ruth_euler_baro_hll_speeds, ruth_euler_baro_hllc,                        &
                                          ruth_euler_baro_hllc_speeds, ruth_euler_baro_llf,                        &
                                          ruth_euler_baro_llf_speeds, ruth_euler_baro_mean_density,                &
                                          ruth_euler_baro_riemann, ruth_euler_baro_roe_average,                    &
                                          ruth_euler_baro_roe_sound_speed, ruth_euler_baro_secant,                 &
                                          ruth_euler_baro_secant_ok,                                               &
                                          ruth_euler_baro_speed_rusanov, ruth_euler_baro_speeds_einfeldt,          &
                                          ruth_euler_iso_conservative_to_auxiliary, ruth_euler_iso_hll,            &
                                          ruth_euler_iso_hllc, ruth_euler_iso_llf, ruth_euler_iso_riemann,         &
                                          ruth_euler_iso_roe_average
use ruth_test_random,              only : ruth_test_seed
implicit none

integer(I4P), parameter :: N_PAIRS = 1000000_I4P !< Random pairs.
real(R8P),    parameter :: R_GAS = 287._R8P      !< Gas constant (only the temperature reads it).
integer(I8P)            :: compared, differing   !< Values compared, differing bitwise.
integer(I8P)            :: slots, slots_bad      !< Energy-slot fluxes checked, not +0.
integer(I8P)            :: n_secant, n_mean      !< Pairs of the table taking each Roe sound speed branch.
real(R8P)               :: worst                 !< Largest relative difference (envelope of FMA compilers).
integer(I4P)            :: table                 !< Id of the registered table.
integer(I4P)            :: n                     !< Counter.

call ruth_test_seed('ruth_test_adam_baro')
compared = 0_I8P ; differing = 0_I8P ; worst = 0._R8P
slots = 0_I8P ; slots_bad = 0_I8P ; n_secant = 0_I8P ; n_mean = 0_I8P
table = register_barotropic_table(c0=1._R8P, rho_ref=1._R8P, breaks=[0.5_R8P, 3._R8P], &
                                  exponents=[1._R8P, 1.4_R8P, 2._R8P])
if (table < 1_I4P) error stop 'ruth_test_adam_baro: the table was not registered'
do n=1, N_PAIRS
   call pair
enddo
print '(A,ES10.2)', '# largest relative difference: ', worst
print '(A,I0,A,I0)', '# table pairs: secant ', n_secant, ', c(rho mean) ', n_mean
if (slots_bad > 0_I8P) then
   print '(A,I0,A,I0,A)', 'ruth_test_adam_baro: ', slots_bad, ' of ', slots, ' energy-slot fluxes are not +0'
   error stop 1
endif
if (n_secant == 0_I8P .or. n_mean == 0_I8P) then
   print '(A)', 'ruth_test_adam_baro: a Roe sound speed branch was never taken'
   error stop 1
endif
if (differing > 0_I8P) then
   print '(A,I0,A,I0,A)', 'ruth_test_adam_baro: ', differing, ' of ', compared, ' values differ bitwise'
#if defined __GFORTRAN__
   error stop 1
#else
   if (worst > 1.e-13_R8P) error stop 1 ! FMA contraction: the envelope of the plan
#endif
endif
print '(A,I0,A,I0,A)', 'ruth_test_adam_baro: ok (', compared, ' values, ', slots, ' slot fluxes +0)'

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

   subroutine slot(f)
   !< Check that the energy-slot flux is +0, bit for bit.
   real(R8P), intent(in) :: f(5) !< Flux.

   slots = slots + 1_I8P
   if (transfer(f(5), 0_I8P) /= 0_I8P) slots_bad = slots_bad + 1_I8P
   endsubroutine slot

   subroutine state(x, q)
   !< A random state from deviates.
   real(R8P), intent(in)  :: x(:) !< Deviates.
   real(R8P), intent(out) :: q(5) !< Conservative variables.

   q(1) = 10._R8P**(2._R8P * x(1) - 1._R8P)
   q(2:4) = q(1) * (4._R8P * x(2:4) - 2._R8P)
   q(5) = 2._R8P * x(5) - 1._R8P
   endsubroutine state

   subroutine pair
   !< One random pair: the isothermal gas and the table, every routine, the three directions.
   real(R8P)    :: x(12), qL(5), qR(5)                 !< Deviates, states.
   real(R8P)    :: c02, c0                             !< Isothermal c0^2, c0.
   real(R8P)    :: qaL(8), qaR(8), qa(8), qf(8)        !< Auxiliary states (RUTH's, FLUME's).
   real(R8P)    :: roe(8), roef(8)                     !< Roe averages.
   real(R8P)    :: f(5), ff(5), fx(5), lam(5), lamf(5) !< Fluxes, eigenvalues.
   real(R8P)    :: el(5,5), er(5,5), elf(5,5), erf(5,5) !< Eigenvectors.
   real(R8P)    :: pL, pR, aL, aR, aRoe, aMean         !< The table's pressures and sound speeds.
   real(R8P)    :: s, sL, sR                           !< Speeds.
   integer(I4P) :: d                                   !< Direction.

   call random_number(x)
   call state(x(1:5), qL)
   call state(x(6:10), qR)
   if (x(12) < 0.125_R8P) qR(1:4) = qL(1:4) * (1._R8P + 1.e-7_R8P * (2._R8P * x(11) - 1._R8P)) ! c(rho mean) branch
   c0 = 0.3_R8P * 10._R8P**x(11)
   c02 = c0 * c0
   ! isothermal: system layer
   call ruth_euler_iso_conservative_to_auxiliary(c02, R_GAS, qL, qaL)
   call fi_c2a(c02, R_GAS, qL, qf) ; call compare(qaL, qf)
   call ruth_euler_iso_conservative_to_auxiliary(c02, R_GAS, qR, qaR)
   call fi_c2a(c02, R_GAS, qR, qf) ; call compare(qaR, qf)
   call ruth_euler_baro_conservative_to_auxiliary(qL, c02 * qL(1), c02 / R_GAS, sqrt(c02), qa) ; call compare(qa, qaL)
   call ruth_euler_iso_roe_average(c02, qaL, qaR, roe)
   call fi_roe(c02, qaL, qaR, roef) ; call compare(roe, roef)
   call ruth_euler_baro_roe_average(qaL, qaR, sqrt(c02), c02 * (sqrt(qaL(1)) * sqrt(qaR(1))), roe)
   call compare(roe, roef)
   do d=1, 3
      call ruth_euler_baro_flux(d, qL, qaL, f) ; call fi_flux(d, qL, qaL, ff) ; call compare(f, ff) ; call slot(f)
      call ruth_euler_baro_eigenvalues(d, roe, lam) ; call fi_eigval(d, roef, lamf) ; call compare(lam, lamf)
      call ruth_euler_baro_eigenvectors(d, roe, el, er) ; call fi_eigvec(c02, d, roef, elf, erf)
      call compare(reshape(el, [25]), reshape(elf, [25])) ; call compare(reshape(er, [25]), reshape(erf, [25]))
      ! isothermal: LLF
      call fi_llf(c02, d, qL, qR, ff)
      call ruth_euler_iso_llf(c02, d, qL, qR, f) ; call compare(f, ff) ; call slot(f)
      call ruth_euler_baro_llf(d, qL, qR, c02 * qL(1), c02 * qR(1), sqrt(c02), sqrt(c02), fx) ; call compare(fx, ff)
      s = ruth_euler_baro_speed_rusanov(d, qaL, qaR)
      call ruth_euler_baro_llf_speeds(d, qL, qaL, qR, qaR, s, fx) ; call compare(fx, ff)
      call ruth_euler_iso_riemann(RUTH_EULER_SOLVER_LLF, c02, d, qL, qR, fx) ; call compare(fx, ff)
      call ruth_euler_baro_riemann(RUTH_EULER_SOLVER_LLF, d, qL, qR, c02 * qL(1), c02 * qR(1), sqrt(c02), sqrt(c02), &
                                   sqrt(c02), fx) ; call compare(fx, ff)
      ! isothermal: HLL
      call fi_hll(c02, d, qL, qR, ff)
      call ruth_euler_iso_hll(c02, d, qL, qR, f) ; call compare(f, ff) ; call slot(f)
      call ruth_euler_baro_hll(d, qL, qR, c02 * qL(1), c02 * qR(1), sqrt(c02), sqrt(c02), sqrt(c02), fx)
      call compare(fx, ff)
      call ruth_euler_baro_speeds_einfeldt(d, qaL, qaR, sqrt(c02), sL, sR)
      call ruth_euler_baro_hll_speeds(d, qL, qaL, qR, qaR, sL, sR, fx) ; call compare(fx, ff)
      call ruth_euler_iso_riemann(RUTH_EULER_SOLVER_HLL, c02, d, qL, qR, fx) ; call compare(fx, ff)
      call ruth_euler_baro_riemann(RUTH_EULER_SOLVER_HLL, d, qL, qR, c02 * qL(1), c02 * qR(1), sqrt(c02), sqrt(c02), &
                                   sqrt(c02), fx) ; call compare(fx, ff)
      ! isothermal: HLLC
      call fi_hllc(c02, d, qL, qR, ff)
      call ruth_euler_iso_hllc(c02, d, qL, qR, f) ; call compare(f, ff) ; call slot(f)
      call ruth_euler_baro_hllc(d, qL, qR, c02 * qL(1), c02 * qR(1), sqrt(c02), sqrt(c02), sqrt(c02), fx)
      call compare(fx, ff)
      call ruth_euler_baro_hllc_speeds(d, qL, qaL, qR, qaR, sL, sR, fx) ; call compare(fx, ff)
      call ruth_euler_iso_riemann(RUTH_EULER_SOLVER_HLLC, c02, d, qL, qR, fx) ; call compare(fx, ff)
      call ruth_euler_baro_riemann(RUTH_EULER_SOLVER_HLLC, d, qL, qR, c02 * qL(1), c02 * qR(1), sqrt(c02), &
                                   sqrt(c02), sqrt(c02), fx) ; call compare(fx, ff)
   enddo
   ! the table, as a caller computes its pressures and sound speeds
   pL = barotropic_pressure(table, qL(1)) ; aL = sqrt(barotropic_c2(table, qL(1)))
   pR = barotropic_pressure(table, qR(1)) ; aR = sqrt(barotropic_c2(table, qR(1)))
   aMean = sqrt(barotropic_c2(table, ruth_euler_baro_mean_density(qL(1), qR(1))))
   aRoe = ruth_euler_baro_roe_sound_speed(qL(1), qR(1), pL, pR, aMean)
   if (ruth_euler_baro_secant_ok(qL(1), qR(1))) then ! the branch helpers agree with the Roe sound speed's branch
      n_secant = n_secant + 1_I8P
      call compare([aRoe], [ruth_euler_baro_secant(qL(1), qR(1), pL, pR)])
   else
      n_mean = n_mean + 1_I8P
      call compare([aRoe], [aMean])
   endif
   call ruth_euler_baro_conservative_to_auxiliary(qL, pL, pL / (qL(1) * R_GAS), aL, qaL)
   call fb_c2a(real(table, R8P), R_GAS, qL, qf) ; call compare(qaL, qf)
   call ruth_euler_baro_conservative_to_auxiliary(qR, pR, pR / (qR(1) * R_GAS), aR, qaR)
   call fb_c2a(real(table, R8P), R_GAS, qR, qf) ; call compare(qaR, qf)
   call ruth_euler_baro_roe_average(qaL, qaR, aRoe, barotropic_pressure(table, sqrt(qaL(1)) * sqrt(qaR(1))), roe)
   call fb_roe(real(table, R8P), qaL, qaR, roef) ; call compare(roe, roef)
   do d=1, 3
      call fb_llf(real(table, R8P), d, qL, qR, ff)
      call ruth_euler_baro_llf(d, qL, qR, pL, pR, aL, aR, f) ; call compare(f, ff) ; call slot(f)
      call fb_hll(real(table, R8P), d, qL, qR, ff)
      call ruth_euler_baro_hll(d, qL, qR, pL, pR, aL, aR, aRoe, f) ; call compare(f, ff) ; call slot(f)
      call fb_hllc(real(table, R8P), d, qL, qR, ff)
      call ruth_euler_baro_hllc(d, qL, qR, pL, pR, aL, aR, aRoe, f) ; call compare(f, ff) ; call slot(f)
   enddo
   endsubroutine pair
endprogram ruth_test_adam_baro
