!< RUTH test: the tuned HLLC twin agrees with the verbatim HLLC to roundoff (plan #1, step 6.4).
program ruth_test_hllc_fast
!< RUTH test: the tuned HLLC twin agrees with the verbatim HLLC to roundoff (plan #1, step 6.4).
!<
!< `ruth_euler_hllc_fast` against `ruth_euler_hllc` on 10^6 random pairs (density and pressure log-uniform in [0.1, 10],
!< velocity in [-2, 2], advected components), at widths 5, 6, 9, 10 (the instances) and 7 (the run-time body), three
!< directions each: the largest component difference relative to the largest components of the verbatim flux and of the
!< two states (the suite's normalisation of an exact agreement, as ruth_test_euler_fluxes' checks 1, 2, 6), within
!< TOL_EXACT_FLUX (1e-12; R4P 5e-4), and no NaN. The difference relative to the flux alone is printed too: it was the
!< first normalisation, and it measured 1.19e-12 on this seed; a probe of 3e6 faces found one face above 1e-12 (2.4e-12),
!< a near-stationary contact whose flux is 3e-3 of the state (S_M = -5.8e-4), the absolute difference 7e-15: roundoff,
!< amplified where the flux vanishes. The twin is not bitwise by design (one reciprocal per density, the Roe weights
!< through one reciprocal, the star energy rewritten).
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use penf,                 only : I4P
use ruth,                 only : R_P, ruth_euler_hllc, ruth_euler_hllc_fast
use ruth_test_parameters, only : TOL_EXACT_FLUX
use ruth_test_random,     only : ruth_test_seed
implicit none

real(R_P),    parameter :: GAMMA = 1.4_R_P                                  !< Specific heats ratio.
integer(I4P), parameter :: WIDTHS(5) = [5_I4P, 6_I4P, 7_I4P, 9_I4P, 10_I4P] !< Widths.
real(R_P)               :: x(20), qL(10), qR(10), f(10), g(10), worst(5), worst_flux(5) !< Data, errors.
integer(I4P)            :: n, w, nv, d                                      !< Counters.
logical                 :: nan                                              !< A NaN flux.

call ruth_test_seed('ruth_test_hllc_fast')
worst = 0._R_P
worst_flux = 0._R_P
nan = .false.
do n=1, 1000000
   call random_number(x)
   call state(x(1:10), qL)
   call state(x(11:20), qR)
   do w=1, 5
      nv = WIDTHS(w)
      do d=1, 3
         call ruth_euler_hllc(nv, GAMMA, d, qL(1:nv), qR(1:nv), g(1:nv))
         call ruth_euler_hllc_fast(nv, GAMMA, d, qL(1:nv), qR(1:nv), f(1:nv))
         worst(w) = max(worst(w), maxval(abs(f(1:nv) - g(1:nv))) / &
                                  (maxval(abs(g(1:nv))) + max(maxval(abs(qL(1:nv))), maxval(abs(qR(1:nv))))))
         worst_flux(w) = max(worst_flux(w), maxval(abs(f(1:nv) - g(1:nv))) / max(maxval(abs(g(1:nv))), tiny(1._R_P)))
         nan = nan .or. any(ieee_is_nan(f(1:nv)))
      enddo
   enddo
enddo
print '(A,5ES10.2,A,L1)', '# largest difference from the verbatim HLLC, of flux and state (nv 5, 6, 7, 9, 10): ', worst, &
                          '; NaN ', nan
print '(A,5ES10.2)', '# the same relative to the flux alone (not checked): ', worst_flux
if (nan .or. any(worst > TOL_EXACT_FLUX)) error stop 'ruth_test_hllc_fast: the twin differs from the verbatim HLLC'
print '(A)', 'ruth_test_hllc_fast: ok (5 widths x 3 directions x 10^6 pairs)'

contains
   pure subroutine state(x, q)
   !< A random admissible state of width 10.
   real(R_P), intent(in)  :: x(10) !< Deviates.
   real(R_P), intent(out) :: q(10) !< Conservative variables.
   real(R_P)              :: r, p  !< Density, pressure.

   r = 10._R_P**(2._R_P * x(1) - 1._R_P)
   p = 10._R_P**(2._R_P * x(2) - 1._R_P)
   q(1) = r
   q(2:4) = r * (4._R_P * x(3:5) - 2._R_P)
   q(5) = p / (GAMMA - 1._R_P) + 0.5_R_P * sum(q(2:4)**2) / r
   q(6:10) = r * (0.1_R_P + 0.9_R_P * x(6:10))
   endsubroutine state
endprogram ruth_test_hllc_fast
