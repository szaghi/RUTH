!< RUTH expected failure: Roe's flux without an entropy fix misses the sonic flux of a transonic rarefaction (plan #1, 6.2).
program ruth_xfail_roe_nofix
!< RUTH expected failure: Roe's flux without an entropy fix misses the sonic flux of a transonic rarefaction (plan #1, 6.2).
!<
!< The check of ruth_test_roe's sonic pairs (ruth_test_roe_cases) with `RUTH_ROE_FIX_NONE`: the flux must be an entropy
!< flux on the sonic wave (`sonic_entropy <= 0`) on each of the three pairs. Roe's sonic wave speed is near zero there,
!< so its flux keeps the central average's defect on that wave: this program must exit non-zero
!< (scripts/run_tests.sh runs `*_xfail_*` programs as expected failures). If it ever passes, the check has lost the power
!< to tell a fix from none.
use penf,                 only : I4P
use ruth,                 only : R_P, RUTH_ROE_FIX_NONE
use ruth_test_roe_cases,  only : NSONIC, sonic_entropy
implicit none

real(R_P)    :: e(NSONIC) !< Relative errors.
integer(I4P) :: k         !< Counter.

do k=1, NSONIC
   e(k) = sonic_entropy(RUTH_ROE_FIX_NONE, k, .false.)
enddo
print '(A,3F8.4,A)', '# Roe without a fix, l_1 . (F - F_exact) over the central defect: ', e, ' (<= 0 is an entropy flux)'
if (any(e > 0._R_P)) error stop 'ruth_xfail_roe_nofix: not an entropy flux at the sonic point, as expected'
print '(A)', 'ruth_xfail_roe_nofix: an entropy flux (an XPASS: the check cannot tell a fix from none)'
endprogram ruth_xfail_roe_nofix
