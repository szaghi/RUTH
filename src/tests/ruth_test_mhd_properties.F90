!< RUTH test: the MHD system layer is an eigensystem of the flux it computes, at random and degenerate states (ADAM #176).
program ruth_test_mhd_properties
!< RUTH test: the MHD system layer is an eigensystem of the flux it computes, at random and degenerate states (ADAM #176).
!<
!< FLUME's unit test MV-0 (`test_flume_mhd_library`, szaghi/adam issues #41, #47, #79), moved here by szaghi/adam#176
!< step 4.1 with FLUME's states and tolerances: the routines it checks are RUTH's since szaghi/adam#167, and the bitwise
!< gates (`ruth_test_mhd_system`) prove only that RUTH equals FLUME, not that either is right. A sign or a normalisation
!< slip in one of the 49 entries of the Roe-Balsara core is invisible in 1-D x-direction runs and in smooth flows, and
!< its degeneracies (field along the normal, no normal field, the triple umbilic) are where codes break.
!<
!< On N random admissible states (plasma beta from ~0.01 to ~100, density and pressure in [0.1, 10], velocity within
!< +-3 a, `psi` in [-1, 1], `c_h` in [0.5, 5]) and each direction d, without cleaning (`nv = 8`) and with GLM (`nv = 9`):
!< 1. `L R = I` of the full systems (8x8, 9x9), TOL_EXACT;
!< 2. the 7x7 core against a central-difference flux Jacobian taken with `B_n` (and `psi`) held fixed,
!<    `L7 A7 R7 = Lambda7` (relative to the largest eigenvalue), TOL_FD: it checks every entry of the core and its
!<    eigenvalues;
!< 3. the GLM `(B_n, psi)` block: `L2 A2 R2 = diag(-c_h, c_h)` and the block structure (zeros outside it); without
!<    cleaning the `B_n` flux and its eigenvalue are zero; the GLM flux is the plain one on the core variables, `psi`
!<    in the `B_n` component and `c_h^2 B_n` in the `psi` one; TOL_EXACT;
!< 4. the round trip primitive -> conservative -> auxiliary, and the fast speed of the eigenvalues against
!<    `ruth_mhd_fast_speed`, TOL_EXACT;
!< 5. the face average of a state with itself returns the state, TOL_EXACT;
!< 6. cyclic invariance with GLM: flux and eigenvectors in direction d of a state equal those in direction 1 of the
!<    cyclically permuted state (velocity and field permuted), components permuted back, TOL_EXACT (the bitwise
!<    rotation of `ruth_test_mhd_system` is the one without cleaning);
!< 7. the degenerate states, through checks 1-3, TOL_FD: B = 0 (hydrodynamic limit), B along x (B_t = 0 in x, B_n = 0
!<    in y and z), weak and strong, the triple umbilic, and the transverse field straddling `RUTH_MHD_EPS_BT` by one ulp;
!< 8. EGLM, TOL_EXACT: the auxiliary state of the EGLM state (energy with `psi^2 / 2`) is that of the MHD state; the
!<    eigenvectors are `L R = I`, GLM's 7x7 core, the energy coupling `l_k(psi) = -psi l_k(E)`, `r_{8,9}(E) = -+psi`, the
!<    `(B_n, psi)` block of the flux `(c_h psi, c_h B_n)` and its structure; the flux is the MHD flux of the state
!<    without `psi^2 / 2` plus `u_n psi^2 / 2 + c_h psi B_n` in the energy, `c_h psi` and `c_h B_n` in the `B_n` and
!<    `psi` components;
!< 9. the relative accuracy of the fast and slow normalisations `alpha_f = r_1(rho)`, `alpha_s = r_3(rho)` at high and
!<    low beta with the field from 0.5 to 1e-6 rad off the normal, against the textbook formulas in quadruple precision
!<    (szaghi/adam#79: subtracting O(a^2) speeds left alpha with a relative error up to 1), TOL_EXACT. A compiler with no
!<    quadruple precision (nvfortran) skips it and says so.
!<
!< FLUME's split, back-projection and WENO-descaler checks test FLUME's own face routines and stay in ADAM. R8P (FLUME's
!< tolerances), FoBiS and fpm.
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use penf,             only : I4P, R8P, str
use ruth,             only : RUTH_IA_A, RUTH_IA_BX, RUTH_IA_H, RUTH_IA_P, RUTH_IA_R, RUTH_IA_U, RUTH_IQ_BX,          &
                             RUTH_IQ_PSI, RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_MHD_EPS_BT, RUTH_NA_MHD,          &
                             RUTH_NV_MHD, RUTH_NV_MHD_EGLM, RUTH_NV_MHD_GLM,                                       &
                             ruth_mhd_conservative_to_auxiliary, ruth_mhd_eglm_conservative_to_auxiliary,          &
                             ruth_mhd_eglm_eigenvectors, ruth_mhd_eglm_flux, ruth_mhd_eigenvalues,                 &
                             ruth_mhd_eigenvectors, ruth_mhd_face_average, ruth_mhd_fast_speed, ruth_mhd_flux,     &
                             ruth_mhd_glm_eigenvalues, ruth_mhd_glm_eigenvectors, ruth_mhd_glm_flux,              &
                             ruth_mhd_primitive_to_conservative
use ruth_test_random, only : ruth_test_seed
implicit none

integer(I4P), parameter :: N=5000_I4P            !< Random states number.
integer(I4P), parameter :: NC=9_I4P              !< Checks number.
integer,      parameter :: QP_SELECTED=selected_real_kind(33)               !< Quadruple precision, -1 if none.
logical,      parameter :: HAS_QP=QP_SELECTED > 0                           !< Quadruple precision available.
integer,      parameter :: QP=merge(QP_SELECTED, R8P, HAS_QP)               !< Kind of the alpha reference.
real(R8P),    parameter :: GAMMA=5._R8P/3._R8P   !< Specific heats ratio.
real(R8P),    parameter :: R=1._R8P              !< Gas constant.
real(R8P),    parameter :: TOL_EXACT=1.e-11_R8P  !< Tolerance of the exact identities (relative), FLUME's.
real(R8P),    parameter :: TOL_FD=1.e-6_R8P      !< Tolerance of the finite-difference Jacobian checks (relative), FLUME's.
real(R8P)               :: err(NC)               !< Maximum error of each check.
real(R8P)               :: prim(8)               !< Primitive state (r, u, v, w, p, bx, by, bz).
real(R8P)               :: psi, ch               !< GLM scalar and cleaning speed.
real(R8P)               :: a                     !< Sound speed.
integer(I4P)            :: n_, c                 !< Counters.
logical                 :: test_passed           !< Aggregate pass flag.
character(len=48)       :: check_name(NC)        !< Checks names.

check_name = ['L R = I (8x8, 9x9)                              ', &
              'L7 A7_fd R7 = Lambda7 (7x7 core, fin. diff.)    ', &
              'GLM (B_n, psi) block, B_n flux without cleaning ', &
              'primitive -> conservative -> auxiliary, c_f     ', &
              'face average of a state with itself             ', &
              'cyclic invariance of GLM fluxes, eigenvectors   ', &
              'degenerate states (checks 1-3 at degeneracies)  ', &
              'EGLM: eigenvectors, flux, conversion            ', &
              'alpha_f, alpha_s relative accuracy (adam #79)   ']
err = 0._R8P
call ruth_test_seed('ruth_test_mhd_properties')
do n_=1, N
   prim(1) = 0.1_R8P + 9.9_R8P * uniform()
   prim(5) = 0.1_R8P + 9.9_R8P * uniform()
   a = sqrt(GAMMA * prim(5) / prim(1))
   do c=2, 4
      prim(c) = 3._R8P * a * (2._R8P * uniform() - 1._R8P)
   enddo
   do c=6, 8
      prim(c) = 10._R8P**(2._R8P * uniform() - 1._R8P) * sqrt(prim(1)) * a * (2._R8P * uniform() - 1._R8P)
   enddo
   psi = 2._R8P * uniform() - 1._R8P
   ch  = 0.5_R8P + 4.5_R8P * uniform()
   call check_state(prim=prim, psi=psi, ch=ch, e=err(1:3))
   call check_conversions(prim=prim, e=err(4))
   call check_average(prim=prim, e=err(5))
   call check_cyclic(prim=prim, psi=psi, ch=ch, e=err(6))
   call check_eglm(prim=prim, psi=psi, ch=ch, e=err(8))
enddo
call check_degenerate(e=err(7))
call check_alpha(e=err(9))
do c=1, NC
   if (ieee_is_nan(err(c))) err(c) = huge(1._R8P) ! a NaN fails
enddo

test_passed = .true.
do c=1, NC
   if (((c == 2 .or. c == 7) .and. err(c) > TOL_FD) .or. (c /= 2 .and. c /= 7 .and. err(c) > TOL_EXACT)) then
      print '(A)', '# FAIL: '//check_name(c)//' max error '//trim(str(err(c)))
      test_passed = .false.
   else
      print '(A)', '# pass: '//check_name(c)//' max error '//trim(str(err(c)))
   endif
enddo
if (.not.test_passed) then
   print '(A)', 'ruth_test_mhd_properties: a check failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_mhd_properties: ok (', N, ' states x 3 directions x 3 variants)'

contains
   function uniform() result(x)
   !< Return a pseudo-random number in [0, 1) from the intrinsic generator (seeded once by ruth_test_seed).
   real(R8P) :: x !< Random number.

   call random_number(x)
   endfunction uniform

   subroutine state(prim, psi, q8, q9, qa)
   !< Return the conservative states of both variants and the auxiliary variables of a primitive state.
   real(R8P), intent(in)  :: prim(8)             !< Primitive state.
   real(R8P), intent(in)  :: psi                 !< GLM scalar.
   real(R8P), intent(out) :: q8(RUTH_NV_MHD)     !< Conservative variables, no cleaning.
   real(R8P), intent(out) :: q9(RUTH_NV_MHD_GLM) !< Conservative variables, GLM.
   real(R8P), intent(out) :: qa(RUTH_NA_MHD)     !< Auxiliary variables.

   call ruth_mhd_primitive_to_conservative(gamma=GAMMA, r=prim(1), u=prim(2), v=prim(3), w=prim(4), p=prim(5), &
                                           bx=prim(6), by=prim(7), bz=prim(8), q=q8)
   q9(1:RUTH_NV_MHD) = q8
   q9(RUTH_IQ_PSI)   = psi
   call ruth_mhd_conservative_to_auxiliary(gamma=GAMMA, R=R, q=q8, qa=qa)
   endsubroutine state

   subroutine core_map(d, mp)
   !< Return the full-state indexes of the 7 core variables in direction d (an independent restatement of the layout).
   integer(I4P), intent(in)  :: d      !< Direction.
   integer(I4P), intent(out) :: mp(7)  !< Core variables indexes.
   integer(I4P)              :: d1, d2 !< Tangential directions.

   d1 = mod(d, 3) + 1
   d2 = mod(d + 1, 3) + 1
   mp = [RUTH_IQ_R, RUTH_IQ_RU+d-1, RUTH_IQ_RU+d1-1, RUTH_IQ_RU+d2-1, RUTH_IQ_RE, RUTH_IQ_BX+d1-1, RUTH_IQ_BX+d2-1]
   endsubroutine core_map

   function identity_error(m, nv) result(e)
   !< Return `max|m - I|`.
   integer(I4P), intent(in) :: nv       !< Size.
   real(R8P),    intent(in) :: m(nv,nv) !< Matrix.
   real(R8P)                :: e        !< Error.
   integer(I4P)             :: i, j     !< Counters.

   e = 0._R8P
   do j=1, nv
      do i=1, nv
         e = max(e, abs(m(i,j) - merge(1._R8P, 0._R8P, i == j)))
      enddo
   enddo
   endfunction identity_error

   subroutine check_state(prim, psi, ch, e)
   !< Checks 1-3 on one state, all directions, both variants; errors accumulated into e(1:3).
   real(R8P), intent(in)    :: prim(8)                                                  !< Primitive state.
   real(R8P), intent(in)    :: psi, ch                                                  !< GLM scalar, cleaning speed.
   real(R8P), intent(inout) :: e(3)                                                     !< Maximum errors of checks 1-3.
   real(R8P)                :: q8(RUTH_NV_MHD), q9(RUTH_NV_MHD_GLM)                     !< Conservative variables.
   real(R8P)                :: qa(RUTH_NA_MHD)                                          !< Auxiliary variables.
   real(R8P)                :: el8(RUTH_NV_MHD,RUTH_NV_MHD), er8(RUTH_NV_MHD,RUTH_NV_MHD) !< Eigenvectors, no cleaning.
   real(R8P)                :: el9(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM)                     !< Left eigenvectors, GLM.
   real(R8P)                :: er9(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM)                     !< Right eigenvectors, GLM.
   real(R8P)                :: lam8(RUTH_NV_MHD), lam9(RUTH_NV_MHD_GLM)                 !< Eigenvalues.
   real(R8P)                :: f8(RUTH_NV_MHD), f9(RUTH_NV_MHD_GLM)                     !< Fluxes.
   real(R8P)                :: A7(7,7), D7(7,7)                                         !< Core Jacobian, residual.
   real(R8P)                :: A2(2,2), D2(2,2)                                         !< GLM block Jacobian, residual.
   real(R8P)                :: qp(RUTH_NV_MHD_GLM), qm(RUTH_NV_MHD_GLM)                 !< Perturbed states.
   real(R8P)                :: qap(RUTH_NA_MHD), qam(RUTH_NA_MHD)                       !< Perturbed auxiliary states.
   real(R8P)                :: fp(RUTH_NV_MHD_GLM), fm(RUTH_NV_MHD_GLM)                 !< Perturbed fluxes.
   real(R8P)                :: h                                                        !< Perturbation.
   integer(I4P)             :: mp(7), bp(2)                                             !< Core and GLM block indexes.
   integer(I4P)             :: d, c, i                                                  !< Counters.

   call state(prim=prim, psi=psi, q8=q8, q9=q9, qa=qa)
   do d=1, 3
      call core_map(d=d, mp=mp)
      bp = [RUTH_IQ_BX+d-1, RUTH_IQ_PSI]
      call ruth_mhd_eigenvectors(gamma=GAMMA, d=d, qa=qa, el=el8, er=er8)
      call ruth_mhd_glm_eigenvectors(ch=ch, gamma=GAMMA, d=d, qa=qa, el=el9, er=er9)
      call ruth_mhd_eigenvalues(d=d, qa=qa, lambda=lam8)
      call ruth_mhd_glm_eigenvalues(ch=ch, d=d, qa=qa, lambda=lam9)
      ! 1. L R = I
      e(1) = max(e(1), identity_error(matmul(el8, er8), RUTH_NV_MHD), &
                 identity_error(matmul(el9, er9), RUTH_NV_MHD_GLM))
      ! 2. the core against the finite-difference Jacobian, B_n and psi held fixed
      do c=1, 7
         h = 1.e-6_R8P * max(1._R8P, abs(q9(mp(c))))
         qp = q9 ; qp(mp(c)) = qp(mp(c)) + h
         qm = q9 ; qm(mp(c)) = qm(mp(c)) - h
         call ruth_mhd_conservative_to_auxiliary(gamma=GAMMA, R=R, q=qp, qa=qap)
         call ruth_mhd_conservative_to_auxiliary(gamma=GAMMA, R=R, q=qm, qa=qam)
         call ruth_mhd_glm_flux(ch=ch, d=d, q=qp, qa=qap, f=fp)
         call ruth_mhd_glm_flux(ch=ch, d=d, q=qm, qa=qam, f=fm)
         A7(:,c) = (fp(mp) - fm(mp)) / (2._R8P * h)
      enddo
      D7 = matmul(el9(1:7,mp), matmul(A7, er9(mp,1:7)))
      do i=1, 7
         D7(i,i) = D7(i,i) - lam9(i)
      enddo
      e(2) = max(e(2), maxval(abs(D7)) / maxval(abs(lam9(1:7))))
      D7 = matmul(el8(1:7,mp), matmul(A7, er8(mp,1:7)))
      do i=1, 7
         D7(i,i) = D7(i,i) - lam8(i)
      enddo
      e(2) = max(e(2), maxval(abs(D7)) / maxval(abs(lam8(1:7))))
      ! 3. the GLM block (linear: exact) and its structure; the B_n flux without cleaning
      A2 = reshape([0._R8P, ch * ch, 1._R8P, 0._R8P], [2, 2])
      D2 = matmul(el9(8:9,bp), matmul(A2, er9(bp,8:9)))
      D2(1,1) = D2(1,1) + ch
      D2(2,2) = D2(2,2) - ch
      e(3) = max(e(3), maxval(abs(D2)) / ch, maxval(abs(el9(8:9,mp))), maxval(abs(er9(mp,8:9))), &
                 maxval(abs(el9(1:7,bp))), maxval(abs(er9(bp,1:7))), abs(lam9(8) + ch), abs(lam9(9) - ch))
      call ruth_mhd_flux(d=d, q=q8, qa=qa, f=f8)
      call ruth_mhd_glm_flux(ch=ch, d=d, q=q9, qa=qa, f=f9)
      e(3) = max(e(3), abs(f8(RUTH_IQ_BX+d-1)), abs(lam8(8)), abs(f9(RUTH_IQ_BX+d-1) - psi),                      &
                 abs(f9(RUTH_IQ_PSI) - ch * ch * q9(RUTH_IQ_BX+d-1)) / (ch * ch), maxval(abs(f9(mp) - f8(mp))) / &
                 maxval(abs(f8)))
   enddo
   endsubroutine check_state

   subroutine check_conversions(prim, e)
   !< Check the round trip primitive -> conservative -> auxiliary and the fast speed of the eigenvalues.
   real(R8P), intent(in)    :: prim(8)                              !< Primitive state.
   real(R8P), intent(inout) :: e                                    !< Maximum error.
   real(R8P)                :: q8(RUTH_NV_MHD), q9(RUTH_NV_MHD_GLM) !< Conservative variables.
   real(R8P)                :: qa(RUTH_NA_MHD)                      !< Auxiliary variables.
   real(R8P)                :: lam(RUTH_NV_MHD)                     !< Eigenvalues.
   real(R8P)                :: back(8)                              !< Recovered primitive state.
   real(R8P)                :: cf                                   !< Fast speed.
   integer(I4P)             :: d                                    !< Direction.

   call state(prim=prim, psi=0._R8P, q8=q8, q9=q9, qa=qa)
   back = [qa(RUTH_IA_R), qa(RUTH_IA_U), qa(RUTH_IA_U+1), qa(RUTH_IA_U+2), qa(RUTH_IA_P), qa(RUTH_IA_BX), &
           qa(RUTH_IA_BX+1), qa(RUTH_IA_BX+2)]
   e = max(e, maxval(abs(back - prim) / max(1._R8P, abs(prim))))
   do d=1, 3
      call ruth_mhd_eigenvalues(d=d, qa=qa, lambda=lam)
      cf = ruth_mhd_fast_speed(d=d, qa=qa)
      e = max(e, abs((lam(7) - qa(RUTH_IA_U+d-1)) - cf) / cf, abs((qa(RUTH_IA_U+d-1) - lam(1)) - cf) / cf)
   enddo
   endsubroutine check_conversions

   subroutine check_average(prim, e)
   !< Check that the face average of a state with itself returns the state.
   real(R8P), intent(in)    :: prim(8)                              !< Primitive state.
   real(R8P), intent(inout) :: e                                    !< Maximum error.
   real(R8P)                :: q8(RUTH_NV_MHD), q9(RUTH_NV_MHD_GLM) !< Conservative variables.
   real(R8P)                :: qa(RUTH_NA_MHD)                      !< Auxiliary variables.
   real(R8P)                :: avg(RUTH_NA_MHD)                     !< Average.
   integer(I4P)             :: idx(9)                               !< Compared auxiliary variables.

   call state(prim=prim, psi=0._R8P, q8=q8, q9=q9, qa=qa)
   idx = [RUTH_IA_R, RUTH_IA_U, RUTH_IA_U+1, RUTH_IA_U+2, RUTH_IA_P, RUTH_IA_H, RUTH_IA_A, RUTH_IA_BX, RUTH_IA_BX+2]
   call ruth_mhd_face_average(gamma=GAMMA, qaL=qa, qaR=qa, avg=avg)
   e = max(e, maxval(abs(avg(idx) - qa(idx)) / max(1._R8P, abs(qa(idx)))))
   endsubroutine check_average

   subroutine check_cyclic(prim, psi, ch, e)
   !< Check that direction d of a state equals direction 1 of the cyclically permuted state, permuted back (GLM).
   real(R8P), intent(in)    :: prim(8)                                    !< Primitive state.
   real(R8P), intent(in)    :: psi, ch                                    !< GLM scalar, cleaning speed.
   real(R8P), intent(inout) :: e                                          !< Maximum error.
   real(R8P)                :: pp(8)                                      !< Permuted primitive state.
   real(R8P)                :: q8(RUTH_NV_MHD), q9(RUTH_NV_MHD_GLM)       !< Original states.
   real(R8P)                :: q8p(RUTH_NV_MHD), q9p(RUTH_NV_MHD_GLM)     !< Permuted states.
   real(R8P)                :: qa(RUTH_NA_MHD), qap(RUTH_NA_MHD)          !< Auxiliary variables.
   real(R8P)                :: el(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM)        !< Original left eigenvectors.
   real(R8P)                :: er(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM)        !< Original right eigenvectors.
   real(R8P)                :: elp(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM)       !< Permuted left eigenvectors.
   real(R8P)                :: erp(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM)       !< Permuted right eigenvectors.
   real(R8P)                :: f(RUTH_NV_MHD_GLM), fp(RUTH_NV_MHD_GLM)    !< Fluxes.
   integer(I4P)             :: perm(RUTH_NV_MHD_GLM)                      !< Permuted state components.
   integer(I4P)             :: d                                          !< Direction.

   call state(prim=prim, psi=psi, q8=q8, q9=q9, qa=qa)
   do d=1, 3
      pp = [prim(1), cshift(prim(2:4), d - 1), prim(5), cshift(prim(6:8), d - 1)]
      call state(prim=pp, psi=psi, q8=q8p, q9=q9p, qa=qap)
      perm = [1, 1+mod(d-1,3)+1, 1+mod(d,3)+1, 1+mod(d+1,3)+1, 5, 5+mod(d-1,3)+1, 5+mod(d,3)+1, 5+mod(d+1,3)+1, 9]
      call ruth_mhd_glm_flux(ch=ch, d=d, q=q9, qa=qa, f=f)
      call ruth_mhd_glm_flux(ch=ch, d=1_I4P, q=q9p, qa=qap, f=fp)
      call ruth_mhd_glm_eigenvectors(ch=ch, gamma=GAMMA, d=d, qa=qa, el=el, er=er)
      call ruth_mhd_glm_eigenvectors(ch=ch, gamma=GAMMA, d=1_I4P, qa=qap, el=elp, er=erp)
      e = max(e, maxval(abs(f(perm) - fp)) / maxval(abs(fp)))
      e = max(e, maxval(abs(er(perm,:) - erp)) / maxval(abs(erp)))
      e = max(e, maxval(abs(el(:,perm) - elp)) / maxval(abs(elp)))
   enddo
   endsubroutine check_cyclic

   subroutine check_degenerate(e)
   !< Checks 1-3 at the degenerate states, and across the transverse-field threshold (one ulp either side).
   real(R8P), intent(inout) :: e      !< Maximum error (over checks 1-3).
   real(R8P)                :: ed(3)  !< Errors of checks 1-3.
   real(R8P)                :: p(8)   !< Primitive state.
   real(R8P)                :: a_     !< Sound speed of the reference state (rho = p = 1).
   real(R8P)                :: t      !< Threshold of the transverse field.
   integer(I4P)             :: k      !< Counter.

   ed = 0._R8P
   a_ = sqrt(GAMMA)
   ! B = 0: the hydrodynamic limit
   p = [1._R8P, 0.3_R8P, -0.2_R8P, 0.1_R8P, 1._R8P, 0._R8P, 0._R8P, 0._R8P]
   call check_state(prim=p, psi=0.1_R8P, ch=2._R8P, e=ed)
   ! the field along x only (B_t = 0 in x, B_n = 0 in y and z), weak and strong
   do k=1, 2
      p = [1._R8P, 0.3_R8P, -0.2_R8P, 0.1_R8P, 1._R8P, merge(0.5_R8P, 3._R8P, k == 1), 0._R8P, 0._R8P]
      call check_state(prim=p, psi=0.1_R8P, ch=2._R8P, e=ed)
   enddo
   ! the triple umbilic in x: B along x with b_n^2 / rho = a^2
   p = [1._R8P, 0.3_R8P, -0.2_R8P, 0.1_R8P, 1._R8P, a_, 0._R8P, 0._R8P]
   call check_state(prim=p, psi=0.1_R8P, ch=2._R8P, e=ed)
   ! the transverse field straddling the RUTH_MHD_EPS_BT threshold by one ulp (direction x, B_t = by; |B| = 2 to the
   ! last bit)
   t = RUTH_MHD_EPS_BT * 2._R8P
   do k=-1, 1, 2
      p = [1._R8P, 0.3_R8P, -0.2_R8P, 0.1_R8P, 1._R8P, 2._R8P, nearest(t, real(k, R8P)), 0._R8P]
      call check_state(prim=p, psi=0.1_R8P, ch=2._R8P, e=ed)
   enddo
   do k=1, 3
      if (ieee_is_nan(ed(k))) ed(k) = huge(1._R8P)
   enddo
   e = max(e, maxval(ed))
   print '(A)', '# degenerate states: L R = I '//trim(str(ed(1)))//', core fin. diff. '//trim(str(ed(2)))// &
                ', GLM block '//trim(str(ed(3)))
   endsubroutine check_degenerate

   subroutine check_eglm(prim, psi, ch, e)
   !< Check 8 on one state, all directions: the EGLM conversion, eigenvectors and flux (FLUME's EV-1, szaghi/adam#47).
   real(R8P), intent(in)    :: prim(8)                                                      !< Primitive state.
   real(R8P), intent(in)    :: psi, ch                                                      !< Cleaning scalar, speed.
   real(R8P), intent(inout) :: e                                                            !< Maximum error.
   real(R8P)                :: q8(RUTH_NV_MHD), q9(RUTH_NV_MHD_GLM), qe(RUTH_NV_MHD_EGLM)   !< Conservative variables.
   real(R8P)                :: qa(RUTH_NA_MHD), qae(RUTH_NA_MHD)                            !< Auxiliary variables.
   real(R8P)                :: elg(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM)                         !< GLM left eigenvectors.
   real(R8P)                :: erg(RUTH_NV_MHD_GLM,RUTH_NV_MHD_GLM)                         !< GLM right eigenvectors.
   real(R8P)                :: ele(RUTH_NV_MHD_EGLM,RUTH_NV_MHD_EGLM)                       !< EGLM left eigenvectors.
   real(R8P)                :: ere(RUTH_NV_MHD_EGLM,RUTH_NV_MHD_EGLM)                       !< EGLM right eigenvectors.
   real(R8P)                :: A2(2,2), D2(2,2)                                             !< Block Jacobian, residual.
   real(R8P)                :: f8(RUTH_NV_MHD), fe(RUTH_NV_MHD_EGLM)                        !< Fluxes.
   real(R8P)                :: sc                                                           !< Flux scale.
   integer(I4P)             :: mp(7), bp(2)                                                 !< Core and block indexes.
   integer(I4P)             :: d, k                                                         !< Counters.

   call state(prim=prim, psi=psi, q8=q8, q9=q9, qa=qa)
   qe = q9
   qe(RUTH_IQ_RE) = q9(RUTH_IQ_RE) + 0.5_R8P * psi**2
   call ruth_mhd_eglm_conservative_to_auxiliary(gamma=GAMMA, R=R, q=qe, qa=qae)
   e = max(e, maxval(abs(qae - qa) / max(1._R8P, abs(qa))))
   do d=1, 3
      call core_map(d=d, mp=mp)
      bp = [RUTH_IQ_BX+d-1, RUTH_IQ_PSI]
      call ruth_mhd_glm_eigenvectors(ch=ch, gamma=GAMMA, d=d, qa=qae, el=elg, er=erg)
      call ruth_mhd_eglm_eigenvectors(gamma=GAMMA, d=d, qa=qae, psi=psi, el=ele, er=ere)
      ! L R = I, the core of GLM, the energy coupling
      e = max(e, identity_error(matmul(ele, ere), RUTH_NV_MHD_EGLM))
      e = max(e, maxval(abs(ele(1:7,mp) - elg(1:7,mp))), maxval(abs(ere(mp,1:7) - erg(mp,1:7))))
      e = max(e, maxval(abs(ele(1:7,RUTH_IQ_PSI) + psi * ele(1:7,RUTH_IQ_RE))), abs(ere(RUTH_IQ_RE,8) + psi), &
                 abs(ere(RUTH_IQ_RE,9) - psi), maxval(abs(ele(1:7,bp(1)))))
      ! the (B_n, psi) block and its structure
      A2 = reshape([0._R8P, ch, ch, 0._R8P], [2, 2])
      D2 = matmul(ele(8:9,bp), matmul(A2, ere(bp,8:9)))
      D2(1,1) = D2(1,1) + ch
      D2(2,2) = D2(2,2) - ch
      e = max(e, maxval(abs(D2)) / ch, maxval(abs(ele(8:9,mp))))
      do k=1, 7
         if (mp(k) /= RUTH_IQ_RE) e = max(e, maxval(abs(ere(mp(k),8:9))))
      enddo
      ! the flux
      call ruth_mhd_eglm_flux(ch=ch, d=d, q=qe, qa=qae, f=fe)
      call ruth_mhd_flux(d=d, q=q8, qa=qa, f=f8)
      sc = max(1._R8P, maxval(abs(f8)))
      e = max(e, abs(fe(RUTH_IQ_BX+d-1) - ch * psi) / ch, abs(fe(RUTH_IQ_PSI) - ch * qe(RUTH_IQ_BX+d-1)) / ch)
      do k=1, 7
         if (mp(k) /= RUTH_IQ_RE) e = max(e, abs(fe(mp(k)) - f8(mp(k))) / sc)
      enddo
      e = max(e, abs(fe(RUTH_IQ_RE) - f8(RUTH_IQ_RE) - qa(RUTH_IA_U+d-1) * 0.5_R8P * psi**2 - &
                     ch * psi * qe(RUTH_IQ_BX+d-1)) / sc)
   enddo
   endsubroutine check_eglm

   subroutine check_alpha(e)
   !< Check 9 (szaghi/adam#79): the relative accuracy of the fast and slow normalisations `alpha_f = er(rho, 1)`,
   !< `alpha_s = er(rho, 3)` against the textbook formulas evaluated in quadruple precision, at high and low beta with
   !< the field from 0.5 to 1e-6 rad off the normal. There one of `c_f^2 - a^2`, `a^2 - c_s^2` is a difference of O(a^2)
   !< speeds much smaller than them: subtracted in double precision it left alpha with an absolute error of ~eps^(1/2)
   !< (relative error up to 1).
   real(R8P), intent(inout)  :: e                                    !< Maximum relative error.
   real(R8P)                 :: p(8)                                 !< Primitive state.
   real(R8P)                 :: q8(RUTH_NV_MHD), q9(RUTH_NV_MHD_GLM) !< Conservative variables.
   real(R8P)                 :: qa(RUTH_NA_MHD)                      !< Auxiliary variables.
   real(R8P)                 :: el(RUTH_NV_MHD,RUTH_NV_MHD)          !< Left eigenvectors.
   real(R8P)                 :: er(RUTH_NV_MHD,RUTH_NV_MHD)          !< Right eigenvectors.
   real(R8P)                 :: bm, th                               !< Field magnitude, angle off the normal.
   real(QP)                  :: asq, vax, ct2, tdif, c               !< Reference squared speeds, c = c_f^2 - c_s^2.
   real(QP)                  :: cfsq, cssq, alf, als                 !< Reference fast, slow speeds and normalisations.
   integer(I4P)              :: m, n                                 !< Counters.

   if (.not.HAS_QP) then
      print '(A)', '# alpha_f, alpha_s: no quadruple precision with this compiler, check skipped'
      return
   endif
   do m=1, 2
      bm = merge(1.e-3_R8P, 10._R8P, m == 1)
      do n=0, 6
         th = merge(0.5_R8P, 10._R8P**(-n), n == 0)
         p = [1._R8P, 0._R8P, 0._R8P, 0._R8P, 1._R8P, bm * cos(th), bm * sin(th), 0._R8P]
         call state(prim=p, psi=0._R8P, q8=q8, q9=q9, qa=qa)
         call ruth_mhd_eigenvectors(gamma=GAMMA, d=1_I4P, qa=qa, el=el, er=er)
         asq  = real(GAMMA, QP) * real(p(5), QP) / real(p(1), QP)
         vax  = real(p(6), QP)**2 / real(p(1), QP)
         ct2  = real(p(7), QP)**2 / real(p(1), QP)
         tdif = vax + ct2 - asq
         c    = sqrt(tdif**2 + 4._QP * asq * ct2)
         cfsq = 0.5_QP * (vax + ct2 + asq + c)
         cssq = asq * vax / cfsq
         alf  = sqrt((asq - cssq) / c)
         als  = sqrt((cfsq - asq) / c)
         e = max(e, real(abs(er(RUTH_IQ_R,1) - alf) / alf, R8P), real(abs(er(RUTH_IQ_R,3) - als) / als, R8P))
      enddo
   enddo
   print '(A)', '# alpha_f, alpha_s at high and low beta, field near the normal: largest relative error '//trim(str(e))
   endsubroutine check_alpha
endprogram ruth_test_mhd_properties
