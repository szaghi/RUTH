!< RUTH test: the MHD system layer is FLUME's, bit for bit, and invariant under a rotation of the axes (plan #1, step 5.2).
program ruth_test_mhd_system
!< RUTH test: the MHD system layer is FLUME's, bit for bit, and invariant under a rotation of the axes (plan #1, step 5.2).
!<
!< 1. On 10^6 random pairs of states, in the three directions, every routine of `ruth_mhd` against the frozen
!<    `adam_flume_mhd_library`: the conversions (MHD and EGLM), the physical flux (MHD, GLM, EGLM), the fast speed, the
!<    eigenvalues and eigenvectors (MHD, GLM, EGLM) of the face average (the MHD ones of the left state too), the face
!<    average, the frame indexes and
!<    `sum3`. One pair in eight has no transverse field on either side and one in sixteen sits at the triple umbilic
!<    (`B_t = 0`, `B_n^2 = gamma p`), so the degenerate branches of the eigenvectors are taken.
!< 2. MV-4: each state rotated from x to y and z (`(v_x, v_y, v_z) -> (v_z, v_x, v_y) -> (v_y, v_z, v_x)` for the
!<    velocity and the field) gives, in the frame order of its direction, bitwise the same auxiliary state, flux, fast
!<    speed, eigenvalues and eigenvectors.
!<
!< States: density and pressure log-uniform in [0.1, 10], velocity and field components in [-2, 2], `psi` and `c_h` in
!< [-1, 1] and [0.5, 2]. R8P, FoBiS-only (frozen modules). With nvfortran `-fast` and ifx, FMA contraction may make
!< values differ by roundoff: the plan's envelope there is 1e-13 relative.
use adam_flume_mhd_library, only : mhd_conservative_to_auxiliary, mhd_eglm_conservative_to_auxiliary,               &
                                   mhd_eglm_eigenvectors, mhd_eglm_flux, mhd_eigenvalues, mhd_eigenvectors,       &
                                   mhd_face_average, mhd_fast_speed, mhd_flux, mhd_frame_indexes,                 &
                                   mhd_glm_eigenvalues, mhd_glm_eigenvectors, mhd_glm_flux,                       &
                                   mhd_primitive_to_conservative, mhd_sum3
use penf,                   only : I4P, I8P, R8P
use ruth,                   only : ruth_mhd_conservative_to_auxiliary, ruth_mhd_eglm_conservative_to_auxiliary,     &
                                   ruth_mhd_eglm_eigenvectors, ruth_mhd_eglm_flux, ruth_mhd_eigenvalues,          &
                                   ruth_mhd_eigenvectors, ruth_mhd_face_average, ruth_mhd_fast_speed,             &
                                   ruth_mhd_flux, ruth_mhd_frame_indexes, ruth_mhd_glm_eigenvalues,               &
                                   ruth_mhd_glm_eigenvectors, ruth_mhd_glm_flux,                                  &
                                   ruth_mhd_primitive_to_conservative, ruth_mhd_sum3
use ruth_test_random,       only : ruth_test_seed
implicit none

integer(I4P), parameter :: N_PAIRS = 1000000_I4P !< Random pairs.
real(R8P),    parameter :: GAMMA = 5._R8P / 3._R8P !< Specific heats ratio.
real(R8P),    parameter :: R_GAS = 1._R8P        !< Gas constant.
integer(I8P)            :: compared, differing   !< Values compared with FLUME, differing bitwise.
integer(I8P)            :: rotated, rot_bad      !< Rotated values compared, differing bitwise.
real(R8P)               :: worst                 !< Largest relative difference (envelope of FMA compilers).
integer(I4P)            :: n                     !< Counter.

call ruth_test_seed('ruth_test_mhd_system')
compared = 0_I8P ; differing = 0_I8P ; rotated = 0_I8P ; rot_bad = 0_I8P ; worst = 0._R8P
do n=1, N_PAIRS
   call pair
enddo
print '(A,ES10.2)', '# largest relative difference: ', worst
if (rot_bad > 0_I8P) then
   print '(A,I0,A,I0,A)', 'ruth_test_mhd_system: ', rot_bad, ' of ', rotated, ' rotated values differ bitwise'
   error stop 1
endif
if (differing > 0_I8P) then
   print '(A,I0,A,I0,A)', 'ruth_test_mhd_system: ', differing, ' of ', compared, ' values differ bitwise'
#if defined __GFORTRAN__
   error stop 1
#else
   if (worst > 1.e-13_R8P) error stop 1 ! FMA contraction: the envelope of the plan
#endif
endif
print '(A,I0,A,I0,A)', 'ruth_test_mhd_system: ok (', compared, ' values, ', rotated, ' rotated values)'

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

   subroutine same(a, b)
   !< Count the values of `a` that differ bitwise from `b` (the rotation check).
   real(R8P), intent(in) :: a(:), b(:) !< Rotated, original.
   integer(I4P)          :: i          !< Counter.

   do i=1, size(a)
      rotated = rotated + 1_I8P
      if (transfer(a(i), 0_I8P) /= transfer(b(i), 0_I8P)) rot_bad = rot_bad + 1_I8P
   enddo
   endsubroutine same

   subroutine state(x, kind, q)
   !< A random state from deviates: `kind` 0 generic, 1 no transverse field, 2 the triple umbilic (in x).
   real(R8P),    intent(in)  :: x(:)  !< Deviates.
   integer(I4P), intent(in)  :: kind  !< Kind of state.
   real(R8P),    intent(out) :: q(9)  !< Conservative variables, `psi` last.
   real(R8P)                 :: r, p, u(3), b(3) !< Primitive variables.

   r = 10._R8P**(2._R8P * x(1) - 1._R8P)
   p = 10._R8P**(2._R8P * x(2) - 1._R8P)
   u = 4._R8P * x(3:5) - 2._R8P
   b = 4._R8P * x(6:8) - 2._R8P
   if (kind >= 1) b(2:3) = 0._R8P
   if (kind == 2) b(1) = sign(sqrt(GAMMA * p), b(1))
   call mhd_primitive_to_conservative(GAMMA, r, u(1), u(2), u(3), p, b(1), b(2), b(3), q(1:8))
   q(9) = 2._R8P * x(9) - 1._R8P
   endsubroutine state

   pure function rotate(q, k) result(qr)
   !< The state rotated `k` times from x to y (`(v_x, v_y, v_z) -> (v_z, v_x, v_y)`), velocity and field.
   real(R8P),    intent(in) :: q(9)  !< State.
   integer(I4P), intent(in) :: k     !< Rotations.
   real(R8P)                :: qr(9) !< Rotated state.
   integer(I4P)             :: i     !< Counter.

   qr = q
   do i=1, k
      qr(2:4) = [qr(4), qr(2), qr(3)]
      qr(6:8) = [qr(8), qr(6), qr(7)]
   enddo
   endfunction rotate

   subroutine pair
   !< One random pair: every routine against FLUME, the three directions; the rotation of the left state.
   real(R8P)    :: x(20), qL(9), qR(9), qe(9), ch                !< Deviates, states (qe: EGLM), cleaning speed.
   real(R8P)    :: qaL(11), qaR(11), qf(11), avg(11), avgf(11)   !< Auxiliary states.
   real(R8P)    :: q8(8), q8f(8)                                  !< Conversions back.
   real(R8P)    :: f(9), ff(9), lam(9), lamf(9)                   !< Fluxes, eigenvalues.
   real(R8P)    :: el(9,9), er(9,9), elf(9,9), erf(9,9)           !< Eigenvectors.
   real(R8P)    :: e8l(8,8), e8r(8,8), e8lf(8,8), e8rf(8,8)       !< Eigenvectors without cleaning.
   integer(I4P) :: pv(8), pvf(8), kind, d, k                      !< Frame indexes, kind of state, counters.
   real(R8P)    :: qrot(9), qa_rot(11), fr(8), lamr(8), elr(8,8), err(8,8), cf, cfr !< Rotated quantities.
   real(R8P)    :: q0(9), qa0(11), f0(8), lam0(8), el0(8,8), er0(8,8) !< The x quantities.
   integer(I4P) :: pvr(8), pv0(8), j                              !< Frame indexes.

   call random_number(x)
   kind = 0_I4P
   if (x(19) < 0.125_R8P) kind = 1_I4P
   if (x(19) < 0.0625_R8P) kind = 2_I4P
   call state(x(1:9), kind, qL)
   call state(x(10:18), kind, qR)
   ch = 0.5_R8P + 1.5_R8P * x(20)
   call ruth_mhd_conservative_to_auxiliary(GAMMA, R_GAS, qL(1:8), qaL)
   call mhd_conservative_to_auxiliary(GAMMA, R_GAS, qL(1:8), qf) ; call compare(qaL, qf)
   call ruth_mhd_conservative_to_auxiliary(GAMMA, R_GAS, qR(1:8), qaR)
   call mhd_conservative_to_auxiliary(GAMMA, R_GAS, qR(1:8), qf) ; call compare(qaR, qf)
   qe = qL ; qe(5) = qL(5) + 0.5_R8P * qL(9)**2 ! an EGLM state: psi^2 / 2 in the energy (else p may be negative)
   call ruth_mhd_eglm_conservative_to_auxiliary(GAMMA, R_GAS, qe, qf) ; call mhd_eglm_conservative_to_auxiliary(GAMMA, &
        R_GAS, qe, avgf) ; call compare(qf, avgf)
   call ruth_mhd_primitive_to_conservative(GAMMA, qaL(1), qaL(2), qaL(3), qaL(4), qaL(5), qaL(9), qaL(10), qaL(11), q8)
   call mhd_primitive_to_conservative(GAMMA, qaL(1), qaL(2), qaL(3), qaL(4), qaL(5), qaL(9), qaL(10), qaL(11), q8f)
   call compare(q8, q8f)
   call compare([ruth_mhd_sum3(qL(2), qL(3), qL(4))], [mhd_sum3(qL(2), qL(3), qL(4))])
   call ruth_mhd_face_average(GAMMA, qaL, qaR, avg) ; call mhd_face_average(GAMMA, qaL, qaR, avgf)
   call compare(avg, avgf)
   do d=1, 3
      call ruth_mhd_frame_indexes(d, pv) ; call mhd_frame_indexes(d, pvf)
      call compare(real(pv, R8P), real(pvf, R8P))
      call ruth_mhd_flux(d, qL(1:8), qaL, f(1:8)) ; call mhd_flux(d, qL(1:8), qaL, ff(1:8))
      call compare(f(1:8), ff(1:8))
      call ruth_mhd_glm_flux(ch, d, qL, qaL, f) ; call mhd_glm_flux(ch, d, qL, qaL, ff) ; call compare(f, ff)
      call ruth_mhd_eglm_flux(ch, d, qL, qaL, f) ; call mhd_eglm_flux(ch, d, qL, qaL, ff) ; call compare(f, ff)
      call compare([ruth_mhd_fast_speed(d, qaL)], [mhd_fast_speed(d, qaL)])
      call ruth_mhd_eigenvalues(d, avg, lam(1:8)) ; call mhd_eigenvalues(d, avg, lamf(1:8))
      call compare(lam(1:8), lamf(1:8))
      call ruth_mhd_glm_eigenvalues(ch, d, avg, lam) ; call mhd_glm_eigenvalues(ch, d, avg, lamf)
      call compare(lam, lamf)
      call ruth_mhd_eigenvectors(GAMMA, d, avg, e8l, e8r) ; call mhd_eigenvectors(GAMMA, d, avg, e8lf, e8rf)
      call compare(reshape(e8l, [64]), reshape(e8lf, [64])) ; call compare(reshape(e8r, [64]), reshape(e8rf, [64]))
      ! at the left state itself too: the degenerate states (no transverse field, triple umbilic) are cell states, and
      ! their face average is not degenerate (without this the mutant that removes the umbilic branch survived, G5)
      call ruth_mhd_eigenvectors(GAMMA, d, qaL, e8l, e8r) ; call mhd_eigenvectors(GAMMA, d, qaL, e8lf, e8rf)
      call compare(reshape(e8l, [64]), reshape(e8lf, [64])) ; call compare(reshape(e8r, [64]), reshape(e8rf, [64]))
      call ruth_mhd_glm_eigenvectors(ch, GAMMA, d, avg, el, er) ; call mhd_glm_eigenvectors(ch, GAMMA, d, avg, elf, erf)
      call compare(reshape(el, [81]), reshape(elf, [81])) ; call compare(reshape(er, [81]), reshape(erf, [81]))
      call ruth_mhd_eglm_eigenvectors(GAMMA, d, avg, qL(9), el, er)
      call mhd_eglm_eigenvectors(GAMMA, d, avg, qL(9), elf, erf)
      call compare(reshape(el, [81]), reshape(elf, [81])) ; call compare(reshape(er, [81]), reshape(erf, [81]))
   enddo
   ! MV-4: the left state in x, rotated to y and z, in the frame order of its direction
   q0 = qL
   call ruth_mhd_conservative_to_auxiliary(GAMMA, R_GAS, q0(1:8), qa0)
   call ruth_mhd_frame_indexes(1_I4P, pv0)
   call ruth_mhd_flux(1_I4P, q0(1:8), qa0, f0)
   call ruth_mhd_eigenvalues(1_I4P, qa0, lam0)
   call ruth_mhd_eigenvectors(GAMMA, 1_I4P, qa0, el0, er0)
   cf = ruth_mhd_fast_speed(1_I4P, qa0)
   do k=1, 2
      d = 1_I4P + k
      qrot = rotate(q0, k)
      call ruth_mhd_conservative_to_auxiliary(GAMMA, R_GAS, qrot(1:8), qa_rot)
      call ruth_mhd_frame_indexes(d, pvr)
      call ruth_mhd_flux(d, qrot(1:8), qa_rot, fr)
      call ruth_mhd_eigenvalues(d, qa_rot, lamr)
      call ruth_mhd_eigenvectors(GAMMA, d, qa_rot, elr, err)
      cfr = ruth_mhd_fast_speed(d, qa_rot)
      call same([qa_rot(1), qa_rot(5:8)], [qa0(1), qa0(5:8)])
      call same([cfr], [cf])
      call same(lamr, lam0)
      do j=1, 8
         call same([fr(pvr(j))], [f0(pv0(j))])
         call same(elr(:,pvr(j)), el0(:,pv0(j)))
         call same(err(pvr(j),:), er0(pv0(j),:))
      enddo
   enddo
   endsubroutine pair
endprogram ruth_test_mhd_system
