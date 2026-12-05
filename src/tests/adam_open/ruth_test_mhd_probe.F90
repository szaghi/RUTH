!< RUTH test support: which branch FLUME's MHD HLLD takes on a pair (plan #1, step 5.3; R8P, FoBiS-only).
module ruth_test_mhd_probe
!< RUTH test support: which branch FLUME's MHD HLLD takes on a pair (plan #1, step 5.3; R8P, FoBiS-only).
!<
!< The gate of step 5.3 asks that at least one pair of the bitwise set take each branch of HLLD. The branch is decided
!< inside the kernel, so this module repeats FLUME's decisions on FLUME's own frame quantities: `frame_state`,
!< `frame_fast_speed` and `frame_speeds` are the frozen routines run through the port's renaming (no arithmetic
!< change), and `hlld_branch` copies the tests of `frame_hlld` and `hlld_star` operation for operation.
use penf,                 only : I4P
use ruth_kind_parameters, only : R_P, RUTH_MHD_EPS_HLLD
use ruth_mhd,            only : ruth_mhd_frame_indexes, ruth_mhd_sum3
use ruth_parameters,     only : RUTH_IQ_R, RUTH_IQ_RE, RUTH_NV_MHD
implicit none
private
public :: hlld_branch

contains
   pure subroutine frame_state(gamma, pv, q, bn, w, u)
   !< Compute the frame primitive and conservative variables of a state whose normal field is set to `bn`: the pressure
   !< of the state is kept, the energy recomputed with `bn` (`q` may be longer than `RUTH_NV_MHD`: its leading entries).
   real(R_P),    intent(in)  :: gamma      !< Specific heats ratio.
   integer(I4P), intent(in)  :: pv(RUTH_NV_MHD) !< State in the frame order.
   real(R_P),    intent(in)  :: q(RUTH_NV_MHD)  !< Conservative variables.
   real(R_P),    intent(in)  :: bn         !< Normal field of the frame state.
   real(R_P),    intent(out) :: w(RUTH_NV_MHD)  !< Frame primitive variables.
   real(R_P),    intent(out) :: u(RUTH_NV_MHD)  !< Frame conservative variables.
   real(R_P)                 :: ek         !< Squared velocity, |u|^2.
   !$acc routine seq
   !$omp declare target

   w(1) = q(RUTH_IQ_R)
   w(2) = q(pv(2)) / q(RUTH_IQ_R)
   w(3) = q(pv(3)) / q(RUTH_IQ_R)
   w(4) = q(pv(4)) / q(RUTH_IQ_R)
   ek   = ruth_mhd_sum3(w(2)**2, w(3)**2, w(4)**2)
   w(5) = (gamma - 1._R_P) * (q(RUTH_IQ_RE) - 0.5_R_P * q(RUTH_IQ_R) * ek - 0.5_R_P * ruth_mhd_sum3(q(pv(6))**2, &
      q(pv(7))**2, q(pv(8))**2))
   w(6) = bn
   w(7) = q(pv(7))
   w(8) = q(pv(8))
   u(1) = q(RUTH_IQ_R)
   u(2) = q(pv(2))
   u(3) = q(pv(3))
   u(4) = q(pv(4))
   u(5) = w(5) / (gamma - 1._R_P) + 0.5_R_P * q(RUTH_IQ_R) * ek + 0.5_R_P * ruth_mhd_sum3(bn**2, w(7)**2, w(8)**2)
   u(6) = bn
   u(7) = w(7)
   u(8) = w(8)
   endsubroutine frame_state

   pure function frame_fast_speed(gamma, w) result(cf)
   !< Return the fast magnetosonic speed along the frame normal (as `ruth_mhd_fast_speed`, from the frame primitive
   !< state).
   real(R_P), intent(in) :: gamma     !< Specific heats ratio.
   real(R_P), intent(in) :: w(RUTH_NV_MHD) !< Frame primitive variables.
   real(R_P)             :: cf        !< Fast magnetosonic speed.
   real(R_P)             :: a2        !< Squared sound speed.
   real(R_P)             :: b2        !< Squared Alfven speed, |B|^2 / rho.
   real(R_P)             :: bt2       !< Transverse part of b2.
   !$acc routine seq
   !$omp declare target

   a2  = gamma * w(5) / w(1)
   b2  = ruth_mhd_sum3(w(6)**2, w(7)**2, w(8)**2) / w(1)
   bt2 = max(b2 - w(6)**2 / w(1), 0._R_P)
   cf  = sqrt(0.5_R_P * (a2 + b2 + sqrt((a2 - b2)**2 + 4._R_P * a2 * bt2)))
   endfunction frame_fast_speed

   pure subroutine frame_speeds(gamma, wL, wR, sL, sR)
   !< Compute the outer wave speeds `S_L = min(u_nL, u_nR) - max(c_fL, c_fR)`, `S_R = max(u_nL, u_nR) + max(c_fL,
   !< c_fR)`.
   real(R_P), intent(in)  :: gamma      !< Specific heats ratio.
   real(R_P), intent(in)  :: wL(RUTH_NV_MHD) !< Left frame primitive variables.
   real(R_P), intent(in)  :: wR(RUTH_NV_MHD) !< Right frame primitive variables.
   real(R_P), intent(out) :: sL, sR     !< Outer wave speeds.
   real(R_P)              :: cf         !< Largest fast speed.
   !$acc routine seq
   !$omp declare target

   cf = max(frame_fast_speed(gamma=gamma, w=wL), frame_fast_speed(gamma=gamma, w=wR))
   sL = min(wL(2), wR(2)) - cf
   sR = max(wL(2), wR(2)) + cf
   endsubroutine frame_speeds

   pure subroutine hlld_branch(gamma, d, qL, qR, branch, degenerate, bn_zero)
   !< The branch FLUME's (and RUTH's) HLLD takes on the pair, by FLUME's own decisions on FLUME's own frame quantities:
   !< `branch` 1 left supersonic, 2 right supersonic, 3 HLL fallback, 4 single star, 5 double star; `degenerate` when a
   !< star state takes the outer transverse velocity and field; `bn_zero` when the face normal field is 0.
   real(R_P),    intent(in)  :: gamma            !< Specific heats ratio.
   integer(I4P), intent(in)  :: d                !< Direction.
   real(R_P),    intent(in)  :: qL(RUTH_NV_MHD)  !< Left state.
   real(R_P),    intent(in)  :: qR(RUTH_NV_MHD)  !< Right state.
   integer(I4P), intent(out) :: branch           !< Branch.
   logical,      intent(out) :: degenerate       !< A degenerate star state.
   logical,      intent(out) :: bn_zero          !< B_n = 0.
   real(R_P)                 :: wL(RUTH_NV_MHD), wR(RUTH_NV_MHD), uL(RUTH_NV_MHD), uR(RUTH_NV_MHD) !< Frame states.
   real(R_P)                 :: bn, sL, sR, ptL, ptR, dL, dR, den, sM, pts, ssL, ssR !< FLUME's frame quantities.
   real(R_P)                 :: rsL, rsR                                            !< Star densities.
   logical                   :: okL, okR, degL, degR                                !< Star admissibility, degeneracy.
   integer(I4P)              :: pv(RUTH_NV_MHD)                                     !< Frame indexes.

   call ruth_mhd_frame_indexes(d=d, pv=pv)
   bn = 0.5_R_P * (qL(pv(6)) + qR(pv(6)))
   bn_zero = .not.(abs(bn) > 0._R_P) ! B_n = 0, without an equality of reals (-Wcompare-reals)
   degenerate = .false.
   call frame_state(gamma=gamma, pv=pv, q=qL, bn=bn, w=wL, u=uL)
   call frame_state(gamma=gamma, pv=pv, q=qR, bn=bn, w=wR, u=uR)
   call frame_speeds(gamma=gamma, wL=wL, wR=wR, sL=sL, sR=sR)
   if (sL >= 0._R_P) then
      branch = 1_I4P ; return
   elseif (sR <= 0._R_P) then
      branch = 2_I4P ; return
   endif
   ptL = wL(5) + 0.5_R_P * ruth_mhd_sum3(wL(6)**2, wL(7)**2, wL(8)**2)
   ptR = wR(5) + 0.5_R_P * ruth_mhd_sum3(wR(6)**2, wR(7)**2, wR(8)**2)
   dL  = sL - wL(2)
   dR  = sR - wR(2)
   den = dR * wR(1) - dL * wL(1)
   sM  = (dR * wR(1) * wR(2) - dL * wL(1) * wL(2) + (ptL - ptR)) / den
   pts = (dR * wR(1) * ptL - dL * wL(1) * ptR + wL(1) * wR(1) * (dR * dL) * (wR(2) - wL(2))) / den
   call star(s=sL, sM=sM, w=wL, u=uL, pts=pts, rs=rsL, ok=okL, deg=degL)
   call star(s=sR, sM=sM, w=wR, u=uR, pts=pts, rs=rsR, ok=okR, deg=degR)
   degenerate = degL .or. degR
   if (okL .and. okR) then
      ssL = sM - abs(wL(6)) / sqrt(rsL)
      ssR = sM + abs(wL(6)) / sqrt(rsR)
      if (.not.(sL < ssL .and. ssL <= sM .and. sM <= ssR .and. ssR < sR)) okL = .false.
   endif
   if (.not.(okL .and. okR)) then
      branch = 3_I4P
   elseif (ssL >= 0._R_P .or. ssR <= 0._R_P) then
      branch = 4_I4P
   else
      branch = 5_I4P
   endif
   endsubroutine hlld_branch

   pure subroutine star(s, sM, w, u, pts, rs, ok, deg)
   !< FLUME's `hlld_star` decisions: the star density, its admissibility, the degenerate branch.
   real(R_P), intent(in)  :: s, sM, pts                    !< Outer, contact speeds, star total pressure.
   real(R_P), intent(in)  :: w(RUTH_NV_MHD), u(RUTH_NV_MHD) !< Frame states.
   real(R_P), intent(out) :: rs                            !< Star density.
   logical,   intent(out) :: ok, deg                       !< Admissible, degenerate.
   real(R_P)              :: d, rdd, e, vs(2), bs(2), pt, ub, ubs, e5 !< FLUME's quantities.
   integer(I4P)           :: k                             !< Counter.

   d   = s - w(2)
   rs  = w(1) * d / (s - sM)
   rdd = w(1) * d * (s - sM)
   e   = rdd - w(6)**2
   deg = abs(e) <= RUTH_MHD_EPS_HLLD * (abs(rdd) + w(6)**2)
   if (deg) then
      do k=1, 2
         vs(k) = w(2+k)
         bs(k) = w(6+k)
      enddo
   else
      do k=1, 2
         vs(k) = w(2+k) - w(6) * w(6+k) * (sM - w(2)) / e
         bs(k) = w(6+k) * (w(1) * d**2 - w(6)**2) / e
      enddo
   endif
   pt  = w(5) + 0.5_R_P * ruth_mhd_sum3(w(6)**2, w(7)**2, w(8)**2)
   ub  = ruth_mhd_sum3(w(2) * w(6), w(3) * w(7), w(4) * w(8))
   ubs = ruth_mhd_sum3(sM * w(6), vs(1) * bs(1), vs(2) * bs(2))
   e5 = (d * u(5) - pt * w(2) + pts * sM + w(6) * (ub - ubs)) / (s - sM)
   ok = rs > 0._R_P
   if (ok) ok = e5 - 0.5_R_P * rs * ruth_mhd_sum3(sM**2, vs(1)**2, vs(2)**2) - &
                0.5_R_P * ruth_mhd_sum3(w(6)**2, bs(1)**2, bs(2)**2) > 0._R_P
   endsubroutine star
endmodule ruth_test_mhd_probe
