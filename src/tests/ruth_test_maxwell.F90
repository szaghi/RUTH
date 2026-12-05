!< RUTH test: Maxwell's system layer, LLF and HLL against Godunov's flux of the linear system (no ADAM reference).
program ruth_test_maxwell
!< RUTH test: Maxwell's system layer, LLF and HLL against Godunov's flux of the linear system (no ADAM reference).
!<
!< On 100,000 random pairs of states, each with its own medium (`eps`, `mu` over four decades each, so `c` over four),
!< in the three directions, and on PRISM's two media (vacuum in SI units, and its adimensional `eps = mu = 1`):
!<
!< 1. the eigensystem: `L R = I`, `A R = R Lambda` with `A` the flux's matrix (the flux of each unit vector: Maxwell's
!<    flux is linear), the eigenvalues `(-c, -c, 0, 0, c, c)` with `c = ruth_maxwell_light_speed` and `c^2 eps mu = 1`;
!< 2. consistency: LLF, HLL, the HLL core with random outer speeds and the dispatcher give `F(q, q) = f(q)`;
!< 3. HLL with the outer speeds `-c`, `+c` is LLF with the speed `c`, to roundoff: per component, relative to the sum of
!<    the magnitudes of the terms (`|f_L| + |f_R| + c |q_R - q_L|`), within `TOL_EXACT_FLUX` (1e-12; R4P 5e-4). It is
!<    not bitwise: HLL computes `(c f_L + c f_R - c^2 [q]) / (2c)`, LLF `(f_L + f_R - c [q]) / 2`;
!< 4. Godunov's flux: the exact upwind flux of the linear system, `f(q*)` with `q* = q_L + sum_{lambda_k < 0} alpha_k r_k`
!<    and `alpha = L (q_R - q_L)` (the characteristic decomposition, waves at `-c`, 0, `+c`). With `c` the light speed,
!<    LLF and HLL are Godunov's flux on the **transverse** components, within `TOL_EXACT_FLUX` of the same scale. On
!<    the **normal** components (`D_n`, `B_n`, eigenvalue 0) Godunov's flux is exactly 0, and LLF and HLL are not: they
!<    give `-c (q_R - q_L) / 2`, a dissipation of the normal jump at the light speed (checked to the same tolerance).
!<    With a caller's speed `s > c` LLF exceeds Godunov's transverse dissipation by `-(s - c) (q_R - q_L) / 2`;
!< 5. cyclic invariance: rotating the state's components x -> y -> z and the direction `d -> d + 1` rotates the flux, the
!<    LLF and HLL fluxes and the eigenvectors, bit for bit;
!< 6. the HLL core's upwind branches (`sL >= 0`: `f_L`; `sR <= 0`: `f_R`) bit for bit; the dispatcher gives the named
!<    solvers bit for bit, and a NaN flux for unknown ids.
!<
!< ADAM's HLL (`compute_riemann_maxwell_hll`) is not a reference: its dissipation term is `lmax*lmin*(F4-F1)` where HLL
!< has `q4-q1` (see `ruth_test_adam_maxwell`). The flux and LLF are compared with ADAM's bit for bit there.
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use penf,                 only : I4P, I8P, R8P
use ruth
use ruth_test_parameters, only : TOL_EIGEN, TOL_EXACT_FLUX
use ruth_test_random,     only : ruth_test_seed
implicit none

integer(I4P), parameter :: N  = 100000_I4P !< Random pairs.
integer(I4P), parameter :: NV = RUTH_NV_MAXWELL !< Width.
integer,      parameter :: IK = merge(I8P, I4P, R_P == R8P) !< The integer kind of R_P's size.
real(R_P),    parameter :: SI_EPS = 8.854187e-12_R_P !< Vacuum permittivity, SI (PRISM's value).
real(R_P),    parameter :: SI_MU  = 1.256637e-6_R_P  !< Vacuum permeability, SI (PRISM's value).
real(R_P)               :: eps, mu, c                !< Medium, light speed.
real(R_P)               :: qL(NV), qR(NV), dq(NV)    !< States, jump.
real(R_P)               :: fL(NV), fR(NV)            !< Physical fluxes.
real(R_P)               :: fllf(NV), fhll(NV), fg(NV), f(NV), g(NV) !< Solver fluxes, Godunov's.
real(R_P)               :: el(NV,NV), er(NV,NV), a(NV,NV), lambda(NV) !< Eigensystem, flux matrix.
real(R_P)               :: x(16)                     !< Deviates.
real(R_P)               :: worst(8)                  !< Largest error per check (see the summary lines).
integer(I8P)            :: bad(8)                    !< Failures per check.
integer(I4P)            :: i, d, m, v                !< Counters.

call ruth_test_seed('ruth_test_maxwell')
worst = 0._R_P
bad = 0_I8P
do i=1, N
   call random_number(x)
   do m=1, 3 ! a random medium, vacuum in SI units, PRISM's adimensional medium
      select case(m)
      case(1)
         eps = 10._R_P**(4._R_P * x(13) - 2._R_P)
         mu  = 10._R_P**(4._R_P * x(14) - 2._R_P)
      case(2)
         eps = SI_EPS
         mu  = SI_MU
      case(3)
         eps = 1._R_P
         mu  = 1._R_P
      endselect
      c = ruth_maxwell_light_speed(eps=eps, mu=mu)
      call state(eps, mu, x(1:6), qL)
      call state(eps, mu, x(7:12), qR)
      dq = qR - qL
      do d=1, 3
         call ruth_maxwell_flux(eps=eps, mu=mu, d=d, q=qL, f=fL)
         call ruth_maxwell_flux(eps=eps, mu=mu, d=d, q=qR, f=fR)
         ! 1. the eigensystem
         call ruth_maxwell_eigenvalues(eps=eps, mu=mu, lambda=lambda)
         call ruth_maxwell_eigenvectors(eps=eps, mu=mu, d=d, el=el, er=er)
         call eigen_check(eps, mu, c, d, lambda, el, er, a)
         ! 2. consistency
         call consistency(eps, mu, c, d, qL, fL, 0.5_R_P + x(15), 0.5_R_P + x(16))
         ! 3. HLL with -c, +c is LLF
         call ruth_maxwell_llf(eps=eps, mu=mu, c=c, d=d, qL=qL, qR=qR, f=fllf)
         call ruth_maxwell_hll(eps=eps, mu=mu, c=c, d=d, qL=qL, qR=qR, f=fhll)
         call compare(3, fhll, fllf, fL, fR, c, dq, [(.true., v=1, NV)])
         ! 4. Godunov's flux of the linear system
         call godunov(eps, mu, d, qL, dq, el, er, lambda, fg)
         call compare(4, fllf, fg, fL, fR, c, dq, transverse(d))
         call compare(4, fhll, fg, fL, fR, c, dq, transverse(d))
         if (transfer(fg(RUTH_IM_DX+d-1), 0_IK) /= 0_IK .or. transfer(fg(RUTH_IM_BX+d-1), 0_IK) /= 0_IK) &
            bad(4) = bad(4) + 1_I8P
         g = 0._R_P
         g(RUTH_IM_DX+d-1) = -0.5_R_P * c * dq(RUTH_IM_DX+d-1)
         g(RUTH_IM_BX+d-1) = -0.5_R_P * c * dq(RUTH_IM_BX+d-1)
         call compare(5, fllf, g, fL, fR, c, dq, .not.transverse(d))
         call compare(5, fhll, g, fL, fR, c, dq, .not.transverse(d))
         call ruth_maxwell_llf(eps=eps, mu=mu, c=2._R_P * c, d=d, qL=qL, qR=qR, f=f)
         g = fg - 0.5_R_P * c * dq ! Godunov's plus the extra dissipation (s - c) [q] / 2, s = 2c
         call compare(6, f, g, fL, fR, 2._R_P * c, dq, transverse(d))
         ! 5. cyclic invariance
         call cyclic(eps, mu, c, d, qL, qR)
         ! 6. the core's branches, the dispatcher
         call branches(eps, mu, c, d, qL, qR, fL, fR, fllf, fhll)
      enddo
   enddo
enddo
print '(A,ES10.2,A,I0)', '# 1 eigensystem:            largest ', worst(1), ', failures ', bad(1)
print '(A,ES10.2,A,I0)', '# 2 consistency:            largest ', worst(2), ', failures ', bad(2)
print '(A,ES10.2,A,I0)', '# 3 HLL(-c,c) vs LLF(c):    largest ', worst(3), ', failures ', bad(3)
print '(A,ES10.2,A,I0)', '# 4 Godunov, transverse:    largest ', worst(4), ', failures ', bad(4)
print '(A,ES10.2,A,I0)', '# 4 normal, -c [q] / 2:     largest ', worst(5), ', failures ', bad(5)
print '(A,ES10.2,A,I0)', '# 4 LLF(2c) vs Godunov:     largest ', worst(6), ', failures ', bad(6)
print '(A,I0)',          '# 5 cyclic, bitwise:        failures ', bad(7)
print '(A,I0)',          '# 6 branches, dispatcher:   failures ', bad(8)
print '(A,ES10.2)',      '# (tolerances: eigensystem ', TOL_EIGEN
print '(A,ES10.2)',      '#  fluxes                  ', TOL_EXACT_FLUX
if (any(bad /= 0_I8P)) error stop 'ruth_test_maxwell: a check failed'
print '(A)', 'ruth_test_maxwell: ok'

contains
   subroutine state(eps, mu, x, q)
   !< A random state: `D = sqrt(eps) r`, `B = sqrt(mu) r` (equal electric and magnetic energies on average), `r` with
   !< random signs and magnitudes over two decades.
   real(R_P), intent(in)  :: eps, mu !< Permittivity, permeability.
   real(R_P), intent(in)  :: x(6)    !< Deviates.
   real(R_P), intent(out) :: q(NV)   !< State.
   real(R_P)              :: r(6)    !< Normalised fields.

   r = sign(10._R_P**(2._R_P * x - 1._R_P), x - 0.5_R_P)
   q(RUTH_IM_DX:RUTH_IM_DZ) = sqrt(eps) * r(1:3)
   q(RUTH_IM_BX:RUTH_IM_BZ) = sqrt(mu) * r(4:6)
   endsubroutine state

   pure function transverse(d) result(mask)
   !< The transverse components of direction `d`.
   integer(I4P), intent(in) :: d        !< Direction.
   logical                  :: mask(NV) !< True on D_t1, D_t2, B_t1, B_t2.

   mask = .true.
   mask(RUTH_IM_DX+d-1) = .false.
   mask(RUTH_IM_BX+d-1) = .false.
   endfunction transverse

   subroutine compare(k, f, g, fL, fR, s, dq, mask)
   !< Check `k`: `|f - g|` per component of `mask`, relative to the terms' magnitudes `|f_L| + |f_R| + s |q_R - q_L|`.
   integer(I4P), intent(in) :: k              !< Check.
   real(R_P),    intent(in) :: f(NV), g(NV)   !< Compared fluxes.
   real(R_P),    intent(in) :: fL(NV), fR(NV) !< Physical fluxes.
   real(R_P),    intent(in) :: s              !< Speed of the dissipation.
   real(R_P),    intent(in) :: dq(NV)         !< Jump.
   logical,      intent(in) :: mask(NV)       !< Components compared.
   real(R_P)                :: e              !< Relative error.
   integer(I4P)             :: v              !< Counter.

   do v=1, NV
      if (.not.mask(v)) cycle
      e = abs(f(v) - g(v)) / max(abs(fL(v)) + abs(fR(v)) + s * abs(dq(v)), tiny(1._R_P))
      if (ieee_is_nan(f(v)) .or. ieee_is_nan(g(v))) e = huge(1._R_P)
      worst(k) = max(worst(k), e)
      if (.not.(e <= TOL_EXACT_FLUX)) bad(k) = bad(k) + 1_I8P
   enddo
   endsubroutine compare

   subroutine eigen_check(eps, mu, c, d, lambda, el, er, a)
   !< `L R = I`, `A R = R Lambda` with `A(:,j) = f(e_j)`; the eigenvalues `(-c, -c, 0, 0, c, c)`, `c^2 eps mu = 1`.
   real(R_P),    intent(in)  :: eps, mu, c           !< Medium, light speed.
   integer(I4P), intent(in)  :: d                    !< Direction.
   real(R_P),    intent(in)  :: lambda(NV)           !< Eigenvalues.
   real(R_P),    intent(in)  :: el(NV,NV), er(NV,NV) !< Eigenvectors.
   real(R_P),    intent(out) :: a(NV,NV)             !< Flux matrix.
   real(R_P)                 :: e(NV), s, t          !< Unit vector, scale, error.
   integer(I4P)              :: j, k                 !< Counters.

   do j=1, NV
      e = 0._R_P
      e(j) = 1._R_P
      call ruth_maxwell_flux(eps=eps, mu=mu, d=d, q=e, f=a(:,j))
   enddo
   do k=1, NV
      do j=1, NV
         s = sum(abs(el(j,:)) * abs(er(:,k)))
         t = abs(sum(el(j,:) * er(:,k)) - merge(1._R_P, 0._R_P, j == k)) / max(s, tiny(1._R_P))
         call record(1, t, TOL_EIGEN)
         s = sum(abs(a(j,:)) * abs(er(:,k))) + abs(er(j,k) * lambda(k))
         t = abs(sum(a(j,:) * er(:,k)) - er(j,k) * lambda(k)) / max(s, tiny(1._R_P))
         call record(1, t, TOL_EIGEN)
      enddo
   enddo
   if (any(transfer(lambda, [0_IK], NV) /= transfer([-c, -c, 0._R_P, 0._R_P, c, c], [0_IK], NV))) bad(1) = bad(1) + 1_I8P
   call record(1, abs(c * c * eps * mu - 1._R_P), TOL_EIGEN)
   endsubroutine eigen_check

   subroutine godunov(eps, mu, d, qL, dq, el, er, lambda, f)
   !< Godunov's flux of the linear system: `f(q*)`, `q* = q_L + sum_{lambda_k < 0} (l_k . [q]) r_k`.
   real(R_P),    intent(in)  :: eps, mu              !< Medium.
   integer(I4P), intent(in)  :: d                    !< Direction.
   real(R_P),    intent(in)  :: qL(NV), dq(NV)       !< Left state, jump.
   real(R_P),    intent(in)  :: el(NV,NV), er(NV,NV) !< Eigenvectors.
   real(R_P),    intent(in)  :: lambda(NV)           !< Eigenvalues.
   real(R_P),    intent(out) :: f(NV)                !< Flux.
   real(R_P)                 :: qs(NV)               !< State at x/t = 0.
   integer(I4P)              :: k                    !< Counter.

   qs = qL
   do k=1, NV
      if (lambda(k) < 0._R_P) qs = qs + sum(el(k,:) * dq) * er(:,k)
   enddo
   call ruth_maxwell_flux(eps=eps, mu=mu, d=d, q=qs, f=f)
   endsubroutine godunov

   subroutine consistency(eps, mu, c, d, q, fq, a, b)
   !< `F(q, q) = f(q)` for LLF, HLL, the HLL core with the speeds `-a c`, `b c`, and the dispatcher.
   real(R_P),    intent(in) :: eps, mu, c !< Medium, light speed.
   integer(I4P), intent(in) :: d          !< Direction.
   real(R_P),    intent(in) :: q(NV)      !< State.
   real(R_P),    intent(in) :: fq(NV)     !< Its physical flux.
   real(R_P),    intent(in) :: a, b       !< Outer speeds over c.
   real(R_P)                :: f(NV)      !< Flux.
   integer(I4P)             :: k          !< Solver.

   do k=1, 5
      select case(k)
      case(1) ; call ruth_maxwell_llf(eps=eps, mu=mu, c=c, d=d, qL=q, qR=q, f=f)
      case(2) ; call ruth_maxwell_hll(eps=eps, mu=mu, c=c, d=d, qL=q, qR=q, f=f)
      case(3) ; call ruth_maxwell_hll_speeds(eps=eps, mu=mu, d=d, qL=q, qR=q, sL=-a * c, sR=b * c, f=f)
      case(4) ; call ruth_maxwell_riemann(RUTH_MAXWELL_SOLVER_LLF, eps, mu, c, d, q, q, f)
      case(5) ; call ruth_maxwell_riemann(RUTH_MAXWELL_SOLVER_HLL, eps, mu, c, d, q, q, f)
      endselect
      ! relative to |f(q)|; where f(q) is +0 (the normal components) the flux must be +0 bit for bit
      call record(2, maxval(abs(f - fq) / max(abs(fq), tiny(1._R_P))), TOL_EXACT_FLUX)
      if (transfer(f(RUTH_IM_DX+d-1), 0_IK) /= 0_IK .or. transfer(f(RUTH_IM_BX+d-1), 0_IK) /= 0_IK) bad(2) = bad(2) + 1_I8P
   enddo
   endsubroutine consistency

   subroutine cyclic(eps, mu, c, d, qL, qR)
   !< Rotating the components x -> y -> z and `d -> d + 1` rotates the fluxes and the eigenvectors, bit for bit.
   real(R_P),    intent(in) :: eps, mu, c     !< Medium, light speed.
   integer(I4P), intent(in) :: d              !< Direction.
   real(R_P),    intent(in) :: qL(NV), qR(NV) !< States.
   real(R_P)                :: pL(NV), pR(NV) !< Rotated states.
   real(R_P)                :: f(NV), g(NV)   !< Fluxes.
   real(R_P)                :: r(NV)          !< A rotated vector.
   real(R_P)                :: lrow(NV)       !< A left eigenvector (a contiguous copy of a row).
   real(R_P)                :: el(NV,NV), er(NV,NV), ml(NV,NV), mr(NV,NV) !< Eigenvectors.
   integer(I4P)             :: dd, k, j       !< Rotated direction, counters.

   dd = mod(d, 3) + 1
   call rotate(qL, pL)
   call rotate(qR, pR)
   do k=1, 3
      select case(k)
      case(1)
         call ruth_maxwell_flux(eps=eps, mu=mu, d=d, q=qL, f=f)
         call ruth_maxwell_flux(eps=eps, mu=mu, d=dd, q=pL, f=g)
      case(2)
         call ruth_maxwell_llf(eps=eps, mu=mu, c=c, d=d, qL=qL, qR=qR, f=f)
         call ruth_maxwell_llf(eps=eps, mu=mu, c=c, d=dd, qL=pL, qR=pR, f=g)
      case(3)
         call ruth_maxwell_hll(eps=eps, mu=mu, c=c, d=d, qL=qL, qR=qR, f=f)
         call ruth_maxwell_hll(eps=eps, mu=mu, c=c, d=dd, qL=pL, qR=pR, f=g)
      endselect
      call rotate(f, r)
      if (any(transfer(r, [0_IK], NV) /= transfer(g, [0_IK], NV))) bad(7) = bad(7) + 1_I8P
   enddo
   call ruth_maxwell_eigenvectors(eps=eps, mu=mu, d=d, el=el, er=er)
   call ruth_maxwell_eigenvectors(eps=eps, mu=mu, d=dd, el=ml, er=mr)
   do j=1, NV
      call rotate(er(:,j), r)
      if (any(transfer(r, [0_IK], NV) /= transfer(mr(:,j), [0_IK], NV))) bad(7) = bad(7) + 1_I8P
      lrow = el(j,:)
      call rotate(lrow, r)
      if (any(transfer(r, [0_IK], NV) /= transfer(ml(j,:), [0_IK], NV))) bad(7) = bad(7) + 1_I8P
   enddo
   endsubroutine cyclic

   pure subroutine rotate(q, p)
   !< The components rotated x -> y -> z -> x, for D and for B. A subroutine: as a function whose result went straight
   !< into `transfer`, nvfortran 26.9 -O2 returned wrong values (2026-12-04).
   real(R_P), intent(in)  :: q(NV) !< Vector.
   real(R_P), intent(out) :: p(NV) !< Rotated vector.
   integer(I4P)          :: m     !< Component, 0=x, 1=y, 2=z.

   do m=0, 2
      p(RUTH_IM_DX+mod(m + 1, 3)) = q(RUTH_IM_DX+m)
      p(RUTH_IM_BX+mod(m + 1, 3)) = q(RUTH_IM_BX+m)
   enddo
   endsubroutine rotate

   subroutine branches(eps, mu, c, d, qL, qR, fL, fR, fllf, fhll)
   !< The HLL core's upwind branches, `ruth_maxwell_hll` as the core on `-c`, `+c`, the dispatcher, the unknown ids.
   real(R_P),    intent(in) :: eps, mu, c         !< Medium, light speed.
   integer(I4P), intent(in) :: d                  !< Direction.
   real(R_P),    intent(in) :: qL(NV), qR(NV)     !< States.
   real(R_P),    intent(in) :: fL(NV), fR(NV)     !< Physical fluxes.
   real(R_P),    intent(in) :: fllf(NV), fhll(NV) !< LLF and HLL fluxes.
   real(R_P)                :: f(NV)              !< Flux.
   integer(I4P)             :: k                  !< Counter.

   call ruth_maxwell_hll_speeds(eps=eps, mu=mu, d=d, qL=qL, qR=qR, sL=0._R_P, sR=c, f=f)
   if (any(transfer(f, [0_IK], NV) /= transfer(fL, [0_IK], NV))) bad(8) = bad(8) + 1_I8P
   call ruth_maxwell_hll_speeds(eps=eps, mu=mu, d=d, qL=qL, qR=qR, sL=-c, sR=0._R_P, f=f)
   if (any(transfer(f, [0_IK], NV) /= transfer(fR, [0_IK], NV))) bad(8) = bad(8) + 1_I8P
   call ruth_maxwell_hll_speeds(eps=eps, mu=mu, d=d, qL=qL, qR=qR, sL=-c, sR=c, f=f)
   if (any(transfer(f, [0_IK], NV) /= transfer(fhll, [0_IK], NV))) bad(8) = bad(8) + 1_I8P
   call ruth_maxwell_riemann(RUTH_MAXWELL_SOLVER_LLF, eps, mu, c, d, qL, qR, f)
   if (any(transfer(f, [0_IK], NV) /= transfer(fllf, [0_IK], NV))) bad(8) = bad(8) + 1_I8P
   call ruth_maxwell_riemann(RUTH_MAXWELL_SOLVER_HLL, eps, mu, c, d, qL, qR, f)
   if (any(transfer(f, [0_IK], NV) /= transfer(fhll, [0_IK], NV))) bad(8) = bad(8) + 1_I8P
   do k=-1, 3, 4 ! ids -1 and 3
      call ruth_maxwell_riemann(k, eps, mu, c, d, qL, qR, f)
      if (.not.all(ieee_is_nan(f))) bad(8) = bad(8) + 1_I8P
   enddo
   call ruth_maxwell_riemann(0_I4P, eps, mu, c, d, qL, qR, f)
   if (.not.all(ieee_is_nan(f))) bad(8) = bad(8) + 1_I8P
   endsubroutine branches

   subroutine record(k, e, tol)
   !< Record the error `e` of check `k` against its tolerance.
   integer(I4P), intent(in) :: k   !< Check.
   real(R_P),    intent(in) :: e   !< Error.
   real(R_P),    intent(in) :: tol !< Tolerance.

   worst(k) = max(worst(k), e)
   if (.not.(e <= tol)) bad(k) = bad(k) + 1_I8P
   endsubroutine record
endprogram ruth_test_maxwell
