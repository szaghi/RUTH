!< RUTH test: the Euler system layer is an eigensystem of the flux it computes (plan #1, step 2.2).
program ruth_test_euler_system
!< RUTH test: the Euler system layer is an eigensystem of the flux it computes (plan #1, step 2.2).
!<
!< On 10,000 random admissible states, in the three directions and for every width FLUME uses (nv = 5, 6, 9, 10):
!<
!< * `L R = I`, each entry within TOL_EIGEN of the magnitude of its summands `sum_v |l_kv r_vj|`;
!< * `L F(q) = Lambda L q` (the flux is homogeneous of degree one, `F = A q`, and `L A = Lambda L`), each component
!<   within TOL_EIGEN of the magnitude of its summands;
!< * `R Lambda L` equals the Jacobian of the flux by central differences, within TOL_JACOBIAN of its largest entry.
!<
!< At each width, every instance of the width (`ruth_euler_<routine>_nv<width>`, szaghi/adam#167 step 0.1) returns bit
!< for bit what its run-time twin returns on the same inputs, so the properties checked on the run-time routines hold
!< for the instances too, in both precisions. The bitwise comparison with FLUME's routines is
!< `ruth_test_adam_euler_system` (R8P only).
use penf,                 only : I4P, I8P, R8P
use ruth,                 only : RUTH_IA_P, RUTH_IA_R, RUTH_IA_U, RUTH_IA_V, RUTH_IA_W, RUTH_NV_EULER, RUTH_NV_MAX,   &
                                 R_P, ruth_euler_conservative_to_auxiliary, ruth_euler_eigenvalues,                   &
                                 ruth_euler_eigenvectors, ruth_euler_flux, ruth_euler_primitive_to_conservative,      &
                                 ruth_euler_roe_average
use ruth,                 only : ruth_euler_conservative_to_auxiliary_nv5, ruth_euler_eigenvalues_nv5,             &
                                 ruth_euler_eigenvectors_nv5, ruth_euler_flux_nv5, ruth_euler_roe_average_nv5,          &
                                 ruth_euler_primitive_to_conservative_nv5
use ruth,                 only : ruth_euler_conservative_to_auxiliary_nv6, ruth_euler_eigenvalues_nv6,             &
                                 ruth_euler_eigenvectors_nv6, ruth_euler_flux_nv6, ruth_euler_roe_average_nv6,          &
                                 ruth_euler_primitive_to_conservative_nv6
use ruth,                 only : ruth_euler_conservative_to_auxiliary_nv9, ruth_euler_eigenvalues_nv9,             &
                                 ruth_euler_eigenvectors_nv9, ruth_euler_flux_nv9, ruth_euler_roe_average_nv9,          &
                                 ruth_euler_primitive_to_conservative_nv9
use ruth,                 only : ruth_euler_conservative_to_auxiliary_nv10, ruth_euler_eigenvalues_nv10,             &
                                 ruth_euler_eigenvectors_nv10, ruth_euler_flux_nv10, ruth_euler_roe_average_nv10,          &
                                 ruth_euler_primitive_to_conservative_nv10
use ruth_test_parameters, only : TOL_EIGEN, TOL_JACOBIAN
implicit none

integer(I4P), parameter :: N_STATES = 10000_I4P            !< Random states per width.
integer(I4P), parameter :: WIDTHS(4) = [5_I4P, 6_I4P, 9_I4P, 10_I4P] !< FLUME's widths.
real(R_P),    parameter :: GAMMA = 1.4_R_P                 !< Specific heats ratio.
real(R_P)               :: worst_identity                  !< Largest relative error of L R = I.
real(R_P)               :: worst_flux                      !< Largest relative error of L F = Lambda L q.
real(R_P)               :: worst_jacobian                  !< Largest relative error of the Jacobian.
integer(I4P)            :: failures                        !< Checks beyond their tolerance.
integer,      parameter :: IK = merge(I8P, I4P, R_P == R8P) !< The integer kind of R_P's size, for bitwise comparisons.
integer(I8P)            :: twin_values                     !< Values of the instances compared with their twins.
integer(I8P)            :: twin_differing                  !< Of those, the values that differ bitwise.
integer(I4P)            :: checks                          !< Checks made.
integer(I4P)            :: w                               !< Counter.

worst_identity = 0._R_P
worst_flux = 0._R_P
worst_jacobian = 0._R_P
failures = 0_I4P
checks = 0_I4P
twin_values = 0_I8P
twin_differing = 0_I8P
do w=1, size(WIDTHS)
   call check_width(nv=WIDTHS(w))
   call check_twins(nv=WIDTHS(w))
enddo
print '(A,3ES10.2)', '# largest relative errors (L R = I, L F = Lambda L q, Jacobian): ', worst_identity, worst_flux, &
                     worst_jacobian
print '(A,I0,A,I0)', '# instances against their run-time twins: values ', twin_values, ', differing bitwise ', &
                     twin_differing
if (twin_differing > 0_I8P) then
   print '(A)', 'ruth_test_euler_system: an instance differs from its run-time twin'
   error stop 1
endif
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_test_euler_system: ', failures, ' of ', checks, ' checks failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_euler_system: ok (', checks, ' checks)'

contains
   subroutine random_state(nv, q)
   !< A random admissible state: density and pressure log-uniform in [0.1, 10], velocity components in [-2, 2],
   !< specific advected components in [0.1, 1].
   integer(I4P), intent(in)  :: nv    !< Conservative variables.
   real(R_P),    intent(out) :: q(nv) !< Conservative variables.
   real(R_P)                 :: x(5 + RUTH_NV_MAX) !< Uniform deviates.

   call random_number(x)
   call ruth_euler_primitive_to_conservative(nv=nv, gamma=GAMMA, r=10._R_P**(2._R_P * x(1) - 1._R_P),         &
                                             u=4._R_P * x(2) - 2._R_P, v=4._R_P * x(3) - 2._R_P,              &
                                             w=4._R_P * x(4) - 2._R_P, p=10._R_P**(2._R_P * x(5) - 1._R_P), q=q)
   if (nv > RUTH_NV_EULER) q(RUTH_NV_EULER+1:nv) = q(1) * (0.1_R_P + 0.9_R_P * x(6:nv))
   endsubroutine random_state

   subroutine flux_of(nv, d, q, f)
   !< The physical flux of a conservative state.
   integer(I4P), intent(in)  :: nv    !< Conservative variables.
   integer(I4P), intent(in)  :: d     !< Direction.
   real(R_P),    intent(in)  :: q(nv) !< Conservative variables.
   real(R_P),    intent(out) :: f(nv) !< Physical flux.
   real(R_P)                 :: qa(nv+3) !< Auxiliary variables.

   call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=GAMMA, R=1._R_P, q=q, qa=qa)
   call ruth_euler_flux(nv=nv, d=d, q=q, qa=qa, f=f)
   endsubroutine flux_of

   subroutine record(error, tolerance, worst)
   !< Count one check of a relative error against its tolerance (a NaN fails).
   real(R_P), intent(in)    :: error     !< Relative error.
   real(R_P), intent(in)    :: tolerance !< Tolerance.
   real(R_P), intent(inout) :: worst     !< Largest error so far.

   checks = checks + 1_I4P
   if (.not.(error <= tolerance)) failures = failures + 1_I4P
   if (.not.(error <= worst)) worst = error ! a NaN error becomes the worst
   endsubroutine record

   subroutine check_width(nv)
   !< The three properties on N_STATES random states of width `nv`, in the three directions.
   integer(I4P), intent(in) :: nv                           !< Conservative variables.
   real(R_P)                :: q(nv), qa(nv+3), f(nv)       !< State, auxiliary variables, flux.
   real(R_P)                :: el(nv,nv), er(nv,nv)         !< Eigenvectors.
   real(R_P)                :: lambda(nv)                   !< Eigenvalues.
   real(R_P)                :: a(nv,nv), a_fd(nv,nv)        !< Jacobian, by the eigensystem and by differences.
   real(R_P)                :: qp(nv), qm(nv), fp(nv), fm(nv) !< Perturbed states and their fluxes.
   real(R_P)                :: h                            !< Difference step.
   real(R_P)                :: error, scale                 !< Relative error, its scale.
   integer(I4P)             :: d, j, k, n                   !< Counters.

   do n=1, N_STATES
      call random_state(nv=nv, q=q)
      call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=GAMMA, R=1._R_P, q=q, qa=qa)
      do d=1, 3
         call ruth_euler_eigenvectors(nv=nv, gamma=GAMMA, d=d, qa=qa, el=el, er=er)
         call ruth_euler_eigenvalues(nv=nv, d=d, qa=qa, lambda=lambda)
         call ruth_euler_flux(nv=nv, d=d, q=q, qa=qa, f=f)
         ! L R = I
         error = 0._R_P
         do j=1, nv
            do k=1, nv
               scale = sum(abs(el(k,:) * er(:,j)))
               if (scale > 0._R_P) then
                  error = max(error, abs(sum(el(k,:) * er(:,j)) - merge(1._R_P, 0._R_P, j == k)) / scale)
               elseif (j == k) then ! no summand: the entry is exactly 0, which is right only off the diagonal
                  error = huge(1._R_P)
               endif
            enddo
         enddo
         call record(error=error, tolerance=TOL_EIGEN, worst=worst_identity)
         ! L F(q) = Lambda L q
         error = 0._R_P
         do k=1, nv
            scale = sum(abs(el(k,:) * f)) + abs(lambda(k)) * sum(abs(el(k,:) * q))
            if (scale > 0._R_P) error = max(error, abs(sum(el(k,:) * f) - lambda(k) * sum(el(k,:) * q)) / scale)
         enddo
         call record(error=error, tolerance=TOL_EIGEN, worst=worst_flux)
         ! R Lambda L against central differences of F(q)
         do j=1, nv
            do k=1, nv
               a(k,j) = sum(er(k,:) * lambda * el(:,j))
            enddo
         enddo
         do j=1, nv
            h = epsilon(1._R_P)**(1._R_P / 3._R_P) * max(abs(q(j)), 1._R_P)
            qp = q ; qp(j) = q(j) + h
            qm = q ; qm(j) = q(j) - h
            call flux_of(nv=nv, d=d, q=qp, f=fp)
            call flux_of(nv=nv, d=d, q=qm, f=fm)
            a_fd(:,j) = (fp - fm) / (qp(j) - qm(j))
         enddo
         call record(error=maxval(abs(a - a_fd)) / maxval(abs(a)), tolerance=TOL_JACOBIAN, worst=worst_jacobian)
      enddo
   enddo
   endsubroutine check_width

   subroutine check_twins(nv)
   !< Every instance of the width against its run-time twin, bit for bit, on N_STATES random pairs, three directions.
   integer(I4P), intent(in) :: nv                                              !< Conservative variables.
   real(R_P)                :: qL(nv), qR(nv), q(nv), qaL(nv+3), qaR(nv+3), roe(nv+3) !< States, Roe average.
   real(R_P)                :: f(nv), lambda(nv), el(nv,nv), er(nv,nv), elr(nv,nv), err(nv,nv) !< Run-time values.
   real(R_P)                :: qi(nv), qai(nv+3), roei(nv+3), fi(nv), lambdai(nv) !< Values of the instances.
   real(R_P)                :: eli(nv,nv), eri(nv,nv), elri(nv,nv), erri(nv,nv) !< Eigenvectors of the instances.
   real(R_P)                :: r, u, v, ww, p                                  !< Primitive variables.
   integer(I4P)             :: d, n                                            !< Counters.

   do n=1, N_STATES
      call random_state(nv=nv, q=qL)
      call random_state(nv=nv, q=qR)
      call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=GAMMA, R=1._R_P, q=qL, qa=qaL)
      call ruth_euler_conservative_to_auxiliary(nv=nv, gamma=GAMMA, R=1._R_P, q=qR, qa=qaR)
      call ruth_euler_roe_average(nv=nv, gamma=GAMMA, qaL=qaL, qaR=qaR, roe=roe)
      r = qaL(RUTH_IA_R) ; u = qaL(RUTH_IA_U) ; v = qaL(RUTH_IA_V) ; ww = qaL(RUTH_IA_W) ; p = qaL(RUTH_IA_P)
      q = qL ! the advected components are the caller's: both forms leave them as they are
      qi = qL
      call ruth_euler_primitive_to_conservative(nv=nv, gamma=GAMMA, r=r, u=u, v=v, w=ww, p=p, q=q)
      select case(nv)
      case(5)
         call ruth_euler_conservative_to_auxiliary_nv5(gamma=GAMMA, R=1._R_P, q=qL, qa=qai)
         call ruth_euler_roe_average_nv5(gamma=GAMMA, qaL=qaL, qaR=qaR, roe=roei)
         call ruth_euler_primitive_to_conservative_nv5(gamma=GAMMA, r=r, u=u, v=v, w=ww, p=p, q=qi)
      case(6)
         call ruth_euler_conservative_to_auxiliary_nv6(gamma=GAMMA, R=1._R_P, q=qL, qa=qai)
         call ruth_euler_roe_average_nv6(gamma=GAMMA, qaL=qaL, qaR=qaR, roe=roei)
         call ruth_euler_primitive_to_conservative_nv6(gamma=GAMMA, r=r, u=u, v=v, w=ww, p=p, q=qi)
      case(9)
         call ruth_euler_conservative_to_auxiliary_nv9(gamma=GAMMA, R=1._R_P, q=qL, qa=qai)
         call ruth_euler_roe_average_nv9(gamma=GAMMA, qaL=qaL, qaR=qaR, roe=roei)
         call ruth_euler_primitive_to_conservative_nv9(gamma=GAMMA, r=r, u=u, v=v, w=ww, p=p, q=qi)
      case(10)
         call ruth_euler_conservative_to_auxiliary_nv10(gamma=GAMMA, R=1._R_P, q=qL, qa=qai)
         call ruth_euler_roe_average_nv10(gamma=GAMMA, qaL=qaL, qaR=qaR, roe=roei)
         call ruth_euler_primitive_to_conservative_nv10(gamma=GAMMA, r=r, u=u, v=v, w=ww, p=p, q=qi)
      endselect
      call same(nv+3, qai, qaL)
      call same(nv+3, roei, roe)
      call same(nv, qi, q)
      do d=1, 3
         call ruth_euler_flux(nv=nv, d=d, q=qL, qa=qaL, f=f)
         call ruth_euler_eigenvalues(nv=nv, d=d, qa=qaL, lambda=lambda)
         call ruth_euler_eigenvectors(nv=nv, gamma=GAMMA, d=d, qa=qaL, el=el, er=er)
         call ruth_euler_eigenvectors(nv=nv, gamma=GAMMA, d=d, qa=roe, el=elr, er=err)
         select case(nv)
         case(5)
            call ruth_euler_flux_nv5(d=d, q=qL, qa=qaL, f=fi)
            call ruth_euler_eigenvalues_nv5(d=d, qa=qaL, lambda=lambdai)
            call ruth_euler_eigenvectors_nv5(gamma=GAMMA, d=d, qa=qaL, el=eli, er=eri)
            call ruth_euler_eigenvectors_nv5(gamma=GAMMA, d=d, qa=roe, el=elri, er=erri)
         case(6)
            call ruth_euler_flux_nv6(d=d, q=qL, qa=qaL, f=fi)
            call ruth_euler_eigenvalues_nv6(d=d, qa=qaL, lambda=lambdai)
            call ruth_euler_eigenvectors_nv6(gamma=GAMMA, d=d, qa=qaL, el=eli, er=eri)
            call ruth_euler_eigenvectors_nv6(gamma=GAMMA, d=d, qa=roe, el=elri, er=erri)
         case(9)
            call ruth_euler_flux_nv9(d=d, q=qL, qa=qaL, f=fi)
            call ruth_euler_eigenvalues_nv9(d=d, qa=qaL, lambda=lambdai)
            call ruth_euler_eigenvectors_nv9(gamma=GAMMA, d=d, qa=qaL, el=eli, er=eri)
            call ruth_euler_eigenvectors_nv9(gamma=GAMMA, d=d, qa=roe, el=elri, er=erri)
         case(10)
            call ruth_euler_flux_nv10(d=d, q=qL, qa=qaL, f=fi)
            call ruth_euler_eigenvalues_nv10(d=d, qa=qaL, lambda=lambdai)
            call ruth_euler_eigenvectors_nv10(gamma=GAMMA, d=d, qa=qaL, el=eli, er=eri)
            call ruth_euler_eigenvectors_nv10(gamma=GAMMA, d=d, qa=roe, el=elri, er=erri)
         endselect
         call same(nv, fi, f)
         call same(nv, lambdai, lambda)
         call same(nv*nv, eli, el)
         call same(nv*nv, eri, er)
         call same(nv*nv, elri, elr)
         call same(nv*nv, erri, err)
      enddo
   enddo
   endsubroutine check_twins

   subroutine same(n, a, b)
   !< Count the values of `a` that differ bitwise from those of `b`.
   integer(I4P), intent(in) :: n    !< Values.
   real(R_P),    intent(in) :: a(n) !< Values of an instance.
   real(R_P),    intent(in) :: b(n) !< Values of its run-time twin.
   integer(I4P)             :: k    !< Counter.

   do k=1, n
      twin_values = twin_values + 1_I8P
      if (transfer(a(k), 0_IK) /= transfer(b(k), 0_IK)) twin_differing = twin_differing + 1_I8P
   enddo
   endsubroutine same
endprogram ruth_test_euler_system
