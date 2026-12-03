!< RUTH test: the Euler system layer is FLUME's, bit for bit (plan #1, step 2.2; decision D2).
program ruth_test_adam_euler_system
!< RUTH test: the Euler system layer is FLUME's, bit for bit (plan #1, step 2.2; decision D2).
!<
!< On 10,000 random pairs of admissible states, for each width FLUME instantiates (5, 6, 9, 10) and in the three
!< directions, every value RUTH's routines return is compared bit for bit with the frozen FLUME routine of that width:
!< conversions both ways, physical flux, eigenvalues, eigenvectors at a state and at the Roe average, the Roe average.
!< Both forms are compared: the routines with the width a dummy (`ruth_euler_<routine>(nv, ...)`) and the instances of
!< the width (`ruth_euler_<routine>_nv<width>`, szaghi/adam#167 step 0.1), the latter called with FLUME's keywords, as
!< FLUME calls them once it imports them under its own names.
!< Uses the frozen copies: FoBiS-only, R8P modes only.
use adam_flume_euler_library,       only : f5_c2a=>conservative_to_auxiliary, f5_p2c=>primitive_to_conservative,      &
                                           f5_flux=>compute_flux, f5_eval=>compute_eigenvalues,                     &
                                           f5_evec=>compute_eigenvectors, f5_roe=>compute_roe_average
use adam_flume_euler_de_library,    only : f6_c2a=>conservative_to_auxiliary, f6_p2c=>primitive_to_conservative,      &
                                           f6_flux=>compute_flux, f6_eval=>compute_eigenvalues,                     &
                                           f6_evec=>compute_eigenvectors, f6_roe=>compute_roe_average
use adam_flume_euler_ps_library,    only : f9_c2a=>conservative_to_auxiliary, f9_p2c=>primitive_to_conservative,      &
                                           f9_flux=>compute_flux, f9_eval=>compute_eigenvalues,                     &
                                           f9_evec=>compute_eigenvectors, f9_roe=>compute_roe_average
use adam_flume_euler_de_ps_library, only : f10_c2a=>conservative_to_auxiliary, f10_p2c=>primitive_to_conservative,    &
                                           f10_flux=>compute_flux, f10_eval=>compute_eigenvalues,                   &
                                           f10_evec=>compute_eigenvectors, f10_roe=>compute_roe_average
use penf,                           only : I4P, I8P, R8P
use ruth,                           only : ruth_euler_conservative_to_auxiliary, ruth_euler_eigenvalues,              &
                                           ruth_euler_eigenvectors, ruth_euler_flux,                                &
                                           ruth_euler_primitive_to_conservative, ruth_euler_roe_average, &
                                           ruth_euler_conservative_to_auxiliary_nv5, ruth_euler_eigenvalues_nv5, &
                                           ruth_euler_eigenvectors_nv5, ruth_euler_flux_nv5, &
                                           ruth_euler_primitive_to_conservative_nv5, ruth_euler_roe_average_nv5, &
                                           ruth_euler_conservative_to_auxiliary_nv6, ruth_euler_eigenvalues_nv6, &
                                           ruth_euler_eigenvectors_nv6, ruth_euler_flux_nv6, &
                                           ruth_euler_primitive_to_conservative_nv6, ruth_euler_roe_average_nv6, &
                                           ruth_euler_conservative_to_auxiliary_nv9, ruth_euler_eigenvalues_nv9, &
                                           ruth_euler_eigenvectors_nv9, ruth_euler_flux_nv9, &
                                           ruth_euler_primitive_to_conservative_nv9, ruth_euler_roe_average_nv9, &
                                           ruth_euler_conservative_to_auxiliary_nv10, ruth_euler_eigenvalues_nv10, &
                                           ruth_euler_eigenvectors_nv10, ruth_euler_flux_nv10, &
                                           ruth_euler_primitive_to_conservative_nv10, ruth_euler_roe_average_nv10
use ruth_test_random,     only : ruth_test_seed
implicit none

integer(I4P), parameter :: N_STATES = 10000_I4P !< Random pairs per width.
real(R8P),    parameter :: GAMMA = 1.4_R8P      !< Specific heats ratio.
real(R8P),    parameter :: R_GAS = 287.05_R8P   !< Gas constant (the temperature).
integer(I8P)            :: compared             !< Values compared.
integer(I8P)            :: differing            !< Values that differ bitwise.

call ruth_test_seed('ruth_test_adam_euler_system')
compared = 0_I8P
differing = 0_I8P
call width_5
call width_6
call width_9
call width_10
if (differing > 0_I8P) then
   print '(A,I0,A,I0,A)', 'ruth_test_adam_euler_system: ', differing, ' of ', compared, ' values differ bitwise'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_adam_euler_system: ok (0 of ', compared, ' values differ bitwise)'

contains
   subroutine compare(label, a, b)
   !< Count the values of `a` and `b` that differ bitwise.
   character(*), intent(in) :: label !< What is compared.
   real(R8P),    intent(in) :: a(:)  !< RUTH's values.
   real(R8P),    intent(in) :: b(:)  !< FLUME's values.
   integer(I4P)             :: i     !< Counter.
   integer(I8P)             :: before !< Differing values before this comparison.

   before = differing
   do i=1, size(a)
      compared = compared + 1_I8P
      if (transfer(a(i), 0_I8P) /= transfer(b(i), 0_I8P)) differing = differing + 1_I8P
   enddo
   if (differing > before .and. before < 10_I8P) print '(A,A,I0,A)', label, ': ', differing - before, ' values differ'
   endsubroutine compare

   subroutine primitives(x, r, u, p)
   !< A random admissible primitive state from deviates.
   real(R8P), intent(in)  :: x(5)  !< Uniform deviates.
   real(R8P), intent(out) :: r     !< Density.
   real(R8P), intent(out) :: u(3)  !< Velocity.
   real(R8P), intent(out) :: p     !< Pressure.

   r = 10._R8P**(2._R8P * x(1) - 1._R8P)
   u = 4._R8P * x(2:4) - 2._R8P
   p = 10._R8P**(2._R8P * x(5) - 1._R8P)
   endsubroutine primitives

   subroutine width_5
   !< Width 5: the Euler model.
   integer(I4P), parameter :: NV = 5_I4P !< Conservative variables.
   real(R8P) :: x(2*NV), r, u(3), p                           !< Deviates, primitives.
   real(R8P) :: qL(NV), qR(NV), qf(NV)                        !< States.
   real(R8P) :: qaL(NV+3), qaR(NV+3), qfa(NV+3), roe(NV+3), roef(NV+3) !< Auxiliary states, Roe averages.
   real(R8P) :: f(NV), ff(NV), lambda(NV), lambdaf(NV)        !< Fluxes, eigenvalues.
   real(R8P) :: el(NV,NV), er(NV,NV), elf(NV,NV), erf(NV,NV)  !< Eigenvectors.
   real(R8P) :: qi(NV), qai(NV+3), roei(NV+3), fi(NV), lambdai(NV) !< Values of RUTH's instances of the width.
   real(R8P) :: eli(NV,NV), eri(NV,NV)                        !< Eigenvectors of RUTH's instances of the width.
   integer(I4P) :: d, n                                       !< Counters.

   do n=1, N_STATES
      call random_number(x)
      call primitives(x(1:5), r, u, p)
      call ruth_euler_primitive_to_conservative(NV, GAMMA, r, u(1), u(2), u(3), p, qL)
      call f5_p2c(GAMMA, r, u(1), u(2), u(3), p, qf) ; call compare('p2c', qL(1:5), qf(1:5))
      call ruth_euler_primitive_to_conservative_nv5(gamma=GAMMA, r=r, u=u(1), v=u(2), w=u(3), p=p, q=qi)
      call compare('p2c nv5', qi(1:5), qf(1:5))
      if (NV > 5) qL(6:NV) = r * (0.1_R8P + 0.9_R8P * x(6:NV))
      call primitives(x(NV+1:NV+5), r, u, p)
      call ruth_euler_primitive_to_conservative(NV, GAMMA, r, u(1), u(2), u(3), p, qR)
      if (NV > 5) qR(6:NV) = r * (0.1_R8P + 0.9_R8P * x(NV+6:2*NV))
      call ruth_euler_conservative_to_auxiliary(NV, GAMMA, R_GAS, qL, qaL)
      call f5_c2a(GAMMA, R_GAS, qL, qfa) ; call compare('c2a', qaL, qfa)
      call ruth_euler_conservative_to_auxiliary_nv5(gamma=GAMMA, R=R_GAS, q=qL, qa=qai)
      call compare('c2a nv5', qai, qfa)
      call ruth_euler_conservative_to_auxiliary(NV, GAMMA, R_GAS, qR, qaR)
      call ruth_euler_roe_average(NV, GAMMA, qaL, qaR, roe)
      call f5_roe(GAMMA, qaL, qaR, roef) ; call compare('roe', roe, roef)
      call ruth_euler_roe_average_nv5(gamma=GAMMA, qaL=qaL, qaR=qaR, roe=roei)
      call compare('roe nv5', roei, roef)
      do d=1, 3
         call ruth_euler_flux(NV, d, qL, qaL, f)
         call f5_flux(d, qL, qaL, ff) ; call compare('flux', f, ff)
         call ruth_euler_flux_nv5(d=d, q=qL, qa=qaL, f=fi) ; call compare('flux nv5', fi, ff)
         call ruth_euler_eigenvalues(NV, d, qaL, lambda)
         call f5_eval(d, qaL, lambdaf) ; call compare('eigenvalues', lambda, lambdaf)
         call ruth_euler_eigenvalues_nv5(d=d, qa=qaL, lambda=lambdai)
         call compare('eigenvalues nv5', lambdai, lambdaf)
         call ruth_euler_eigenvectors(NV, GAMMA, d, qaL, el, er)
         call f5_evec(GAMMA, d, qaL, elf, erf)
         call compare('el', reshape(el, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er', reshape(er, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors_nv5(gamma=GAMMA, d=d, qa=qaL, el=eli, er=eri)
         call compare('el nv5', reshape(eli, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er nv5', reshape(eri, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors(NV, GAMMA, d, roe, el, er)
         call f5_evec(GAMMA, d, roe, elf, erf)
         call compare('el(roe)', reshape(el, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er(roe)', reshape(er, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors_nv5(gamma=GAMMA, d=d, qa=roe, el=eli, er=eri)
         call compare('el(roe) nv5', reshape(eli, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er(roe) nv5', reshape(eri, [NV*NV]), reshape(erf, [NV*NV]))
      enddo
   enddo
   endsubroutine width_5

   subroutine width_6
   !< Width 6: Euler with dual energy.
   integer(I4P), parameter :: NV = 6_I4P !< Conservative variables.
   real(R8P) :: x(2*NV), r, u(3), p                           !< Deviates, primitives.
   real(R8P) :: qL(NV), qR(NV), qf(NV)                        !< States.
   real(R8P) :: qaL(NV+3), qaR(NV+3), qfa(NV+3), roe(NV+3), roef(NV+3) !< Auxiliary states, Roe averages.
   real(R8P) :: f(NV), ff(NV), lambda(NV), lambdaf(NV)        !< Fluxes, eigenvalues.
   real(R8P) :: el(NV,NV), er(NV,NV), elf(NV,NV), erf(NV,NV)  !< Eigenvectors.
   real(R8P) :: qi(NV), qai(NV+3), roei(NV+3), fi(NV), lambdai(NV) !< Values of RUTH's instances of the width.
   real(R8P) :: eli(NV,NV), eri(NV,NV)                        !< Eigenvectors of RUTH's instances of the width.
   integer(I4P) :: d, n                                       !< Counters.

   do n=1, N_STATES
      call random_number(x)
      call primitives(x(1:5), r, u, p)
      call ruth_euler_primitive_to_conservative(NV, GAMMA, r, u(1), u(2), u(3), p, qL)
      call f6_p2c(GAMMA, r, u(1), u(2), u(3), p, qf) ; call compare('p2c', qL(1:5), qf(1:5))
      call ruth_euler_primitive_to_conservative_nv6(gamma=GAMMA, r=r, u=u(1), v=u(2), w=u(3), p=p, q=qi)
      call compare('p2c nv6', qi(1:5), qf(1:5))
      qL(6:NV) = r * (0.1_R8P + 0.9_R8P * x(6:NV))
      call primitives(x(NV+1:NV+5), r, u, p)
      call ruth_euler_primitive_to_conservative(NV, GAMMA, r, u(1), u(2), u(3), p, qR)
      qR(6:NV) = r * (0.1_R8P + 0.9_R8P * x(NV+6:2*NV))
      call ruth_euler_conservative_to_auxiliary(NV, GAMMA, R_GAS, qL, qaL)
      call f6_c2a(GAMMA, R_GAS, qL, qfa) ; call compare('c2a', qaL, qfa)
      call ruth_euler_conservative_to_auxiliary_nv6(gamma=GAMMA, R=R_GAS, q=qL, qa=qai)
      call compare('c2a nv6', qai, qfa)
      call ruth_euler_conservative_to_auxiliary(NV, GAMMA, R_GAS, qR, qaR)
      call ruth_euler_roe_average(NV, GAMMA, qaL, qaR, roe)
      call f6_roe(GAMMA, qaL, qaR, roef) ; call compare('roe', roe, roef)
      call ruth_euler_roe_average_nv6(gamma=GAMMA, qaL=qaL, qaR=qaR, roe=roei)
      call compare('roe nv6', roei, roef)
      do d=1, 3
         call ruth_euler_flux(NV, d, qL, qaL, f)
         call f6_flux(d, qL, qaL, ff) ; call compare('flux', f, ff)
         call ruth_euler_flux_nv6(d=d, q=qL, qa=qaL, f=fi) ; call compare('flux nv6', fi, ff)
         call ruth_euler_eigenvalues(NV, d, qaL, lambda)
         call f6_eval(d, qaL, lambdaf) ; call compare('eigenvalues', lambda, lambdaf)
         call ruth_euler_eigenvalues_nv6(d=d, qa=qaL, lambda=lambdai)
         call compare('eigenvalues nv6', lambdai, lambdaf)
         call ruth_euler_eigenvectors(NV, GAMMA, d, qaL, el, er)
         call f6_evec(GAMMA, d, qaL, elf, erf)
         call compare('el', reshape(el, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er', reshape(er, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors_nv6(gamma=GAMMA, d=d, qa=qaL, el=eli, er=eri)
         call compare('el nv6', reshape(eli, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er nv6', reshape(eri, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors(NV, GAMMA, d, roe, el, er)
         call f6_evec(GAMMA, d, roe, elf, erf)
         call compare('el(roe)', reshape(el, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er(roe)', reshape(er, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors_nv6(gamma=GAMMA, d=d, qa=roe, el=eli, er=eri)
         call compare('el(roe) nv6', reshape(eli, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er(roe) nv6', reshape(eri, [NV*NV]), reshape(erf, [NV*NV]))
      enddo
   enddo
   endsubroutine width_6

   subroutine width_9
   !< Width 9: Euler with four passive scalars.
   integer(I4P), parameter :: NV = 9_I4P !< Conservative variables.
   real(R8P) :: x(2*NV), r, u(3), p                           !< Deviates, primitives.
   real(R8P) :: qL(NV), qR(NV), qf(NV)                        !< States.
   real(R8P) :: qaL(NV+3), qaR(NV+3), qfa(NV+3), roe(NV+3), roef(NV+3) !< Auxiliary states, Roe averages.
   real(R8P) :: f(NV), ff(NV), lambda(NV), lambdaf(NV)        !< Fluxes, eigenvalues.
   real(R8P) :: el(NV,NV), er(NV,NV), elf(NV,NV), erf(NV,NV)  !< Eigenvectors.
   real(R8P) :: qi(NV), qai(NV+3), roei(NV+3), fi(NV), lambdai(NV) !< Values of RUTH's instances of the width.
   real(R8P) :: eli(NV,NV), eri(NV,NV)                        !< Eigenvectors of RUTH's instances of the width.
   integer(I4P) :: d, n                                       !< Counters.

   do n=1, N_STATES
      call random_number(x)
      call primitives(x(1:5), r, u, p)
      call ruth_euler_primitive_to_conservative(NV, GAMMA, r, u(1), u(2), u(3), p, qL)
      call f9_p2c(GAMMA, r, u(1), u(2), u(3), p, qf) ; call compare('p2c', qL(1:5), qf(1:5))
      call ruth_euler_primitive_to_conservative_nv9(gamma=GAMMA, r=r, u=u(1), v=u(2), w=u(3), p=p, q=qi)
      call compare('p2c nv9', qi(1:5), qf(1:5))
      qL(6:NV) = r * (0.1_R8P + 0.9_R8P * x(6:NV))
      call primitives(x(NV+1:NV+5), r, u, p)
      call ruth_euler_primitive_to_conservative(NV, GAMMA, r, u(1), u(2), u(3), p, qR)
      qR(6:NV) = r * (0.1_R8P + 0.9_R8P * x(NV+6:2*NV))
      call ruth_euler_conservative_to_auxiliary(NV, GAMMA, R_GAS, qL, qaL)
      call f9_c2a(GAMMA, R_GAS, qL, qfa) ; call compare('c2a', qaL, qfa)
      call ruth_euler_conservative_to_auxiliary_nv9(gamma=GAMMA, R=R_GAS, q=qL, qa=qai)
      call compare('c2a nv9', qai, qfa)
      call ruth_euler_conservative_to_auxiliary(NV, GAMMA, R_GAS, qR, qaR)
      call ruth_euler_roe_average(NV, GAMMA, qaL, qaR, roe)
      call f9_roe(GAMMA, qaL, qaR, roef) ; call compare('roe', roe, roef)
      call ruth_euler_roe_average_nv9(gamma=GAMMA, qaL=qaL, qaR=qaR, roe=roei)
      call compare('roe nv9', roei, roef)
      do d=1, 3
         call ruth_euler_flux(NV, d, qL, qaL, f)
         call f9_flux(d, qL, qaL, ff) ; call compare('flux', f, ff)
         call ruth_euler_flux_nv9(d=d, q=qL, qa=qaL, f=fi) ; call compare('flux nv9', fi, ff)
         call ruth_euler_eigenvalues(NV, d, qaL, lambda)
         call f9_eval(d, qaL, lambdaf) ; call compare('eigenvalues', lambda, lambdaf)
         call ruth_euler_eigenvalues_nv9(d=d, qa=qaL, lambda=lambdai)
         call compare('eigenvalues nv9', lambdai, lambdaf)
         call ruth_euler_eigenvectors(NV, GAMMA, d, qaL, el, er)
         call f9_evec(GAMMA, d, qaL, elf, erf)
         call compare('el', reshape(el, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er', reshape(er, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors_nv9(gamma=GAMMA, d=d, qa=qaL, el=eli, er=eri)
         call compare('el nv9', reshape(eli, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er nv9', reshape(eri, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors(NV, GAMMA, d, roe, el, er)
         call f9_evec(GAMMA, d, roe, elf, erf)
         call compare('el(roe)', reshape(el, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er(roe)', reshape(er, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors_nv9(gamma=GAMMA, d=d, qa=roe, el=eli, er=eri)
         call compare('el(roe) nv9', reshape(eli, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er(roe) nv9', reshape(eri, [NV*NV]), reshape(erf, [NV*NV]))
      enddo
   enddo
   endsubroutine width_9

   subroutine width_10
   !< Width 10: Euler with dual energy and four passive scalars.
   integer(I4P), parameter :: NV = 10_I4P !< Conservative variables.
   real(R8P) :: x(2*NV), r, u(3), p                           !< Deviates, primitives.
   real(R8P) :: qL(NV), qR(NV), qf(NV)                        !< States.
   real(R8P) :: qaL(NV+3), qaR(NV+3), qfa(NV+3), roe(NV+3), roef(NV+3) !< Auxiliary states, Roe averages.
   real(R8P) :: f(NV), ff(NV), lambda(NV), lambdaf(NV)        !< Fluxes, eigenvalues.
   real(R8P) :: el(NV,NV), er(NV,NV), elf(NV,NV), erf(NV,NV)  !< Eigenvectors.
   real(R8P) :: qi(NV), qai(NV+3), roei(NV+3), fi(NV), lambdai(NV) !< Values of RUTH's instances of the width.
   real(R8P) :: eli(NV,NV), eri(NV,NV)                        !< Eigenvectors of RUTH's instances of the width.
   integer(I4P) :: d, n                                       !< Counters.

   do n=1, N_STATES
      call random_number(x)
      call primitives(x(1:5), r, u, p)
      call ruth_euler_primitive_to_conservative(NV, GAMMA, r, u(1), u(2), u(3), p, qL)
      call f10_p2c(GAMMA, r, u(1), u(2), u(3), p, qf) ; call compare('p2c', qL(1:5), qf(1:5))
      call ruth_euler_primitive_to_conservative_nv10(gamma=GAMMA, r=r, u=u(1), v=u(2), w=u(3), p=p, q=qi)
      call compare('p2c nv10', qi(1:5), qf(1:5))
      qL(6:NV) = r * (0.1_R8P + 0.9_R8P * x(6:NV))
      call primitives(x(NV+1:NV+5), r, u, p)
      call ruth_euler_primitive_to_conservative(NV, GAMMA, r, u(1), u(2), u(3), p, qR)
      qR(6:NV) = r * (0.1_R8P + 0.9_R8P * x(NV+6:2*NV))
      call ruth_euler_conservative_to_auxiliary(NV, GAMMA, R_GAS, qL, qaL)
      call f10_c2a(GAMMA, R_GAS, qL, qfa) ; call compare('c2a', qaL, qfa)
      call ruth_euler_conservative_to_auxiliary_nv10(gamma=GAMMA, R=R_GAS, q=qL, qa=qai)
      call compare('c2a nv10', qai, qfa)
      call ruth_euler_conservative_to_auxiliary(NV, GAMMA, R_GAS, qR, qaR)
      call ruth_euler_roe_average(NV, GAMMA, qaL, qaR, roe)
      call f10_roe(GAMMA, qaL, qaR, roef) ; call compare('roe', roe, roef)
      call ruth_euler_roe_average_nv10(gamma=GAMMA, qaL=qaL, qaR=qaR, roe=roei)
      call compare('roe nv10', roei, roef)
      do d=1, 3
         call ruth_euler_flux(NV, d, qL, qaL, f)
         call f10_flux(d, qL, qaL, ff) ; call compare('flux', f, ff)
         call ruth_euler_flux_nv10(d=d, q=qL, qa=qaL, f=fi) ; call compare('flux nv10', fi, ff)
         call ruth_euler_eigenvalues(NV, d, qaL, lambda)
         call f10_eval(d, qaL, lambdaf) ; call compare('eigenvalues', lambda, lambdaf)
         call ruth_euler_eigenvalues_nv10(d=d, qa=qaL, lambda=lambdai)
         call compare('eigenvalues nv10', lambdai, lambdaf)
         call ruth_euler_eigenvectors(NV, GAMMA, d, qaL, el, er)
         call f10_evec(GAMMA, d, qaL, elf, erf)
         call compare('el', reshape(el, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er', reshape(er, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors_nv10(gamma=GAMMA, d=d, qa=qaL, el=eli, er=eri)
         call compare('el nv10', reshape(eli, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er nv10', reshape(eri, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors(NV, GAMMA, d, roe, el, er)
         call f10_evec(GAMMA, d, roe, elf, erf)
         call compare('el(roe)', reshape(el, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er(roe)', reshape(er, [NV*NV]), reshape(erf, [NV*NV]))
         call ruth_euler_eigenvectors_nv10(gamma=GAMMA, d=d, qa=roe, el=eli, er=eri)
         call compare('el(roe) nv10', reshape(eli, [NV*NV]), reshape(elf, [NV*NV]))
         call compare('er(roe) nv10', reshape(eri, [NV*NV]), reshape(erf, [NV*NV]))
      enddo
   enddo
   endsubroutine width_10
endprogram ruth_test_adam_euler_system
