!< RUTH test: the Maxwell flux and LLF are ADAM's PRISM routines bit for bit (frozen at ADAM e47afa81; R8P, FoBiS-only).
program ruth_test_adam_maxwell
!< RUTH test: the Maxwell flux and LLF are ADAM's PRISM routines bit for bit (frozen at ADAM e47afa81; R8P, FoBiS-only).
!<
!< The reference is ADAM's `adam_prism_riemann_library` as frozen in `notes/adam-reference/prism/`. It does not compile
!< under `-std=f2018` unchanged (a unary minus after a `+`, an extension), so its flux and LLF routines are transcribed in
!< `src/tests/adam_open/ruth_test_prism_open.F90` with those terms parenthesised as the extension parses them, and
!< compiled with the frozen `adam_prism_parameters` (`EPS0`, `MU0`, byte for byte). On 1,000,000 random states and the
!< three directions:
!<
!< 1. `ruth_maxwell_flux(EPS0, MU0, ...)` against `compute_convective_fluxes_maxwell` (PRISM's dimensional model) and
!<    `ruth_maxwell_flux(1, 1, ...)` against `compute_convective_fluxes_maxwell_adim` (its adimensional model), the
!<    direction passed to ADAM as the unit vector `sir = e_d`: every value bit for bit, the null components `+0`;
!< 2. on 1,000,000 random pairs, `ruth_maxwell_llf` and the dispatcher's LLF, with `c = ruth_maxwell_light_speed(EPS0,
!<    MU0)`, against `compute_riemann_maxwell_llf` called **with** its optional `lmax` (without it ADAM's routine assigns
!<    an absent dummy), and that `lmax` against `c`: bit for bit.
!<
!< ADAM's HLL (`compute_riemann_maxwell_hll`) is **not** a reference, and RUTH's HLL is checked against Godunov's flux
!< instead (`ruth_test_maxwell`): its dissipation term is `lmax*lmin*(F4-F1)`, a jump of the fluxes where HLL has the
!< jump of the states `q4-q1`, so it is not HLL's flux; `lmax` and `lmin` are optional dummies assigned without
!< `present()`; and it is not in the module's public list, so nothing in ADAM ever called it.
use adam_prism_parameters,         only : EPS0, MU0
use ruth_test_prism_open,          only : compute_convective_fluxes_maxwell, compute_convective_fluxes_maxwell_adim, &
                                          compute_riemann_maxwell_llf
use penf,                          only : I4P, I8P, R8P
use ruth
use ruth_test_random,              only : ruth_test_seed
implicit none

integer(I4P), parameter :: N = 1000000_I4P !< States, and pairs.
real(R8P),    parameter :: CHI = 0._R8P    !< ADAM's cleaning speed coefficient (not read by these routines).
real(R8P)               :: qL(6), qR(6)    !< States.
real(R8P)               :: fa(6), fr(6)    !< ADAM's and RUTH's fluxes.
real(R8P)               :: sir(3)          !< ADAM's direction.
real(R8P)               :: c, lmax         !< RUTH's light speed, ADAM's LLF speed.
real(R8P)               :: x(12)           !< Deviates.
integer(I8P)            :: compared(3)     !< Values compared: flux, adimensional flux, LLF.
integer(I8P)            :: differing(3)    !< Values differing bitwise.
integer(I8P)            :: null_zero       !< Null flux components that are not +0 in RUTH's flux.
integer(I4P)            :: i, d            !< Counters.

call ruth_test_seed('ruth_test_adam_maxwell')
compared = 0_I8P
differing = 0_I8P
null_zero = 0_I8P
c = ruth_maxwell_light_speed(eps=EPS0, mu=MU0)
do i=1, N
   call random_number(x)
   call state(EPS0, MU0, x(1:6), qL)
   call state(1._R8P, 1._R8P, x(7:12), qR)
   do d=1, 3
      sir = 0._R8P
      sir(d) = 1._R8P
      ! 1. the physical flux, dimensional (PRISM's EPS0, MU0) and adimensional
      fa = 0._R8P
      call compute_convective_fluxes_maxwell(sir=sir, q=qL, f=fa, chi=CHI)
      call ruth_maxwell_flux(eps=EPS0, mu=MU0, d=d, q=qL, f=fr)
      call tally(1, fa, fr)
      if (transfer(fr(RUTH_IM_DX+d-1), 0_I8P) /= 0_I8P .or. transfer(fr(RUTH_IM_BX+d-1), 0_I8P) /= 0_I8P) &
         null_zero = null_zero + 1_I8P
      fa = 0._R8P
      call compute_convective_fluxes_maxwell_adim(sir=sir, q=qR, f=fa, chi=CHI)
      call ruth_maxwell_flux(eps=1._R8P, mu=1._R8P, d=d, q=qR, f=fr)
      call tally(2, fa, fr)
   enddo
enddo
do i=1, N
   call random_number(x)
   call state(EPS0, MU0, x(1:6), qL)
   call state(EPS0, MU0, x(7:12), qR)
   do d=1, 3
      sir = 0._R8P
      sir(d) = 1._R8P
      ! 2. LLF, named and dispatched, with ADAM's lmax present
      fa = 0._R8P
      call compute_riemann_maxwell_llf(sir=sir, nv=6_I4P, q1=qL, q4=qR, chi=CHI, f=fa, lmax=lmax)
      call ruth_maxwell_llf(eps=EPS0, mu=MU0, c=c, d=d, qL=qL, qR=qR, f=fr)
      call tally(3, fa, fr)
      call ruth_maxwell_riemann(id=RUTH_MAXWELL_SOLVER_LLF, eps=EPS0, mu=MU0, c=c, d=d, qL=qL, qR=qR, f=fr)
      call tally(3, fa, fr)
      if (transfer(lmax, 0_I8P) /= transfer(c, 0_I8P)) differing(3) = differing(3) + 1_I8P
   enddo
enddo
print '(A,I0,A,I0)', '# flux (EPS0, MU0):       compared ', compared(1), ', differing bitwise ', differing(1)
print '(A,I0,A,I0)', '# flux (adimensional):    compared ', compared(2), ', differing bitwise ', differing(2)
print '(A,I0,A,I0)', '# LLF (named, dispatched): compared ', compared(3), ', differing bitwise ', differing(3)
print '(A,I0)',      '# null components not +0: ', null_zero
if (any(differing /= 0_I8P) .or. null_zero /= 0_I8P) error stop 'ruth_test_adam_maxwell: RUTH differs from ADAM'
print '(A,I0,A)', 'ruth_test_adam_maxwell: ok (', sum(compared), ' values, bitwise)'

contains
   subroutine state(eps, mu, x, q)
   !< A random state: `D = sqrt(eps) r`, `B = sqrt(mu) r` (equal electric and magnetic energies on average), `r` with
   !< random signs and magnitudes over four decades.
   real(R8P), intent(in)  :: eps, mu !< Permittivity, permeability.
   real(R8P), intent(in)  :: x(6)    !< Deviates.
   real(R8P), intent(out) :: q(6)    !< State.
   real(R8P)              :: r(6)    !< Normalised fields.

   r = sign(10._R8P**(4._R8P * x - 2._R8P), x - 0.5_R8P)
   q(1:3) = sqrt(eps) * r(1:3)
   q(4:6) = sqrt(mu) * r(4:6)
   endsubroutine state

   subroutine tally(k, fa, fr)
   !< Count the values compared and those differing bitwise in check `k`.
   integer(I4P), intent(in) :: k      !< Check.
   real(R8P),    intent(in) :: fa(6)  !< ADAM's.
   real(R8P),    intent(in) :: fr(6)  !< RUTH's.
   integer(I4P)             :: v      !< Counter.

   do v=1, 6
      compared(k) = compared(k) + 1_I8P
      if (transfer(fa(v), 0_I8P) /= transfer(fr(v), 0_I8P)) differing(k) = differing(k) + 1_I8P
   enddo
   endsubroutine tally
endprogram ruth_test_adam_maxwell
