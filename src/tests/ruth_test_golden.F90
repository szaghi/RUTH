!< RUTH test: the fluxes reproduce a golden file across compilers and releases (plan #1, step 3.4).
program ruth_test_golden
!< RUTH test: the fluxes reproduce a golden file across compilers and releases (plan #1, step 3.4).
!<
!< Deterministic inputs (Toro's five tests and 20 pairs from Park & Miller's generator, nv = 10, three directions),
!< four fluxes (LLF, HLL, HLLC, the exact solver's): each value must equal the one of `src/tests/golden/
!< ruth_golden_v1.txt` to TOL_GOLDEN of the largest component of its flux (1e-13 in R8P; the file is R8P). The file was
!< written once, by `ruth_test_golden --write` (gfortran 16.2, R8P, 2026-11-30), which refuses to overwrite it: a new
!< golden is a new file (`_v2`), never an edit. Run from the repository root.
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use penf,                 only : I4P, I8P, R8P
use ruth,                 only : R_P, ruth_euler_exact_flux, ruth_euler_hll, ruth_euler_hllc, ruth_euler_llf
use ruth_test_parameters, only : TOL_GOLDEN
implicit none

character(*), parameter :: GOLDEN = 'src/tests/golden/ruth_golden_v1.txt' !< The golden file.
integer(I4P), parameter :: NV = 10_I4P       !< Conservative variables.
integer(I4P), parameter :: NPAIRS = 25_I4P   !< Toro's five and 20 generated.
real(R_P),    parameter :: GAMMA = 1.4_R_P   !< Specific heats ratio.
real(R_P)               :: qL(NV,NPAIRS), qR(NV,NPAIRS), f(NV), g(NV) !< Inputs, a flux, its golden value.
real(R8P)               :: gold(NV)          !< A golden line.
character(64)           :: argument          !< Command-line argument.
logical                 :: writing, exists   !< Mode, the file exists.
integer(I4P)            :: unit, n, d, k, ios, nn, dd, kk !< Unit, counters, the line's indices.
integer(I8P)            :: seed              !< Generator state.
real(R_P)               :: worst             !< Largest relative difference.

writing = .false.
if (command_argument_count() >= 1) then
   call get_command_argument(1, argument)
   writing = trim(argument) == '--write'
endif
call inputs
if (writing) then
   inquire(file=GOLDEN, exist=exists)
   if (exists) error stop 'ruth_test_golden: the golden file exists; a new golden is a new file, never an edit'
   open(newunit=unit, file=GOLDEN, action='write', status='new')
   write(unit, '(A)') '# RUTH golden fluxes v1: pair, direction, solver (1 llf, 2 hll, 3 hllc, 4 exact), 10 values'
   do n=1, NPAIRS
      do d=1, 3
         do k=1, 4
            call flux(k, d, qL(:,n), qR(:,n), f)
            write(unit, '(3I4,10ES26.17E3)') n, d, k, real(f, R8P)
         enddo
      enddo
   enddo
   close(unit)
   print '(A)', 'ruth_test_golden: wrote '//GOLDEN
   stop
endif
open(newunit=unit, file=GOLDEN, action='read', status='old')
read(unit, *) ! header
worst = 0._R_P
do n=1, NPAIRS
   do d=1, 3
      do k=1, 4
         read(unit, *, iostat=ios) nn, dd, kk, gold
         if (ios /= 0 .or. nn /= n .or. dd /= d .or. kk /= k) error stop 'ruth_test_golden: the golden file is malformed'
         call flux(k, d, qL(:,n), qR(:,n), f)
         g = real(gold, R_P)
         worst = max(worst, maxval(abs(f - g)) / max(maxval(abs(g)), tiny(1._R_P)))
         if (any(ieee_is_nan(f))) worst = huge(1._R_P) ! maxval skips NaN when another value is not NaN
      enddo
   enddo
enddo
close(unit)
print '(A,ES10.2,A,ES9.2,A)', '# largest relative difference from the golden values: ', worst, ' (tolerance ', &
                              TOL_GOLDEN, ')'
if (.not.(worst <= TOL_GOLDEN)) error stop 'ruth_test_golden: the fluxes differ from the golden values'
print '(A,I0,A)', 'ruth_test_golden: ok (', NPAIRS * 3 * 4, ' fluxes)'

contains
   subroutine flux(k, d, qL, qR, f)
   !< The flux of solver k.
   integer(I4P), intent(in)  :: k, d             !< Solver, direction.
   real(R_P),    intent(in)  :: qL(NV), qR(NV)   !< States.
   real(R_P),    intent(out) :: f(NV)            !< Flux.

   select case(k)
   case(1) ; call ruth_euler_llf(NV, GAMMA, d, qL, qR, f)
   case(2) ; call ruth_euler_hll(NV, GAMMA, d, qL, qR, f)
   case(3) ; call ruth_euler_hllc(NV, GAMMA, d, qL, qR, f)
   case default ; call ruth_euler_exact_flux(NV, GAMMA, d, qL, qR, f)
   endselect
   endsubroutine flux

   function deviate() result(x)
   !< Park & Miller's minimal standard generator, in (0, 1): the same on every compiler.
   real(R_P) :: x !< Deviate.

   seed = mod(48271_I8P * seed, 2147483647_I8P)
   x = real(seed, R_P) / 2147483647._R_P
   endfunction deviate

   subroutine inputs
   !< Toro's five tests (transverse velocity and scalars added) and 20 generated pairs.
   real(R_P), parameter :: TORO(6,5) = reshape([                                            &
      1._R_P,       0._R_P,      1._R_P,     0.125_R_P,   0._R_P,       0.1_R_P,     &
      1._R_P,      -2._R_P,      0.4_R_P,    1._R_P,      2._R_P,       0.4_R_P,     &
      1._R_P,       0._R_P,   1000._R_P,     1._R_P,      0._R_P,       0.01_R_P,    &
      1._R_P,       0._R_P,      0.01_R_P,   1._R_P,      0._R_P,     100._R_P,      &
      5.99924_R_P, 19.5975_R_P, 460.894_R_P, 5.99242_R_P, -6.19633_R_P, 46.0950_R_P], [6, 5]) !< rL uL pL rR uR pR.
   integer(I4P) :: i, v !< Counters.

   seed = 20261130_I8P
   do i=1, 5
      call state(TORO(1,i), TORO(2,i), 0.3_R_P, -0.2_R_P, TORO(3,i), 0.5_R_P, qL(:,i))
      call state(TORO(4,i), TORO(5,i), -0.1_R_P, 0.4_R_P, TORO(6,i), 0.25_R_P, qR(:,i))
   enddo
   do i=6, NPAIRS
      call state(10._R_P**(2._R_P * deviate() - 1._R_P), 4._R_P * deviate() - 2._R_P, 4._R_P * deviate() - 2._R_P, &
                 4._R_P * deviate() - 2._R_P, 10._R_P**(2._R_P * deviate() - 1._R_P), deviate(), qL(:,i))
      call state(10._R_P**(2._R_P * deviate() - 1._R_P), 4._R_P * deviate() - 2._R_P, 4._R_P * deviate() - 2._R_P, &
                 4._R_P * deviate() - 2._R_P, 10._R_P**(2._R_P * deviate() - 1._R_P), deviate(), qR(:,i))
   enddo
   do i=1, NPAIRS ! the scalars of the generated pairs vary per component
      do v=7, NV
         qL(v,i) = qL(6,i) * real(v - 5, R_P) / 5._R_P
         qR(v,i) = qR(6,i) * real(11 - v, R_P) / 5._R_P
      enddo
   enddo
   endsubroutine inputs

   subroutine state(r, u, v, w, p, s, q)
   !< A conservative state of width 10 with all five scalars s (their variation is set after).
   real(R_P), intent(in)  :: r, u, v, w, p, s !< Density, velocity, pressure, specific scalar.
   real(R_P), intent(out) :: q(NV)            !< State.

   q(1:5) = [r, r * u, r * v, r * w, p / (GAMMA - 1._R_P) + 0.5_R_P * r * (u**2 + v**2 + w**2)]
   q(6:NV) = r * s
   endsubroutine state
endprogram ruth_test_golden
