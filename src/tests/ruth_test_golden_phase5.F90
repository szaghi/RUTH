!< RUTH test: the solvers of phase 5 reproduce a golden file across compilers and releases (plan #1, G5).
program ruth_test_golden_phase5
!< RUTH test: the solvers of phase 5 reproduce a golden file across compilers and releases (plan #1, G5).
!<
!< `ruth_test_golden`'s design (step 3.4) for the barotropic Euler and MHD solvers: deterministic inputs (Brio & Wu's
!< shock tube, `gamma = 2`, with `psi` added, and 20 pairs from Park & Miller's generator), three directions, eleven
!< solvers (isothermal Euler LLF, HLL, HLLC; MHD LLF, HLL, HLLD; GLM HLLD; EGLM HLLD; the Wu backbone; isothermal MHD
!< HLLD and GLM HLLD). Each value must equal the one of `src/tests/golden/ruth_golden_phase5_v1.txt` to TOL_GOLDEN of
!< the largest component of its flux (1e-13 in R8P; the file is R8P). The file was written once, by
!< `ruth_test_golden_phase5 --write` (gfortran 16.2, R8P), which refuses to overwrite it: a new golden is a new file
!< (`_v2`), never an edit. HLLD's fallback flag is written as a tenth value (0 or 1). Run from the repository root.
use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
use penf,                 only : I4P, I8P, R8P
use ruth,                 only : R_P, ruth_euler_iso_hll, ruth_euler_iso_hllc, ruth_euler_iso_llf,                     &
                                 ruth_mhd_backbone_flux, ruth_mhd_eglm_hlld, ruth_mhd_glm_hlld, ruth_mhd_hll,       &
                                 ruth_mhd_hlld, ruth_mhd_iso_glm_hlld, ruth_mhd_iso_hlld, ruth_mhd_llf,             &
                                 ruth_mhd_primitive_to_conservative
use ruth_test_parameters, only : TOL_GOLDEN
implicit none

character(*), parameter :: GOLDEN = 'src/tests/golden/ruth_golden_phase5_v1.txt' !< The golden file.
integer(I4P), parameter :: NPAIRS = 21_I4P   !< Brio & Wu, and 20 generated.
integer(I4P), parameter :: NS = 11_I4P       !< Solvers.
integer(I4P), parameter :: NO = 10_I4P       !< Values per line: 9 flux components and the fallback flag.
real(R_P),    parameter :: GAMMA = 2._R_P    !< Specific heats ratio (Brio & Wu's).
real(R_P),    parameter :: CH = 2._R_P       !< Cleaning speed.
real(R_P),    parameter :: C02 = 1.3_R_P     !< Isothermal sound speed squared.
real(R_P)               :: qL(9,NPAIRS), qR(9,NPAIRS), f(NO), g(NO) !< Inputs (MHD with psi), a result, its golden value.
real(R8P)               :: gold(NO)          !< A golden line.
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
   if (exists) error stop 'ruth_test_golden_phase5: the golden file exists; a new golden is a new file, never an edit'
   open(newunit=unit, file=GOLDEN, action='write', status='new')
   write(unit, '(A)') '# RUTH golden fluxes, phase 5, v1: pair, direction, solver (1-3 iso Euler llf hll hllc, 4-6 MHD '// &
                      'llf hll hlld, 7 GLM hlld, 8 EGLM hlld, 9 backbone, 10-11 iso MHD hlld, GLM hlld), 9 values, flag'
   do n=1, NPAIRS
      do d=1, 3
         do k=1, NS
            call result(k, d, qL(:,n), qR(:,n), f)
            write(unit, '(3I4,10ES26.17E3)') n, d, k, real(f, R8P)
         enddo
      enddo
   enddo
   close(unit)
   print '(A)', 'ruth_test_golden_phase5: wrote '//GOLDEN
   stop
endif
open(newunit=unit, file=GOLDEN, action='read', status='old')
read(unit, *) ! header
worst = 0._R_P
do n=1, NPAIRS
   do d=1, 3
      do k=1, NS
         read(unit, *, iostat=ios) nn, dd, kk, gold
         if (ios /= 0 .or. nn /= n .or. dd /= d .or. kk /= k) error stop 'ruth_test_golden_phase5: the file is malformed'
         call result(k, d, qL(:,n), qR(:,n), f)
         g = real(gold, R_P)
         worst = max(worst, maxval(abs(f - g)) / max(maxval(abs(g)), tiny(1._R_P)))
         if (any(ieee_is_nan(f))) worst = huge(1._R_P) ! maxval skips NaN when another value is not NaN
      enddo
   enddo
enddo
close(unit)
print '(A,ES10.2,A,ES9.2,A)', '# largest relative difference from the golden values: ', worst, ' (tolerance ', &
                              TOL_GOLDEN, ')'
if (.not.(worst <= TOL_GOLDEN)) error stop 'ruth_test_golden_phase5: the fluxes differ from the golden values'
print '(A,I0,A)', 'ruth_test_golden_phase5: ok (', NPAIRS * 3 * NS, ' fluxes)'

contains
   subroutine result(k, d, qL, qR, f)
   !< The flux of solver k and HLLD's fallback flag (0 or 1, the tenth value), zeros elsewhere.
   integer(I4P), intent(in)  :: k, d           !< Solver, direction.
   real(R_P),    intent(in)  :: qL(9), qR(9)   !< MHD states with psi (the Euler solvers read the first five).
   real(R_P),    intent(out) :: f(NO)          !< Flux and flag.
   real(R_P)                 :: eL(5), eR(5)   !< Barotropic Euler states.
   real(R_P)                 :: xL(9), xR(9)   !< EGLM states.
   logical                   :: fb             !< Fallback flag.

   f = 0._R_P
   fb = .false.
   eL = [qL(1:4), 0._R_P] ; eR = [qR(1:4), 0._R_P]
   xL = qL ; xL(5) = qL(5) + 0.5_R_P * qL(9)**2
   xR = qR ; xR(5) = qR(5) + 0.5_R_P * qR(9)**2
   select case(k)
   case(1)  ; call ruth_euler_iso_llf(C02, d, eL, eR, f(1:5))
   case(2)  ; call ruth_euler_iso_hll(C02, d, eL, eR, f(1:5))
   case(3)  ; call ruth_euler_iso_hllc(C02, d, eL, eR, f(1:5))
   case(4)  ; call ruth_mhd_llf(GAMMA, d, qL(1:8), qR(1:8), f(1:8))
   case(5)  ; call ruth_mhd_hll(GAMMA, d, qL(1:8), qR(1:8), f(1:8))
   case(6)  ; call ruth_mhd_hlld(GAMMA, d, qL(1:8), qR(1:8), f(1:8), fb)
   case(7)  ; call ruth_mhd_glm_hlld(CH, GAMMA, d, qL, qR, f(1:9), fb)
   case(8)  ; call ruth_mhd_eglm_hlld(CH, GAMMA, d, xL, xR, f(1:9), fb)
   case(9)  ; call ruth_mhd_backbone_flux(GAMMA, d, qL(1:8), qR(1:8), f(1:8))
   case(10) ; call ruth_mhd_iso_hlld(C02, d, qL(1:8), qR(1:8), f(1:8), fb)
   case default ; call ruth_mhd_iso_glm_hlld(CH, C02, d, qL, qR, f(1:9), fb)
   endselect
   f(NO) = merge(1._R_P, 0._R_P, fb)
   endsubroutine result

   function deviate() result(x)
   !< Park & Miller's minimal standard generator, in (0, 1): the same on every compiler.
   real(R_P) :: x !< Deviate.

   seed = mod(48271_I8P * seed, 2147483647_I8P)
   x = real(seed, R_P) / 2147483647._R_P
   endfunction deviate

   subroutine inputs
   !< Brio & Wu's states (psi added) and 20 generated pairs.
   integer(I4P) :: i !< Counter.

   seed = 20261203_I8P
   call state(1._R_P, 0._R_P, 0._R_P, 0._R_P, 1._R_P, 0.75_R_P, 1._R_P, 0._R_P, 0.1_R_P, qL(:,1))
   call state(0.125_R_P, 0._R_P, 0._R_P, 0._R_P, 0.1_R_P, 0.75_R_P, -1._R_P, 0._R_P, -0.1_R_P, qR(:,1))
   do i=2, NPAIRS
      call state(10._R_P**(2._R_P * deviate() - 1._R_P), 4._R_P * deviate() - 2._R_P, 4._R_P * deviate() - 2._R_P, &
                 4._R_P * deviate() - 2._R_P, 10._R_P**(2._R_P * deviate() - 1._R_P), 4._R_P * deviate() - 2._R_P, &
                 4._R_P * deviate() - 2._R_P, 4._R_P * deviate() - 2._R_P, 2._R_P * deviate() - 1._R_P, qL(:,i))
      call state(10._R_P**(2._R_P * deviate() - 1._R_P), 4._R_P * deviate() - 2._R_P, 4._R_P * deviate() - 2._R_P, &
                 4._R_P * deviate() - 2._R_P, 10._R_P**(2._R_P * deviate() - 1._R_P), 4._R_P * deviate() - 2._R_P, &
                 4._R_P * deviate() - 2._R_P, 4._R_P * deviate() - 2._R_P, 2._R_P * deviate() - 1._R_P, qR(:,i))
   enddo
   endsubroutine inputs

   subroutine state(r, u, v, w, p, bx, by, bz, psi, q)
   !< A GLM state of the primitive one.
   real(R_P), intent(in)  :: r, u, v, w, p, bx, by, bz, psi !< Density, velocity, pressure, field, cleaning scalar.
   real(R_P), intent(out) :: q(9)                          !< State.

   call ruth_mhd_primitive_to_conservative(GAMMA, r, u, v, w, p, bx, by, bz, q(1:8))
   q(9) = psi
   endsubroutine state
endprogram ruth_test_golden_phase5
