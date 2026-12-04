!< RUTH benchmark: the cost per face of the phase 6 kernels; the tuned HLLC against the verbatim one (plan #1, 6.4).
program ruth_bench_phase6
!< RUTH benchmark: the cost per face of the phase 6 kernels; the tuned HLLC against the verbatim one (plan #1, 6.4).
!<
!< `ruth_bench_euler`'s method (step 1.3): each kernel sweeps N faces of random ideal-gas pairs (`gamma = 1.4`, density
!< and pressure log-uniform in [0.1, 10], velocity in [-2, 2], advected components) in the three directions, one loop per
!< kernel, `!$acc parallel loop` in the OpenACC modes, a plain loop on one core otherwise; the time of a pass is read
!< between two `!$acc wait`, the kernel's figure is the median of the timed passes after the warm-up ones, in ns per face
!< and direction. The kernels:
!<
!< * `hllc`, `hllc_fast` at widths 5, 6, 9, 10: the verbatim HLLC instance and the tuned twin's instance of the width,
!<   called by name, in pairs: their ratio in one run is step 6.4's gate (a variant ships only at <= 0.90 on the A30 or
!<   on a core, in three runs);
!< * at width 5, for the docs' tables (no gate): HLLEM, the two-shock solver, Roe with Harten and Hyman's fix, the two
!<   low-Mach HLLC variants, and the exact solver.
!<
!< Usage: ruth_bench_phase6 [faces [passes]] (defaults: 2^23 faces and 50 passes with OpenACC, 2^21 faces and 20 passes
!< on a core). Output: one line per kernel, `kernel nv median_ns min_ns max_ns`, then a checksum line.
use penf,                           only : I4P, I8P, R8P
use ruth,                           only : RUTH_ROE_FIX_HARTEN_HYMAN, ruth_euler_exact_flux, ruth_euler_hllc_apc,      &
                                           ruth_euler_hllc_fast_nv5, ruth_euler_hllc_fast_nv6, ruth_euler_hllc_fast_nv9, &
                                           ruth_euler_hllc_fast_nv10, ruth_euler_hllc_nv5, ruth_euler_hllc_nv6,          &
                                           ruth_euler_hllc_nv9, ruth_euler_hllc_nv10, ruth_euler_hllc_thornber,         &
                                           ruth_euler_hllem, ruth_euler_roe, ruth_euler_two_shock
implicit none

real(R8P),    parameter :: GAMMA = 1.4_R8P                     !< Specific heats ratio.
integer(I4P), parameter :: PASSES_MAX = 1000_I4P               !< Cap on the passes.
integer(I4P), parameter :: NK = 14_I4P                         !< Kernels.
character(14), parameter :: KERNEL_NAMES(NK) = [character(14) :: 'hllc', 'hllc_fast', 'hllc', 'hllc_fast', 'hllc', &
                                                'hllc_fast', 'hllc', 'hllc_fast', 'hllem', 'two_shock', 'roe_hh',        &
                                                'hllc_thornber', 'hllc_apc', 'exact'] !< In the order measured.
integer(I4P), parameter :: NV_OF(NK) = [5, 5, 6, 6, 9, 9, 10, 10, 5, 5, 5, 5, 5, 5] !< Widths.
integer(I8P)            :: faces                               !< Faces of one sweep.
integer(I4P)            :: passes, warmup                      !< Timed and warm-up passes per kernel.
real(R8P)               :: checksum                            !< Sum of every flux of the last pass.
real(R8P), allocatable  :: qL(:,:), qR(:,:), f(:,:)            !< Inputs, fluxes.
logical,   allocatable  :: fb(:)                               !< Fallback flags.
real(R8P)               :: times(PASSES_MAX), t0, x(20)        !< Pass times, clock, deviates.
integer(I8P)            :: i                                   !< Face.
integer(I4P)            :: d, k, p                             !< Direction, kernel, pass.
character(32)           :: argument                            !< Command-line argument.

faces = 2_I8P**21 ; passes = 20_I4P ; warmup = 1_I4P
#ifdef _OPENACC
faces = 2_I8P**23 ; passes = 50_I4P ; warmup = 5_I4P
#endif
if (command_argument_count() >= 1) then
   call get_command_argument(1, argument) ; read(argument, *) faces
endif
if (command_argument_count() >= 2) then
   call get_command_argument(2, argument) ; read(argument, *) passes
endif
if (faces < 1_I8P .or. passes < 1_I4P .or. passes > PASSES_MAX) error stop 'ruth_bench_phase6: faces >= 1, 1 <= passes <= 1000'
print '(A,I0,A,I0,A,I0,A)', '# ruth_bench_phase6: ', faces, ' faces, ', passes, ' passes after ', warmup, &
      ' warm-up, ns per face and direction'
print '(A)', '# kernel nv median_ns min_ns max_ns'
allocate(qL(10,faces), qR(10,faces), f(10,faces), fb(faces))
do i=1, faces
   call random_number(x)
   call state(x(1:10), qL(:,i))
   call state(x(11:20), qR(:,i))
enddo
checksum = 0._R8P
!$acc data copyin(qL, qR) create(f, fb)
do k=1, NK
   do p=1-warmup, passes ! passes up to 0: warm-up, not timed
      t0 = seconds()
      do d=1, 3
         select case(k)
         case(1)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_hllc_nv5(gamma=GAMMA, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(2)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_hllc_fast_nv5(gamma=GAMMA, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(3)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_hllc_nv6(gamma=GAMMA, d=d, qL=qL(1:6,i), qR=qR(1:6,i), f=f(1:6,i))
            enddo
         case(4)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_hllc_fast_nv6(gamma=GAMMA, d=d, qL=qL(1:6,i), qR=qR(1:6,i), f=f(1:6,i))
            enddo
         case(5)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_hllc_nv9(gamma=GAMMA, d=d, qL=qL(1:9,i), qR=qR(1:9,i), f=f(1:9,i))
            enddo
         case(6)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_hllc_fast_nv9(gamma=GAMMA, d=d, qL=qL(1:9,i), qR=qR(1:9,i), f=f(1:9,i))
            enddo
         case(7)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_hllc_nv10(gamma=GAMMA, d=d, qL=qL(1:10,i), qR=qR(1:10,i), f=f(1:10,i))
            enddo
         case(8)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_hllc_fast_nv10(gamma=GAMMA, d=d, qL=qL(1:10,i), qR=qR(1:10,i), f=f(1:10,i))
            enddo
         case(9)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_hllem(nv=5_I4P, gamma=GAMMA, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(10)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_two_shock(nv=5_I4P, gamma=GAMMA, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(11)
            !$acc parallel loop gang vector present(qL, qR, f, fb)
            do i=1, faces
               call ruth_euler_roe(nv=5_I4P, gamma=GAMMA, d=d, fix=RUTH_ROE_FIX_HARTEN_HYMAN, eps=0.1_R8P, &
                                   qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i), fallback=fb(i))
            enddo
         case(12)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_hllc_thornber(nv=5_I4P, gamma=GAMMA, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(13)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_hllc_apc(nv=5_I4P, gamma=GAMMA, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(14)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_exact_flux(nv=5_I4P, gamma=GAMMA, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         endselect
      enddo
      if (p >= 1_I4P) times(p) = seconds() - t0
   enddo
   call report(k, times(1:passes))
   !$acc update self(f)
   checksum = checksum + sum(f(1:NV_OF(k),:))
enddo
!$acc end data
print '(A,ES24.16)', '# checksum ', checksum

contains
   function seconds() result(t)
   !< Wall-clock seconds, after the device queue is empty.
   real(R8P)    :: t           !< Seconds.
   integer(I8P) :: count, rate !< Clock count and rate.

   !$acc wait
   call system_clock(count, rate)
   t = real(count, R8P) / real(rate, R8P)
   endfunction seconds

   pure subroutine state(x, q)
   !< A random admissible state of width 10.
   real(R8P), intent(in)  :: x(10) !< Deviates.
   real(R8P), intent(out) :: q(10) !< Conservative variables.
   real(R8P)              :: r, p  !< Density, pressure.

   r = 10._R8P**(2._R8P * x(1) - 1._R8P)
   p = 10._R8P**(2._R8P * x(2) - 1._R8P)
   q(1) = r
   q(2:4) = r * (4._R8P * x(3:5) - 2._R8P)
   q(5) = p / (GAMMA - 1._R8P) + 0.5_R8P * sum(q(2:4)**2) / r
   q(6:10) = r * (0.1_R8P + 0.9_R8P * x(6:10))
   endsubroutine state

   subroutine report(kernel, times)
   !< Print the median, minimum and maximum time per face and direction of one kernel.
   integer(I4P), intent(in)    :: kernel   !< Kernel index in KERNEL_NAMES.
   real(R8P),    intent(inout) :: times(:) !< Seconds of each pass (sorted here).
   real(R8P)                   :: median, swap, scale !< Median, sort buffer, scale to ns per face.
   integer(I4P)                :: i, j, m  !< Counters, passes.

   m = size(times, kind=I4P)
   do i=2, m ! insertion sort
      swap = times(i)
      j = i - 1
      do while (j >= 1)
         if (times(j) <= swap) exit
         times(j+1) = times(j)
         j = j - 1
      enddo
      times(j+1) = swap
   enddo
   median = merge(times(m/2+1), 0.5_R8P * (times(max(m/2, 1)) + times(m/2+1)), mod(m, 2_I4P) == 1_I4P)
   scale = 1.e9_R8P / (3._R8P * real(faces, R8P))
   print '(A,1X,I0,3(1X,F10.4))', trim(KERNEL_NAMES(kernel)), NV_OF(kernel), median * scale, times(1) * scale, &
                                  times(m) * scale
   endsubroutine report
endprogram ruth_bench_phase6
