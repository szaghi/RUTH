!< RUTH benchmark: the cost per face of the Euler Riemann kernels, ADAM's frozen ones first (plan step 1.3).
program ruth_bench_euler
!< RUTH benchmark: the cost per face of the Euler Riemann kernels, ADAM's frozen ones first (plan step 1.3).
!<
!< Ten kernels per width: FLUME's frozen `llf`, `hll`, `hllc`; RUTH's `ruth_llf`, `ruth_hll`, `ruth_hllc` (the entry
!< points with `nv`, which select the instance of the width: step 3.8), `ruth_dispatch`, the dispatcher
!< `ruth_euler_riemann` with the HLLC id read at run time (against `ruth_hllc` it prices D4; plan step 3.6), and
!< `inst_llf`, `inst_hll`, `inst_hllc`, the instances of the width called by name (against FLUME's they price decision
!< D3's fallback C; the entry points against them price the selection by `nv`).
!<
!< Each kernel sweeps N faces of random admissible state pairs in the three directions, in one loop per kernel (no
!< dispatch inside the loop): `!$acc parallel loop` in the OpenACC modes, a plain loop on one core otherwise. A pass is
!< one sweep of the N faces in d = 1, 2, 3; the time of a pass is read between two `!$acc wait` (no-ops on the host),
!< and the kernel's figure is the median of the timed passes after the untimed warm-up ones, in ns per face and
!< direction. The GPU gets 5 warm-up passes, the host 1: after the seconds of host work that set up each width the GPU
!< idles at its lowest clock, and one pass did not bring it back to boost (the first kernel of a width ran up to 6 %
!< slow in one run of three, 2026-11-30).
!< Every width FLUME instantiates is measured: 5 (Euler), 6 (dual energy), 9 (passive scalars), 10 (both).
!<
!< Usage: ruth_bench_euler [faces [passes]] (defaults: 2^24 faces and 50 passes with OpenACC, 2^22 faces and 20 passes
!< on a core). A GPU pass lasts milliseconds, so a disturbance of a second (the desktop, the driver) covers many passes:
!< with 20 of them it moved one median of three runs by 5 % (HLL, nv = 9, 2026-11-30), with 50 it cannot reach it.
!< Output: one line per kernel, `kernel nv median_ns min_ns max_ns`, then a checksum line (keeps the work alive).
use adam_flume_euler_library,       only : e5_llf=>compute_riemann_llf, e5_hll=>compute_riemann_hll,                 &
                                           e5_hllc=>compute_riemann_hllc
use adam_flume_euler_de_library,    only : e6_llf=>compute_riemann_llf, e6_hll=>compute_riemann_hll,                 &
                                           e6_hllc=>compute_riemann_hllc
use adam_flume_euler_ps_library,    only : e9_llf=>compute_riemann_llf, e9_hll=>compute_riemann_hll,                 &
                                           e9_hllc=>compute_riemann_hllc
use adam_flume_euler_de_ps_library, only : e10_llf=>compute_riemann_llf, e10_hll=>compute_riemann_hll,               &
                                           e10_hllc=>compute_riemann_hllc
use adam_flume_parameters,          only : NV_EULER, NV_EULER_DE, NV_EULER_DE_PS, NV_EULER_PS
use penf,                           only : I4P, I8P, R8P
use ruth,                           only : RUTH_EULER_SOLVER_HLLC, ruth_euler_hll, ruth_euler_hllc, ruth_euler_llf,  &
                                           ruth_euler_riemann, ruth_euler_hll_nv5, ruth_euler_hll_nv6,           &
                                           ruth_euler_hll_nv9, ruth_euler_hll_nv10, ruth_euler_hllc_nv5,          &
                                           ruth_euler_hllc_nv6, ruth_euler_hllc_nv9, ruth_euler_hllc_nv10,        &
                                           ruth_euler_llf_nv5, ruth_euler_llf_nv6, ruth_euler_llf_nv9,            &
                                           ruth_euler_llf_nv10
implicit none

real(R8P),    parameter :: GAMMA = 1.4_R8P                     !< Specific heats ratio.
integer(I4P), parameter :: PASSES_MAX = 1000_I4P               !< Cap on the passes.
integer(I4P), parameter :: NK = 10_I4P                         !< Kernels per width.
character(13), parameter :: KERNEL_NAMES(NK) = ['llf          ', 'hll          ', 'hllc         ', 'ruth_llf     ', &
                                                'ruth_hll     ', 'ruth_hllc    ', 'ruth_dispatch', 'inst_llf     ', &
                                                'inst_hll     ', 'inst_hllc    '] !< In the order measured.
integer(I4P)            :: solver_id                           !< The dispatcher's id, read at run time (not foldable).
integer(I8P)            :: faces                               !< Faces of one sweep.
integer(I4P)            :: passes                              !< Timed passes per kernel.
real(R8P)               :: checksum                            !< Sum of every flux computed in the last pass.
integer(I4P)            :: warmup                              !< Untimed passes before the timed ones.
character(32)           :: argument                            !< Command-line argument.

solver_id = RUTH_EULER_SOLVER_HLLC
if (command_argument_count() >= 3) then
   call get_command_argument(3, argument)
   read(argument, *) solver_id
endif
faces = 2_I8P**22
passes = 20_I4P
warmup = 1_I4P
#ifdef _OPENACC
faces = 2_I8P**24
passes = 50_I4P
warmup = 5_I4P
#endif
if (command_argument_count() >= 1) then
   call get_command_argument(1, argument)
   read(argument, *) faces
endif
if (command_argument_count() >= 2) then
   call get_command_argument(2, argument)
   read(argument, *) passes
endif
if (faces < 1_I8P .or. passes < 1_I4P .or. passes > PASSES_MAX) error stop 'ruth_bench_euler: faces >= 1, 1 <= passes <= 1000'
#ifdef _OPENACC
print '(A,I0,A,I0,A,I0,A)', '# ruth_bench_euler: OpenACC, ', faces, ' faces, ', passes, ' passes after ', warmup, &
      ' warm-up, ns per face and direction'
#else
print '(A,I0,A,I0,A,I0,A)', '# ruth_bench_euler: host, ', faces, ' faces, ', passes, ' passes after ', warmup, &
      ' warm-up, ns per face and direction'
#endif
print '(A)', '# kernel nv median_ns min_ns max_ns'
checksum = 0._R8P
call bench_5
call bench_6
call bench_9
call bench_10
print '(A,ES24.16)', '# checksum ', checksum

contains
   subroutine random_pairs(nv, n, qL, qR)
   !< Random admissible left and right states: density and pressure in [0.1, 10], velocity in [-2, 2] (subsonic and
   !< supersonic faces, so that every branch of the solvers is taken), scalars `rho s` with s in [0.1, 1].
   integer(I4P), intent(in)  :: nv        !< Components.
   integer(I8P), intent(in)  :: n         !< Faces.
   real(R8P),    intent(out) :: qL(nv,n)  !< Left states.
   real(R8P),    intent(out) :: qR(nv,n)  !< Right states.
   real(R8P)                 :: x(10)     !< Uniform deviates.
   integer(I8P)              :: i         !< Counter.

   do i=1, n
      call random_number(x)
      call state(x=x(1:5), q=qL(:,i))
      call random_number(x)
      call state(x=x(1:5), q=qR(:,i))
      if (nv > 5_I4P) then
         qL(6:nv,i) = qL(1,i) * (0.1_R8P + 0.9_R8P * x(6:nv))
         qR(6:nv,i) = qR(1,i) * (0.1_R8P + 0.9_R8P * x(6:nv))
      endif
   enddo
   endsubroutine random_pairs

   pure subroutine state(x, q)
   !< The Euler components of one state from five deviates.
   real(R8P), intent(in)    :: x(5)  !< Deviates.
   real(R8P), intent(inout) :: q(:)  !< Conservative variables (first five set).
   real(R8P)                :: r, p  !< Density, pressure.

   r = 10._R8P**(2._R8P * x(1) - 1._R8P)
   p = 10._R8P**(2._R8P * x(2) - 1._R8P)
   q(1) = r
   q(2:4) = r * (4._R8P * x(3:5) - 2._R8P)
   q(5) = p / (GAMMA - 1._R8P) + 0.5_R8P * (q(2)**2 + q(3)**2 + q(4)**2) / r
   endsubroutine state

   function seconds() result(t)
   !< Wall-clock seconds, after the device queue is empty.
   real(R8P)    :: t           !< Seconds.
   integer(I8P) :: count, rate !< Clock count and rate.

   !$acc wait
   call system_clock(count, rate)
   t = real(count, R8P) / real(rate, R8P)
   endfunction seconds

   subroutine report(kernel, nv, n, times)
   !< Print the median, minimum and maximum time per face and direction of one kernel.
   integer(I4P), intent(in)    :: kernel    !< Kernel index in KERNEL_NAMES.
   integer(I4P), intent(in)    :: nv        !< Components.
   integer(I8P), intent(in)    :: n         !< Faces.
   real(R8P),    intent(inout) :: times(:)  !< Seconds of each pass (sorted here).
   real(R8P)                   :: scale     !< Seconds of a pass to ns per face and direction.
   real(R8P)                   :: median    !< Median of the passes.
   real(R8P)                   :: swap      !< Sort buffer.
   integer(I4P)                :: i, j, m   !< Counters, passes.

   m = size(times, kind=I4P)
   do i=2, m ! insertion sort: at most PASSES_MAX values
      swap = times(i)
      j = i - 1
      do while (j >= 1)
         if (times(j) <= swap) exit
         times(j+1) = times(j)
         j = j - 1
      enddo
      times(j+1) = swap
   enddo
   if (mod(m, 2_I4P) == 1_I4P) then
      median = times(m/2+1)
   else
      median = 0.5_R8P * (times(m/2) + times(m/2+1))
   endif
   scale = 1.e9_R8P / (3._R8P * real(n, R8P))
   print '(A,1X,I0,3(1X,F10.4))', trim(KERNEL_NAMES(kernel)), nv, median * scale, times(1) * scale, times(m) * scale
   endsubroutine report

   subroutine bench_5
   !< ADAM's Euler kernels, 5 components.
   integer(I4P), parameter :: NV = NV_EULER                !< Components.
   real(R8P), allocatable  :: qL(:,:), qR(:,:), f(:,:)     !< States and fluxes.
   real(R8P)               :: times(PASSES_MAX), t0        !< Pass times, clock.
   integer(I8P)            :: i                            !< Face.
   integer(I4P)            :: d, k, p                      !< Direction, kernel, pass.

   allocate(qL(NV,faces), qR(NV,faces), f(NV,faces))
   call random_pairs(nv=NV, n=faces, qL=qL, qR=qR)
   !$acc data copyin(qL, qR) create(f)
   do k=1, NK
      do p=1-warmup, passes ! passes up to 0: warm-up, not timed
         t0 = seconds()
         do d=1, 3
            select case(k)
            case(1)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e5_llf(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(2)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e5_hll(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(3)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e5_hllc(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(4)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_llf(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(5)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hll(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(6)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hllc(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(7)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_riemann(id=solver_id, nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(8)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_llf_nv5(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(9)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hll_nv5(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(10)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hllc_nv5(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            endselect
         enddo
         if (p > 0) times(p) = seconds() - t0
      enddo
      call report(kernel=k, nv=NV, n=faces, times=times(1:passes))
      !$acc update self(f)
      checksum = checksum + sum(f)
   enddo
   !$acc end data
   endsubroutine bench_5

   subroutine bench_6
   !< ADAM's Euler kernels, 6 components (dual energy).
   integer(I4P), parameter :: NV = NV_EULER_DE             !< Components.
   real(R8P), allocatable  :: qL(:,:), qR(:,:), f(:,:)     !< States and fluxes.
   real(R8P)               :: times(PASSES_MAX), t0        !< Pass times, clock.
   integer(I8P)            :: i                            !< Face.
   integer(I4P)            :: d, k, p                      !< Direction, kernel, pass.

   allocate(qL(NV,faces), qR(NV,faces), f(NV,faces))
   call random_pairs(nv=NV, n=faces, qL=qL, qR=qR)
   !$acc data copyin(qL, qR) create(f)
   do k=1, NK
      do p=1-warmup, passes
         t0 = seconds()
         do d=1, 3
            select case(k)
            case(1)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e6_llf(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(2)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e6_hll(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(3)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e6_hllc(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(4)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_llf(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(5)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hll(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(6)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hllc(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(7)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_riemann(id=solver_id, nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(8)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_llf_nv6(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(9)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hll_nv6(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(10)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hllc_nv6(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            endselect
         enddo
         if (p > 0) times(p) = seconds() - t0
      enddo
      call report(kernel=k, nv=NV, n=faces, times=times(1:passes))
      !$acc update self(f)
      checksum = checksum + sum(f)
   enddo
   !$acc end data
   endsubroutine bench_6

   subroutine bench_9
   !< ADAM's Euler kernels, 9 components (passive scalars).
   integer(I4P), parameter :: NV = NV_EULER_PS             !< Components.
   real(R8P), allocatable  :: qL(:,:), qR(:,:), f(:,:)     !< States and fluxes.
   real(R8P)               :: times(PASSES_MAX), t0        !< Pass times, clock.
   integer(I8P)            :: i                            !< Face.
   integer(I4P)            :: d, k, p                      !< Direction, kernel, pass.

   allocate(qL(NV,faces), qR(NV,faces), f(NV,faces))
   call random_pairs(nv=NV, n=faces, qL=qL, qR=qR)
   !$acc data copyin(qL, qR) create(f)
   do k=1, NK
      do p=1-warmup, passes
         t0 = seconds()
         do d=1, 3
            select case(k)
            case(1)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e9_llf(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(2)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e9_hll(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(3)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e9_hllc(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(4)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_llf(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(5)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hll(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(6)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hllc(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(7)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_riemann(id=solver_id, nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(8)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_llf_nv9(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(9)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hll_nv9(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(10)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hllc_nv9(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            endselect
         enddo
         if (p > 0) times(p) = seconds() - t0
      enddo
      call report(kernel=k, nv=NV, n=faces, times=times(1:passes))
      !$acc update self(f)
      checksum = checksum + sum(f)
   enddo
   !$acc end data
   endsubroutine bench_9

   subroutine bench_10
   !< ADAM's Euler kernels, 10 components (dual energy and passive scalars).
   integer(I4P), parameter :: NV = NV_EULER_DE_PS          !< Components.
   real(R8P), allocatable  :: qL(:,:), qR(:,:), f(:,:)     !< States and fluxes.
   real(R8P)               :: times(PASSES_MAX), t0        !< Pass times, clock.
   integer(I8P)            :: i                            !< Face.
   integer(I4P)            :: d, k, p                      !< Direction, kernel, pass.

   allocate(qL(NV,faces), qR(NV,faces), f(NV,faces))
   call random_pairs(nv=NV, n=faces, qL=qL, qR=qR)
   !$acc data copyin(qL, qR) create(f)
   do k=1, NK
      do p=1-warmup, passes
         t0 = seconds()
         do d=1, 3
            select case(k)
            case(1)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e10_llf(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(2)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e10_hll(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(3)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call e10_hllc(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(4)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_llf(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(5)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hll(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(6)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hllc(nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(7)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_riemann(id=solver_id, nv=NV, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(8)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_llf_nv10(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(9)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hll_nv10(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            case(10)
               !$acc parallel loop gang vector present(qL, qR, f)
               do i=1, faces
                  call ruth_euler_hllc_nv10(gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i))
               enddo
            endselect
         enddo
         if (p > 0) times(p) = seconds() - t0
      enddo
      call report(kernel=k, nv=NV, n=faces, times=times(1:passes))
      !$acc update self(f)
      checksum = checksum + sum(f)
   enddo
   !$acc end data
   endsubroutine bench_10
endprogram ruth_bench_euler
