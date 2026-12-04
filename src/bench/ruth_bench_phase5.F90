!< RUTH benchmark: the cost per face of the phase 5 kernels, each next to ADAM's frozen one (plan #1, G5).
program ruth_bench_phase5
!< RUTH benchmark: the cost per face of the phase 5 kernels, each next to ADAM's frozen one (plan #1, G5).
!<
!< `ruth_bench_euler`'s method (step 1.3): each kernel sweeps N faces of random state pairs in the three directions, one
!< loop per kernel, `!$acc parallel loop` in the OpenACC modes, a plain loop on one core otherwise; the time of a pass is
!< read between two `!$acc wait`, the kernel's figure is the median of the timed passes after the warm-up ones, in ns per
!< face and direction. The kernels come in pairs, FLUME's frozen one (`flume_*`) then RUTH's (`ruth_*`), so that the
!< ratio of the two in one run prices the port (machine drift between runs cancels):
!<
!< * isothermal Euler (width 5): LLF, HLL, HLLC;
!< * ideal MHD (8): LLF, HLL, HLLD, and RUTH's dispatcher with the HLLD id read at run time (`ruth_mhd_dispatch`);
!< * GLM and EGLM (9): HLLD;
!< * the Wu backbone (8);
!< * isothermal MHD (8): HLLD, and RUTH's caller-EOS twin fed the isothermal pressures and sound speeds
!<   (`ruth_mhdbaro_hlld`, against `flume_mhdiso_hlld` it prices the two extra arguments).
!<
!< Usage: ruth_bench_phase5 [faces [passes]] (defaults: 2^23 faces and 50 passes with OpenACC, 2^21 faces and 20 passes
!< on a core). Output: one line per kernel, `kernel nv median_ns min_ns max_ns`, then a checksum line.
use adam_flume_euler_iso_library,   only : fi_llf=>compute_riemann_llf, fi_hll=>compute_riemann_hll,                 &
                                           fi_hllc=>compute_riemann_hllc
use adam_flume_mhd_library,         only : mhd_primitive_to_conservative
use adam_flume_mhd_riemann_library, only : mhd_backbone_flux, mhd_eglm_riemann_hlld, mhd_glm_riemann_hlld,            &
                                           mhd_riemann_hll, mhd_riemann_hlld, mhd_riemann_llf
use adam_flume_mhd_iso_library,     only : fmi_hlld=>mhd_riemann_hlld
use penf,                           only : I4P, I8P, R8P
use ruth,                           only : RUTH_MHD_SOLVER_HLLD, ruth_euler_iso_hll, ruth_euler_iso_hllc,             &
                                           ruth_euler_iso_llf, ruth_mhd_backbone_flux, ruth_mhd_baro_hlld,          &
                                           ruth_mhd_eglm_hlld, ruth_mhd_glm_hlld, ruth_mhd_hll, ruth_mhd_hlld,      &
                                           ruth_mhd_iso_hlld, ruth_mhd_llf, ruth_mhd_riemann
implicit none

real(R8P),    parameter :: GAMMA = 5._R8P / 3._R8P             !< Specific heats ratio.
real(R8P),    parameter :: C02 = 1.3_R8P                       !< Isothermal sound speed squared.
real(R8P),    parameter :: CH = 2._R8P                         !< Cleaning speed.
integer(I4P), parameter :: PASSES_MAX = 1000_I4P               !< Cap on the passes.
integer(I4P), parameter :: NK = 21_I4P                         !< Kernels.
character(18), parameter :: KERNEL_NAMES(NK) = [character(18) :: 'flume_iso_llf', 'ruth_iso_llf', 'flume_iso_hll', &
                                                'ruth_iso_hll', 'flume_iso_hllc', 'ruth_iso_hllc', 'flume_mhd_llf',  &
                                                'ruth_mhd_llf', 'flume_mhd_hll', 'ruth_mhd_hll', 'flume_mhd_hlld',   &
                                                'ruth_mhd_hlld', 'ruth_mhd_dispatch', 'flume_glm_hlld',            &
                                                'ruth_glm_hlld', 'flume_eglm_hlld', 'ruth_eglm_hlld',              &
                                                'flume_backbone', 'ruth_backbone', 'flume_mhdiso_hlld',            &
                                                'ruth_mhdiso_hlld'] !< In the order measured.
integer(I4P), parameter :: NV_OF(NK) = [5, 5, 5, 5, 5, 5, 8, 8, 8, 8, 8, 8, 8, 9, 9, 9, 9, 8, 8, 8, 8] !< Widths.
integer(I4P)            :: solver_id                           !< The dispatcher's id, read at run time.
integer(I8P)            :: faces                               !< Faces of one sweep.
integer(I4P)            :: passes, warmup                      !< Timed and warm-up passes per kernel.
real(R8P)               :: checksum                            !< Sum of every flux of the last pass.
real(R8P), allocatable  :: qL(:,:), qR(:,:), xL(:,:), xR(:,:), f(:,:), pL(:), pR(:), aL(:), aR(:) !< Inputs, fluxes.
logical,   allocatable  :: fb(:)                               !< Fallback flags.
real(R8P)               :: times(PASSES_MAX), t0, x(18)        !< Pass times, clock, deviates.
integer(I8P)            :: i                                   !< Face.
integer(I4P)            :: d, k, p                             !< Direction, kernel, pass.
character(32)           :: argument                            !< Command-line argument.

solver_id = RUTH_MHD_SOLVER_HLLD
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
if (faces < 1_I8P .or. passes < 1_I4P .or. passes > PASSES_MAX) error stop 'ruth_bench_phase5: faces >= 1, 1 <= passes <= 1000'
print '(A,I0,A,I0,A,I0,A)', '# ruth_bench_phase5: ', faces, ' faces, ', passes, ' passes after ', warmup, &
      ' warm-up, ns per face and direction'
print '(A)', '# kernel nv median_ns min_ns max_ns'
allocate(qL(9,faces), qR(9,faces), xL(9,faces), xR(9,faces), f(9,faces), pL(faces), pR(faces), aL(faces), aR(faces), &
         fb(faces))
do i=1, faces ! MHD states with psi; the isothermal Euler kernels read the first five components (energy inert)
   call random_number(x)
   call mhd_primitive_to_conservative(GAMMA, 10._R8P**(2._R8P * x(1) - 1._R8P), 4._R8P * x(2) - 2._R8P,           &
                                      4._R8P * x(3) - 2._R8P, 4._R8P * x(4) - 2._R8P, 10._R8P**(2._R8P * x(5) - 1._R8P), &
                                      4._R8P * x(6) - 2._R8P, 4._R8P * x(7) - 2._R8P, 4._R8P * x(8) - 2._R8P, qL(1:8,i))
   call mhd_primitive_to_conservative(GAMMA, 10._R8P**(2._R8P * x(10) - 1._R8P), 4._R8P * x(11) - 2._R8P,          &
                                      4._R8P * x(12) - 2._R8P, 4._R8P * x(13) - 2._R8P, 10._R8P**(2._R8P * x(14) - 1._R8P), &
                                      4._R8P * x(15) - 2._R8P, 4._R8P * x(16) - 2._R8P, 4._R8P * x(17) - 2._R8P, qR(1:8,i))
   qL(9,i) = 2._R8P * x(9) - 1._R8P ; qR(9,i) = 2._R8P * x(18) - 1._R8P
   xL(:,i) = qL(:,i) ; xL(5,i) = qL(5,i) + 0.5_R8P * qL(9,i)**2
   xR(:,i) = qR(:,i) ; xR(5,i) = qR(5,i) + 0.5_R8P * qR(9,i)**2
   pL(i) = C02 * qL(1,i) ; pR(i) = C02 * qR(1,i) ; aL(i) = sqrt(C02) ; aR(i) = sqrt(C02)
enddo
checksum = 0._R8P
!$acc data copyin(qL, qR, xL, xR, pL, pR, aL, aR) create(f, fb)
do k=1, NK
   do p=1-warmup, passes ! passes up to 0: warm-up, not timed
      t0 = seconds()
      do d=1, 3
         select case(k)
         case(1)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call fi_llf(gamma=C02, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(2)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_iso_llf(c02=C02, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(3)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call fi_hll(gamma=C02, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(4)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_iso_hll(c02=C02, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(5)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call fi_hllc(gamma=C02, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(6)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_euler_iso_hllc(c02=C02, d=d, qL=qL(1:5,i), qR=qR(1:5,i), f=f(1:5,i))
            enddo
         case(7)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call mhd_riemann_llf(gamma=GAMMA, d=d, qL=qL(1:8,i), qR=qR(1:8,i), f=f(1:8,i))
            enddo
         case(8)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_mhd_llf(gamma=GAMMA, d=d, qL=qL(1:8,i), qR=qR(1:8,i), f=f(1:8,i))
            enddo
         case(9)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call mhd_riemann_hll(gamma=GAMMA, d=d, qL=qL(1:8,i), qR=qR(1:8,i), f=f(1:8,i))
            enddo
         case(10)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_mhd_hll(gamma=GAMMA, d=d, qL=qL(1:8,i), qR=qR(1:8,i), f=f(1:8,i))
            enddo
         case(11)
            !$acc parallel loop gang vector present(qL, qR, f, fb)
            do i=1, faces
               call mhd_riemann_hlld(gamma=GAMMA, d=d, qL=qL(1:8,i), qR=qR(1:8,i), f=f(1:8,i), fallback=fb(i))
            enddo
         case(12)
            !$acc parallel loop gang vector present(qL, qR, f, fb)
            do i=1, faces
               call ruth_mhd_hlld(gamma=GAMMA, d=d, qL=qL(1:8,i), qR=qR(1:8,i), f=f(1:8,i), fallback=fb(i))
            enddo
         case(13)
            !$acc parallel loop gang vector present(qL, qR, f, fb)
            do i=1, faces
               call ruth_mhd_riemann(id=solver_id, gamma=GAMMA, d=d, qL=qL(1:8,i), qR=qR(1:8,i), f=f(1:8,i), &
                                     fallback=fb(i))
            enddo
         case(14)
            !$acc parallel loop gang vector present(qL, qR, f, fb)
            do i=1, faces
               call mhd_glm_riemann_hlld(ch=CH, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i), fallback=fb(i))
            enddo
         case(15)
            !$acc parallel loop gang vector present(qL, qR, f, fb)
            do i=1, faces
               call ruth_mhd_glm_hlld(ch=CH, gamma=GAMMA, d=d, qL=qL(:,i), qR=qR(:,i), f=f(:,i), fallback=fb(i))
            enddo
         case(16)
            !$acc parallel loop gang vector present(xL, xR, f, fb)
            do i=1, faces
               call mhd_eglm_riemann_hlld(ch=CH, gamma=GAMMA, d=d, qL=xL(:,i), qR=xR(:,i), f=f(:,i), fallback=fb(i))
            enddo
         case(17)
            !$acc parallel loop gang vector present(xL, xR, f, fb)
            do i=1, faces
               call ruth_mhd_eglm_hlld(ch=CH, gamma=GAMMA, d=d, qL=xL(:,i), qR=xR(:,i), f=f(:,i), fallback=fb(i))
            enddo
         case(18)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call mhd_backbone_flux(gamma=GAMMA, d=d, qL=qL(1:8,i), qR=qR(1:8,i), f=f(1:8,i))
            enddo
         case(19)
            !$acc parallel loop gang vector present(qL, qR, f)
            do i=1, faces
               call ruth_mhd_backbone_flux(gamma=GAMMA, d=d, qL=qL(1:8,i), qR=qR(1:8,i), f=f(1:8,i))
            enddo
         case(20)
            !$acc parallel loop gang vector present(qL, qR, f, fb)
            do i=1, faces
               call fmi_hlld(gamma=C02, d=d, qL=qL(1:8,i), qR=qR(1:8,i), f=f(1:8,i), fallback=fb(i))
            enddo
         case(21)
            !$acc parallel loop gang vector present(qL, qR, f, fb)
            do i=1, faces
               call ruth_mhd_iso_hlld(c02=C02, d=d, qL=qL(1:8,i), qR=qR(1:8,i), f=f(1:8,i), fallback=fb(i))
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
call caller_eos ! the caller-EOS twin of the isothermal HLLD, reported after the pairs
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

   subroutine report(kernel, times, name)
   !< Print the median, minimum and maximum time per face and direction of one kernel.
   integer(I4P),           intent(in)    :: kernel   !< Kernel index in KERNEL_NAMES (0: `name`).
   real(R8P),              intent(inout) :: times(:) !< Seconds of each pass (sorted here).
   character(*), optional, intent(in)    :: name     !< Name of a kernel outside the list.
   real(R8P)                             :: median, swap, scale !< Median, sort buffer, scale to ns per face.
   integer(I4P)                          :: i, j, m  !< Counters, passes.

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
   if (present(name)) then
      print '(A,1X,I0,3(1X,F10.4))', name, 8, median * scale, times(1) * scale, times(m) * scale
   else
      print '(A,1X,I0,3(1X,F10.4))', trim(KERNEL_NAMES(kernel)), NV_OF(kernel), median * scale, times(1) * scale, &
                                     times(m) * scale
   endif
   endsubroutine report

   subroutine caller_eos
   !< RUTH's caller-EOS isothermal HLLD, fed the pressures and sound speeds.
   integer(I4P) :: dd, pp !< Direction, pass.

   !$acc data copyin(qL, qR, pL, pR, aL, aR) create(f, fb)
   do pp=1-warmup, passes
      t0 = seconds()
      do dd=1, 3
         !$acc parallel loop gang vector present(qL, qR, pL, pR, aL, aR, f, fb)
         do i=1, faces
            call ruth_mhd_baro_hlld(d=dd, qL=qL(1:8,i), qR=qR(1:8,i), pL=pL(i), pR=pR(i), aL=aL(i), aR=aR(i), &
                                    f=f(1:8,i), fallback=fb(i))
         enddo
      enddo
      if (pp >= 1_I4P) times(pp) = seconds() - t0
   enddo
   call report(0_I4P, times(1:passes), 'ruth_mhdbaro_hlld')
   !$acc update self(f)
   checksum = checksum + sum(f(1:8,:))
   !$acc end data
   endsubroutine caller_eos
endprogram ruth_bench_phase5
