!< RUTH test: the Maxwell kernels compute the same on the device as on the host.
program ruth_test_device_maxwell
!< RUTH test: the Maxwell kernels compute the same on the device as on the host.
!<
!< 100,000 random pairs, each with its own medium (`eps`, `mu` over two decades), three directions: the flux, LLF, HLL,
!< the HLL core on random outer speeds and the dispatcher (both ids, and an unknown one, whose NaN flux is compared as
!< bits), called in an `!$acc parallel loop` and in a host loop over the same inputs (`ruth_test_device`'s design, plan
!< step 3.4). Built with `--varset nofma` every kernel must agree bit for bit; without it, to 1e-13 of the size of its
!< output (FMA contraction differs between the host and the device). In a host build the parallel loop runs on the host
!< and the check is trivial.
use penf, only : I4P, I8P, R8P
use ruth
use ruth_test_random, only : ruth_test_seed
implicit none

integer(I4P), parameter :: N = 100000_I4P  !< Pairs.
integer,      parameter :: IK = merge(I8P, I4P, R_P == R8P) !< The integer kind of R_P's size.
integer(I4P), parameter :: NV = RUTH_NV_MAXWELL !< Width.
integer(I4P), parameter :: NK = 7_I4P      !< Kernels.
character(16), parameter :: NAMES(NK) = ['flux            ', 'llf             ', 'hll             ', &
                                         'hll speeds      ', 'riemann llf     ', 'riemann hll     ', &
                                         'riemann unknown ']
real(R_P), allocatable  :: qL(:,:), qR(:,:), md(:,:), host(:,:,:), dev(:,:,:) !< Inputs, outputs.
real(R_P)               :: x(16)                           !< Deviates.
integer(I8P)            :: differing(NK)                   !< Values differing bitwise, per kernel.
real(R_P)               :: worst(NK)                       !< Largest relative difference, per kernel.
logical                 :: bad                             !< A kernel outside its gate.
integer(I4P)            :: i, d, k, j                      !< Counters.

call ruth_test_seed('ruth_test_device_maxwell')
allocate(qL(NV,N), qR(NV,N), md(4,N), host(NV,NK,N), dev(NV,NK,N))
do i=1, N
   call random_number(x)
   md(1,i) = 10._R_P**(2._R_P * x(13) - 1._R_P)                ! eps
   md(2,i) = 10._R_P**(2._R_P * x(14) - 1._R_P)                ! mu
   md(3,i) = -(0.5_R_P + x(15)) / sqrt(md(1,i) * md(2,i))       ! sL
   md(4,i) =  (0.5_R_P + x(16)) / sqrt(md(1,i) * md(2,i))       ! sR
   qL(:,i) = sign(10._R_P**(2._R_P * x(1:6) - 1._R_P), x(1:6) - 0.5_R_P)
   qR(:,i) = sign(10._R_P**(2._R_P * x(7:12) - 1._R_P), x(7:12) - 0.5_R_P)
enddo
differing = 0_I8P
worst = 0._R_P
do d=1, 3
   host = 0._R_P
   dev = 0._R_P
   do i=1, N
      call kernels(d, md(:,i), qL(:,i), qR(:,i), host(:,:,i))
   enddo
   !$acc parallel loop gang vector copyin(md, qL, qR) copy(dev)
   do i=1, N
      call kernels(d, md(:,i), qL(:,i), qR(:,i), dev(:,:,i))
   enddo
   do k=1, NK ! loops, not whole-array expressions: ifx puts their temporaries on the stack
      do i=1, N
         do j=1, NV
            if (transfer(dev(j,k,i), 0_IK) /= transfer(host(j,k,i), 0_IK)) differing(k) = differing(k) + 1_I8P
         enddo
         if (k < NK) worst(k) = max(worst(k), maxval(abs(dev(:,k,i) - host(:,k,i))) / &
                                              max(maxval(abs(host(:,k,i))), tiny(1._R_P)))
      enddo
   enddo
enddo
do k=1, NK
   print '(A,A,A,I0,A,ES10.2)', '# ', NAMES(k), ': differing bitwise ', differing(k), ', largest relative ', worst(k)
enddo
bad = differing(NK) > 0_I8P ! the NaN of an unknown id, bit for bit everywhere
do k=1, NK - 1
#if defined RUTH_NOFMA || !defined _OPENACC
   bad = bad .or. differing(k) > 0_I8P
#else
   bad = bad .or. .not.(worst(k) <= 1.e-13_R_P)
#endif
enddo
if (bad) error stop 'ruth_test_device_maxwell: host and device differ beyond the gate'
#if defined RUTH_NOFMA || !defined _OPENACC
print '(A)', 'ruth_test_device_maxwell: ok (bitwise)'
#else
print '(A)', 'ruth_test_device_maxwell: ok (to 1e-13; build with --varset nofma for bitwise)'
#endif

contains
   subroutine kernels(d, md, qL, qR, out)
   !< Every kernel on one pair, each in a column of `out`.
   !$acc routine seq
   integer(I4P), intent(in)  :: d              !< Direction.
   real(R_P),    intent(in)  :: md(4)          !< eps, mu, sL, sR.
   real(R_P),    intent(in)  :: qL(NV), qR(NV) !< States.
   real(R_P),    intent(out) :: out(NV,NK)     !< Results.
   real(R_P)                 :: c              !< Light speed.

   c = ruth_maxwell_light_speed(eps=md(1), mu=md(2))
   call ruth_maxwell_flux(eps=md(1), mu=md(2), d=d, q=qL, f=out(:,1))
   call ruth_maxwell_llf(eps=md(1), mu=md(2), c=c, d=d, qL=qL, qR=qR, f=out(:,2))
   call ruth_maxwell_hll(eps=md(1), mu=md(2), c=c, d=d, qL=qL, qR=qR, f=out(:,3))
   call ruth_maxwell_hll_speeds(eps=md(1), mu=md(2), d=d, qL=qL, qR=qR, sL=md(3), sR=md(4), f=out(:,4))
   call ruth_maxwell_riemann(RUTH_MAXWELL_SOLVER_LLF, md(1), md(2), c, d, qL, qR, out(:,5))
   call ruth_maxwell_riemann(RUTH_MAXWELL_SOLVER_HLL, md(1), md(2), c, d, qL, qR, out(:,6))
   call ruth_maxwell_riemann(0_I4P, md(1), md(2), c, d, qL, qR, out(:,7))
   endsubroutine kernels
endprogram ruth_test_device_maxwell
