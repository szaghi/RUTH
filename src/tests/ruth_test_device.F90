!< RUTH test: every kernel computes the same on the device as on the host (plan #1, step 3.4).
program ruth_test_device
!< RUTH test: every kernel computes the same on the device as on the host (plan #1, step 3.4).
!<
!< 100,000 random pairs, nv = 10, three directions: each kernel (the conversions, the physical flux, the eigenvectors,
!< Einfeldt's speeds, LLF, HLL, HLLC, the dispatcher, the system layer's instances of widths 10 and 5 that FLUME calls
!< in its face kernels, szaghi/adam#167, width 5 on the Euler components of the same states, the exact solver's Godunov
!< flux) called in an `!$acc parallel loop`
!< and in a host loop over the same inputs. Built with `--varset nofma` (FMA contraction off on the host and the device,
!< `-DRUTH_NOFMA`) the two must agree bitwise, except the exact solver's flux: its powers with real exponents come from
!< the device's and the host's math libraries, which are not correctly rounded and differ in the last bits, and Newton
!< amplifies that to a few units of its own tolerance (measured 3.3e-14 of the flux, RTX 4070, 2026-11-30); it agrees to
!< 1e-13. Without `nofma` every kernel agrees to 1e-13 of the size of its output. In a host build the parallel loop runs
!< on the host and the check is trivial.
use penf, only : I4P, I8P, R8P
use ruth, only : R_P, RUTH_EULER_SOLVER_HLLC, RUTH_IA_P, RUTH_IA_R, RUTH_IA_U, RUTH_IA_V, RUTH_IA_W,                &
                 ruth_euler_conservative_to_auxiliary, ruth_euler_eigenvectors, ruth_euler_exact_flux,              &
                 ruth_euler_flux, ruth_euler_hll, ruth_euler_hllc, ruth_euler_llf, ruth_euler_riemann,              &
                 ruth_euler_speeds_einfeldt,                                                                        &
                 ruth_euler_conservative_to_auxiliary_nv10, ruth_euler_eigenvalues_nv10,                            &
                 ruth_euler_eigenvectors_nv10, ruth_euler_flux_nv10, ruth_euler_primitive_to_conservative_nv10,     &
                 ruth_euler_roe_average_nv10,                                                                       &
                 ruth_euler_conservative_to_auxiliary_nv5, ruth_euler_eigenvalues_nv5,                              &
                 ruth_euler_eigenvectors_nv5, ruth_euler_flux_nv5, ruth_euler_primitive_to_conservative_nv5,        &
                 ruth_euler_roe_average_nv5
use ruth_test_random,     only : ruth_test_seed
implicit none

integer(I4P), parameter :: N = 100000_I4P  !< Pairs.
integer(I4P), parameter :: NV = 10_I4P     !< Conservative variables.
integer,      parameter :: IK = merge(I8P, I4P, R_P == R8P) !< The integer kind of R_P's size: a transfer to a
                                                      !< wider integer leaves bytes processor-dependent.
integer(I4P), parameter :: NK = 23_I4P     !< Kernels (the exact flux last).
integer(I4P), parameter :: NOUT = NV*NV    !< Values per kernel and pair (the largest: the eigenvectors).
character(12), parameter :: NAMES(NK) = ['c2a         ', 'flux        ', 'eigenvectors', 'einfeldt    ', 'llf         ', &
                                         'hll         ', 'hllc        ', 'dispatcher  ', 'c2a nv10    ', &
                                         'flux nv10   ', 'el nv10     ', 'er nv10     ', 'eigval nv10 ', &
                                         'roe nv10    ', 'p2c nv10    ', 'c2a nv5     ', 'flux nv5    ', &
                                         'el nv5      ', 'er nv5      ', 'eigval nv5  ', 'roe nv5     ', &
                                         'p2c nv5     ', 'exact       ']
real(R_P), allocatable  :: qL(:,:), qR(:,:), host(:,:,:), dev(:,:,:) !< Inputs, outputs (pair last: contiguous).
real(R_P)               :: x(20), r, p                     !< Deviates, primitives.
integer(I8P)            :: differing(NK)                   !< Values differing bitwise, per kernel.
real(R_P)               :: worst(NK)                       !< Largest relative difference, per kernel.
integer(I4P)            :: i, d, k, j                      !< Counters.

call ruth_test_seed('ruth_test_device')
allocate(qL(NV,N), qR(NV,N), host(NOUT,NK,N), dev(NOUT,NK,N))
do i=1, N
   call random_number(x)
   r = 10._R_P**(2._R_P * x(1) - 1._R_P) ; p = 10._R_P**(2._R_P * x(2) - 1._R_P)
   qL(1:5,i) = [r, r * (4._R_P * x(3) - 2._R_P), r * (4._R_P * x(4) - 2._R_P), r * (4._R_P * x(5) - 2._R_P), 0._R_P]
   qL(5,i) = p / 0.4_R_P + 0.5_R_P * (qL(2,i)**2 + qL(3,i)**2 + qL(4,i)**2) / r
   qL(6:10,i) = r * (0.1_R_P + 0.9_R_P * x(6:10))
   r = 10._R_P**(2._R_P * x(11) - 1._R_P) ; p = 10._R_P**(2._R_P * x(12) - 1._R_P)
   qR(1:5,i) = [r, r * (4._R_P * x(13) - 2._R_P), r * (4._R_P * x(14) - 2._R_P), r * (4._R_P * x(15) - 2._R_P), 0._R_P]
   qR(5,i) = p / 0.4_R_P + 0.5_R_P * (qR(2,i)**2 + qR(3,i)**2 + qR(4,i)**2) / r
   qR(6:10,i) = r * (0.1_R_P + 0.9_R_P * x(16:20))
enddo
differing = 0_I8P
worst = 0._R_P
do d=1, 3
   host = 0._R_P
   dev = 0._R_P
   do i=1, N
      call kernels(d, qL(:,i), qR(:,i), host(:,:,i))
   enddo
   !$acc parallel loop gang vector copyin(qL, qR) copy(dev)
   do i=1, N
      call kernels(d, qL(:,i), qR(:,i), dev(:,:,i)) ! a contiguous block: no temporary on the device
   enddo
   do k=1, NK ! loops, not whole-array expressions: ifx puts their temporaries (80 MB here) on the stack
      do i=1, N
         do j=1, NOUT
            if (transfer(dev(j,k,i), 0_IK) /= transfer(host(j,k,i), 0_IK)) differing(k) = differing(k) + 1_I8P
         enddo
         ! relative to the size of the kernel's output for that pair
         worst(k) = max(worst(k), maxval(abs(dev(:,k,i) - host(:,k,i))) / max(maxval(abs(host(:,k,i))), tiny(1._R_P)))
      enddo
   enddo
enddo
do k=1, NK
   print '(A,A,A,I0,A,ES10.2)', '# ', NAMES(k), ': differing bitwise ', differing(k), ', largest relative ', worst(k)
enddo
#if defined RUTH_NOFMA || !defined _OPENACC
if (any(differing(1:NK-1) > 0_I8P)) error stop 'ruth_test_device: host and device differ bitwise'
if (worst(NK) > 1.e-13_R_P) error stop 'ruth_test_device: the exact flux differs by more than 1e-13'
print '(A)', 'ruth_test_device: ok (bitwise; the exact flux to 1e-13)'
#else
if (any(worst > 1.e-13_R_P)) error stop 'ruth_test_device: host and device differ by more than 1e-13'
print '(A)', 'ruth_test_device: ok (to 1e-13; build with --varset nofma for bitwise)'
#endif

contains
   subroutine kernels(d, qL, qR, out)
   !< Every kernel on one pair; the results packed in the columns of `out`, zeros elsewhere.
   !$acc routine seq
   integer(I4P), intent(in)  :: d                     !< Direction.
   real(R_P),    intent(in)  :: qL(NV), qR(NV)        !< States.
   real(R_P),    intent(out) :: out(NOUT,NK)          !< Results.
   real(R_P)                 :: qaL(NV+3), qaR(NV+3), el(NV,NV), er(NV,NV) !< Auxiliary states, eigenvectors.
   real(R_P)                 :: q5L(5), q5R(5), qa5L(8), qa5R(8), el5(5,5), er5(5,5) !< The same at width 5.
   integer(I4P)              :: j                     !< Counter.

   do j=1, NK
      out(:,j) = 0._R_P
   enddo
   call ruth_euler_conservative_to_auxiliary(NV, 1.4_R_P, 1._R_P, qL, qaL)
   call ruth_euler_conservative_to_auxiliary(NV, 1.4_R_P, 1._R_P, qR, qaR)
   out(1:NV+3,1) = qaL
   call ruth_euler_flux(NV, d, qL, qaL, out(1:NV,2))
   call ruth_euler_eigenvectors(NV, 1.4_R_P, d, qaL, el, er)
   do j=1, NV ! no reshape: an array temporary in device code comes from the device heap
      out((j-1)*NV+1:j*NV,3) = el(:,j)
   enddo
   call ruth_euler_speeds_einfeldt(NV, 1.4_R_P, d, qaL, qaR, out(1,4), out(2,4))
   call ruth_euler_llf(NV, 1.4_R_P, d, qL, qR, out(1:NV,5))
   call ruth_euler_hll(NV, 1.4_R_P, d, qL, qR, out(1:NV,6))
   call ruth_euler_hllc(NV, 1.4_R_P, d, qL, qR, out(1:NV,7))
   call ruth_euler_riemann(RUTH_EULER_SOLVER_HLLC, NV, 1.4_R_P, d, qL, qR, out(1:NV,8))
   call ruth_euler_conservative_to_auxiliary_nv10(1.4_R_P, 1._R_P, qL, out(1:NV+3,9))
   call ruth_euler_flux_nv10(d, qL, qaL, out(1:NV,10))
   call ruth_euler_eigenvectors_nv10(1.4_R_P, d, qaL, el, er)
   do j=1, NV
      out((j-1)*NV+1:j*NV,11) = el(:,j)
      out((j-1)*NV+1:j*NV,12) = er(:,j)
   enddo
   call ruth_euler_eigenvalues_nv10(d, qaL, out(1:NV,13))
   call ruth_euler_roe_average_nv10(1.4_R_P, qaL, qaR, out(1:NV+3,14))
   out(1:NV,15) = qL ! the advected components are the caller's: they stay as they are
   call ruth_euler_primitive_to_conservative_nv10(1.4_R_P, qaL(RUTH_IA_R), qaL(RUTH_IA_U), qaL(RUTH_IA_V), &
                                                  qaL(RUTH_IA_W), qaL(RUTH_IA_P), out(1:NV,15))
   ! width 5: the instances compiled with the advected loops removed, on the Euler components of the same states
   q5L = qL(1:5)
   q5R = qR(1:5)
   call ruth_euler_conservative_to_auxiliary_nv5(1.4_R_P, 1._R_P, q5L, qa5L)
   call ruth_euler_conservative_to_auxiliary_nv5(1.4_R_P, 1._R_P, q5R, qa5R)
   out(1:8,16) = qa5L
   call ruth_euler_flux_nv5(d, q5L, qa5L, out(1:5,17))
   call ruth_euler_eigenvectors_nv5(1.4_R_P, d, qa5L, el5, er5)
   do j=1, 5
      out((j-1)*5+1:j*5,18) = el5(:,j)
      out((j-1)*5+1:j*5,19) = er5(:,j)
   enddo
   call ruth_euler_eigenvalues_nv5(d, qa5L, out(1:5,20))
   call ruth_euler_roe_average_nv5(1.4_R_P, qa5L, qa5R, out(1:8,21))
   call ruth_euler_primitive_to_conservative_nv5(1.4_R_P, qa5L(RUTH_IA_R), qa5L(RUTH_IA_U), qa5L(RUTH_IA_V), &
                                                 qa5L(RUTH_IA_W), qa5L(RUTH_IA_P), out(1:5,22))
   call ruth_euler_exact_flux(NV, 1.4_R_P, d, qL, qR, out(1:NV,NK))
   endsubroutine kernels
endprogram ruth_test_device
