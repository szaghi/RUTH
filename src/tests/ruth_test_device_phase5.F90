!< RUTH test: the kernels of phase 5 compute the same on the device as on the host (plan #1, G5).
program ruth_test_device_phase5
!< RUTH test: the kernels of phase 5 compute the same on the device as on the host (plan #1, G5).
!<
!< 100,000 random pairs, three directions: each kernel of the barotropic Euler system (step 5.1), of ideal MHD with and
!< without cleaning (5.2-5.4) and of barotropic MHD (5.5), dispatchers included, called in an `!$acc parallel loop` and
!< in a host loop over the same inputs (`ruth_test_device`'s design, step 3.4). The barotropic law of the caller-EOS
!< kernels is a polytrope `P = rho^1.4`; its pressures and sound speeds are computed on the host and passed in, so no
!< math library's `pow` enters the comparison. Built with `--varset nofma` the two must agree bitwise; without it every
!< kernel agrees to 1e-13 of the size of its output (HLLD's fallback flag is one of the outputs, 0 or 1: a branch that
!< FMA flips fails the gate). In a host build the parallel loop runs on the host and the check is trivial.
use penf, only : I4P, I8P, R8P
use ruth
use ruth_test_random, only : ruth_test_seed
implicit none

integer(I4P), parameter :: N = 100000_I4P  !< Pairs.
integer,      parameter :: IK = merge(I8P, I4P, R_P == R8P) !< The integer kind of R_P's size.
integer(I4P), parameter :: NK = 25_I4P     !< Kernels.
integer(I4P), parameter :: NOUT = 64_I4P   !< Values per kernel and pair (the largest: the MHD eigenvectors).
integer(I4P), parameter :: NE = 10_I4P     !< Host-computed equation-of-state values per pair.
character(14), parameter :: NAMES(NK) = ['iso llf       ', 'iso hll       ', 'iso hllc      ', 'baro hllc     ', &
                                         'iso dispatch  ', 'baro er       ', 'mhd c2a       ', 'mhd flux      ', &
                                         'mhd el        ', 'mhd er        ', 'mhd llf       ', 'mhd hll       ', &
                                         'mhd hlld      ', 'glm hlld      ', 'eglm hlld     ', 'backbone      ', &
                                         'eglm backbone ', 'mhd dispatch  ', 'fast speed    ', 'mhd iso hlld  ', &
                                         'mhd baro hlld ', 'iso glm hlld  ', 'iso backbone  ', 'mhd baro el   ', &
                                         'mhd iso disp. ']
real(R_P), parameter    :: G_POLY = 1.4_R_P !< Exponent of the polytrope.
real(R_P), parameter    :: GAMMA = 5._R_P / 3._R_P !< Specific heats ratio of ideal MHD.
real(R_P), parameter    :: CH = 2._R_P      !< Cleaning speed.
real(R_P), parameter    :: C02 = 1.3_R_P    !< Isothermal sound speed squared.
real(R_P), allocatable  :: eL(:,:), eR(:,:), mL(:,:), mR(:,:), eos(:,:), host(:,:,:), dev(:,:,:) !< Inputs, outputs.
real(R_P)               :: x(20), r, p                     !< Deviates, primitives.
integer(I8P)            :: differing(NK)                   !< Values differing bitwise, per kernel.
real(R_P)               :: worst(NK)                       !< Largest relative difference, per kernel.
integer(I4P)            :: i, d, k, j                      !< Counters.

call ruth_test_seed('ruth_test_device_phase5')
allocate(eL(5,N), eR(5,N), mL(9,N), mR(9,N), eos(NE,N), host(NOUT,NK,N), dev(NOUT,NK,N))
do i=1, N
   call random_number(x)
   r = 10._R_P**(2._R_P * x(1) - 1._R_P)
   eL(:,i) = [r, r * (4._R_P * x(3) - 2._R_P), r * (4._R_P * x(4) - 2._R_P), r * (4._R_P * x(5) - 2._R_P), 0._R_P]
   p = 10._R_P**(2._R_P * x(2) - 1._R_P)
   call ruth_mhd_primitive_to_conservative(GAMMA, r, 4._R_P * x(3) - 2._R_P, 4._R_P * x(4) - 2._R_P, &
                                           4._R_P * x(5) - 2._R_P, p, 4._R_P * x(6) - 2._R_P, 4._R_P * x(7) - 2._R_P, &
                                           4._R_P * x(8) - 2._R_P, mL(1:8,i))
   mL(9,i) = 2._R_P * x(9) - 1._R_P
   r = 10._R_P**(2._R_P * x(11) - 1._R_P)
   eR(:,i) = [r, r * (4._R_P * x(13) - 2._R_P), r * (4._R_P * x(14) - 2._R_P), r * (4._R_P * x(15) - 2._R_P), 0._R_P]
   p = 10._R_P**(2._R_P * x(12) - 1._R_P)
   call ruth_mhd_primitive_to_conservative(GAMMA, r, 4._R_P * x(13) - 2._R_P, 4._R_P * x(14) - 2._R_P, &
                                           4._R_P * x(15) - 2._R_P, p, 4._R_P * x(16) - 2._R_P, &
                                           4._R_P * x(17) - 2._R_P, 4._R_P * x(18) - 2._R_P, mR(1:8,i))
   mR(9,i) = 2._R_P * x(19) - 1._R_P
   ! the polytrope, on the host: Euler (1-5) and MHD (6-10) pressures, sound speeds, Roe (Euler) or mean (MHD) speed
   call polytrope(eL(1,i), eR(1,i), eos(1:5,i))
   call polytrope(mL(1,i), mR(1,i), eos(6:10,i))
enddo
differing = 0_I8P
worst = 0._R_P
do d=1, 3
   host = 0._R_P
   dev = 0._R_P
   do i=1, N
      call kernels(d, eL(:,i), eR(:,i), mL(:,i), mR(:,i), eos(:,i), host(:,:,i))
   enddo
   !$acc parallel loop gang vector copyin(eL, eR, mL, mR, eos) copy(dev)
   do i=1, N
      call kernels(d, eL(:,i), eR(:,i), mL(:,i), mR(:,i), eos(:,i), dev(:,:,i))
   enddo
   do k=1, NK ! loops, not whole-array expressions: ifx puts their temporaries on the stack
      do i=1, N
         do j=1, NOUT
            if (transfer(dev(j,k,i), 0_IK) /= transfer(host(j,k,i), 0_IK)) differing(k) = differing(k) + 1_I8P
         enddo
         worst(k) = max(worst(k), maxval(abs(dev(:,k,i) - host(:,k,i))) / max(maxval(abs(host(:,k,i))), tiny(1._R_P)))
      enddo
   enddo
enddo
do k=1, NK
   print '(A,A,A,I0,A,ES10.2)', '# ', NAMES(k), ': differing bitwise ', differing(k), ', largest relative ', worst(k)
enddo
#if defined RUTH_NOFMA || !defined _OPENACC
if (any(differing > 0_I8P)) error stop 'ruth_test_device_phase5: host and device differ bitwise'
print '(A)', 'ruth_test_device_phase5: ok (bitwise)'
#else
if (any(worst > 1.e-13_R_P)) error stop 'ruth_test_device_phase5: host and device differ by more than 1e-13'
print '(A)', 'ruth_test_device_phase5: ok (to 1e-13; build with --varset nofma for bitwise)'
#endif

contains
   subroutine polytrope(rL, rR, e)
   !< The polytrope's pressures, sound speeds and the speed of the Roe average (secant) of a pair, on the host.
   real(R_P), intent(in)  :: rL, rR !< Densities.
   real(R_P), intent(out) :: e(5)   !< pL, pR, aL, aR, Roe sound speed.
   real(R_P)              :: rm     !< Mean density.

   e(1) = rL**G_POLY ; e(2) = rR**G_POLY
   e(3) = sqrt(G_POLY * e(1) / rL) ; e(4) = sqrt(G_POLY * e(2) / rR)
   rm = ruth_euler_baro_mean_density(rL, rR)
   e(5) = ruth_euler_baro_roe_sound_speed(rL, rR, e(1), e(2), sqrt(G_POLY * rm**(G_POLY - 1._R_P)))
   endsubroutine polytrope

   subroutine kernels(d, eL, eR, mL, mR, e, out)
   !< Every kernel on one pair; the results packed in the columns of `out`, zeros elsewhere.
   !$acc routine seq
   integer(I4P), intent(in)  :: d                     !< Direction.
   real(R_P),    intent(in)  :: eL(5), eR(5)          !< Barotropic Euler states.
   real(R_P),    intent(in)  :: mL(9), mR(9)          !< MHD states (GLM: psi last).
   real(R_P),    intent(in)  :: e(NE)                 !< Host-computed polytrope values.
   real(R_P),    intent(out) :: out(NOUT,NK)          !< Results.
   real(R_P)                 :: qa(8), qa5L(8), qa5R(8), el5(5,5), er5(5,5) !< Euler auxiliary states, eigenvectors.
   real(R_P)                 :: maL(11), maR(11), avg(11), lvec(8,8), rvec(8,8) !< MHD auxiliary states, eigenvectors.
   real(R_P)                 :: xL(9), xR(9)          !< EGLM states.
   logical                   :: fb                    !< Fallback flag.
   integer(I4P)              :: j                     !< Counter.

   do j=1, NK
      out(:,j) = 0._R_P
   enddo
   ! barotropic Euler
   call ruth_euler_iso_llf(c02, d, eL, eR, out(1:5,1))
   call ruth_euler_iso_hll(c02, d, eL, eR, out(1:5,2))
   call ruth_euler_iso_hllc(c02, d, eL, eR, out(1:5,3))
   call ruth_euler_baro_hllc(d, eL, eR, e(1), e(2), e(3), e(4), e(5), out(1:5,4))
   call ruth_euler_iso_riemann(RUTH_EULER_SOLVER_HLLC, c02, d, eL, eR, out(1:5,5))
   call ruth_euler_baro_conservative_to_auxiliary(eL, e(1), 0._R_P, e(3), qa5L)
   call ruth_euler_baro_conservative_to_auxiliary(eR, e(2), 0._R_P, e(4), qa5R)
   call ruth_euler_baro_roe_average(qa5L, qa5R, e(5), e(1), qa)
   call ruth_euler_baro_eigenvectors(d, qa, el5, er5)
   do j=1, 5
      out((j-1)*5+1:j*5,6) = er5(:,j)
   enddo
   ! ideal MHD
   call ruth_mhd_conservative_to_auxiliary(GAMMA, 1._R_P, mL(1:8), maL)
   call ruth_mhd_conservative_to_auxiliary(GAMMA, 1._R_P, mR(1:8), maR)
   out(1:11,7) = maL
   call ruth_mhd_flux(d, mL(1:8), maL, out(1:8,8))
   call ruth_mhd_face_average(GAMMA, maL, maR, avg)
   call ruth_mhd_eigenvectors(GAMMA, d, avg, lvec, rvec)
   do j=1, 8 ! no reshape: an array temporary in device code comes from the device heap
      out((j-1)*8+1:j*8,9) = lvec(:,j)
      out((j-1)*8+1:j*8,10) = rvec(:,j)
   enddo
   call ruth_mhd_llf(GAMMA, d, mL(1:8), mR(1:8), out(1:8,11))
   call ruth_mhd_hll(GAMMA, d, mL(1:8), mR(1:8), out(1:8,12))
   call ruth_mhd_hlld(GAMMA, d, mL(1:8), mR(1:8), out(1:8,13), fb) ; out(9,13) = merge(1._R_P, 0._R_P, fb)
   call ruth_mhd_glm_hlld(CH, GAMMA, d, mL, mR, out(1:9,14), fb) ; out(10,14) = merge(1._R_P, 0._R_P, fb)
   xL = mL ; xL(5) = mL(5) + 0.5_R_P * mL(9)**2
   xR = mR ; xR(5) = mR(5) + 0.5_R_P * mR(9)**2
   call ruth_mhd_eglm_hlld(CH, GAMMA, d, xL, xR, out(1:9,15), fb) ; out(10,15) = merge(1._R_P, 0._R_P, fb)
   call ruth_mhd_backbone_flux(GAMMA, d, mL(1:8), mR(1:8), out(1:8,16))
   call ruth_mhd_eglm_backbone_flux(CH, GAMMA, d, xL, xR, out(1:9,17))
   call ruth_mhd_riemann(RUTH_MHD_SOLVER_HLLD, GAMMA, d, mL(1:8), mR(1:8), out(1:8,18), fb)
   out(9,18) = merge(1._R_P, 0._R_P, fb)
   out(1,19) = ruth_mhd_fast_speed(d, maL)
   ! barotropic MHD
   call ruth_mhd_iso_hlld(c02, d, mL(1:8), mR(1:8), out(1:8,20), fb) ; out(9,20) = merge(1._R_P, 0._R_P, fb)
   call ruth_mhd_baro_hlld(d, mL(1:8), mR(1:8), e(6), e(7), e(8), e(9), out(1:8,21), fb)
   out(9,21) = merge(1._R_P, 0._R_P, fb)
   call ruth_mhd_iso_glm_hlld(CH, c02, d, mL, mR, out(1:9,22), fb) ; out(10,22) = merge(1._R_P, 0._R_P, fb)
   call ruth_mhd_iso_backbone_flux(c02, d, mL(1:8), mR(1:8), out(1:8,23))
   call ruth_mhd_baro_conservative_to_auxiliary(mL(1:8), e(6), 0._R_P, e(8), maL)
   call ruth_mhd_baro_conservative_to_auxiliary(mR(1:8), e(7), 0._R_P, e(9), maR)
   call ruth_mhd_baro_face_average(maL, maR, e(6), e(10), avg)
   call ruth_mhd_baro_eigenvectors(d, avg, lvec, rvec)
   do j=1, 8
      out((j-1)*8+1:j*8,24) = lvec(:,j)
   enddo
   call ruth_mhd_iso_riemann(RUTH_MHD_SOLVER_HLLD, c02, d, mL(1:8), mR(1:8), out(1:8,25), fb)
   out(9,25) = merge(1._R_P, 0._R_P, fb)
   endsubroutine kernels
endprogram ruth_test_device_phase5
