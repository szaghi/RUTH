!< RUTH test: the MHD Riemann solvers are mirror-symmetric, bit for bit (ADAM #138, #166, #176).
program ruth_test_mhd_mirror
!< RUTH test: the MHD Riemann solvers are mirror-symmetric, bit for bit (ADAM #138, #166, #176).
!<
!< FLUME's `test_flume_mirror_riemann`, moved here by szaghi/adam#176 step 4.1 with FLUME's states. A face and its mirror
!< image must get fluxes equal bit for bit, or the WENO sensor of FLUME's flux correction can decide differently at the
!< two, and one flipped face turns a round-off seed into a 1e-4 defect (the rotor, szaghi/adam#154). No tolerance-based
!< test sees an ulp: this one compares `F(P qR, P qL)` with `-P F(qL, qR)` with `==` (`P` the mirror).
!<
!< On N random pairs (density and pressure log-uniform in [0.1, 10], velocity and field components in [-1, 1], `psi` in
!< [-0.5, 0.5], `c_h = 2`), for LLF, HLL and HLLD of the ideal MHD (`ruth_mhd_*`, `gamma = 5/3`), GLM (`ruth_mhd_glm_*`)
!< and EGLM (`ruth_mhd_eglm_*`) solvers and of the isothermal MHD and GLM solvers (`ruth_mhd_iso_*`, `c0^2 = 1`: FLUME's
!< isothermal library calls the caller-EOS entry points with these `p = c0^2 rho`, `a = c0`, the same arithmetic),
!< under the four mirrors of ideal MHD: the inversion (`u -> -u`, `B -> B`, `psi -> -psi`), the reflection of the face
!< normal (`u_n -> -u_n`, `B_t -> -B_t`, `psi -> -psi`), and both with `B -> -B` too (`psi` then keeps its sign). Two
!< passes: 2-D states (`w = B_z = 0`), x and y faces (FLUME's default), and 3-D states, every component non-zero, the
!< three directions (FLUME's `--3d`: the three-term sums `ruth_mhd_sum3` then carry terms of either sign, and the test
!< passes only if they are odd under negation). Every count must be zero where FMA contraction is off (gfortran,
!< the OpenACC modes with `--varset nofma`: RUTH_NOFMA), as `ruth_test_euler_fluxes`'s mirror check: a fused
!< `a*b - c*d` rounds a face and its mirror image differently (ADAM #138, #166), so with contraction on (nvfortran's
!< default, its CPU modes always) the fluxes must agree
!< within TOL_MIRROR_HLLC relative to the pair's largest flux component, and the counts are reported. The largest
!< relative difference of each row is printed. R8P (FLUME's), FoBiS and fpm.
use penf,             only : I4P, R8P
use ruth,             only : RUTH_IQ_BX, RUTH_IQ_PSI, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_NV_MHD, RUTH_NV_MHD_GLM,           &
                             ruth_mhd_baro_primitive_to_conservative, ruth_mhd_eglm_hll, ruth_mhd_eglm_hlld,       &
                             ruth_mhd_eglm_llf, ruth_mhd_glm_hll, ruth_mhd_glm_hlld, ruth_mhd_glm_llf,             &
                             ruth_mhd_hll, ruth_mhd_hlld, ruth_mhd_iso_glm_hll, ruth_mhd_iso_glm_hlld,             &
                             ruth_mhd_iso_glm_llf, ruth_mhd_iso_hll, ruth_mhd_iso_hlld, ruth_mhd_iso_llf,          &
                             ruth_mhd_llf, ruth_mhd_primitive_to_conservative
use ruth_test_parameters, only : TOL_MIRROR_HLLC
use ruth_test_random, only : ruth_test_seed
implicit none

integer(I4P), parameter :: N=200000_I4P         !< Random pairs number (per pass), FLUME's.
integer(I4P), parameter :: NM=5_I4P             !< Models number: MHD, GLM, EGLM, isothermal MHD, isothermal GLM.
integer(I4P), parameter :: NS=3_I4P             !< Solvers number: LLF, HLL, HLLD.
integer(I4P), parameter :: NP=4_I4P             !< Mirrors number.
real(R8P),    parameter :: GAMMA=5._R8P/3._R8P  !< Specific heats ratio.
real(R8P),    parameter :: C02=1._R8P           !< Isothermal sound speed squared.
real(R8P),    parameter :: CH=2._R8P            !< Cleaning speed.
character(len=8)        :: model_name(NM)       !< Models names.
character(len=4)        :: solver_name(NS)      !< Solvers names.
integer(I4P)            :: miss(NP,NS,NM,2)     !< Pairs whose flux is not mirrored bit for bit, per pass.
real(R8P)               :: worst(NP,NS,NM,2)    !< Largest relative mirror difference, per pass.
real(R8P)               :: rel                  !< Relative mirror difference of a pair.
logical                 :: bitwise              !< The mirror must hold bit for bit (FMA contraction off).
integer(I4P)            :: i, d, m, s, p, pass  !< Counters.
logical                 :: is_3d                !< 3-D states.
real(R8P)               :: pL(8), pR(8)         !< Primitive states.
real(R8P)               :: psi(2)               !< Cleaning scalars.
real(R8P)               :: x                    !< Random number.

model_name  = ['mhd     ', 'glm     ', 'eglm    ', 'iso     ', 'iso-glm ']
solver_name = ['LLF ', 'HLL ', 'HLLD']
call ruth_test_seed('ruth_test_mhd_mirror')
miss = 0
worst = 0._R8P
#if defined __GFORTRAN__ || defined RUTH_NOFMA
bitwise = .true.
#else
bitwise = .false.
#endif
do pass=1, 2
   is_3d = pass == 2
   do i=1, N
      call random_number(x)
      d = 1 + int(x * merge(3._R8P, 2._R8P, is_3d), I4P)
      call random_prim(prim=pL)
      call random_prim(prim=pR)
      call random_number(psi)
      psi = psi - 0.5_R8P
      do m=1, NM
         do s=1, NS
            do p=1, NP
               if (.not.is_mirrored(m=m, s=s, p=p, d=d, pL=pL, pR=pR, psi=psi, rel=rel)) &
                  miss(p,s,m,pass) = miss(p,s,m,pass) + 1
               worst(p,s,m,pass) = max(worst(p,s,m,pass), rel)
            enddo
         enddo
      enddo
   enddo
   print '(A,I0,A)', '# mirror mismatches per ', N, ' pairs, '//merge('3-D states', '2-D states', is_3d)// &
                     ' (inversion, reflection, both with B -> -B)'
   do m=1, NM
      do s=1, NS
         print '(A,4I8,ES11.2)', '#    '//model_name(m)//solver_name(s), miss(:,s,m,pass), maxval(worst(:,s,m,pass))
      enddo
   enddo
enddo
if (bitwise .and. any(miss /= 0)) then
   print '(A,I0)', 'ruth_test_mhd_mirror: fluxes not mirrored bit for bit: ', sum(miss)
   error stop 1
elseif (.not.bitwise .and. maxval(worst) > TOL_MIRROR_HLLC) then
   print '(A,ES11.2)', 'ruth_test_mhd_mirror: FMA contraction on, fluxes not mirrored within TOL_MIRROR_HLLC: ', &
                       maxval(worst)
   error stop 1
endif
if (.not.bitwise) print '(A,ES11.2,A)', '# FMA contraction on: mirrored within ', maxval(worst),     &
                                         ' (TOL_MIRROR_HLLC); bit for bit only without it (the OpenACC '// &
                                         'modes, --varset nofma)'
print '(A,I0,A)', 'ruth_test_mhd_mirror: ok (', 2 * N, ' pairs x 5 models x 3 solvers x 4 mirrors)'

contains
   subroutine random_prim(prim)
   !< Return a random admissible primitive state `(r, u, v, w, p, bx, by, bz)`, `w = bz = 0` in the 2-D pass.
   real(R8P), intent(out) :: prim(8) !< Primitive state.
   real(R8P)              :: u(8)    !< Random numbers.

   call random_number(u)
   prim(1) = 10._R8P**(-1._R8P + 2._R8P * u(1))
   prim(5) = 10._R8P**(-1._R8P + 2._R8P * u(5))
   prim(2:4) = 2._R8P * u(2:4) - 1._R8P
   prim(6:8) = 2._R8P * u(6:8) - 1._R8P
   if (.not.is_3d) then
      prim(4) = 0._R8P
      prim(8) = 0._R8P
   endif
   endsubroutine random_prim

   pure subroutine mirror_signs(p, d, sg)
   !< Return the signs of mirror `p` at a face of direction `d` on the conservative state.
   integer(I4P), intent(in)  :: p                   !< Mirror.
   integer(I4P), intent(in)  :: d                   !< Direction.
   real(R8P),    intent(out) :: sg(RUTH_NV_MHD_GLM) !< Signs.

   sg = 1._R8P
   select case(p)
   case(1, 3) ! inversion
      sg(RUTH_IQ_RU:RUTH_IQ_RU+2) = -1._R8P
      sg(RUTH_IQ_PSI) = -1._R8P
   case(2, 4) ! reflection of the face normal
      sg(RUTH_IQ_RU+d-1) = -1._R8P
      sg(RUTH_IQ_BX:RUTH_IQ_BX+2) = -1._R8P
      sg(RUTH_IQ_BX+d-1) = 1._R8P
      sg(RUTH_IQ_PSI) = -1._R8P
   endselect
   if (p >= 3) then ! with B -> -B
      sg(RUTH_IQ_BX:RUTH_IQ_BX+2) = -sg(RUTH_IQ_BX:RUTH_IQ_BX+2)
      sg(RUTH_IQ_PSI) = -sg(RUTH_IQ_PSI)
   endif
   endsubroutine mirror_signs

   function is_mirrored(m, s, p, d, pL, pR, psi, rel) result(ok)
   !< Return true if the flux of the mirrored pair is the mirrored flux, bit for bit, and in `rel` their largest
   !< difference relative to the pair's largest flux component.
   integer(I4P), intent(in) :: m, s, p, d          !< Model, solver, mirror, direction.
   real(R8P),    intent(in) :: pL(8), pR(8)        !< Primitive states.
   real(R8P),    intent(in) :: psi(2)              !< Cleaning scalars.
   real(R8P),    intent(out):: rel                 !< Largest relative difference.
   logical                  :: ok                  !< Result.
   real(R8P)                :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R8P)                :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R8P)                :: f(RUTH_NV_MHD_GLM)  !< Flux.
   real(R8P)                :: fm(RUTH_NV_MHD_GLM) !< Flux of the mirrored pair.
   real(R8P)                :: sg(RUTH_NV_MHD_GLM) !< Mirror signs.
   integer(I4P)             :: nv                  !< Variables number of the model.

   nv = merge(RUTH_NV_MHD, RUTH_NV_MHD_GLM, m == 1 .or. m == 4)
   call to_conservative(m=m, prim=pL, psi=psi(1), q=qL)
   call to_conservative(m=m, prim=pR, psi=psi(2), q=qR)
   call mirror_signs(p=p, d=d, sg=sg)
   f = 0._R8P ; fm = 0._R8P
   call solver(m=m, s=s, d=d, qL=qL, qR=qR, f=f)
   call solver(m=m, s=s, d=d, qL=sg*qR, qR=sg*qL, f=fm)
   ! FLUME's `fm == -sg f`, written without an equality of reals (-Wcompare-reals): the same truth for every value
   ! (+-0 equal, NaN unequal), as RUTH's HLLD writes its ties
   ok = all(fm(1:nv) <= -sg(1:nv) * f(1:nv) .and. fm(1:nv) >= -sg(1:nv) * f(1:nv))
   rel = maxval(abs(fm(1:nv) + sg(1:nv) * f(1:nv))) / max(maxval(abs(f(1:nv))), tiny(1._R8P))
   endfunction is_mirrored

   subroutine to_conservative(m, prim, psi, q)
   !< Return the conservative state of model `m` (the isothermal ones with the inert energy slot, zero).
   integer(I4P), intent(in)  :: m                  !< Model.
   real(R8P),    intent(in)  :: prim(8)            !< Primitive state.
   real(R8P),    intent(in)  :: psi                !< Cleaning scalar.
   real(R8P),    intent(out) :: q(RUTH_NV_MHD_GLM) !< Conservative state.

   q = 0._R8P
   if (m <= 3) then
      call ruth_mhd_primitive_to_conservative(gamma=GAMMA, r=prim(1), u=prim(2), v=prim(3), w=prim(4), p=prim(5), &
                                              bx=prim(6), by=prim(7), bz=prim(8), q=q(1:RUTH_NV_MHD))
   else
      call ruth_mhd_baro_primitive_to_conservative(r=prim(1), u=prim(2), v=prim(3), w=prim(4), bx=prim(6), by=prim(7), &
                                                   bz=prim(8), q=q(1:RUTH_NV_MHD))
   endif
   q(RUTH_IQ_PSI) = psi
   if (m == 3) q(RUTH_IQ_RE) = q(RUTH_IQ_RE) + 0.5_R8P * psi**2
   endsubroutine to_conservative

   subroutine solver(m, s, d, qL, qR, f)
   !< Compute the flux of model `m` with solver `s`.
   integer(I4P), intent(in)    :: m, s, d             !< Model, solver, direction.
   real(R8P),    intent(in)    :: qL(RUTH_NV_MHD_GLM) !< Left state.
   real(R8P),    intent(in)    :: qR(RUTH_NV_MHD_GLM) !< Right state.
   real(R8P),    intent(inout) :: f(RUTH_NV_MHD_GLM)  !< Flux.
   logical                     :: fallback            !< HLLD fallback flag.

   select case(10 * m + s)
   case(11) ; call ruth_mhd_llf(gamma=GAMMA, d=d, qL=qL(1:RUTH_NV_MHD), qR=qR(1:RUTH_NV_MHD), f=f(1:RUTH_NV_MHD))
   case(12) ; call ruth_mhd_hll(gamma=GAMMA, d=d, qL=qL(1:RUTH_NV_MHD), qR=qR(1:RUTH_NV_MHD), f=f(1:RUTH_NV_MHD))
   case(13) ; call ruth_mhd_hlld(gamma=GAMMA, d=d, qL=qL(1:RUTH_NV_MHD), qR=qR(1:RUTH_NV_MHD), f=f(1:RUTH_NV_MHD), &
                                 fallback=fallback)
   case(21) ; call ruth_mhd_glm_llf(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(22) ; call ruth_mhd_glm_hll(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(23) ; call ruth_mhd_glm_hlld(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f, fallback=fallback)
   case(31) ; call ruth_mhd_eglm_llf(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(32) ; call ruth_mhd_eglm_hll(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(33) ; call ruth_mhd_eglm_hlld(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f, fallback=fallback)
   case(41) ; call ruth_mhd_iso_llf(c02=C02, d=d, qL=qL(1:RUTH_NV_MHD), qR=qR(1:RUTH_NV_MHD), f=f(1:RUTH_NV_MHD))
   case(42) ; call ruth_mhd_iso_hll(c02=C02, d=d, qL=qL(1:RUTH_NV_MHD), qR=qR(1:RUTH_NV_MHD), f=f(1:RUTH_NV_MHD))
   case(43) ; call ruth_mhd_iso_hlld(c02=C02, d=d, qL=qL(1:RUTH_NV_MHD), qR=qR(1:RUTH_NV_MHD), f=f(1:RUTH_NV_MHD), &
                                     fallback=fallback)
   case(51) ; call ruth_mhd_iso_glm_llf(ch=CH, c02=C02, d=d, qL=qL, qR=qR, f=f)
   case(52) ; call ruth_mhd_iso_glm_hll(ch=CH, c02=C02, d=d, qL=qL, qR=qR, f=f)
   case(53) ; call ruth_mhd_iso_glm_hlld(ch=CH, c02=C02, d=d, qL=qL, qR=qR, f=f, fallback=fallback)
   endselect
   endsubroutine solver
endprogram ruth_test_mhd_mirror
