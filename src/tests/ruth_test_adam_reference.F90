!< RUTH test: the frozen copies of FLUME's kernels build, link and are consistent, `F(q, q) = f(q)`.
program ruth_test_adam_reference
!< RUTH test: the frozen copies of FLUME's kernels build, link and are consistent, `F(q, q) = f(q)`.
!<
!< The copies in src/tests/adam_reference are the reference the port is tested against (plan step 1.2): this program
!< only proves that every one of their modules compiles in RUTH's build and that each Riemann solver they hold returns
!< the physical flux for two equal states, on random admissible states and in the three directions. It tests nothing
!< of RUTH: it guards the reference itself (a copy damaged or compiled with the wrong widths fails here first).
use adam_flume_eos_tables_library, only : register_barotropic_table
use adam_flume_euler_library,       only : e5_c2a=>conservative_to_auxiliary, e5_flux=>compute_flux,                   &
                                           e5_llf=>compute_riemann_llf, e5_hll=>compute_riemann_hll,                  &
                                           e5_hllc=>compute_riemann_hllc
use adam_flume_euler_de_library,    only : e6_c2a=>conservative_to_auxiliary, e6_flux=>compute_flux,                   &
                                           e6_llf=>compute_riemann_llf, e6_hll=>compute_riemann_hll,                  &
                                           e6_hllc=>compute_riemann_hllc
use adam_flume_euler_ps_library,    only : e9_c2a=>conservative_to_auxiliary, e9_flux=>compute_flux,                   &
                                           e9_llf=>compute_riemann_llf, e9_hll=>compute_riemann_hll,                  &
                                           e9_hllc=>compute_riemann_hllc
use adam_flume_euler_de_ps_library, only : e10_c2a=>conservative_to_auxiliary, e10_flux=>compute_flux,                 &
                                           e10_llf=>compute_riemann_llf, e10_hll=>compute_riemann_hll,                &
                                           e10_hllc=>compute_riemann_hllc
use adam_flume_euler_iso_library,   only : ei_c2a=>conservative_to_auxiliary, ei_flux=>compute_flux,                   &
                                           ei_llf=>compute_riemann_llf, ei_hll=>compute_riemann_hll,                  &
                                           ei_hllc=>compute_riemann_hllc
use adam_flume_euler_baro_library,  only : eb_c2a=>conservative_to_auxiliary, eb_flux=>compute_flux,                   &
                                           eb_llf=>compute_riemann_llf, eb_hll=>compute_riemann_hll,                  &
                                           eb_hllc=>compute_riemann_hllc
use adam_flume_mhd_library,         only : m_c2a=>mhd_conservative_to_auxiliary, m_flux=>mhd_flux,                     &
                                           m_p2c=>mhd_primitive_to_conservative
use adam_flume_mhd_riemann_library, only : m_llf=>mhd_riemann_llf, m_hll=>mhd_riemann_hll, m_hlld=>mhd_riemann_hlld
use adam_flume_mhd_iso_library,     only : mi_c2a=>mhd_conservative_to_auxiliary, mi_flux=>mhd_flux,                   &
                                           mi_p2c=>mhd_primitive_to_conservative, mi_llf=>mhd_riemann_llf,            &
                                           mi_hll=>mhd_riemann_hll, mi_hlld=>mhd_riemann_hlld
use adam_flume_mhd_baro_library,    only : mb_c2a=>mhd_conservative_to_auxiliary, mb_flux=>mhd_flux,                   &
                                           mb_p2c=>mhd_primitive_to_conservative, mb_llf=>mhd_riemann_llf,            &
                                           mb_hll=>mhd_riemann_hll, mb_hlld=>mhd_riemann_hlld
use adam_flume_parameters,          only : NV_AUX, NV_AUX_DE, NV_AUX_DE_PS, NV_AUX_MHD, NV_AUX_PS, NV_EULER,          &
                                           NV_EULER_DE, NV_EULER_DE_PS, NV_EULER_PS, NV_MHD
use penf,                           only : I4P, R8P
use ruth_test_random,     only : ruth_test_seed
implicit none

integer(I4P), parameter :: N_STATES = 1000_I4P     !< Random states per model.
real(R8P),    parameter :: GAMMA = 1.4_R8P         !< Specific heats ratio of the ideal-gas models.
real(R8P),    parameter :: C0_SQUARED = 1._R8P     !< Isothermal models: c0^2, carried by the argument `gamma`.
real(R8P),    parameter :: TOLERANCE = 1.e-12_R8P  !< Relative to the flux and state magnitudes.
real(R8P)               :: table_id                !< Barotropic models: the table id, carried by `gamma`.
integer(I4P)            :: checks                  !< Comparisons made.
integer(I4P)            :: failures                !< Comparisons failed.
integer(I4P)            :: id                      !< Table id.

call ruth_test_seed('ruth_test_adam_reference')
checks = 0_I4P
failures = 0_I4P
id = register_barotropic_table(c0=1._R8P, rho_ref=1._R8P, breaks=[1.5_R8P], exponents=[1._R8P, 1.4_R8P])
if (id == 0_I4P) error stop 'ruth_test_adam_reference: the barotropic table registry is full'
table_id = real(id, R8P)
call check_euler_5
call check_euler_6
call check_euler_9
call check_euler_10
call check_euler_iso(eos=C0_SQUARED, label='euler-iso')
call check_euler_baro(eos=table_id, label='euler-baro')
call check_mhd
call check_mhd_iso(eos=C0_SQUARED, label='mhd-iso')
call check_mhd_baro(eos=table_id, label='mhd-baro')
if (failures > 0_I4P) then
   print '(A,I0,A,I0,A)', 'ruth_test_adam_reference: ', failures, ' of ', checks, ' checks failed'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_adam_reference: ok (', checks, ' checks)'

contains
   subroutine random_primitive(r, u, p, b, s)
   !< A random admissible primitive state: density and pressure in [0.5, 2], velocity and field in [-1, 1], scalars
   !< in [0.1, 1].
   real(R8P), intent(out) :: r    !< Density.
   real(R8P), intent(out) :: u(3) !< Velocity.
   real(R8P), intent(out) :: p    !< Pressure.
   real(R8P), intent(out) :: b(3) !< Magnetic field.
   real(R8P), intent(out) :: s(5) !< Specific advected scalars.
   real(R8P)              :: x(13) !< Uniform deviates.

   call random_number(x)
   r = 0.5_R8P + 1.5_R8P * x(1)
   u = 2._R8P * x(2:4) - 1._R8P
   p = 0.5_R8P + 1.5_R8P * x(5)
   b = 2._R8P * x(6:8) - 1._R8P
   s = 0.1_R8P + 0.9_R8P * x(9:13)
   endsubroutine random_primitive

   subroutine euler_state(nv, gamma, q)
   !< A random ideal-gas Euler state of `nv` components (the components beyond 5 are `rho s`).
   integer(I4P), intent(in)  :: nv    !< Components.
   real(R8P),    intent(in)  :: gamma !< Specific heats ratio.
   real(R8P),    intent(out) :: q(nv) !< Conservative variables.
   real(R8P)                 :: r, u(3), p, b(3), s(5) !< Primitive state.

   call random_primitive(r=r, u=u, p=p, b=b, s=s)
   q(1) = r
   q(2:4) = r * u
   q(5) = p / (gamma - 1._R8P) + 0.5_R8P * r * sum(u**2)
   if (nv > 5_I4P) q(6:nv) = r * s(1:nv-5)
   endsubroutine euler_state

   subroutine compare(label, solver, d, f, fq, q)
   !< Count one comparison of the two-state flux `f` with the physical flux `fq`.
   character(*), intent(in) :: label  !< Model.
   character(*), intent(in) :: solver !< Solver.
   integer(I4P), intent(in) :: d      !< Direction.
   real(R8P),    intent(in) :: f(:)   !< Flux of the solver for two equal states.
   real(R8P),    intent(in) :: fq(:)  !< Physical flux.
   real(R8P),    intent(in) :: q(:)   !< State.
   real(R8P)                :: scale  !< Magnitude the error is measured against.

   checks = checks + 1_I4P
   scale = maxval(abs(fq)) + maxval(abs(q))
   if (.not.(maxval(abs(f - fq)) <= TOLERANCE * scale)) then
      failures = failures + 1_I4P
      if (failures <= 10_I4P) print '(A,1X,A,A,I0,A,ES10.3)', label, solver, ', d=', d, ': |F(q,q) - f(q)| = ', &
                                    maxval(abs(f - fq))
   endif
   endsubroutine compare

   subroutine check_euler_5
   !< Ideal-gas Euler, 5 components.
   real(R8P)    :: q(NV_EULER), qa(NV_AUX), fq(NV_EULER), f(NV_EULER) !< State, auxiliary, fluxes.
   integer(I4P) :: d, n                                                  !< Direction, counter.

   do n=1, N_STATES
      call euler_state(nv=NV_EULER, gamma=GAMMA, q=q)
      call e5_c2a(gamma=GAMMA, R=1._R8P, q=q, qa=qa)
      do d=1, 3
         call e5_flux(d=d, q=q, qa=qa, f=fq)
         call e5_llf(gamma=GAMMA, d=d, qL=q, qR=q, f=f)  ; call compare('euler', 'llf', d, f, fq, q)
         call e5_hll(gamma=GAMMA, d=d, qL=q, qR=q, f=f)  ; call compare('euler', 'hll', d, f, fq, q)
         call e5_hllc(gamma=GAMMA, d=d, qL=q, qR=q, f=f) ; call compare('euler', 'hllc', d, f, fq, q)
      enddo
   enddo
   endsubroutine check_euler_5

   subroutine check_euler_6
   !< Ideal-gas Euler with dual energy, 6 components.
   real(R8P)    :: q(NV_EULER_DE), qa(NV_AUX_DE), fq(NV_EULER_DE), f(NV_EULER_DE) !< State, auxiliary, fluxes.
   integer(I4P) :: d, n                                                             !< Direction, counter.

   do n=1, N_STATES
      call euler_state(nv=NV_EULER_DE, gamma=GAMMA, q=q)
      call e6_c2a(gamma=GAMMA, R=1._R8P, q=q, qa=qa)
      do d=1, 3
         call e6_flux(d=d, q=q, qa=qa, f=fq)
         call e6_llf(gamma=GAMMA, d=d, qL=q, qR=q, f=f)  ; call compare('euler-de', 'llf', d, f, fq, q)
         call e6_hll(gamma=GAMMA, d=d, qL=q, qR=q, f=f)  ; call compare('euler-de', 'hll', d, f, fq, q)
         call e6_hllc(gamma=GAMMA, d=d, qL=q, qR=q, f=f) ; call compare('euler-de', 'hllc', d, f, fq, q)
      enddo
   enddo
   endsubroutine check_euler_6

   subroutine check_euler_9
   !< Ideal-gas Euler with passive scalars, 9 components.
   real(R8P)    :: q(NV_EULER_PS), qa(NV_AUX_PS), fq(NV_EULER_PS), f(NV_EULER_PS) !< State, auxiliary, fluxes.
   integer(I4P) :: d, n                                                             !< Direction, counter.

   do n=1, N_STATES
      call euler_state(nv=NV_EULER_PS, gamma=GAMMA, q=q)
      call e9_c2a(gamma=GAMMA, R=1._R8P, q=q, qa=qa)
      do d=1, 3
         call e9_flux(d=d, q=q, qa=qa, f=fq)
         call e9_llf(gamma=GAMMA, d=d, qL=q, qR=q, f=f)  ; call compare('euler-ps', 'llf', d, f, fq, q)
         call e9_hll(gamma=GAMMA, d=d, qL=q, qR=q, f=f)  ; call compare('euler-ps', 'hll', d, f, fq, q)
         call e9_hllc(gamma=GAMMA, d=d, qL=q, qR=q, f=f) ; call compare('euler-ps', 'hllc', d, f, fq, q)
      enddo
   enddo
   endsubroutine check_euler_9

   subroutine check_euler_10
   !< Ideal-gas Euler with dual energy and passive scalars, 10 components.
   real(R8P)    :: q(NV_EULER_DE_PS), qa(NV_AUX_DE_PS), fq(NV_EULER_DE_PS), f(NV_EULER_DE_PS) !< State, fluxes.
   integer(I4P) :: d, n                                                                         !< Direction, counter.

   do n=1, N_STATES
      call euler_state(nv=NV_EULER_DE_PS, gamma=GAMMA, q=q)
      call e10_c2a(gamma=GAMMA, R=1._R8P, q=q, qa=qa)
      do d=1, 3
         call e10_flux(d=d, q=q, qa=qa, f=fq)
         call e10_llf(gamma=GAMMA, d=d, qL=q, qR=q, f=f)  ; call compare('euler-de-ps', 'llf', d, f, fq, q)
         call e10_hll(gamma=GAMMA, d=d, qL=q, qR=q, f=f)  ; call compare('euler-de-ps', 'hll', d, f, fq, q)
         call e10_hllc(gamma=GAMMA, d=d, qL=q, qR=q, f=f) ; call compare('euler-de-ps', 'hllc', d, f, fq, q)
      enddo
   enddo
   endsubroutine check_euler_10

   subroutine check_euler_iso(eos, label)
   !< Isothermal Euler, 5 components, `gamma` = c0^2.
   real(R8P),    intent(in) :: eos                                       !< EOS argument.
   character(*), intent(in) :: label                                     !< Model.
   real(R8P)                :: q(NV_EULER), qa(NV_AUX), fq(NV_EULER), f(NV_EULER) !< State, auxiliary, fluxes.
   integer(I4P)             :: d, n                                      !< Direction, counter.

   do n=1, N_STATES
      call euler_state(nv=NV_EULER, gamma=GAMMA, q=q)
      call ei_c2a(gamma=eos, R=1._R8P, q=q, qa=qa)
      do d=1, 3
         call ei_flux(d=d, q=q, qa=qa, f=fq)
         call ei_llf(gamma=eos, d=d, qL=q, qR=q, f=f)  ; call compare(label, 'llf', d, f, fq, q)
         call ei_hll(gamma=eos, d=d, qL=q, qR=q, f=f)  ; call compare(label, 'hll', d, f, fq, q)
         call ei_hllc(gamma=eos, d=d, qL=q, qR=q, f=f) ; call compare(label, 'hllc', d, f, fq, q)
      enddo
   enddo
   endsubroutine check_euler_iso

   subroutine check_euler_baro(eos, label)
   !< Barotropic Euler, 5 components, `gamma` = the table id.
   real(R8P),    intent(in) :: eos                                       !< EOS argument.
   character(*), intent(in) :: label                                     !< Model.
   real(R8P)                :: q(NV_EULER), qa(NV_AUX), fq(NV_EULER), f(NV_EULER) !< State, auxiliary, fluxes.
   integer(I4P)             :: d, n                                      !< Direction, counter.

   do n=1, N_STATES
      call euler_state(nv=NV_EULER, gamma=GAMMA, q=q)
      call eb_c2a(gamma=eos, R=1._R8P, q=q, qa=qa)
      do d=1, 3
         call eb_flux(d=d, q=q, qa=qa, f=fq)
         call eb_llf(gamma=eos, d=d, qL=q, qR=q, f=f)  ; call compare(label, 'llf', d, f, fq, q)
         call eb_hll(gamma=eos, d=d, qL=q, qR=q, f=f)  ; call compare(label, 'hll', d, f, fq, q)
         call eb_hllc(gamma=eos, d=d, qL=q, qR=q, f=f) ; call compare(label, 'hllc', d, f, fq, q)
      enddo
   enddo
   endsubroutine check_euler_baro

   subroutine check_mhd
   !< Ideal MHD, 8 components, no divergence control.
   real(R8P)    :: q(NV_MHD), qa(NV_AUX_MHD), fq(NV_MHD), f(NV_MHD) !< State, auxiliary, fluxes.
   real(R8P)    :: r, u(3), p, b(3), s(5)                          !< Primitive state.
   logical      :: fallback                                        !< HLLD fell back to HLL.
   integer(I4P) :: d, n                                            !< Direction, counter.

   do n=1, N_STATES
      call random_primitive(r=r, u=u, p=p, b=b, s=s)
      call m_p2c(gamma=GAMMA, r=r, u=u(1), v=u(2), w=u(3), p=p, bx=b(1), by=b(2), bz=b(3), q=q)
      call m_c2a(gamma=GAMMA, R=1._R8P, q=q, qa=qa)
      do d=1, 3
         call m_flux(d=d, q=q, qa=qa, f=fq)
         call m_llf(gamma=GAMMA, d=d, qL=q, qR=q, f=f)                     ; call compare('mhd', 'llf', d, f, fq, q)
         call m_hll(gamma=GAMMA, d=d, qL=q, qR=q, f=f)                     ; call compare('mhd', 'hll', d, f, fq, q)
         call m_hlld(gamma=GAMMA, d=d, qL=q, qR=q, f=f, fallback=fallback) ; call compare('mhd', 'hlld', d, f, fq, q)
      enddo
   enddo
   endsubroutine check_mhd

   subroutine check_mhd_iso(eos, label)
   !< Isothermal MHD, 8 components, `gamma` = c0^2.
   real(R8P),    intent(in) :: eos                                       !< EOS argument.
   character(*), intent(in) :: label                                     !< Model.
   real(R8P)                :: q(NV_MHD), qa(NV_AUX_MHD), fq(NV_MHD), f(NV_MHD) !< State, auxiliary, fluxes.
   real(R8P)                :: r, u(3), p, b(3), s(5)                    !< Primitive state.
   logical                  :: fallback                                  !< HLLD fell back to HLL.
   integer(I4P)             :: d, n                                      !< Direction, counter.

   do n=1, N_STATES
      call random_primitive(r=r, u=u, p=p, b=b, s=s)
      call mi_p2c(gamma=eos, r=r, u=u(1), v=u(2), w=u(3), p=p, bx=b(1), by=b(2), bz=b(3), q=q)
      call mi_c2a(gamma=eos, R=1._R8P, q=q, qa=qa)
      do d=1, 3
         call mi_flux(d=d, q=q, qa=qa, f=fq)
         call mi_llf(gamma=eos, d=d, qL=q, qR=q, f=f)                     ; call compare(label, 'llf', d, f, fq, q)
         call mi_hll(gamma=eos, d=d, qL=q, qR=q, f=f)                     ; call compare(label, 'hll', d, f, fq, q)
         call mi_hlld(gamma=eos, d=d, qL=q, qR=q, f=f, fallback=fallback) ; call compare(label, 'hlld', d, f, fq, q)
      enddo
   enddo
   endsubroutine check_mhd_iso

   subroutine check_mhd_baro(eos, label)
   !< Barotropic MHD, 8 components, `gamma` = the table id.
   real(R8P),    intent(in) :: eos                                       !< EOS argument.
   character(*), intent(in) :: label                                     !< Model.
   real(R8P)                :: q(NV_MHD), qa(NV_AUX_MHD), fq(NV_MHD), f(NV_MHD) !< State, auxiliary, fluxes.
   real(R8P)                :: r, u(3), p, b(3), s(5)                    !< Primitive state.
   logical                  :: fallback                                  !< HLLD fell back to HLL.
   integer(I4P)             :: d, n                                      !< Direction, counter.

   do n=1, N_STATES
      call random_primitive(r=r, u=u, p=p, b=b, s=s)
      call mb_p2c(gamma=eos, r=r, u=u(1), v=u(2), w=u(3), p=p, bx=b(1), by=b(2), bz=b(3), q=q)
      call mb_c2a(gamma=eos, R=1._R8P, q=q, qa=qa)
      do d=1, 3
         call mb_flux(d=d, q=q, qa=qa, f=fq)
         call mb_llf(gamma=eos, d=d, qL=q, qR=q, f=f)                     ; call compare(label, 'llf', d, f, fq, q)
         call mb_hll(gamma=eos, d=d, qL=q, qR=q, f=f)                     ; call compare(label, 'hll', d, f, fq, q)
         call mb_hlld(gamma=eos, d=d, qL=q, qR=q, f=f, fallback=fallback) ; call compare(label, 'hlld', d, f, fq, q)
      enddo
   enddo
   endsubroutine check_mhd_baro
endprogram ruth_test_adam_reference
