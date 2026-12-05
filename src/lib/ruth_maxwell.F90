!< RUTH, Maxwell's equations in a linear medium: system layer, LLF and HLL, on PRISM's state (D, B).
module ruth_maxwell
!< RUTH, Maxwell's equations in a linear medium: system layer, LLF and HLL, on PRISM's state (D, B).
!<
!< The state is PRISM's (ADAM e47afa81, `adam_prism_physics_object`), so that ADAM passes its arrays without a copy:
!< `q = (Dx, Dy, Dz, Bx, By, Bz)`, the electric displacement **D** and the magnetic induction **B**, not E and H. The
!< medium is linear, isotropic and uniform across the face, `E = D / eps` and `H = B / mu`, with the permittivity `eps`
!< and the permeability `mu` the caller's arguments: no constant of ADAM is inside RUTH (PRISM passes its `EPS0` and
!< `MU0`; its adimensional model `eps = mu = 1`, for which these kernels are its `_adim` flux). PRISM's currents, and
!< its divergence-cleaning scalars, are sources and extra fields of the caller: RUTH's system is the six fields alone,
!<
!< `dD/dt - curl H = 0`,  `dB/dt + curl E = 0`.
!<
!< In direction `n = e_d`, with the tangents taken cyclically (`t1 = e_{mod(d,3)+1}`, `t2 = e_{mod(d+1,3)+1}`, a
!< right-handed frame for every `d`), the physical flux is
!<
!< `F(D_n) = 0`, `F(D_t1) = H_t2`, `F(D_t2) = -H_t1`, `F(B_n) = 0`, `F(B_t1) = -E_t2`, `F(B_t2) = E_t1`,
!<
!< linear in `q`, with the eigenvalues `(-c, -c, 0, 0, +c, +c)`, `c = 1 / sqrt(eps mu)`: the two transverse
!< polarisations travel at `-+c`, the normal components do not move. The flux is ADAM's `compute_convective_fluxes_maxwell`
!< operation for operation (a division by `mu` and by `eps`, the null components `+0`), so the two agree bit for bit.
!<
!< The solvers take the speed from the caller (`ruth_maxwell_light_speed` gives `1 / sqrt(eps mu)` with the operations of
!< ADAM's LLF): LLF (Rusanov) with the speed `c`, HLL with the outer speeds `-c` and `+c` or the caller's. With `c` the
!< light speed both are Godunov's flux on the transverse fields (the jump there is all in the `-+c` waves, and
!< `|A| = c I` on them); on the normal components, where Godunov's flux is 0, they add the dissipation
!< `-c (q_R - q_L) / 2`. ADAM's own HLL (`compute_riemann_maxwell_hll`) is not a reference: its dissipation term is
!< `lmax lmin (F_R - F_L)`, a flux jump where HLL has the state jump, and it was never callable (not public, nothing
!< calls it).
use penf,                 only : I4P
use ruth_kind_parameters, only : R_P
use ruth_parameters,      only : RUTH_IM_BX, RUTH_IM_DX, RUTH_NV_MAXWELL
implicit none
private
! system layer
public :: ruth_maxwell_light_speed, ruth_maxwell_flux, ruth_maxwell_eigenvalues, ruth_maxwell_eigenvectors
! solvers
public :: ruth_maxwell_llf, ruth_maxwell_hll, ruth_maxwell_hll_speeds

integer(I4P), parameter :: NV = RUTH_NV_MAXWELL !< Conservative variables.

contains
   ! system layer
   pure function ruth_maxwell_light_speed(eps, mu) result(c)
   !< The speed of light of the medium, `sqrt(1 / (eps mu))` (the operations of ADAM's `compute_riemann_maxwell_llf`).
   real(R_P), intent(in) :: eps !< Permittivity.
   real(R_P), intent(in) :: mu  !< Permeability.
   real(R_P)             :: c   !< Speed of light.
   !$acc routine seq
   !$omp declare target

   c = sqrt(1._R_P / (eps * mu))
   endfunction ruth_maxwell_light_speed

   pure subroutine ruth_maxwell_flux(eps, mu, d, q, f)
   !< The physical flux in direction `d`: `(0, H_t2, -H_t1)` for D and `(0, -E_t2, E_t1)` for B, in the frame
   !< `(n, t1, t2)`, with `E = D / eps` and `H = B / mu`; the normal components' flux `+0`.
   real(R_P),    intent(in)  :: eps   !< Permittivity.
   real(R_P),    intent(in)  :: mu    !< Permeability.
   integer(I4P), intent(in)  :: d     !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: q(NV) !< Conservative variables (D, B).
   real(R_P),    intent(out) :: f(NV) !< Physical flux.
   integer(I4P)              :: d1, d2 !< Tangential directions.
   !$acc routine seq
   !$omp declare target

   d1 = mod(d, 3) + 1
   d2 = mod(d + 1, 3) + 1
   f(RUTH_IM_DX+d-1)  = 0._R_P
   f(RUTH_IM_DX+d1-1) =  q(RUTH_IM_BX+d2-1) / mu
   f(RUTH_IM_DX+d2-1) = -q(RUTH_IM_BX+d1-1) / mu
   f(RUTH_IM_BX+d-1)  = 0._R_P
   f(RUTH_IM_BX+d1-1) = -q(RUTH_IM_DX+d2-1) / eps
   f(RUTH_IM_BX+d2-1) =  q(RUTH_IM_DX+d1-1) / eps
   endsubroutine ruth_maxwell_flux

   pure subroutine ruth_maxwell_eigenvalues(eps, mu, lambda)
   !< The eigenvalues, the same in every direction: `(-c, -c, 0, 0, +c, +c)`, `c = 1 / sqrt(eps mu)`.
   real(R_P), intent(in)  :: eps        !< Permittivity.
   real(R_P), intent(in)  :: mu         !< Permeability.
   real(R_P), intent(out) :: lambda(NV) !< Eigenvalues.
   real(R_P)              :: c          !< Speed of light.
   !$acc routine seq
   !$omp declare target

   c = ruth_maxwell_light_speed(eps=eps, mu=mu)
   lambda(1) = -c
   lambda(2) = -c
   lambda(3) = 0._R_P
   lambda(4) = 0._R_P
   lambda(5) = c
   lambda(6) = c
   endsubroutine ruth_maxwell_eigenvalues

   pure subroutine ruth_maxwell_eigenvectors(eps, mu, d, el, er)
   !< The left (rows) and right (columns) eigenvectors in direction `d`, the waves in the order of the eigenvalues, with
   !< the impedance `Z = sqrt(mu / eps)`: `r1 = D_t1 - Z B_t2`, `r2 = D_t2 + Z B_t1` (at `-c`), `r3 = D_n`, `r4 = B_n`
   !< (at 0), `r5 = D_t1 + Z B_t2`, `r6 = D_t2 - Z B_t1` (at `+c`), each written as the unit vectors it combines;
   !< `l1 = (D_t1 - B_t2 / Z) / 2`, `l2 = (D_t2 + B_t1 / Z) / 2`, `l5 = (D_t1 + B_t2 / Z) / 2`,
   !< `l6 = (D_t2 - B_t1 / Z) / 2`, `l3 = D_n`, `l4 = B_n`, so that `L R = I`.
   real(R_P),    intent(in)  :: eps       !< Permittivity.
   real(R_P),    intent(in)  :: mu        !< Permeability.
   integer(I4P), intent(in)  :: d         !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(out) :: el(NV,NV) !< Left eigenvectors, el(k,:) = l_k.
   real(R_P),    intent(out) :: er(NV,NV) !< Right eigenvectors, er(:,k) = r_k.
   real(R_P)                 :: z, zi     !< Impedance and its inverse.
   integer(I4P)              :: dn, dt1, dt2, bn, bt1, bt2 !< Frame indexes of D and B.
   integer(I4P)              :: k         !< Counter.
   !$acc routine seq
   !$omp declare target

   z  = sqrt(mu / eps)
   zi = sqrt(eps / mu)
   dn  = RUTH_IM_DX + d - 1
   dt1 = RUTH_IM_DX + mod(d, 3)
   dt2 = RUTH_IM_DX + mod(d + 1, 3)
   bn  = RUTH_IM_BX + d - 1
   bt1 = RUTH_IM_BX + mod(d, 3)
   bt2 = RUTH_IM_BX + mod(d + 1, 3)
   do k=1, NV
      el(:,k) = 0._R_P
      er(:,k) = 0._R_P
   enddo
   er(dt1,1) = 1._R_P ; er(bt2,1) = -z
   er(dt2,2) = 1._R_P ; er(bt1,2) =  z
   er(dn,3)  = 1._R_P
   er(bn,4)  = 1._R_P
   er(dt1,5) = 1._R_P ; er(bt2,5) =  z
   er(dt2,6) = 1._R_P ; er(bt1,6) = -z
   el(1,dt1) = 0.5_R_P ; el(1,bt2) = -0.5_R_P * zi
   el(2,dt2) = 0.5_R_P ; el(2,bt1) =  0.5_R_P * zi
   el(3,dn)  = 1._R_P
   el(4,bn)  = 1._R_P
   el(5,dt1) = 0.5_R_P ; el(5,bt2) =  0.5_R_P * zi
   el(6,dt2) = 0.5_R_P ; el(6,bt1) = -0.5_R_P * zi
   endsubroutine ruth_maxwell_eigenvectors

   ! solvers
   pure subroutine ruth_maxwell_llf(eps, mu, c, d, qL, qR, f)
   !< The LLF (Rusanov) flux with the caller's speed `c`: `F = (f_L + f_R - c (q_R - q_L)) / 2` (the operations of
   !< ADAM's `compute_riemann_maxwell_llf`). With `c` the light speed, Godunov's flux on the transverse fields.
   real(R_P),    intent(in)  :: eps    !< Permittivity.
   real(R_P),    intent(in)  :: mu     !< Permeability.
   real(R_P),    intent(in)  :: c      !< Speed of the dissipation (the light speed, or larger).
   integer(I4P), intent(in)  :: d      !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV) !< Left state.
   real(R_P),    intent(in)  :: qR(NV) !< Right state.
   real(R_P),    intent(out) :: f(NV)  !< Flux.
   real(R_P)                 :: fL(NV), fR(NV) !< Physical fluxes.
   integer(I4P)              :: v      !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_maxwell_flux(eps=eps, mu=mu, d=d, q=qL, f=fL)
   call ruth_maxwell_flux(eps=eps, mu=mu, d=d, q=qR, f=fR)
   do v=1, NV
      f(v) = 0.5_R_P * (fL(v) + fR(v) - c * (qR(v) - qL(v)))
   enddo
   endsubroutine ruth_maxwell_llf

   pure subroutine ruth_maxwell_hll(eps, mu, c, d, qL, qR, f)
   !< The HLL flux with the outer speeds `-c` and `+c`: LLF's flux to roundoff.
   real(R_P),    intent(in)  :: eps    !< Permittivity.
   real(R_P),    intent(in)  :: mu     !< Permeability.
   real(R_P),    intent(in)  :: c      !< Outer speed (the light speed, or larger).
   integer(I4P), intent(in)  :: d      !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV) !< Left state.
   real(R_P),    intent(in)  :: qR(NV) !< Right state.
   real(R_P),    intent(out) :: f(NV)  !< Flux.
   !$acc routine seq
   !$omp declare target

   call ruth_maxwell_hll_speeds(eps=eps, mu=mu, d=d, qL=qL, qR=qR, sL=-c, sR=c, f=f)
   endsubroutine ruth_maxwell_hll

   pure subroutine ruth_maxwell_hll_speeds(eps, mu, d, qL, qR, sL, sR, f)
   !< The HLL flux for the caller's outer speeds (Harten, Lax & van Leer 1983):
   !< `F = (s_R f_L - s_L f_R + s_L s_R (q_R - q_L)) / (s_R - s_L)`, or the upwind flux when both speeds have one sign.
   real(R_P),    intent(in)  :: eps    !< Permittivity.
   real(R_P),    intent(in)  :: mu     !< Permeability.
   integer(I4P), intent(in)  :: d      !< Direction, 1=x, 2=y, 3=z.
   real(R_P),    intent(in)  :: qL(NV) !< Left state.
   real(R_P),    intent(in)  :: qR(NV) !< Right state.
   real(R_P),    intent(in)  :: sL, sR !< Outer speeds, sL < sR.
   real(R_P),    intent(out) :: f(NV)  !< Flux.
   real(R_P)                 :: fL(NV), fR(NV) !< Physical fluxes.
   integer(I4P)              :: v      !< Counter.
   !$acc routine seq
   !$omp declare target

   call ruth_maxwell_flux(eps=eps, mu=mu, d=d, q=qL, f=fL)
   call ruth_maxwell_flux(eps=eps, mu=mu, d=d, q=qR, f=fR)
   if (sL >= 0._R_P) then
      f = fL
   elseif (sR <= 0._R_P) then
      f = fR
   else
      do v=1, NV
         f(v) = (sR * fL(v) - sL * fR(v) + sL * sR * (qR(v) - qL(v))) / (sR - sL)
      enddo
   endif
   endsubroutine ruth_maxwell_hll_speeds
endmodule ruth_maxwell
