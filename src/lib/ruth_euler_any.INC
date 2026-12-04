!< RUTH, the macros of the run-time-width build of the bodies `ruth_euler_*.INC` (plan #1, step 3.8): `nv` a dummy, the
!< locals sized by the largest width, the system and speed routines under their public names.
#define RK_NV_DUMMY nv,
#define RK_NV_DECL integer(I4P), intent(in) :: nv
#define RK_NV_PASS nv=nv,
#define RK_NV nv
#define RK_NA nv+3
#define RK_NVL RUTH_NV_MAX
#define RK_NAL RUTH_NA_MAX
#define RK_SCALARS 1
#define RK_C2A ruth_euler_conservative_to_auxiliary
#define RK_FLUX ruth_euler_flux
#define RK_ROE ruth_euler_roe_average
#define RK_EIGVAL ruth_euler_eigenvalues
#define RK_EIGVEC ruth_euler_eigenvectors
#define RK_P2C ruth_euler_primitive_to_conservative
#define RK_EINFELDT ruth_euler_speeds_einfeldt
#define RK_CONTACT ruth_euler_speed_contact
#define RK_LLF_SPEEDS ruth_euler_llf_speeds_any
#define RK_LLF_WAVES ruth_euler_llf_waves_any
#define RK_LLF ruth_euler_llf_any
#define RK_HLL_SPEEDS ruth_euler_hll_speeds_any
#define RK_HLL_WAVES ruth_euler_hll_waves_any
#define RK_HLL ruth_euler_hll_any
#define RK_HLLC_SPEEDS ruth_euler_hllc_speeds_any
#define RK_HLLC_WAVES ruth_euler_hllc_waves_any
#define RK_HLLC ruth_euler_hllc_any
#define RK_HLLC_FAST ruth_euler_hllc_fast_any
#define RK_LLF_CORE llf_core
#define RK_HLL_CORE hll_core
#define RK_HLLC_CORE hllc_core
#define RK_STAR star_flux
