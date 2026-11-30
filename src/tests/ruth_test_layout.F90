!< RUTH test: the state layout is FLUME's, index by index (plan #1, step 2.1).
program ruth_test_layout
!< RUTH test: the state layout is FLUME's, index by index (plan #1, step 2.1).
!<
!< A FLUME state must be a RUTH state without a copy: the 5 conservative and 8 auxiliary indices of the Euler model,
!< the first specific advected component and the widths equal those of the frozen `adam_flume_parameters`. Uses the
!< frozen copies: FoBiS-only, R8P modes only.
use adam_flume_parameters, only : IA_A, IA_H, IA_P, IA_R, IA_S, IA_T, IA_U, IA_V, IA_W, IQ_R, IQ_RE, IQ_RU, IQ_RV, &
                                  IQ_RW, NV_AUX, NV_AUX_DE_PS, NV_EULER, NV_EULER_DE_PS
use penf,                  only : I4P
use ruth,                  only : RUTH_IA_A, RUTH_IA_H, RUTH_IA_P, RUTH_IA_R, RUTH_IA_S, RUTH_IA_T, RUTH_IA_U,      &
                                  RUTH_IA_V, RUTH_IA_W, RUTH_IQ_R, RUTH_IQ_RE, RUTH_IQ_RU, RUTH_IQ_RV, RUTH_IQ_RW, &
                                  RUTH_NA_EULER, RUTH_NA_MAX, RUTH_NV_EULER, RUTH_NV_MAX
implicit none
integer(I4P) :: equal  !< Indices equal to FLUME's.
integer(I4P) :: checks !< Indices compared.

equal = 0_I4P
checks = 0_I4P
call check('IQ_R',  RUTH_IQ_R,  IQ_R)
call check('IQ_RU', RUTH_IQ_RU, IQ_RU)
call check('IQ_RV', RUTH_IQ_RV, IQ_RV)
call check('IQ_RW', RUTH_IQ_RW, IQ_RW)
call check('IQ_RE', RUTH_IQ_RE, IQ_RE)
call check('IA_R',  RUTH_IA_R,  IA_R)
call check('IA_U',  RUTH_IA_U,  IA_U)
call check('IA_V',  RUTH_IA_V,  IA_V)
call check('IA_W',  RUTH_IA_W,  IA_W)
call check('IA_P',  RUTH_IA_P,  IA_P)
call check('IA_T',  RUTH_IA_T,  IA_T)
call check('IA_H',  RUTH_IA_H,  IA_H)
call check('IA_A',  RUTH_IA_A,  IA_A)
if (equal /= 13_I4P) then
   print '(A,I0,A)', 'ruth_test_layout: ', equal, ' of 13 Euler indices equal FLUME''s'
   error stop 1
endif
call check('IA_S',          RUTH_IA_S,     IA_S)
call check('NV_EULER',      RUTH_NV_EULER, NV_EULER)
call check('NV_AUX',        RUTH_NA_EULER, NV_AUX)
call check('NV_EULER_DE_PS', RUTH_NV_MAX,  NV_EULER_DE_PS)
call check('NV_AUX_DE_PS',  RUTH_NA_MAX,   NV_AUX_DE_PS)
if (equal /= checks) then
   print '(A,I0,A,I0,A)', 'ruth_test_layout: ', equal, ' of ', checks, ' layout constants equal FLUME''s'
   error stop 1
endif
print '(A,I0,A)', 'ruth_test_layout: ok (13 of 13 Euler indices, ', checks, ' constants)'

contains
   subroutine check(name, ruth_value, flume_value)
   !< Count one constant, and report it if it differs from FLUME's.
   character(*), intent(in) :: name        !< FLUME's name of the constant.
   integer(I4P), intent(in) :: ruth_value  !< RUTH's value.
   integer(I4P), intent(in) :: flume_value !< FLUME's value.

   checks = checks + 1_I4P
   if (ruth_value == flume_value) then
      equal = equal + 1_I4P
   else
      print '(A,A,I0,A,I0)', name, ': RUTH ', ruth_value, ', FLUME ', flume_value
   endif
   endsubroutine check
endprogram ruth_test_layout
