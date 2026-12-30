program test_glow_diagnostics
use, intrinsic :: iso_fortran_env, only: real32
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
use glow_diagnostics, only: warn_glow_diagnostics
implicit none
character(16) :: mode
integer :: ierr
real(real32) :: efrac
call get_command_argument(1,mode)
ierr=0; efrac=0
select case (mode)
case ('normal')
  efrac=0.2_real32
case ('ierr')
  ierr=2
case ('energy')
  efrac=-0.25_real32
case ('nan')
  efrac=ieee_value(efrac,ieee_quiet_nan)
case ('inf')
  efrac=ieee_value(efrac,ieee_positive_inf)
case ('both')
  ierr=1; efrac=0.25_real32
case default
  error stop 'unexpected diagnostic test mode'
end select
call warn_glow_diagnostics(ierr,efrac,0.5_real32,0.6_real32,2020123, &
                           42._real32,65._real32,210._real32)
end program test_glow_diagnostics
