module glow_diagnostics
use, intrinsic :: iso_fortran_env, only: real32, error_unit
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
implicit none
private
public :: warn_glow_diagnostics
contains
subroutine warn_glow_diagnostics(ierr,efrac,sza,dip,date_doy,ut,glat,glon)
  integer, intent(in) :: ierr,date_doy
  real(real32), intent(in) :: efrac,sza,dip,ut,glat,glon

  if (ierr/=0) then
    write(error_unit,'(a,i0,a,i0,a,f10.2,a,2(f10.3,1x))') &
      'GLOW warning: ETRANS IERR=',ierr,' date_doy=',date_doy,' UTsec=',ut,' lat/lon=',glat,glon
  endif
  if (.not.ieee_is_finite(efrac)) then
    write(error_unit,'(a,i0,a,f10.2,a,2(f10.3,1x))') &
      'GLOW warning: nonfinite EFRAC date_doy=',date_doy,' UTsec=',ut,' lat/lon=',glat,glon
  else if (abs(efrac)>0.2_real32) then
    write(error_unit,'(a,es12.4,a,2(f10.4,1x),a,i0,a,f10.2,a,2(f10.3,1x))') &
      'GLOW warning: EFRAC=',efrac,' SZA/DIP(rad)=',sza,dip, &
      ' date_doy=',date_doy,' UTsec=',ut,' lat/lon=',glat,glon
  endif
end subroutine warn_glow_diagnostics
end module glow_diagnostics
