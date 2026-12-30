module msis21_atmos
use phys_consts, only: wp
implicit none
private
public :: msis21_neutral
contains
subroutine msis21_neutral(doy,utsec,alt_km,glat,glon,activ,ap7,d,t)
  integer, intent(in) :: doy
  real(wp), intent(in) :: utsec,alt_km,glat,glon,activ(3),ap7(7)
  real(wp), intent(out) :: d(10),t(2)
  error stop 'MSIS 2.1 requested but this build does not enable MSIS 2.x'
end subroutine msis21_neutral
end module msis21_atmos
