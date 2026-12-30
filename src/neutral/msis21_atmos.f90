module msis21_atmos
use phys_consts, only: wp
use msis_calc, only: msiscalc
use msis_constants, only: rp
implicit none
private
public :: msis21_neutral
contains
subroutine msis21_neutral(doy,utsec,alt_km,glat,glon,activ,ap7,d,t)
  integer, intent(in) :: doy
  real(wp), intent(in) :: utsec,alt_km,glat,glon,activ(3),ap7(7)
  real(wp), intent(out) :: d(10),t(2)
  real(rp) :: raw(10),temp(2)

  call msiscalc(real(doy,rp),real(utsec,rp),real(alt_km,rp), &
    real(glat,rp),real(glon,rp),real(activ(1),rp),real(activ(2),rp), &
    real(ap7,rp),temp(2),raw,temp(1))

  d(1)=real(raw(5),wp)  ! He
  d(2)=real(raw(4),wp)  ! O
  d(3)=real(raw(2),wp)  ! N2
  d(4)=real(raw(3),wp)  ! O2
  d(5)=real(raw(7),wp)  ! Ar
  d(6)=real(raw(1),wp)  ! total mass density
  d(7)=real(raw(6),wp)  ! H
  d(8)=real(raw(8),wp)  ! N
  d(9)=real(raw(9),wp)  ! anomalous O
  d(10)=real(raw(10),wp) ! NO
  t=real(temp,wp)
end subroutine msis21_neutral
end module msis21_atmos
