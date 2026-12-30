program audit_msis21_no
use phys_consts, only: wp
use msis_interface, only: msisinit
use msis21_atmos, only: msis21_neutral
implicit none
real(wp) :: d(10),t(2),activ(3),ap(7)

call msisinit(parmfile='msis21.parm')
activ=[163.1_wp,172.7_wp,15._wp]
ap=15._wp
call msis21_neutral(132,15320._wp,73.6_wp,-72._wp,283._wp,activ,ap,d,t)
! The published MSIS test table is in cm^-3; the MSIS interface returns m^-3.
if (abs(d(10)-4.027e13_wp)>3.e10_wp) error stop 'MSIS 2.1 native NO differs from its test reference'
if (abs(d(2)-5.839e14_wp)>3.e11_wp) error stop 'MSIS 2.1 O mapping changed'
if (abs(d(3)-4.218e20_wp)>3.e17_wp) error stop 'MSIS 2.1 N2 mapping changed'
print *, 'MSIS 2.1 native NO and legacy species mapping match the pinned reference'
end program audit_msis21_no
