program audit_background_efield
use phys_consts, only: wp,Re
use grid, only: set_total_grid_sizes,set_subgrid_sizes
use meshobj_cart, only: cartmesh
use efielddataobj, only: efielddata
use potentialBCs_mumps, only: compute_rootBGEfields
use potentialBCs_nompi, only: bc_field => compute_BGEfields_nompi
use potential_nompi, only: local_field => compute_BGEfields_nompi
implicit none
type(cartmesh) :: x
type(efielddata) :: efield
real(wp) :: e2(5,2,2),e3(5,2,2)
integer :: i

call set_total_grid_sizes(5,2,2)
call set_subgrid_sizes(2,2)
allocate(x%r(-1:7,2,2),x%rall(-1:7,2,2))
allocate(x%h2(-1:7,2,2),x%h3(-1:7,2,2),x%h2all(-1:7,2,2),x%h3all(-1:7,2,2))
allocate(efield%E0xinow(2,2),efield%E0yinow(2,2))
efield%E0xinow=2._wp
efield%E0yinow=3._wp
do i=-1,7
  x%r(i,:,:)=Re+100e3_wp+real(i+1,wp)*50e3_wp
  x%rall(i,:,:)=x%r(i,:,:)
  x%h2(i,:,:)=real(i+3,wp)
  x%h3(i,:,:)=real(i+10,wp)
enddo
x%h2all=x%h2
x%h3all=x%h3

call compute_rootBGEfields(x,e2,e3,efield)
call check()
call bc_field(x,e2,e3,efield)
call check()
call local_field(x,e2,e3,efield)
call check()

contains
subroutine check()
  integer :: k
  do k=1,5
    if (maxval(abs(e2(k,:,:)-2._wp*6/(k+3)))>1e-14_wp) error stop 'incorrect E2 reference'
    if (maxval(abs(e3(k,:,:)-3._wp*13/(k+10)))>1e-14_wp) error stop 'incorrect E3 reference'
  enddo
end subroutine check
end program audit_background_efield
