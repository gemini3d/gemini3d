program qualification_gradient_metric
use phys_consts, only: wp
use meshobj_cart, only: cartmesh
use calculus, only: grad3D1,grad3D2
implicit none
type(cartmesh) :: x
real(wp) :: f(2,4,3),g(2,4,3),expected(2,4,3)
integer :: j,k
x%lx1=2;x%lx2=4;x%lx3=3;x%lx2all=4;x%lx3all=3
allocate(x%h2(2,4,3),x%dx2(4));x%dx2=2._wp
! Manufactured scalar linear in coordinate x2, with a metric that varies
! across x3. Its physical derivative is 1/h2 at every boundary and interior.
do k=1,3
  x%h2(:,:,k)=real(k,wp)
  do j=1,4
    f(:,j,k)=2._wp*real(j,wp)
  enddo
enddo
expected=1._wp/x%h2
g=grad3D2(f,x,1,2,1,4,1,3)
if(maxval(abs(g-expected))>1e-14_wp) error stop 'Incorrect metric at x2 boundary'
deallocate(x%h2,x%dx2)
call check_x1_gradient()
print *, 'Manufactured curved-metric gradient passed'

contains

subroutine check_x1_gradient()
  type(cartmesh) :: mesh
  real(wp) :: f1(4,2,2),g1(4,2,2),gtrim(3,2,2)
  real(wp) :: coord(4)
  integer :: i

  mesh%lx1=4; mesh%lx2=2; mesh%lx3=2
  mesh%lx2all=2; mesh%lx3all=2
  allocate(mesh%h1(4,2,2),mesh%dx1(4))
  coord=[1._wp,3._wp,6._wp,10._wp]
  mesh%dx1=[1._wp,2._wp,3._wp,4._wp]
  do i=1,4
    mesh%h1(i,:,:)=real(i,wp)
    f1(i,:,:)=3._wp*coord(i)+2._wp
  enddo
  g1=grad3D1(f1,mesh,1,4,1,2,1,2)
  if (maxval(abs(g1-3._wp/mesh%h1))>1e-14_wp) error stop 'Incorrect nonuniform x1 gradient'
  gtrim=grad3D1(f1(2:4,:,:),mesh,2,4,1,2,1,2)
  if (maxval(abs(gtrim-3._wp/mesh%h1(2:4,:,:)))>1e-14_wp) error stop 'Incorrect trimmed x1 gradient'
end subroutine check_x1_gradient
end program
