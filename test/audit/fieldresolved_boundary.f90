program audit_fieldresolved_boundary
use mpi_f08, only: MPI_Init,MPI_Finalize
use phys_consts, only: wp
use meshobj_cart, only: cartmesh
use potential_mumps, only: potential3D_fieldresolved
implicit none
integer, parameter :: n=5
type(cartmesh) :: x
real(wp) :: source(n,n,n),sig0(n,n,n),sigp(n,n,n),sigh(n,n,n)
real(wp) :: lo1(n,n),hi1(n,n),lo2(n,n),hi2(n,n),lo3(n,n),hi3(n,n)
real(wp), allocatable :: phi(:,:,:)
real(wp) :: conductivity
integer :: periodic,iteration
character(16) :: argument

call MPI_Init()
x%lx1=n; x%lx2=n; x%lx3=n; x%lx2all=n; x%lx3all=n
allocate(x%h1(n,n,n),x%h2(n,n,n),x%h3(n,n,n))
allocate(x%dx1(0:n+2),x%dx1i(n+1),x%dx2all(0:n+2),x%dx2iall(n+1),x%dx3all(0:n+2),x%dx3iall(n+1))
allocate(x%dx2(n),x%dx3(n))
x%h1=1; x%h2=1; x%h3=1
x%dx1=1; x%dx1i=1; x%dx2=1; x%dx3=1; x%dx2all=1; x%dx2iall=1; x%dx3all=1; x%dx3iall=1
source=0; sigp=1; sigh=0
lo1=0; hi1=0; lo2=0; hi2=0; lo3=0; hi3=0; sig0=1
call get_command_argument(1,argument)
if (argument=='unsupported') then
  phi=potential3D_fieldresolved(source,sig0,sigp,sigh,lo1,hi1,lo2,hi2,lo3,hi3,x,2,.false.,1)
  error stop 'unsupported boundary mode was accepted'
endif
do periodic=0,1
  x%flagper=periodic==1
  do iteration=1,2
    conductivity=real(2*iteration,wp)
    sig0=conductivity
    hi1=10; lo2=10; hi2=10; lo3=10; hi3=10
    phi=potential3D_fieldresolved(source,sig0,sigp,sigh,lo1,hi1,lo2,hi2,lo3,hi3,x,1,.false.,1)
    if (abs(phi(n,3,3)-10._wp)>1e-10_wp) error stop 'incorrect prescribed voltage'

    hi1=2; lo2=0; hi2=0; lo3=0; hi3=0
    phi=potential3D_fieldresolved(source,sig0,sigp,sigh,lo1,hi1,lo2,hi2,lo3,hi3,x,0,.false.,1)
    if (abs(phi(n,3,3)-phi(n-1,3,3)+2._wp/conductivity)>1e-10_wp) error stop 'incorrect prescribed current'
  enddo
enddo
call MPI_Finalize()
end program audit_fieldresolved_boundary
