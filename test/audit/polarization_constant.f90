program audit_polarization_constant
use mpi_f08, only: MPI_Init,MPI_Finalize
use phys_consts, only: wp
use PDEelliptic, only: elliptic2D_polarization,elliptic2D_polarization_periodic
implicit none
integer, parameter :: n=9
real(wp) :: zero(n,n),one(n,n),v3(n,n),phi(n,n),bc(n)
real(wp) :: dx1(0:n+2),dx1i(n+1),dx2(0:n+2),dx2i(n+1),dx3(0:n+2),dx3i(n+1)
integer :: j,probe
character(16) :: argument

call MPI_Init()
zero=0; one=1; v3=0; bc=1
dx1=1; dx1i=1; dx2=1; dx2i=1; dx3=1
dx3(6)=3
do j=1,n+1
  dx3i(j)=(dx3(j)+dx3(j+1))/2
enddo
call get_command_argument(1,argument)
do probe=1,2
  v3=0
  if (probe==1) then
    v3(4,5)=1
  else
    if (argument/='periodic') exit
    dx3(1)=3; dx3(n+1)=dx3(1)
    do j=1,n+1
      dx3i(j)=(dx3(j)+dx3(j+1))/2
    enddo
    v3(4,1)=1
  endif
  select case (argument)
  case ('periodic')
    phi=elliptic2D_polarization_periodic(zero,one,one,zero,zero,zero,one,zero,v3,bc,bc,bc,bc, &
                                        1._wp,dx1,dx1i,dx2,dx2i,dx3,dx3i,one,.false.,1)
  case ('nonperiodic')
    phi=elliptic2D_polarization(zero,one,one,zero,zero,zero,one,zero,v3,bc,bc,bc,bc, &
                               1._wp,dx1,dx1i,dx2,dx2i,dx3,dx3i,one,.false.,1)
  case default
    error stop 'expected periodic or nonperiodic'
  end select
  if (maxval(abs(phi-1._wp))>1e-10_wp) error stop 'constant potential was not preserved'
enddo
call MPI_Finalize()
end program audit_polarization_constant
