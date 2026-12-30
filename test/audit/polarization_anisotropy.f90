program audit_polarization_anisotropy
use mpi_f08, only: MPI_Init,MPI_Finalize
use phys_consts, only: wp
use PDEelliptic, only: elliptic2D_polarization_periodic
implicit none
integer, parameter :: n=9
real(wp) :: source(n,n),sigp2(n,n),sigp3(n,n),zero(n,n),expected(n,n),phi(n,n),bc(n)
real(wp) :: dx(0:n+2),dxi(n+1),theta
integer :: i,j,case_number

call MPI_Init()
dx=1; dxi=1; zero=0; sigp2=1
theta=2._wp*acos(-1._wp)/real(n,wp)
do j=1,n
  bc(j)=cos(theta*real(j-1,wp))
  do i=1,n
    expected(i,j)=bc(j)+0.01_wp*real((i-1)*(n-i),wp)
  enddo
enddo
do case_number=1,2
  sigp3=real(1+3*(case_number-1),wp)
  do j=1,n
    source(:,j)=2._wp*(cos(theta)-1._wp)*sigp3(:,j)*bc(j)-0.02_wp*sigp2(:,j)
  enddo
  phi=elliptic2D_polarization_periodic(source,sigp2,sigp3,zero,zero,zero,zero,zero,zero,bc,bc,bc,bc, &
                                      1._wp,dx,dxi,dx,dxi,dx,dxi,zero,.false.,1)
  if (maxval(abs(phi-expected))>1e-10_wp) error stop 'incorrect periodic directional conductances'
enddo
call MPI_Finalize()
end program audit_polarization_anisotropy
