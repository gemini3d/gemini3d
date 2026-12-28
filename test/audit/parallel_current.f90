program audit_parallel_current
use mpi_f08, only: MPI_Init, MPI_Finalize
use mpimod, only: mpisetup, mpi_manualgrid, mpi_cfg
use phys_consts, only: wp
use grid, only: set_total_grid_sizes, set_subgrid_sizes, set_gridflag
use meshobj_cart, only: cartmesh
use gemini3d_config, only: gemini_cfg
use potential_comm, only: parallel_currents, acc_perpBGconductioncurrents
implicit none
integer, parameter :: n=4
type(cartmesh) :: x
type(gemini_cfg) :: cfg
real(wp) :: j1(-1:n+2,-1:n+2,-1:n+2),j2(-1:n+2,-1:n+2,-1:n+2),j3(-1:n+2,-1:n+2,-1:n+2)
real(wp) :: e1(-1:n+2,-1:n+2,-1:n+2),phi(-1:n+2,-1:n+2,-1:n+2)
real(wp) :: sig0(n,n,n),lo(n,n),hi(n,n),expected,flux
real(wp) :: sigp(n,n,n),sigh(n,n,n),e02(n,n,n),e03(n,n,n)
integer :: i,j,k,grid,hemisphere

call MPI_Init()
call mpisetup()
call mpi_manualgrid(n*mpi_cfg%lid,n,mpi_cfg%lid,1)
call set_total_grid_sizes(n,n*mpi_cfg%lid,n)
call set_subgrid_sizes(n,n)
x%lx1=n; x%lx2=n; x%lx3=n; x%lx2all=n*mpi_cfg%lid; x%lx3all=n
allocate(x%h1(-1:n+2,-1:n+2,-1:n+2),x%h2(-1:n+2,-1:n+2,-1:n+2),x%h3(-1:n+2,-1:n+2,-1:n+2))
allocate(x%dx1(-1:n+2),x%dx2(-1:n+2),x%dx3(-1:n+2))
x%h1=1; x%dx1=1; x%dx2=1; x%dx3=1
do i=-1,n+2
  x%h2(i,:,:)=real(i+3,wp)
  x%h3(i,:,:)=real(i+5,wp)
enddo
cfg%potsolve=1; cfg%flagJpar=.true.
sig0=2; sigp=1; sigh=0; e03=0; lo=3; hi=7; phi=0
do grid=0,2
  call set_gridflag(grid)
  do hemisphere=-1,1,2
    cfg%sourcemlat=real(hemisphere,wp)
    j1=0; j2=0; j3=0; e1=0
    do k=1,n
      do j=1,n
        do i=1,n
          e02(i,j,k)=real(mpi_cfg%myid2*n+j,wp)/x%h3(i,j,k)
        enddo
      enddo
    enddo
    call acc_perpBGconductioncurrents(sigp,sigh,e02,e03,j2,j3)
    call parallel_currents(cfg,x,j2,j3,lo,hi,phi,sig0,0,j1,e1)
    do k=2,n-1
      do j=2,n-1
        do i=1,n
          if (grid==2 .or. (grid==0 .and. hemisphere>0)) then
            expected=x%h2(n,j,k)*x%h3(n,j,k)*hi(j,k)+real(n-i,wp)
          else
            expected=x%h2(1,j,k)*x%h3(1,j,k)*lo(j,k)-real(i-1,wp)
          endif
          flux=x%h2(i,j,k)*x%h3(i,j,k)*j1(i,j,k)
          if (abs(flux-expected)>1e-10_wp) error stop 'incorrect field-aligned current flux'
          if (abs(e1(i,j,k)-j1(i,j,k)/sig0(i,j,k))>1e-10_wp) error stop 'incorrect parallel field'
        enddo
      enddo
    enddo
  enddo
enddo
call MPI_Finalize()
end program audit_parallel_current
