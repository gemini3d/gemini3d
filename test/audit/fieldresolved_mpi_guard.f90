program audit_fieldresolved_mpi_guard
use mpi_f08, only: MPI_Init, MPI_Finalize, MPI_Barrier, MPI_COMM_WORLD
use phys_consts, only: wp, lsp
use grid, only: set_total_grid_sizes, set_subgrid_sizes
use meshobj_cart, only: cartmesh
use gemini3d_config, only: gemini_cfg
use efielddataobj, only: efielddata
use potential_comm, only: electrodynamics, validate_fieldresolved_boundary
implicit none
integer, parameter :: n=3
type(cartmesh) :: x
type(gemini_cfg) :: cfg
type(efielddata) :: efield
character(16) :: mode
real(wp) :: nn(n,n,n,1),vn2(n,n,n),vn3(n,n,n),tn(n,n,n)
real(wp) :: ns(-1:n+2,-1:n+2,-1:n+2,lsp),ts(-1:n+2,-1:n+2,-1:n+2,lsp)
real(wp) :: vs1(-1:n+2,-1:n+2,-1:n+2,lsp),vs2(-1:n+2,-1:n+2,-1:n+2,lsp)
real(wp) :: vs3(-1:n+2,-1:n+2,-1:n+2,lsp),b1(-1:n+2,-1:n+2,-1:n+2)
real(wp) :: e1(-1:n+2,-1:n+2,-1:n+2),e2(-1:n+2,-1:n+2,-1:n+2),e3(-1:n+2,-1:n+2,-1:n+2)
real(wp) :: j1(-1:n+2,-1:n+2,-1:n+2),j2(-1:n+2,-1:n+2,-1:n+2),j3(-1:n+2,-1:n+2,-1:n+2)
real(wp) :: sig0(n,n,n),sigp(n,n,n),sigh(n,n,n),signcp(n,n,n),signch(n,n,n)
real(wp) :: vminx2(n,n),vmaxx2(n,n),vminx3(n,n),vmaxx3(n,n),vminslab(n,n),vmaxslab(n,n)
real(wp) :: e01(n,n,n),e02(n,n,n),e03(n,n,n)
real(wp), pointer :: vminx1(:,:),vmaxx1(:,:),phiall(:,:,:)
integer :: boundary

call MPI_Init()
call set_total_grid_sizes(n,n,n)
call set_subgrid_sizes(n,n)
x%lx1=n; x%lx2=n; x%lx3=n; x%lx2all=n; x%lx3all=n
cfg%potsolve=3; cfg%flagcap=0
call get_command_argument(1,mode)
if (mode=='supported') then
  call validate_fieldresolved_boundary(cfg,x,0)
  call validate_fieldresolved_boundary(cfg,x,1)
  cfg%potsolve=1
  call validate_fieldresolved_boundary(cfg,x,2)
  cfg%potsolve=3
  x%lx2all=1
  call validate_fieldresolved_boundary(cfg,x,2)
  call MPI_Barrier(MPI_COMM_WORLD)
  call MPI_Finalize()
  stop
endif
if (mode/='unsupported') error stop 'unexpected test mode'
allocate(vminx1(n,n),vmaxx1(n,n),phiall(n,n,n))
nn=0; vn2=0; vn3=0; tn=0; ns=0; ts=0; vs1=0; vs2=0; vs3=0; b1=0
e1=0; e2=0; e3=0; j1=0; j2=0; j3=0
sig0=0; sigp=0; sigh=0; signcp=0; signch=0
vminx1=0; vmaxx1=0; phiall=0; vminx2=0; vmaxx2=0; vminx3=0; vmaxx3=0
vminslab=0; vmaxslab=0; e01=0; e02=0; e03=0
boundary=2
call MPI_Barrier(MPI_COMM_WORLD)
call electrodynamics(1,0._wp,1._wp,nn,vn2,vn3,tn,cfg,ns,ts,vs1,b1,vs2,vs3,x,efield, &
                    e1,e2,e3,j1,j2,j3,phiall,boundary,vminx1,vmaxx1,vminx2,vmaxx2,vminx3,vmaxx3, &
                    vminslab,vmaxslab,e01,e02,e03,[2020,1,1],0._wp,sig0,sigp,sigh,signcp,signch)
error stop 'unsupported boundary mode reached electrodynamics'
end program audit_fieldresolved_mpi_guard
