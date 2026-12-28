program audit_gravcurrents
use phys_consts, only: wp
use grid, only: set_total_grid_sizes, set_subgrid_sizes
use potential_comm, only: acc_perpgravcurrents
implicit none
real(wp) :: sigp(1,1,1), sigh(1,1,1), g2(1,1,1), g3(1,1,1)
real(wp) :: j2(-1:3,-1:3,-1:3), j3(-1:3,-1:3,-1:3)

call set_total_grid_sizes(1,1,1)
call set_subgrid_sizes(1,1)
sigp=2; sigh=3; g2=4; g3=1
j2=10; j3=20
call acc_perpgravcurrents(sigp,sigh,g2,g3,j2,j3)
if (j2(1,1,1)/=15._wp .or. j3(1,1,1)/=34._wp) error stop 'incorrect gravity-current accumulation'
if (j2(0,1,1)/=10._wp .or. j3(0,1,1)/=20._wp) error stop 'gravity currents changed ghost cells'

sigp=0; sigh=0
call acc_perpgravcurrents(sigp,sigh,g2,g3,j2,j3)
if (j2(1,1,1)/=15._wp .or. j3(1,1,1)/=34._wp) error stop 'zero gravity changed currents'
end program audit_gravcurrents
