program test_perpgravcurrents

use phys_consts, only: wp
use grid, only: set_size_gridcenter, set_subgrid_sizes
use potential_comm, only: acc_perpgravcurrents

implicit none (type, external)

real(wp), dimension(1,1,1) :: sigPgrav, sigHgrav, g2, g3
real(wp), dimension(-1:3,-1:3,-1:3) :: J2, J3

call set_size_gridcenter(1, 1, 1, 0._wp, 0._wp)
call set_subgrid_sizes(1, 1)

sigPgrav = 2
sigHgrav = 3
g2 = 4
g3 = 1
J2 = 10
J3 = 20

call acc_perpgravcurrents(sigPgrav, sigHgrav, g2, g3, J2, J3)

print *, 'J2, J3:', J2(1,1,1), J3(1,1,1)
if (abs(J2(1,1,1) - 15) > epsilon(1._wp)) error stop 'expected J2 = 15'
if (abs(J3(1,1,1) - 34) > epsilon(1._wp)) error stop 'expected J3 = 34'

end program test_perpgravcurrents
