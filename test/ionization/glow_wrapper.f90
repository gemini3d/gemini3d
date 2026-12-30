program test_glow_wrapper
use phys_consts, only: wp, lsp, lwave
use ionization, only: ionrate_glow98
implicit none
real(wp) :: w0(1,1,1), flux(1,1,1), lat(1,1), lon(1,1)
real(wp) :: alt(3,1,1), nn(3,1,1,6), tn(3,1,1)
real(wp) :: ns(-1:5,-1:3,-1:3,lsp), ts(-1:5,-1:3,-1:3,lsp)
real(wp) :: heating(3,1,1), emissions(1,1,lwave), ionrate(3,1,1,lsp-1)

w0=1000._wp; flux=1._wp; lat=65._wp; lon=210._wp
alt(:,1,1)=[100.e3_wp, 200.e3_wp, 300.e3_wp]
nn=1.e11_wp; tn=1000._wp; ns=1.e11_wp; ts=1000._wp
call ionrate_glow98(w0,flux,[2020,5,2],42._wp,100._wp,100._wp,lat,lon,alt,nn,tn,ns,ts, &
                    heating,emissions,ionrate)
if (any(ionrate(:,1,1,1)/=2.e6_wp)) error stop 'unexpected ionization output'
if (any(heating/=0._wp) .or. any(emissions/=0._wp)) error stop 'unexpected GLOW output'
end program test_glow_wrapper

subroutine glow
use cglow, only: ierr, efrac, sza, dip, sion, eheat, vcb
implicit none
character(16) :: mode
call get_command_argument(1,mode)
ierr=0; efrac=0.; sza=0.5; dip=0.6
if (mode=='both') then
  ierr=1; efrac=0.25
else if (mode/='normal') then
  error stop 'unexpected GLOW stub mode'
endif
sion=0.; sion(1,:)=2.; eheat=0.; vcb=0.
end subroutine glow
