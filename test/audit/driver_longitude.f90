program audit_driver_longitude
use phys_consts, only: wp,pi,Re
use grid, only: set_total_grid_sizes,set_subgrid_sizes
use meshobj_cart, only: cartmesh
use gemini3d_config, only: gemini_cfg
use inputdataobj, only: inputdata
use interpolation, only: align_longitudes,coverage_mask
use efielddataobj, only: efielddata
use precipdataobj, only: precipdata
implicit none
type(cartmesh) :: x
type(gemini_cfg) :: cfg
type(efielddata) :: field
type(precipdata) :: precip
integer :: mode, root, dip
real(wp) :: targets(6),singleton(1),wide(1)
character(24) :: coverage_case

targets=[355._wp,-5._wp,5._wp,720._wp,-370._wp,350._wp]
call align_longitudes([-10._wp,0._wp],targets)
if (any(abs(targets-[-5._wp,-5._wp,5._wp,0._wp,-10._wp,-10._wp])>1.e-10_wp)) &
  error stop 'incorrect equivalent longitude alignment'
if (any(coverage_mask([-10._wp,0._wp],targets(3:3)))) error stop 'uncovered longitude was admitted'
singleton=[355._wp]
call align_longitudes([0._wp],singleton)
if (singleton(1)/=355._wp) error stop 'singleton longitude changed'
wide=[-5._wp]
call align_longitudes([0._wp,360._wp],wide)
if (wide(1)/=-5._wp) error stop 'ambiguous full-circle longitude changed'

call set_total_grid_sizes(2,2,2)
call set_subgrid_sizes(2,2)
x%lx1=2; x%lx2=2; x%lx3=2; x%lx2all=2; x%lx3all=2
allocate(x%r(-1:4,2,2),x%rall(-1:4,2,2))
allocate(x%phi(-1:4,2,2),x%phiall(-1:4,2,2))
allocate(x%theta(-1:4,2,2),x%thetaall(-1:4,2,2))
x%r=Re+300e3_wp; x%rall=x%r
x%theta=25._wp*pi/180._wp; x%thetaall=x%theta

do root=0,1
  do dip=0,1
    field%flagrootonly=root==1; field%flagdipmesh=dip==1
    allocate(field%lc1,field%lc2,field%lc3)
    field%lc1=0; field%lc2=2; field%lc3=2; field%flagdatasize=.true.
    call field%set_sizes(0,0,1,1,1,0,0,0,x)
    call field%init_storage()
    do mode=1,4
      call configure(field,mode)
      call field%set_coordsi(cfg,x)
      call field%spaceinterp()
      call check(field)
    enddo
    x%phi=20._wp*pi/180._wp; x%phiall=x%phi
    field%allow_missing_spatial=.true.
    call field%set_coordsi(cfg,x)
    call field%spaceinterp()
    if (field%spatial_missing_count/=6 .or. any(field%coverage(4)%valid)) &
      error stop 'uncovered electric field was admitted'
    if (any(field%data2Dax23i(:,:,1,2)/=0._wp)) error stop 'uncovered field was not zero-filled'
    field%allow_missing_spatial=.false.
    call configure(field,3)
    field%flagnointerp=.true.
    call field%set_coordsi(cfg,x)
    if (maxval(abs(field%coord2iax23-5._wp))>1.e-10_wp) error stop 'direct-fill coordinates changed'
    field%flagnointerp=.false.
    call field%dissociate_pointers()
  enddo
enddo

allocate(precip%lc1,precip%lc2,precip%lc3)
precip%lc1=0; precip%lc2=2; precip%lc3=2; precip%flagdatasize=.true.
call precip%set_sizes(0,0,0,0,1,0,0,0,x)
call precip%init_storage()
do mode=1,4
  call configure(precip,mode)
  call precip%set_coordsi(cfg,x)
  call precip%spaceinterp()
  call check(precip)
enddo
x%phi=20._wp*pi/180._wp
precip%allow_missing_spatial=.true.
call precip%set_coordsi(cfg,x)
call precip%spaceinterp()
if (precip%spatial_missing_count/=4 .or. any(precip%coverage(4)%valid)) &
  error stop 'uncovered precipitation was admitted'
if (any(precip%data2Dax23i(:,:,1,2)/=0._wp)) error stop 'uncovered precipitation was not zero-filled'
call precip%dissociate_pointers()

call get_command_argument(1,coverage_case)
if (trim(coverage_case)=='field-gap') then
  field%flagrootonly=.true.; field%flagdipmesh=.false.
  field%allow_missing_spatial=.false.
  allocate(field%lc1,field%lc2,field%lc3)
  field%lc1=0; field%lc2=2; field%lc3=2; field%flagdatasize=.true.
  call field%set_sizes(0,0,1,1,1,0,0,0,x)
  call field%init_storage()
  call field%set_name('electric field boundary conditions')
  field%coord2=[-10._wp,0._wp]; field%coord3=[60._wp,70._wp]
  field%data2Dax23=1._wp
  x%phi=20._wp*pi/180._wp; x%phiall=x%phi
  call field%set_coordsi(cfg,x)
  call field%spaceinterp()
  error stop 'uncovered electric field was accepted'
else if (trim(coverage_case)=='precip-gap') then
  precip%allow_missing_spatial=.false.
  allocate(precip%lc1,precip%lc2,precip%lc3)
  precip%lc1=0; precip%lc2=2; precip%lc3=2; precip%flagdatasize=.true.
  call precip%set_sizes(0,0,0,0,1,0,0,0,x)
  call precip%init_storage()
  call precip%set_name('electron precipitation')
  precip%coord2=[-10._wp,0._wp]; precip%coord3=[60._wp,70._wp]
  precip%data2Dax23=1._wp
  x%phi=20._wp*pi/180._wp; x%phiall=x%phi
  call precip%set_coordsi(cfg,x)
  call precip%spaceinterp()
  error stop 'uncovered precipitation was accepted'
endif

contains
subroutine configure(driver,which)
  class(inputdata), intent(inout) :: driver
  integer, intent(in) :: which
  select case(which)
  case(1)
    driver%coord2=[-10._wp,0._wp]
    x%phi=355._wp*pi/180._wp
  case(2)
    driver%coord2=[350._wp,360._wp]
    x%phi=-5._wp*pi/180._wp
  case(3)
    driver%coord2=[350._wp,370._wp]
    x%phi=5._wp*pi/180._wp
  case(4)
    driver%coord2=[-10._wp,10._wp]
    x%phi(:,1,:)=355._wp*pi/180._wp
    x%phi(:,2,:)=5._wp*pi/180._wp
  end select
  x%phiall=x%phi
  driver%coord3=[60._wp,70._wp]
  driver%data2Dax23(1,:,1)=0._wp
  driver%data2Dax23(2,:,1)=merge(20._wp,10._wp,which>=3)
  driver%data2Dax23i=0._wp
  if (driver%l1Dax2>0) then
    driver%data1Dax2(:,1)=driver%data2Dax23(:,1,1)
    driver%data1Dax3(:,1)=1._wp
    driver%data1Dax2i=0._wp; driver%data1Dax3i=0._wp
  endif
end subroutine configure

subroutine check(driver)
  class(inputdata), intent(in) :: driver
  real(wp) :: expected
  expected=merge(15._wp,5._wp,mode==3)
  if (driver%spatial_missing_count/=0) error stop 'equivalent longitude marked uncovered'
  if (mode==4) then
    if (maxval(abs(driver%data2Dax23i(:,1,1,2)-[5._wp,15._wp]))>1.e-10_wp .or. &
        maxval(abs(driver%data2Dax23i(:,2,1,2)-[5._wp,15._wp]))>1.e-10_wp) &
      error stop 'incorrect seam interpolation'
  else
    if (maxval(abs(driver%data2Dax23i(:,:,1,2)-expected))>1.e-10_wp) error stop 'incorrect field interpolation'
  endif
  if (driver%l1Dax2>0) then
    if (mode==4 .and. .not.driver%flagdipmesh) then
      if (maxval(abs(driver%data1Dax2i(:,1,2)-[5._wp,15._wp]))>1.e-10_wp) &
        error stop 'incorrect seam boundary interpolation'
    else
      if (maxval(abs(driver%data1Dax2i(:,1,2)-expected))>1.e-10_wp) error stop 'incorrect boundary interpolation'
    endif
  endif
end subroutine check
end program audit_driver_longitude
