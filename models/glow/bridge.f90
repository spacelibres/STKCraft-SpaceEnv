! Original SpaceEnv interface, created 2026-12-21, MIT licensed.
! Calls an unmodified, separately obtained GLOW 0.981 model.
! This software is part of the GLOW model. Use is governed by the Open Source
! Academic Research License Agreement contained in the file Glowlicense.txt.
! The notice describes the external model; it grants no additional use rights.
program spaceenv_glow_bridge
  use cglow
  implicit none
  real, allocatable :: heights(:), wind_u(:), wind_v(:), background(:,:)
  character(len=32) :: mode
  character(len=1024) :: ionosphere_dir
  integer :: j, k, ios
  real :: local_time, input_power

  call get_command_argument(1, mode)
  jmax = 102
  call cglow_init
  call egrid(ener, del, nbins)
  if (trim(mode) == 'grid') then
    write(*,'(A,I0)') 'GRID ', nbins
    do k=1,nbins
      write(*,'(2ES24.15)') ener(k), del(k)
    end do
    stop
  end if
  if (trim(mode) /= 'profile') error stop 'unknown bridge mode'
  read(*,'(A)',iostat=ios) data_dir
  if (ios /= 0) error stop 'missing external data directory'
  ionosphere_dir = trim(data_dir)//'iri90/'
  read(*,*,iostat=ios) idate,ut,glat,glong,f107a,f107,f107p,ap
  if (ios /= 0) error stop 'missing explicit environment inputs'
  read(*,*,iostat=ios) phitop
  if (ios /= 0) error stop 'missing explicit native precipitation spectrum'
  if (any(phitop < 0.)) error stop 'negative downward precipitation'
  input_power = sum(phitop * ener * del)
  iscale=1
  xuvfac=3.
  kchem=4
  jlocal=0
  allocate(heights(jmax),wind_u(jmax),wind_v(jmax),background(11,jmax))
  local_time = modulo(ut/3600. + glong/15.,24.)
  call mzgrid(jmax,nex,idate,ut,glat,glong,local_time,f107a,f107,f107p,ap,ionosphere_dir, &
    heights,zo,zo2,zn2,zns,znd,zno,ztn,wind_u,wind_v,ze,zti,zte,zxden)
  zz = heights * 1.e5
  call glow
  write(*,'(A)') 'SPACEENV_GLOW_1'
  write(*,'(A,I0,4ES24.15)') 'STATUS ',ierr,efrac,sza,dip,input_power
  write(*,'(A,15ES24.15)') 'COLUMN ',vcb
  write(*,'(A,I0)') 'PROFILE ',jmax
  do j=1,jmax
    write(*,'(24ES24.15)') heights(j),zeta(:,j),zo(j),zo2(j),zn2(j),ze(j),ztn(j),zte(j),zti(j),tir(j)
  end do
  write(*,'(A)') 'END_SPACEENV_GLOW_1'
end program spaceenv_glow_bridge
