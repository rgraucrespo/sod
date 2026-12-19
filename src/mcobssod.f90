! Read saved Metropolis visit counts and evaluate finite-cell CPME pairs.
program mcobssod
  use iso_fortran_env, only: real64, int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use ensemble_io, only: read_ensemble
  use cpme_observables, only: cpme_observer
  implicit none
  character(4096) :: result_dir, arg
  character(40) :: temperature_dir
  integer, allocatable :: nsubs(:),npositions(:),configurations(:,:),visits(:)
  integer :: ntarget,nrows,ios,i,unit
  real(real64) :: temperature,cutoff,stored_temperature
  logical :: ok
  type(cpme_observer) :: observer
  write(*,'(a)') 'SOD (Site-Occupancy Disorder) version 0.93 - mcobssod'
  if (command_argument_count() /= 3) error stop 'Expected CPME sample directory, temperature and pair cutoff'
  call get_command_argument(1,result_dir,status=ios)
  if (ios /= 0) error stop 'Invalid CPME sample path'
  call get_command_argument(2,arg)
  read(arg,*,iostat=ios) temperature
  if (ios /= 0 .or. .not. ieee_is_finite(temperature) .or. temperature <= 0 .or. &
      temperature >= real(huge(i),real64)) error stop 'Invalid temperature'
  write(temperature_dir,'(a,i0,a)') '/MCT_',int(temperature),'K/'
  if (index(trim(result_dir),trim(temperature_dir)) == 0) error stop 'Temperature does not match CPME sample directory'
  call get_command_argument(3,arg)
  read(arg,*,iostat=ios) cutoff
  if (ios /= 0 .or. .not. ieee_is_finite(cutoff) .or. cutoff < 0) error stop 'Invalid pair cutoff'
  call read_ensemble(trim(result_dir)//'/ENSEMBLE',ntarget,nsubs,npositions,nrows, &
    configurations,visits,stored_temperature,ok)
  if (.not. ok) error stop 'Cannot read CPME ENSEMBLE'
  if (.not. ieee_is_finite(stored_temperature) .or. stored_temperature <= 0 .or. &
      abs(stored_temperature-temperature) > 0.050001_real64) error stop 'Expected a Metropolis ensemble at the requested temperature'
  if (ntarget /= 1 .or. size(nsubs) /= 1) error stop 'Expected one binary target in the saved CPME ensemble'
  if (nsubs(1) < 0 .or. nsubs(1) > npositions(1) .or. any(visits <= 0)) error stop 'Invalid CPME substitutions or visits'
  call observer%init(cutoff,1,npositions(1),0_int64)
  do i = 1,nrows
    call observer%add_global(configurations(i,:nsubs(1)),visits(i))
  end do
  open(newunit=unit,file=trim(result_dir)//'/OUTOBS',status='replace',action='write')
  write(unit,'(a)') 'SOD_CPME_OUTOBS 1'
  write(unit,'(a,1x,es24.16e3)') 'temperature_K',stored_temperature
  write(unit,'(a,1x,i0)') 'substitutions',nsubs(1)
  call observer%write_summary(unit,nsubs(1))
  close(unit)
end program
