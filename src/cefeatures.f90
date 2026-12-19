! Batch correlation driver for native SOD occupations.
program cefeatures
  use iso_fortran_env, only: int64, real64, iostat_end
  use insod_reader, only: insod_t, read_insod
  use config_sampling, only: read_next_data_line
  use ce_orbits, only: ce_parent, ce_orbit, load_ce_parent, enumerate_orbits
  use ce_correlations, only: ce_features
  use ce_model_io, only: load_ce_interactions
  use cemod, only: ce_interactions
  implicit none
  type(insod_t) :: input
  type(ce_parent) :: parent
  type(ce_orbit), allocatable :: orbits(:)
  type(ce_features) :: features
  type(ce_interactions) :: model
  logical :: predict
  character(32) :: mode
  character(:), allocatable :: line
  character(4096) :: basis_path, request_path, response_path
  character(32) :: level
  character :: surplus
  real(real64), allocatable :: cutoffs(:)
  integer(int64), allocatable :: values(:)
  integer, allocatable :: spin(:), positions(:)
  integer :: unit, request, response, last_order, nrows, nsites, i, j, ios, index, count, site

  write (*,'(a)') 'SOD (Site-Occupancy Disorder) version 0.93 - cefeatures'
  predict = command_argument_count() == 4
  if (predict) then
    call get_command_argument(4,mode)
    if (mode /= 'predict') error stop 'Unknown CE batch mode'
  end if
  if (command_argument_count() /= 3 .and. .not. predict) error stop 'Expected INCE, request and response paths'
  call get_command_argument(1,basis_path,status=ios)
  if (ios /= 0) error stop 'Invalid INCE path'
  call get_command_argument(2,request_path,status=ios)
  if (ios /= 0) error stop 'Invalid CE request path'
  call get_command_argument(3,response_path,status=ios)
  if (ios /= 0) error stop 'Invalid CE response path'
  call read_insod('INSOD',input)
  call load_ce_parent(input,'SGO',parent)

  if (predict) then
    call load_ce_interactions(trim(basis_path),input,parent,model)
  else
    open(newunit=unit,file=basis_path,status='old',action='read')
    allocate(character(256) :: line)
    call read_next_data_line(unit,line,ios)
    if (ios /= 0) error stop 'Missing maximum order in INCE'
    read(line,*,iostat=ios) last_order
    if (ios /= 0) error stop 'Invalid maximum order in INCE'
    if (last_order < 2 .or. last_order > 6) error stop 'INCE maximum order must be 2 through 6'
    allocate(cutoffs(2:last_order))
    do i = 2,last_order
      call read_next_data_line(unit,line,ios)
      if (ios /= 0) error stop 'Missing cutoff in INCE'
      read(line,*,iostat=ios) cutoffs(i)
      if (ios /= 0) error stop 'Invalid cutoff in INCE'
    end do
    call read_next_data_line(unit,line,ios)
    if (ios /= iostat_end) error stop 'Unexpected data after the INCE cutoffs'
    close(unit)
    call enumerate_orbits(parent,cutoffs,orbits)
    call features%build(parent,orbits,parent%repeats)

  end if

  nsites = size(parent%basis,2)*product(parent%repeats)
  allocate(spin(nsites),positions(nsites))
  if (allocated(line)) deallocate(line)
  allocate(character(64+12_int64*nsites) :: line)
  open(newunit=request,file=request_path,status='old',action='read')
  read(request,'(a)',iostat=ios) line
  if (ios /= 0 .or. trim(line) /= 'SOD_CE_REQUEST 1') error stop 'Invalid CE request version'
  read(request,'(a)',iostat=ios) line
  if (ios /= 0) error stop 'Missing CE request row count'
  nrows = -1
  read(line,*,iostat=ios) nrows
  if (ios /= 0 .or. nrows < 0) error stop 'Invalid CE request row count'

  open(newunit=response,file=response_path,status='new',action='write')
  if (predict) then
    write(response,'(a)') 'SOD_CE_PREDICTIONS 1'
  else
    allocate(values(size(orbits)+2))
    write(response,'(a)') 'SOD_CE_FEATURES 2'
    write(response,'(7(i0,1x))') parent%repeats, parent%first_site, nsites, size(values), nrows
    do i = 1,3
      write(response,'(3es26.17e3)') parent%lattice(:,i)
    end do
    do i = 1,size(parent%basis,2)
      write(response,'(3es26.17e3)') parent%basis(:,i)
    end do
    write(response,'(a)') 'constant 0 1 0'
    write(response,'(a,i0,a)') 'point 1 ',size(parent%basis,2),' 0'
    do i = 1,size(orbits)
      write(response,'(a,2(1x,i0),1x,es25.16e3)') orbits(i)%id(), &
        size(orbits(i)%orientations,2),size(orbits(i)%orientations,3),orbits(i)%diameter
      do j = 1,size(orbits(i)%orientations,3)
        write(response,'(*(i0,1x))') orbits(i)%orientations(:,:,j)
      end do
    end do
  end if
  do i = 1,nrows
    read(request,'(a)',iostat=ios) line
    if (ios /= 0) error stop 'Truncated CE request occupations'
    if (verify(trim(line),'nc0123456789 '//achar(9)) /= 0) error stop 'Invalid characters in CE occupation row'
    index = 0
    count = -1
    read(line,*,iostat=ios) level,index,count
    if (ios /= 0 .or. index < 1 .or. count < 0 .or. count > nsites) error stop 'Invalid CE occupation header'
    read(line,*,iostat=ios) level,index,count,positions(:count)
    if (ios /= 0) error stop 'Invalid CE occupation positions'
    read(line,*,iostat=ios) level,index,count,positions(:count),surplus
    if (ios /= iostat_end) error stop 'Surplus fields in CE occupation row'
    spin = 1
    do j = 1,count
      site = parent%ensemble_site(positions(j))
      if (spin(site) == -1) error stop 'Duplicate CE occupation position'
      spin(site) = -1
    end do
    if (predict) then
      write(response,'(a,1x,i0,1x,es26.17e3)') trim(level),index,model%energy(spin)
    else
      call features%sums(spin,values)
      write(response,'(a,*(1x,i0))') trim(level),index,values
    end if
  end do
  read(request,'(a)',iostat=ios) line
  if (ios /= iostat_end) error stop 'Unexpected rows after CE occupations'
  close(request)
  close(response)
end program
