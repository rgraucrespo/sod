! Portable fixed-temperature CE coupling ladder with one provenance header.
module ce_coupling_io
  use iso_fortran_env, only: real64, int64, iostat_end, iostat_eor, error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: ce_coupling, coupling_path, create_point_directory, open_staged, publish_staged, optional_real_text
  public :: write_coupling_ladder, read_coupling_ladder
  public :: lambda_prepare, lambda_publish, lambda_job, valid_point_directory
  public :: write_worker_result, read_worker_result
  character(*), parameter :: version = 'SOD_CE_COUPLING 1', footer = 'end_ce_coupling'
  integer, parameter :: lambda_prepare = -1, lambda_publish = -2
  type lambda_job
    integer :: point = 0
    character(48) :: directory = ''
  end type

  type ce_coupling
    character(16) :: model, slopes
    character(48) :: point_directory
    character(64) :: input_fingerprints
    integer :: repeats(3), nsites, nsub
    real(real64) :: temperature, random
    ! Index zero is the analytic random point.
    real(real64), allocatable :: mean(:), sem(:)
  end type

contains
  function coupling_path(temperature) result(path)
    real(real64), intent(in) :: temperature
    character(:), allocatable :: path
    character(32) :: label
    write(label,'(a,i0,a)') 'MCT_',int(temperature),'K/CE_lambda'
    path = trim(label)
  end function

  pure logical function valid_point_directory(label)
    character(*), intent(in) :: label
    valid_point_directory = .false.
    if (len_trim(label) < 7) return
    valid_point_directory = label(:4) == 'run.' .and. verify(trim(label(5:)),'0123456789.-') == 0
  end function

  function create_point_directory(path) result(directory)
    character(*), intent(in) :: path
    character(48) :: directory
    integer(int64) :: ticks
    integer :: ios,attempt
    call execute_command_line('mkdir -p '//path,exitstat=ios)
    if (ios /= 0) call coupling_error(path,'could not create coupling output directory')
    call system_clock(ticks)
    do attempt = 1,10
      write(directory,'(a,i0,a,i0)') 'run.',ticks,'.',attempt
      call execute_command_line('mkdir '//path//'/'//trim(directory),exitstat=ios)
      if (ios == 0) return
    end do
    call coupling_error(path,'could not create a directory for coupling points')
  end function

  ! Worker results are private to a fresh generation. Include the physical
  ! inputs so a change to the model or grid cannot silently mix points.
  subroutine write_worker_result(path,k,steps,mean,sem,ladder)
    character(*), intent(in) :: path
    integer, intent(in) :: k,steps
    real(real64), intent(in) :: mean,sem
    type(ce_coupling), intent(in) :: ladder
    integer :: unit
    open(newunit=unit,file=path,status='new',action='write')
    write(unit,'(a,7(1x,i0),3(1x,a),2(1x,es24.16e3))') 'provenance',k,steps, &
      ladder%repeats,ladder%nsites,ladder%nsub,ladder%model,trim(ladder%slopes),ladder%input_fingerprints, &
      ladder%temperature,ladder%random
    write(unit,'(a,2(1x,es24.16e3))') 'result',mean,sem
    close(unit)
  end subroutine

  subroutine read_worker_result(path,k,ladder)
    character(*), intent(in) :: path
    integer, intent(in) :: k
    type(ce_coupling), intent(inout) :: ladder
    character(256) :: line
    character(32) :: key,model,slopes
    character(64) :: input_fingerprints
    integer :: unit,ios,point,steps,repeats(3),nsites,nsub
    real(real64) :: temperature,random
    open(newunit=unit,file=path,status='old',action='read',iostat=ios)
    if (ios /= 0) call coupling_error(path,'missing coupling worker result')
    call read_record(unit,path,'provenance',13,line)
    read(line,*,iostat=ios) key,point,steps,repeats,nsites,nsub,model,slopes,input_fingerprints,temperature,random
    if (ios /= 0) call coupling_error(path,'invalid coupling worker provenance')
    if (point /= k .or. steps /= ubound(ladder%mean,1) .or. any(repeats /= ladder%repeats) .or. &
        nsites /= ladder%nsites .or. nsub /= ladder%nsub .or. model /= ladder%model .or. slopes /= ladder%slopes .or. &
        input_fingerprints /= ladder%input_fingerprints .or. temperature /= ladder%temperature .or. random /= ladder%random) &
      call coupling_error(path,'coupling worker provenance differs from the requested ladder')
    call read_record(unit,path,'result',3,line)
    read(line,*,iostat=ios) key,ladder%mean(k),ladder%sem(k)
    if (ios /= 0) call coupling_error(path,'invalid coupling worker result')
    if (.not. ieee_is_finite(ladder%mean(k)) .or. .not. ieee_is_finite(ladder%sem(k)) .or. &
        (ladder%sem(k) < 0 .and. ladder%sem(k) /= -1)) call coupling_error(path,'invalid coupling worker result')
    close(unit)
  end subroutine

  subroutine write_coupling_ladder(path,ladder)
    character(*), intent(in) :: path
    type(ce_coupling), intent(in) :: ladder
    character(:), allocatable :: staged
    character(24) :: error_text
    integer :: unit,k,steps
    if (.not. all(ieee_is_finite([ladder%random,ladder%mean,ladder%sem]))) &
      call coupling_error(path,'non-finite coupling results')
    call open_staged(path,unit,staged)
    steps = ubound(ladder%mean,1)
    write(unit,'(a)') version
    write(unit,'(a)') 'model_crc64 '//ladder%model
    write(unit,'(a)') 'eci_slope_crc64 '//trim(ladder%slopes)
    write(unit,'(a)') 'point_directory '//trim(ladder%point_directory)
    write(unit,'(a,1x,es24.16e3)') 'temperature_K',ladder%temperature
    write(unit,'(a,3(1x,i0))') 'repeats',ladder%repeats
    write(unit,'(a,2(1x,i0))') 'active_sites_substitutions',ladder%nsites,ladder%nsub
    write(unit,'(a,1x,i0)') 'steps',steps
    write(unit,'(a,1x,es24.16e3)') 'random_interaction_eV',ladder%random
    ! point index, lambda, mean dE/dlambda in total eV, block SEM in total eV.
    do k = 0,steps
      call optional_real_text(ladder%sem(k),error_text)
      write(unit,'(a,1x,i0,2(1x,es24.16e3),1x,a)') &
        'point',k,real(k,real64)/steps,ladder%mean(k),trim(adjustl(error_text))
    end do
    write(unit,'(a)') footer
    close(unit)
    call publish_staged(path,staged)
  end subroutine

  subroutine read_coupling_ladder(path,ladder)
    character(*), intent(in) :: path
    type(ce_coupling), intent(out) :: ladder
    character(256) :: line
    character(32) :: key, fingerprint, error_text
    integer :: unit,ios,steps,k,index
    integer(int64) :: file_bytes
    real(real64) :: lambda

    open(newunit=unit,file=path,status='old',action='read',iostat=ios)
    if (ios /= 0) call coupling_error(path,'missing CE coupling summary')
    call read_record(unit,path,'SOD_CE_COUPLING',2,line)
    if (trim(line) /= version) call coupling_error(path,'invalid CE coupling summary version')
    call read_record(unit,path,'model_crc64',2,line)
    read(line,*,iostat=ios) key,fingerprint
    if (ios /= 0 .or. .not. valid_crc(fingerprint)) call coupling_error(path,'invalid model fingerprint')
    ladder%model = fingerprint
    call read_record(unit,path,'eci_slope_crc64',2,line)
    read(line,*,iostat=ios) key,fingerprint
    if (ios /= 0 .or. (fingerprint /= 'none' .and. .not. valid_crc(fingerprint))) &
      call coupling_error(path,'invalid slope fingerprint')
    ladder%slopes = fingerprint
    call read_record(unit,path,'point_directory',2,line)
    read(line,*,iostat=ios) key,ladder%point_directory
    if (ios /= 0 .or. .not. valid_point_directory(ladder%point_directory)) &
      call coupling_error(path,'invalid coupling point directory label')
    call read_record(unit,path,'temperature_K',2,line)
    read(line,*,iostat=ios) key,ladder%temperature
    if (ios /= 0) call coupling_error(path,'invalid target temperature')
    call read_record(unit,path,'repeats',4,line)
    read(line,*,iostat=ios) key,ladder%repeats
    if (ios /= 0) call coupling_error(path,'invalid repeat cell')
    call read_record(unit,path,'active_sites_substitutions',3,line)
    read(line,*,iostat=ios) key,ladder%nsites,ladder%nsub
    if (ios /= 0) call coupling_error(path,'invalid composition')
    call read_record(unit,path,'steps',2,line)
    read(line,*,iostat=ios) key,steps
    if (ios /= 0) call coupling_error(path,'invalid coupling ladder size')
    inquire(unit=unit,size=file_bytes)
    ! Even a single-digit point record needs at least 14 bytes.
    if (steps < 1 .or. steps == huge(steps) .or. steps > file_bytes/14) &
      call coupling_error(path,'invalid or incomplete coupling ladder size')
    call read_record(unit,path,'random_interaction_eV',2,line)
    read(line,*,iostat=ios) key,ladder%random
    if (ios /= 0) call coupling_error(path,'invalid exact random reference')
    if (.not. all(ieee_is_finite([ladder%temperature,ladder%random]))) &
      call coupling_error(path,'non-finite temperature or exact random reference')
    if (ladder%temperature <= 0 .or. any(ladder%repeats < 1) .or. ladder%nsites < 1 .or. &
        ladder%nsub < 0 .or. ladder%nsub > ladder%nsites) call coupling_error(path,'invalid temperature, repeat cell or composition')

    allocate(ladder%mean(0:steps),ladder%sem(0:steps))
    do k = 0,steps
      call read_record(unit,path,'point',5,line)
      read(line,*,iostat=ios) key,index,lambda,ladder%mean(k),error_text
      if (ios /= 0) call coupling_error(path,'invalid coupling point')
      if (.not. all(ieee_is_finite([lambda,ladder%mean(k)]))) call coupling_error(path,'non-finite coupling point')
      if (index /= k) call coupling_error(path,'missing, duplicate or out-of-order coupling point')
      if (abs(lambda-real(k,real64)/steps) > 8*epsilon(lambda)) call coupling_error(path,'lambda disagrees with the coupling grid')
      ladder%sem(k) = -1
      if (error_text /= 'NA') then
        read(error_text,*,iostat=ios) ladder%sem(k)
        if (ios /= 0) call coupling_error(path,'invalid coupling block SEM')
        if (.not. ieee_is_finite(ladder%sem(k)) .or. ladder%sem(k) < 0) call coupling_error(path,'invalid coupling block SEM')
      end if
    end do
    if (ladder%mean(0) /= ladder%random .or. ladder%sem(0) /= 0) call coupling_error(path,'invalid analytic lambda=0 endpoint')
    call read_record(unit,path,footer,1,line)
    read(unit,'(a)',advance='no',iostat=ios) line
    if (ios /= iostat_end) call coupling_error(path,'unexpected data after coupling summary terminator')
    close(unit)
  end subroutine

  subroutine read_record(unit,path,expected,nfields,line)
    integer, intent(in) :: unit,nfields
    character(*), intent(in) :: path,expected
    character(*), intent(out) :: line
    integer :: ios,k,fields
    logical :: start
    character(32) :: key
    read(unit,'(a)',advance='no',iostat=ios) line
    if (ios == iostat_end) call coupling_error(path,'incomplete coupling summary, expected '//expected)
    if (ios /= iostat_eor .or. scan(line,',/*!'//achar(34)//achar(39)) /= 0) &
      call coupling_error(path,'invalid coupling record, expected '//expected)
    start = .true.
    fields = 0
    do k = 1,len_trim(line)
      if (line(k:k) == ' ' .or. line(k:k) == achar(9)) then
        start = .true.
      else if (start) then
        fields = fields+1
        start = .false.
      end if
    end do
    key = ''
    read(line,*,iostat=ios) key
    if (ios /= 0 .or. fields /= nfields .or. key /= expected) &
      call coupling_error(path,'invalid coupling record, expected '//expected)
  end subroutine

  pure logical function valid_crc(value)
    character(*), intent(in) :: value
    valid_crc = len_trim(value) == 16 .and. verify(trim(value),'0123456789ABCDEF') == 0
  end function

  subroutine coupling_error(path,reason)
    character(*), intent(in) :: path,reason
    write(error_unit,'(a)') path//': '//reason
    error stop 1
  end subroutine

  subroutine open_staged(path,unit,staged)
    character(*), intent(in) :: path
    integer, intent(out) :: unit
    character(:), allocatable, intent(out) :: staged
    character(48) :: suffix
    integer(int64) :: ticks
    integer :: attempt,ios
    logical :: exists
    call system_clock(ticks)
    do attempt = 1,10
      write(suffix,'(a,i0,a,i0)') '.tmp.',ticks,'.',attempt
      staged = path//trim(suffix)
      open(newunit=unit,file=staged,status='new',action='write',iostat=ios)
      if (ios == 0) return
      inquire(file=staged,exist=exists)
      if (.not. exists) exit
    end do
    call coupling_error(path,'could not stage CE output')
  end subroutine

  subroutine publish_staged(path,staged)
    character(*), intent(in) :: path,staged
    integer :: ios
    ! Callers supply paths made from SOD directory labels and fixed filenames.
    call execute_command_line('mv -f -- '//staged//' '//path,exitstat=ios)
    if (ios /= 0) call coupling_error(path,'could not publish CE output')
  end subroutine

  pure subroutine optional_real_text(value,text)
    real(real64), intent(in) :: value
    character(*), intent(out) :: text
    text = 'NA'
    if (value >= 0) write(text,'(es24.16e3)') value
  end subroutine
end module
