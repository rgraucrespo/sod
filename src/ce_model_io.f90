! Versioned portable binary CE model, readable by compiled consumers.
module ce_model_io
  use iso_fortran_env, only: real64, iostat_end, iostat_eor, error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use insod_reader, only: insod_t
  use ce_orbits, only: ce_parent, ce_orbit
  use ce_correlations, only: ce_features
  use cemod, only: ce_template, ce_interactions
  use model_identity, only: model_fingerprint
  implicit none
  private
  public :: load_ce_interactions, ce_eci_schedule
  ! INSOD written by pysod rounds geometry to six decimal places.
  real(real64), parameter :: geometry_tolerance = 1.e-6_real64
  type ce_eci_schedule
    private
    character(:), allocatable :: path
    character(16) :: fingerprint
    logical, public :: temperature_dependent = .false.
    integer, allocatable :: first_template(:)
    real(real64), allocatable :: base(:), slope(:), effective(:), template_ecis(:)
  contains
    procedure :: apply => apply_temperature
    procedure :: write_summary => write_eci_summary
    procedure :: sidecar_fingerprint
  end type
contains
  subroutine load_ce_interactions(filename,input,parent,model,catalogue,schedule)
    character(*), intent(in) :: filename
    type(insod_t), intent(in) :: input
    type(ce_parent), intent(in) :: parent
    type(ce_interactions), intent(out) :: model
    type(ce_orbit), allocatable :: orbits(:)
    type(ce_orbit), allocatable, optional, intent(out) :: catalogue(:)
    type(ce_eci_schedule), optional, intent(out) :: schedule
    type(ce_template), allocatable :: templates(:)
    real(real64), allocatable :: coefficients(:)
    integer :: unit, ios, nbasis, n, i, j, k, t, order, multiplicity, target, vertex
    integer :: a(4), b(4)
    real(real64) :: lattice(3,3), coordinates(3), constant, point, displacement(3)
    character(512) :: line, original, substituent, reference, orbit_id
    open(newunit=unit,file=filename,status='old',action='read')
    read(unit,'(a)',iostat=ios) line
    if (ios /= 0 .or. trim(line) /= 'SOD_CE_MODEL 1') error stop 'Invalid CE model version'
    call read_record(unit,line,3)
    read(line,*,iostat=ios) original, substituent, reference
    if (ios /= 0) error stop 'Invalid CE model species or reference'
    target = input%sptarget(1)
    if (original /= input%symbol(target) .or. substituent /= input%newsymbol(1,1)) &
      error stop 'CE model species disagree with INSOD'
    if (reference /= 'absolute' .and. reference /= 'per-level') error stop 'Invalid CE model energy reference'
    call read_record(unit,line,2)
    read(line,*,iostat=ios) nbasis, n
    if (ios /= 0) error stop 'Invalid CE model dimensions'
    if (nbasis /= size(parent%basis,2) .or. n < 0) error stop 'Invalid CE model basis or orbit count'
    do i = 1,3
      call read_record(unit,line,3)
      read(line,*,iostat=ios) lattice(:,i)
      if (ios /= 0) error stop 'Invalid CE model lattice'
    end do
    if (.not. all(ieee_is_finite(lattice))) error stop 'Nonfinite CE model lattice'
    if (maxval(abs(lattice-parent%lattice)) > geometry_tolerance*max(1.0_real64,maxval(abs(lattice)))) &
      error stop 'CE model lattice disagrees with INSOD'
    do i = 1,nbasis
      call read_record(unit,line,3)
      read(line,*,iostat=ios) coordinates
      if (ios /= 0 .or. .not. all(ieee_is_finite(coordinates))) error stop 'Invalid CE model basis site'
      if (maxval(abs(coordinates-parent%basis(:,i))) > geometry_tolerance) &
        error stop 'CE model basis disagrees with INSOD and SGO'
    end do
    call read_record(unit,line,2)
    read(line,*,iostat=ios) constant, point
    if (ios /= 0 .or. .not. ieee_is_finite(constant) .or. .not. ieee_is_finite(point)) &
      error stop 'Invalid CE constant or point coefficient'
    if (reference == 'per-level' .and. (constant /= 0 .or. point /= 0)) &
      error stop 'Per-level CE model must have zero constant and point terms'
    allocate(orbits(n),coefficients(n))
    t = nbasis+1
    do i = 1,n
      call read_record(unit,line,4)
      read(line,*,iostat=ios) orbit_id,order,multiplicity,coefficients(i)
      if (ios /= 0) error stop 'Invalid CE model orbit header'
      if (order < 2 .or. order > 6 .or. multiplicity < 1 .or. &
          multiplicity > size(parent%rotations,3) .or. .not. ieee_is_finite(coefficients(i))) &
        error stop 'Invalid CE model cluster order, multiplicity or ECI'
      allocate(orbits(i)%orientations(4,order,multiplicity))
      orbits(i)%diameter = 0
      do j = 1,multiplicity
        call read_record(unit,line,4*order)
        read(line,*,iostat=ios) orbits(i)%orientations(:,:,j)
        if (ios /= 0) error stop 'Invalid CE model orientation'
        if (any(orbits(i)%orientations(1,:,j) < 1) .or. any(orbits(i)%orientations(1,:,j) > nbasis)) &
          error stop 'Invalid CE model basis index'
        do k = 1,order
          a = orbits(i)%orientations(:,k,j)
          do vertex = k+1,order
            b = orbits(i)%orientations(:,vertex,j)
            displacement = parent%basis(:,b(1))-parent%basis(:,a(1))+real(b(2:),real64)-real(a(2:),real64)
            orbits(i)%diameter = max(orbits(i)%diameter,norm2(matmul(parent%lattice,displacement)))
          end do
        end do
      end do
      if (orbits(i)%id() /= orbit_id) error stop 'CE model orbit ID disagrees with its template'
      if (multiplicity > huge(t)-t) error stop 'Too many CE model templates'
      t = t+multiplicity
    end do
    read(unit,'(a)',iostat=ios) line
    if (ios /= iostat_end) error stop 'Unexpected record after CE model'
    close(unit)

    ! Validate finite-cell eligibility and collisions with the feature path.
    block
      type(ce_features) :: validation
      call validation%build(parent,orbits,parent%repeats)
    end block
    allocate(templates(t))
    templates(1)%coefficient = constant
    allocate(templates(1)%basis(0),templates(1)%translation(3,0))
    do i = 1,nbasis
      templates(i+1)%basis = [i]
      allocate(templates(i+1)%translation(3,1),source=0)
      templates(i+1)%coefficient = point
    end do
    t = nbasis+1
    do i = 1,n
      do j = 1,size(orbits(i)%orientations,3)
        t = t+1
        templates(t)%basis = orbits(i)%orientations(1,:,j)
        templates(t)%translation = orbits(i)%orientations(2:,:,j)
        templates(t)%coefficient = coefficients(i)
      end do
    end do
    call model%tile(nbasis,parent%repeats,templates)
    if (present(schedule)) call load_eci_schedule(filename,orbits,coefficients,nbasis,templates,schedule)
    if (present(catalogue)) call move_alloc(orbits,catalogue)
  end subroutine

  subroutine load_eci_schedule(filename,orbits,coefficients,nbasis,templates,schedule)
    character(*), intent(in) :: filename
    type(ce_orbit), intent(in) :: orbits(:)
    real(real64), intent(in) :: coefficients(:)
    integer, intent(in) :: nbasis
    type(ce_template), intent(in) :: templates(:)
    type(ce_eci_schedule), intent(out) :: schedule
    character(:), allocatable :: path
    character(1024) :: line,orbit_id
    character(320) :: ids(size(orbits))
    logical :: exists, seen(size(orbits))
    integer :: unit,ios,row,comment,i
    real(real64) :: slope

    path = filename//'.dT'
    inquire(file=path,exist=exists)
    if (.not. exists) return
    schedule%path = path
    schedule%fingerprint = model_fingerprint(path)
    schedule%base = coefficients
    schedule%effective = coefficients
    schedule%template_ecis = templates%coefficient
    allocate(schedule%slope(size(orbits)),source=0.0_real64)
    allocate(schedule%first_template(size(orbits)+1))
    schedule%first_template(1) = nbasis+2
    do i = 1,size(orbits)
      ids(i) = orbits(i)%id()
      schedule%first_template(i+1) = schedule%first_template(i)+size(orbits(i)%orientations,3)
    end do
    seen = .false.

    open(newunit=unit,file=path,status='old',action='read',iostat=ios)
    if (ios /= 0) call sidecar_error(path,0,'could not open file')
    row = 0
    do
      read(unit,'(a)',advance='no',iostat=ios) line
      if (ios == iostat_end) exit
      row = row+1
      if (ios == 0) call sidecar_error(path,row,'record is too long')
      if (ios /= iostat_eor) call sidecar_error(path,row,'could not read record')
      comment = index(line,'#')
      if (comment > 0) line(comment:) = ''
      if (verify(trim(line),' '//achar(9)) == 0) cycle
      if (record_fields(line) /= 2) call sidecar_error(path,row,'expected orbit_id and slope')
      read(line,*,iostat=ios) orbit_id,slope
      if (ios /= 0) call sidecar_error(path,row,'invalid slope')
      if (.not. ieee_is_finite(slope)) call sidecar_error(path,row,'slope must be finite')
      do i = 1,size(ids)
        if (ids(i) == orbit_id) exit
      end do
      if (i > size(ids)) call sidecar_error(path,row,'unknown fitted orbit '//trim(orbit_id))
      if (seen(i)) call sidecar_error(path,row,'duplicate orbit '//trim(orbit_id))
      seen(i) = .true.
      schedule%slope(i) = slope
    end do
    close(unit)
    if (schedule%fingerprint /= model_fingerprint(path)) call sidecar_error(path,0,'file changed while loading')
    schedule%temperature_dependent = any(schedule%slope /= 0)
  end subroutine

  subroutine sidecar_error(path,row,message)
    character(*), intent(in) :: path,message
    integer, intent(in) :: row
    if (row > 0) then
      write(error_unit,'(a,a,i0,2a)') path,':',row,': ',message
    else
      write(error_unit,'(3a)') path,': ',message
    end if
    error stop 1
  end subroutine

  subroutine apply_temperature(self,model,temperature)
    class(ce_eci_schedule), intent(inout) :: self
    type(ce_interactions), intent(inout) :: model
    real(real64), intent(in) :: temperature
    integer :: i
    if (.not. self%temperature_dependent) return
    self%effective = self%base
    where (self%slope /= 0) self%effective = self%base+temperature*self%slope
    if (.not. all(ieee_is_finite(self%effective))) call sidecar_error(self%path,0,'nonfinite effective ECI')
    do i = 1,size(self%effective)
      self%template_ecis(self%first_template(i):self%first_template(i+1)-1) = self%effective(i)
    end do
    call model%set_template_coefficients(self%template_ecis)
  end subroutine

  subroutine write_eci_summary(self,unit,ids)
    class(ce_eci_schedule), intent(in) :: self
    integer, intent(in) :: unit
    character(*), intent(in) :: ids(:)
    integer :: i
    if (self%temperature_dependent) then
      write(unit,'(a)') 'ce_hamiltonian temperature_dependent'
    else
      write(unit,'(a)') 'ce_hamiltonian fixed'
    end if
    if (.not. allocated(self%path)) return
    write(unit,'(a)') 'eci_slope_file '//self%path
    write(unit,'(a)') 'eci_slope_crc64 '//self%fingerprint
    write(unit,'(a)') 'eci_slope_convention J(T)=J(0)+T*slope (slope in eV per instance per K)'
    write(unit,'(a,1x,es26.17e3)') 'effective_constant_eV_per_parent_cell',self%template_ecis(1)
    write(unit,'(a,1x,es26.17e3)') 'effective_point_eci_eV_per_site',self%template_ecis(2)
    do i = 1,size(self%effective)
      write(unit,'(2a,1x,es26.17e3)') 'effective_eci_eV_per_instance ',trim(ids(i)),self%effective(i)
    end do
  end subroutine

  function sidecar_fingerprint(self) result(fingerprint)
    class(ce_eci_schedule), intent(in) :: self
    character(16) :: fingerprint
    fingerprint = 'none'
    if (allocated(self%path)) fingerprint = self%fingerprint
  end function

  subroutine read_record(unit,line,expected)
    integer, intent(in) :: unit, expected
    character(*), intent(out) :: line
    integer :: ios, fields
    read(unit,'(a)',iostat=ios) line
    if (ios /= 0) error stop 'Truncated CE model'
    fields = record_fields(line)
    if (fields < 0) error stop 'Invalid CE model record'
    if (fields /= expected) error stop 'Incorrect number of fields in CE model record'
  end subroutine

  integer function record_fields(line) result(fields)
    character(*), intent(in) :: line
    integer :: i
    logical :: new_field
    ! The portable format has space-separated fields, with no Fortran
    ! list-directed control tokens or null values.
    fields = -1
    if (scan(line,',/*!'//achar(34)//achar(39)) > 0) return
    fields = 0
    new_field = .true.
    do i = 1,len_trim(line)
      if (line(i:i) == ' ' .or. line(i:i) == achar(9)) then
        new_field = .true.
      else if (new_field) then
        fields = fields+1
        new_field = .false.
      end if
    end do
  end function
end module
