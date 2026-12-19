! Fixed-composition probe environments for CE and CPME Monte Carlo.
module mc_environments
  use iso_fortran_env, only: real64, int64, error_unit
  use insod_reader, only: insod_t
  use config_sampling, only: expand_to_supercell_natsp
  use ce_orbits, only: ce_parent
  use cemod, only: ce_site_index
  use spin_observables, only: orbit_statistics
  implicit none
  private
  public :: environment_request, environment_observer, init_environments, probe_basis

  type environment_request
    character(8) :: symbol = ''
    real(real64) :: cutoff = 0
  end type

  type environment_observer
    private
    type(environment_request) :: request
    integer, allocatable :: neighbours(:,:)
    real(real64), allocatable :: random(:), histogram(:)
    type(orbit_statistics) :: stats
  contains
    procedure :: reset, due, add, write_summary
  end type

contains

  subroutine probe_basis(input,coords,species)
    type(insod_t), intent(in) :: input
    real(real64), allocatable, intent(out) :: coords(:,:)
    integer, allocatable, intent(out) :: species(:)
    integer, allocatable :: counts(:)
    type(insod_t) :: unit_cell
    unit_cell = input
    unit_cell%na = 1
    unit_cell%nb = 1
    unit_cell%nc = 1
    call expand_to_supercell_natsp(unit_cell,'SGO',counts,coords,species)
  end subroutine

  subroutine init_environments(input,parent,requests,nsub,ce_order,observers)
    type(insod_t), intent(in) :: input
    type(ce_parent), intent(in) :: parent
    type(environment_request), intent(in) :: requests(:)
    integer, intent(in) :: nsub
    logical, intent(in) :: ce_order
    type(environment_observer), allocatable, intent(out) :: observers(:)
    real(real64), allocatable :: basis(:,:)
    integer, allocatable :: species(:)
    integer :: i, probe
    allocate(observers(size(requests)))
    if (size(requests) == 0) return
    call probe_basis(input,basis,species)
    do i = 1,size(requests)
      probe = findloc(input%symbol,requests(i)%symbol,dim=1)
      if (probe == 0 .or. probe == input%sptarget(1)) then
        write(error_unit,'(a)') 'Expected a non-active parent species for environment '//trim(requests(i)%symbol)
        error stop 1
      end if
      observers(i)%request = requests(i)
      call build_neighbours(parent,requests(i)%cutoff,pack_basis(basis,species,probe), &
                           nsub,ce_order,observers(i))
    end do
  end subroutine

  function pack_basis(basis,species,probe) result(coords)
    real(real64), intent(in) :: basis(:,:)
    integer, intent(in) :: species(:),probe
    real(real64), allocatable :: coords(:,:)
    integer :: i
    coords = basis(:,pack([(i,i=1,size(species))],species == probe))
  end function

  subroutine build_neighbours(parent,cutoff,probes,nsub,ce_order,observer)
    type(ce_parent), intent(in) :: parent
    real(real64), intent(in) :: cutoff,probes(:,:)
    integer, intent(in) :: nsub
    logical, intent(in) :: ce_order
    type(environment_observer), intent(inout) :: observer
    integer, allocatable :: translations(:,:), bases(:)
    integer :: ncells,nbasis,p,a,x,y,z,count,pass,lo(3),hi(3),repeat(3),column,site,image(3),coordination
    integer(int64) :: total_probes
    real(real64) :: reciprocal(3),bounds(3),offset(3),radius,tolerance,half_width
    repeat = parent%repeats
    ncells = product(repeat)
    nbasis = size(parent%basis,2)
    total_probes = int(size(probes,2),int64)*ncells
    if (total_probes < 1 .or. total_probes > huge(column)) error stop 'Invalid environment probe count'
    reciprocal = sqrt(sum(parent%inverse**2,dim=2))
    half_width = 0.5_real64*minval(repeat/reciprocal)
    tolerance = 1.e-10_real64*max(1.0_real64,cutoff,half_width)
    radius = cutoff+tolerance
    if (radius >= half_width) error stop 'Environment cutoff reaches the strict half-width limit'
    bounds = radius*reciprocal
    coordination = -1
    column = 0
    do p = 1,size(probes,2)
      do pass = 1,2
        count = 0
        do a = 1,nbasis
          offset = parent%basis(:,a)-probes(:,p)
          lo = ceiling(-bounds-offset)
          hi = floor(bounds-offset)
          do z = lo(3),hi(3)
            do y = lo(2),hi(2)
              do x = lo(1),hi(1)
                if (norm2(matmul(parent%lattice,offset+[x,y,z])) > radius) cycle
                count = count+1
                if (pass == 2) then
                  translations(:,count) = [x,y,z]
                  bases(count) = a
                end if
              end do
            end do
          end do
        end do
        if (pass == 1) allocate(translations(3,count),bases(count))
      end do
      if (coordination == -1) then
        coordination = count
        if (count < 1) error stop 'Environment cutoff contains no active neighbours'
        allocate(observer%neighbours(count,total_probes))
      else if (coordination /= count) then
        write(error_unit,'(a,i0,a,i0)') 'Environment probe coordination differs: ',coordination,' and ',count
        error stop 1
      end if
      do z = 0,repeat(3)-1
        do y = 0,repeat(2)-1
          do x = 0,repeat(1)-1
            column = column+1
            do a = 1,count
              image = modulo([x,y,z]+translations(:,a),repeat)
              site = ce_site_index(bases(a),nbasis,image,repeat)
              if (.not. ce_order) site = parent%global_site(site)-parent%first_site+1
              observer%neighbours(a,column) = site
            end do
          end do
        end do
      end do
      deallocate(translations,bases)
    end do
    allocate(observer%histogram(0:coordination),observer%random(0:coordination))
    call hypergeometric(ncells*nbasis,nsub,coordination,observer%random)
  end subroutine

  pure subroutine hypergeometric(n,nsub,z,probabilities)
    integer, intent(in) :: n,nsub,z
    real(real64), intent(out) :: probabilities(0:)
    integer :: lo,hi,k
    lo = max(0,z-(n-nsub))
    hi = min(nsub,z)
    probabilities = 0
    probabilities(lo) = 1
    ! Adjacent probability ratios preserve the exact finite-cell distribution.
    ! Rescale along the way so the largest term remains bounded.
    do k = lo+1,hi
      probabilities(k) = probabilities(k-1) * real(nsub-k+1,real64)/k * &
        real(z-k+1,real64)/(n-nsub-z+k)
      if (probabilities(k) > 1.0_real64) probabilities(lo:k) = probabilities(lo:k)/probabilities(k)
    end do
    probabilities = probabilities/sum(probabilities)
  end subroutine

  subroutine reset(self,nprod,stride)
    class(environment_observer), intent(inout) :: self
    integer, intent(in) :: nprod
    integer(int64), intent(in) :: stride
    call self%stats%reset(size(self%histogram),nprod,stride)
  end subroutine

  pure logical function due(self,step,nprod)
    class(environment_observer), intent(in) :: self
    integer, intent(in) :: step,nprod
    due = self%stats%due(step,nprod)
  end function

  subroutine add(self,spin)
    class(environment_observer), intent(inout) :: self
    integer, intent(in) :: spin(:)
    integer :: p,n
    self%histogram = 0
    do p = 1,size(self%neighbours,2)
      n = count(spin(self%neighbours(:,p)) == -1)
      self%histogram(n) = self%histogram(n)+1
    end do
    call self%stats%add(self%histogram/size(self%neighbours,2))
  end subroutine

  subroutine write_summary(self,unit)
    class(environment_observer), intent(in) :: self
    integer, intent(in) :: unit
    integer :: n
    real(real64) :: mean,sem
    character(32) :: error_text
    write(unit,'(a,1x,a,1x,es24.16e3,a,i0,a,i0)') 'environment',trim(self%request%symbol), &
      self%request%cutoff,' coordination ',size(self%neighbours,1),' probes ',size(self%neighbours,2)
    write(unit,'(a,4(1x,i0))') 'environment_sampling',self%stats%samples,self%stats%stride, &
      self%stats%nblocks,self%stats%block_size
    do n = 0,ubound(self%histogram,1)
      call self%stats%estimate(n+1,mean,sem)
      error_text = 'NA'
      if (sem >= 0) write(error_text,'(es24.16e3)') sem
      write(unit,'(a,1x,i0,1x,es24.16e3,1x,a,1x,es24.16e3)') 'env_hist',n,mean, &
        trim(adjustl(error_text)),self%random(n)
    end do
  end subroutine
end module
