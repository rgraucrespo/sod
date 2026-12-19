! Binary pair observations in the finite CPME supercell.
module cpme_observables
  use iso_fortran_env, only: real64, int64
  use insod_reader, only: insod_t, read_insod
  use config_sampling, only: expand_to_supercell_natsp, load_eqmatrix
  use cluster_geometry, only: read_cluster_cif, distance_matrix, canonical_instances, spin_correlation
  use spin_observables, only: orbit_statistics
  implicit none
  private
  public :: cpme_observer

  type pair_orbit
    character(48) :: id
    real(real64) :: distance
    integer, allocatable :: instances(:,:)
  end type

  type cpme_observer
    private
    type(pair_orbit), allocatable :: pairs(:)
    type(orbit_statistics) :: statistics
    integer, allocatable :: spins(:)
    real(real64), allocatable :: values(:)
    integer :: first_site
  contains
    procedure :: init, due, add, add_global, write_summary
  end type

contains

  subroutine init(self,cutoff,nprod,nsites,stride)
    class(cpme_observer), intent(out) :: self
    real(real64), intent(in) :: cutoff
    integer, intent(in) :: nprod,nsites
    integer(int64), intent(in) :: stride
    type(insod_t) :: input
    type(pair_orbit), allocatable :: work(:), grown(:)
    real(real64), allocatable :: coords(:,:), distances(:,:)
    character(10), allocatable :: species(:)
    integer, allocatable :: counts(:), rows(:,:), operators(:,:), images(:,:)
    real(real64) :: a,b,c,alpha,beta,gamma,lattice(3,3)
    integer :: target,nop,n,found,i,j,k,natoms

    call read_insod('INSOD',input)
    if (input%ntarget /= 1 .or. input%nk(1) /= 1) error stop 'CPME pair observations require one binary target'
    target = input%sptarget(1)
    call expand_to_supercell_natsp(input,'SGO',counts)
    self%first_site = 1+sum(counts(:target-1))
    if (nsites /= counts(target) .or. nsites < 1) error stop 'CPME observation site count disagrees with INSOD'
    allocate(coords(sum(counts),3),species(sum(counts)))
    call read_cluster_cif(a,b,c,alpha,beta,gamma,species,coords,natoms)
    if (natoms /= size(species)) error stop 'CPME observation geometry disagrees with INSOD'
    if (any(species(self%first_site:self%first_site+nsites-1) /= input%symbol(target))) &
      error stop 'CPME observation sites disagree with INSOD target species'
    call cell(lattice,a,b,c,alpha,beta,gamma)
    call distance_matrix(lattice,coords(self%first_site:self%first_site+nsites-1,:),distances)
    call load_eqmatrix('EQMATRIX',rows,nop,n)
    if (n /= nsites .or. any(rows < 1) .or. any(rows > n)) error stop 'Invalid EQMATRIX for CPME observations'
    operators = transpose(rows)
    allocate(images(2,nop),work(16))
    found = 0
    do i = 1,n-1
      do j = i+1,n
        if (distances(i,j) > cutoff+1.e-5_real64) cycle
        call canonical_instances([i,j],operators,images,k)
        if (k == 0) cycle
        if (found == size(work)) then
          allocate(grown(2*found))
          grown(:found) = work
          call move_alloc(grown,work)
        end if
        found = found+1
        write(work(found)%id,'(a,i0,a,i0)') 'finite_pair_',i,'_',j
        work(found)%distance = distances(i,j)
        work(found)%instances = images(:,:k)
      end do
    end do
    self%pairs = work(:found)
    allocate(self%spins(nsites),self%values(found))
    call self%statistics%reset(found,nprod,max(1_int64,stride))
    if (stride == 0) then
      self%statistics%stride = 0
      self%statistics%nblocks = 0
      self%statistics%block_size = 0
    end if
  end subroutine

  logical function due(self,step,nprod)
    class(cpme_observer), intent(in) :: self
    integer, intent(in) :: step,nprod
    due = .false.
    if (allocated(self%pairs)) due = self%statistics%due(step,nprod)
  end function

  subroutine add(self,sites,visits)
    class(cpme_observer), intent(inout) :: self
    integer, intent(in) :: sites(:)
    integer, optional, intent(in) :: visits
    integer :: i
    self%spins = 1
    do i = 1,size(sites)
      if (sites(i) < 1 .or. sites(i) > size(self%spins)) error stop 'Invalid CPME occupation for observations'
      if (self%spins(sites(i)) == -1) error stop 'Duplicate CPME occupation for observations'
      self%spins(sites(i)) = -1
    end do
    do i = 1,size(self%pairs)
      self%values(i) = spin_correlation(self%spins,self%pairs(i)%instances)
    end do
    call self%statistics%add(self%values,visits)
  end subroutine

  subroutine add_global(self,sites,visits)
    class(cpme_observer), intent(inout) :: self
    integer, intent(in) :: sites(:),visits
    call self%add(sites-self%first_site+1,visits)
  end subroutine

  subroutine write_summary(self,unit,nsub)
    class(cpme_observer), intent(in) :: self
    integer, intent(in) :: unit,nsub
    integer :: i
    if (.not. allocated(self%pairs)) return
    if (size(self%pairs) == 0) return
    write(unit,'(a)') 'orbit_multiplicity_scope supercell'
    call self%statistics%write_summary(unit,self%pairs%id,[(2,i=1,size(self%pairs))], &
      [(size(self%pairs(i)%instances,2),i=1,size(self%pairs))],self%pairs%distance, &
      [(0,i=1,size(self%pairs))],size(self%spins),nsub)
  end subroutine
end module
