! Parent-cell CE clusters in basis-index and integer-translation coordinates.
module ce_orbits
  use iso_fortran_env, only: real64, error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use insod_reader, only: insod_t
  use config_sampling, only: expand_to_supercell_natsp
  use cemod, only: ce_site_index
  implicit none
  private
  public :: ce_parent, ce_orbit, load_ce_parent, enumerate_orbits, same_orientations
  integer, parameter :: max_order = 6
  real(real64), parameter :: mapping_tol = 1.e-4_real64

  type ce_parent
    real(real64) :: lattice(3,3), inverse(3,3)
    real(real64), allocatable :: basis(:,:)
    integer, allocatable :: rotations(:,:,:), images(:,:), shifts(:,:,:)
    integer :: first_site, repeats(3)
  contains
    procedure :: ensemble_site, global_site
  end type

  type ce_orbit
    integer, allocatable :: orientations(:,:,:)  ! (basis and translation, vertex, orientation)
    real(real64) :: diameter
  contains
    procedure :: id
  end type

contains

  subroutine load_ce_parent(input, sgo, parent)
    type(insod_t), intent(in) :: input
    character(len=*), intent(in) :: sgo
    type(ce_parent), intent(out) :: parent
    real(real64), allocatable :: coords(:,:), rotations(:,:,:), shifts(:,:)
    integer, allocatable :: counts(:), species(:)
    integer :: i, j, op, target, n, matches, image(3), row, atoms
    real(real64) :: diff(3), metric(3,3), transformed(3)
    type(insod_t) :: unit_cell

    if (input%ntarget /= 1 .or. input%nk(1) /= 1) error stop 'CE requires one binary target'
    parent%repeats = [input%na, input%nb, input%nc]
    if (any(parent%repeats < 1)) error stop 'Invalid CE repeat dimensions'
    target = input%sptarget(1)
    unit_cell = input
    unit_cell%na = 1
    unit_cell%nb = 1
    unit_cell%nc = 1
    call expand_to_supercell_natsp(unit_cell, sgo, counts, coords, species, rotations, shifts)
    n = counts(target)
    if (n < 1) error stop 'CE target has no basis sites'
    atoms = sum(counts)
    do i = 1, 3
      if (atoms > huge(atoms)/parent%repeats(i)) error stop 'CE supercell atom count is too large'
      atoms = atoms*parent%repeats(i)
    end do
    parent%first_site = 1 + product(parent%repeats)*sum(counts(:target-1))
    parent%basis = coords(:,pack([(i,i=1,size(species))],species == target))
    call cell(parent%lattice, unit_cell%a1, unit_cell%b1, unit_cell%c1, &
              unit_cell%alpha, unit_cell%beta, unit_cell%gamma)
    if (.not. all(ieee_is_finite(parent%lattice))) error stop 'Invalid CE parent cell'
    parent%inverse = 0
    do row = 3, 1, -1
      if (parent%lattice(row,row) <= 0) error stop 'Singular CE parent cell'
      parent%inverse(row,row) = 1 / parent%lattice(row,row)
      do j = row+1, 3
        parent%inverse(row,j) = -dot_product(parent%lattice(row,row+1:j), &
          parent%inverse(row+1:j,j)) / parent%lattice(row,row)
      end do
    end do
    metric = matmul(transpose(parent%lattice),parent%lattice)

    allocate(parent%rotations(3,3,size(shifts,1)), parent%images(n,size(shifts,1)), &
             parent%shifts(3,n,size(shifts,1)))
    if (size(shifts,1) < 1) error stop 'CE parent has no SGO operators'
    do op = 1, size(shifts,1)
      if (.not. all(ieee_is_finite(rotations(op,:,:))) .or. &
          .not. all(ieee_is_finite(shifts(op,:)))) call bad_operator(op,0)
      parent%rotations(:,:,op) = nint(rotations(op,:,:))
      if (maxval(abs(rotations(op,:,:)-parent%rotations(:,:,op))) > mapping_tol) call bad_operator(op,0)
      if (maxval(abs(matmul(transpose(rotations(op,:,:)),matmul(metric,rotations(op,:,:)))-metric)) &
          > mapping_tol*maxval(abs(metric))) call bad_operator(op,0)
      do i = 1, n
        transformed = matmul(rotations(op,:,:),parent%basis(:,i)) + shifts(op,:)
        matches = 0
        do j = 1, n
          diff = transformed - parent%basis(:,j)
          image = nint(diff)
          if (maxval(abs(diff-image)) > mapping_tol) cycle
          matches = matches + 1
          parent%images(i,op) = j
          parent%shifts(:,i,op) = image
        end do
        if (matches /= 1) call bad_operator(op,i)
        if (any(parent%images(:i-1,op) == parent%images(i,op))) call bad_operator(op,i)
      end do
    end do
  end subroutine

  subroutine bad_operator(op, site)
    integer, intent(in) :: op, site
    write(error_unit,'(a,i0,a,i0)') 'Invalid CE parent symmetry mapping for operator ',op,', basis site ',site
    error stop 1
  end subroutine

  integer function ensemble_site(self, global_site) result(site)
    class(ce_parent), intent(in) :: self
    integer, intent(in) :: global_site
    integer :: local, cells, basis, image(3), n
    cells = product(self%repeats)
    n = size(self%basis,2)
    local = global_site - self%first_site
    if (local < 0 .or. local >= cells*n) error stop 'ENSEMBLE index outside the CE target'
    basis = local/cells + 1
    local = modulo(local,cells)
    image(3) = modulo(local,self%repeats(3))
    local = local/self%repeats(3)
    image(2) = modulo(local,self%repeats(2))
    image(1) = local/self%repeats(2)
    site = ce_site_index(basis,n,image,self%repeats)
  end function

  pure integer function global_site(self,site) result(global_index)
    class(ce_parent), intent(in) :: self
    integer, intent(in) :: site
    integer :: basis, cell, image(3), n
    n = size(self%basis,2)
    basis = modulo(site-1,n)
    cell = (site-1)/n
    image(1) = modulo(cell,self%repeats(1))
    cell = cell/self%repeats(1)
    image(2) = modulo(cell,self%repeats(2))
    image(3) = cell/self%repeats(2)
    global_index = self%first_site + basis*product(self%repeats) + &
      image(3) + self%repeats(3)*(image(2)+self%repeats(2)*image(1))
  end function

  ! Catalogue IDs are integer keys rendered as text, independent of cutoffs.
  function id(self) result(name)
    class(ce_orbit), intent(in) :: self
    character(:), allocatable :: name
    character(56) :: vertex
    integer :: j
    name = 'orbit'
    do j = 1, size(self%orientations,2)
      write(vertex,'(4(a,i0))') '_',self%orientations(1,j,1), &
        '_',self%orientations(2,j,1), '_',self%orientations(3,j,1), '_',self%orientations(4,j,1)
      name = name//trim(vertex)
    end do
  end function

  subroutine enumerate_orbits(parent, cutoff, orbits)
    type(ce_parent), intent(in) :: parent
    real(real64), intent(in) :: cutoff(2:)
    type(ce_orbit), allocatable, intent(out) :: orbits(:)
    type(ce_orbit), allocatable :: work(:), grown(:)
    integer, allocatable :: neighbors(:,:)
    integer :: order, anchor, basis, x, y, z, count, pass, n, lo(3), hi(3), tuple(4,max_order)
    real(real64) :: bounds(3), offset(3), radius

    if (size(cutoff) < 1 .or. ubound(cutoff,1) > max_order .or. &
        any(cutoff < 0) .or. .not. all(ieee_is_finite(cutoff))) error stop 'Invalid CE cutoffs'
    allocate(work(16))
    n = 0
    do order = 2, ubound(cutoff,1)
      radius = cutoff(order) + 1.e-10_real64*max(1.0_real64,cutoff(order))
      bounds = radius * sqrt(sum(parent%inverse**2,dim=2))
      if (.not. all(ieee_is_finite(bounds)) .or. any(bounds >= real(huge(x)/4,real64))) &
        error stop 'CE neighbour search bounds exceed integer range'
      do anchor = 1, size(parent%basis,2)
        tuple(:,1) = [anchor,0,0,0]
        count = 0
        do pass = 1, 2
          do basis = anchor, size(parent%basis,2)
            offset = parent%basis(:,basis) - parent%basis(:,anchor)
            lo = ceiling(-bounds-offset)
            hi = floor(bounds-offset)
            do x = lo(1), hi(1)
              do y = lo(2), hi(2)
                do z = lo(3), hi(3)
                  if (.not. vertex_less(tuple(:,1),[basis,x,y,z])) cycle
                  if (norm2(matmul(parent%lattice,offset+[x,y,z])) > radius) cycle
                  count = count+1
                  if (pass == 2) neighbors(:,count) = [basis,x,y,z]
                end do
              end do
            end do
          end do
          if (pass == 1) then
            allocate(neighbors(4,count))
            count = 0
          end if
        end do
        call grow(2,1,0.0_real64)
        deallocate(neighbors)
      end do
    end do
    orbits = work(:n)
  contains
    recursive subroutine grow(depth, start, diameter)
      integer, intent(in) :: depth, start
      real(real64), intent(in) :: diameter
      integer :: k, j
      real(real64) :: span
      type(ce_orbit) :: orbit

      if (depth > order) then
        call classify(parent, tuple(:,:order), diameter, orbit)
        if (.not. allocated(orbit%orientations)) return
        if (n == size(work)) then
          allocate(grown(2*n))
          grown(:n) = work
          call move_alloc(grown,work)
        end if
        n = n+1
        work(n) = orbit
        return
      end if
      do k = start, count-(order-depth)
        tuple(:,depth) = neighbors(:,k)
        span = diameter
        do j = 1, depth-1
          span = max(span,distance(parent,tuple(:,j),tuple(:,depth)))
        end do
        if (span <= radius) call grow(depth+1,k+1,span)
      end do
    end subroutine
  end subroutine

  pure real(real64) function distance(parent,a,b)
    type(ce_parent), intent(in) :: parent
    integer, intent(in) :: a(4), b(4)
    distance = norm2(matmul(parent%lattice, parent%basis(:,b(1))-parent%basis(:,a(1))+b(2:)-a(2:)))
  end function

  subroutine classify(parent, tuple, diameter, orbit)
    type(ce_parent), intent(in) :: parent
    integer, intent(in) :: tuple(:,:)
    real(real64), intent(in) :: diameter
    type(ce_orbit), intent(out) :: orbit
    integer :: image(4,size(tuple,2)), key(4,size(tuple,2)), j, op, n, b, pos
    integer :: unique(4,size(tuple,2),size(parent%rotations,3))
    n = 0
    do op = 1, size(parent%rotations,3)
      do j = 1, size(tuple,2)
        b = tuple(1,j)
        image(1,j) = parent%images(b,op)
        image(2:,j) = parent%shifts(:,b,op) + matmul(parent%rotations(:,:,op),tuple(2:,j))
      end do
      call normalise(image,key)
      if (tuple_less(key,tuple)) return
      do pos = 1, n
        if (.not. tuple_less(unique(:,:,pos),key)) exit
      end do
      if (pos <= n) then
        if (all(unique(:,:,pos) == key)) cycle
      end if
      do j = n, pos, -1
        unique(:,:,j+1) = unique(:,:,j)
      end do
      unique(:,:,pos) = key
      n = n+1
    end do
    if (.not. all(unique(:,:,1) == tuple)) error stop 'CE parent operators do not include an identity'
    orbit%orientations = unique(:,:,:n)
    orbit%diameter = diameter
  end subroutine

  pure logical function same_orientations(a,b) result(same)
    type(ce_orbit), intent(in) :: a,b
    integer :: i,j,order
    integer :: left(4,size(a%orientations,2)), right(4,size(b%orientations,2))
    same = .false.
    if (any(shape(a%orientations) /= shape(b%orientations))) return
    order = size(a%orientations,3)
    do i = 1,order
      call normalise(a%orientations(:,:,i),left)
      do j = 1,order
        call normalise(b%orientations(:,:,j),right)
        if (all(left == right)) exit
      end do
      if (j > order) return
    end do
    same = .true.
  end function

  pure subroutine normalise(image,key)
    integer, intent(in) :: image(:,:)
    integer, intent(out) :: key(:,:)
    integer :: j, k, vertex(4), origin(3)
    ! Lexicographic vertex order is unchanged by a common translation.
    key = image
    do j = 2, size(key,2)
      vertex = key(:,j)
      k = j
      do while (k > 1)
        if (.not. vertex_less(vertex,key(:,k-1))) exit
        key(:,k) = key(:,k-1)
        k = k-1
      end do
      key(:,k) = vertex
    end do
    origin = key(2:,1)
    do j = 1, size(key,2)
      key(2:,j) = key(2:,j)-origin
    end do
  end subroutine

  pure logical function tuple_less(a,b) result(less)
    integer, intent(in) :: a(:,:), b(:,:)
    integer :: j
    less = .false.
    do j = 1, size(a,2)
      if (all(a(:,j) == b(:,j))) cycle
      less = vertex_less(a(:,j),b(:,j))
      return
    end do
  end function

  pure logical function vertex_less(a,b) result(less)
    integer, intent(in) :: a(4), b(4)
    integer :: j
    less = .false.
    do j = 1, 4
      if (a(j) == b(j)) cycle
      less = a(j) < b(j)
      return
    end do
  end function
end module
