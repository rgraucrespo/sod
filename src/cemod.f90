! Binary CE on an expanded list of physical cluster instances.
! Each column contains one instance. Its coefficient is eV per instance.
module cemod
  use iso_fortran_env, only: real64
  use spin_observables, only: random_spin_products
  implicit none
  private
  public :: ce_interactions, ce_template, ce_site_index, tile_ce_instances
  ! One distinct orientation in the parent lattice, with translations relative
  ! to its anchor cell. Symmetry-equivalent orientations share one ECI.
  type ce_template
    integer, allocatable :: basis(:), translation(:,:)  ! translation(3, order)
    real(real64) :: coefficient
  end type
  type ce_interactions
    private
    integer, allocatable :: order(:), sites(:,:)
    ! Per-site incidence ranges, grouped by cluster order. Each entry stores
    ! the other sites and a local copy of the coefficient for the swap kernel.
    integer, allocatable :: first(:,:), partners(:,:), incidence_template(:)
    integer :: template_count = 0
    real(real64), allocatable :: coefficient(:), incidence_coefficient(:), point_field(:)
  contains
    procedure :: tile, set_template_coefficients, keep_interactions, energy, swap_delta, random_energy
  end type
contains
  pure integer function ce_site_index(basis, n_basis, image, repeats) result(site)
    integer, intent(in) :: basis, n_basis, image(3), repeats(3)
    site = basis + n_basis * (image(1) + repeats(1)*(image(2) + repeats(2)*image(3)))
  end function

  subroutine tile(self, n_basis, repeats, templates)
    class(ce_interactions), intent(inout) :: self
    integer, intent(in) :: n_basis, repeats(3)
    type(ce_template), intent(in) :: templates(:)
    integer, allocatable :: orders(:), vertices(:,:)
    real(real64), allocatable :: template_ecis(:)
    call tile_ce_instances(n_basis,repeats,templates,orders,vertices)
    call init(self, n_basis*product(repeats), orders, vertices, size(templates))
    template_ecis = templates%coefficient
    call self%set_template_coefficients(template_ecis)
  end subroutine

  subroutine set_template_coefficients(self, coefficients)
    class(ce_interactions), intent(inout) :: self
    real(real64), intent(in) :: coefficients(:)
    integer :: first, count, site
    count = self%template_count
    if (size(coefficients) /= count) error stop 'Incorrect number of CE template coefficients'
    if (count == 0) return
    ! tile_ce_instances emits one full set of templates for each cell.
    do first = 1, size(self%coefficient), count
      self%coefficient(first:first+count-1) = coefficients
    end do
    self%incidence_coefficient(:) = coefficients(self%incidence_template)
    do site = 1, size(self%point_field)
      self%point_field(site) = sum(self%incidence_coefficient(self%first(1,site):self%first(2,site)-1))
    end do
  end subroutine

  ! Empty and point clusters are constant on the canonical composition slice.
  subroutine keep_interactions(self)
    class(ce_interactions), intent(inout) :: self
    where (self%order < 2) self%coefficient = 0.0_real64
    ! Point terms are handled entirely by point_field in swap_delta.
    self%point_field = 0.0_real64
  end subroutine

  subroutine tile_ce_instances(n_basis, repeats, templates, orders, vertices)
    integer, intent(in) :: n_basis, repeats(3)
    type(ce_template), intent(in) :: templates(:)
    integer, allocatable, intent(out) :: orders(:), vertices(:,:)
    integer :: cell(3), image(3), x, y, z, i, j, t, count, max_order, cells
    if (any(repeats < 1) .or. n_basis < 1) error stop 'Invalid CE supercell dimensions'
    max_order = 0
    do t = 1, size(templates)
      count = size(templates(t)%basis)
      if (any(shape(templates(t)%translation) /= [3,count])) error stop 'Invalid CE template dimensions'
      if (any(templates(t)%basis < 1) .or. any(templates(t)%basis > n_basis)) error stop 'Invalid CE basis site'
      max_order = max(max_order, count)
    end do
    cells = 1
    do i = 1, 3
      if (cells > huge(cells)/repeats(i)) error stop 'CE cell count is too large'
      cells = cells*repeats(i)
    end do
    if (n_basis > huge(count)/cells .or. size(templates) > huge(count)/cells) &
      error stop 'CE site or instance count is too large'
    count = cells*size(templates)
    allocate(orders(count), vertices(max_order,count))
    vertices = 0
    i = 0
    do z = 0, repeats(3)-1
      do y = 0, repeats(2)-1
        do x = 0, repeats(1)-1
          cell = [x,y,z]
          do t = 1, size(templates)
            i = i + 1
            orders(i) = size(templates(t)%basis)
            do j = 1, orders(i)
              image = modulo(cell + templates(t)%translation(:,j), repeats)
              vertices(j,i) = ce_site_index(templates(t)%basis(j), n_basis, image, repeats)
            end do
          end do
        end do
      end do
    end do
  end subroutine

  ! Uniform fixed-composition mean of products on k distinct sites.
  ! Multiply a k-site product by the fixed total spin and split the sum
  ! into its k repeated sites and the remaining N-k distinct sites.
  pure real(real64) function random_energy(self, n_sub)
    class(ce_interactions), intent(in) :: self
    integer, intent(in) :: n_sub
    real(real64) :: correlation(0:max(1,maxval(self%order)))
    integer :: i
    call random_spin_products(size(self%first,2),n_sub,correlation)
    random_energy = 0
    do i = 1, size(self%order)
      random_energy = random_energy + self%coefficient(i)*correlation(self%order(i))
    end do
  end function

  subroutine init(self, nsites, orders, vertices, ntemplates)
    type(ce_interactions), intent(out) :: self
    integer, intent(in) :: nsites, orders(:), vertices(:,:), ntemplates
    integer, allocatable :: cursor(:,:)
    integer :: i, j, site, cluster_order, max_order, entry, next_entry
    if (nsites < 1 .or. size(vertices,2) /= size(orders)) error stop 'Invalid CE instance dimensions'
    self%order = orders
    self%sites = vertices
    self%template_count = ntemplates
    allocate(self%coefficient(size(orders)))
    max_order = max(3,size(vertices,1))
    allocate(self%first(max_order+1,nsites))
    allocate(self%point_field(nsites),source=0.0_real64)
    allocate(cursor(max_order,nsites),source=0)
    do i = 1, size(orders)
      cluster_order = orders(i)
      if (cluster_order < 0 .or. cluster_order > size(vertices,1)) error stop 'Invalid CE cluster order'
      do j = 1, cluster_order
        site = vertices(j,i)
        if (site < 1 .or. site > nsites) error stop 'Invalid CE site'
        if (any(vertices(:j-1,i) == site)) error stop 'Aliased sites in CE instance'
        cursor(cluster_order,site) = cursor(cluster_order,site) + 1
      end do
    end do
    next_entry = 1
    do site = 1, nsites
      do cluster_order = 1, max_order
        self%first(cluster_order,site) = next_entry
        if (cursor(cluster_order,site) > huge(next_entry)-next_entry) error stop 'Too many CE incidences'
        next_entry = next_entry + cursor(cluster_order,site)
        cursor(cluster_order,site) = self%first(cluster_order,site)
      end do
      self%first(max_order+1,site) = next_entry
    end do
    allocate(self%partners(max_order-1,next_entry-1))
    allocate(self%incidence_template(next_entry-1),self%incidence_coefficient(next_entry-1))
    do i = 1, size(orders)
      cluster_order = orders(i)
      do j = 1, cluster_order
        site = vertices(j,i)
        entry = cursor(cluster_order,site)
        self%partners(:j-1,entry) = vertices(:j-1,i)
        self%partners(j:cluster_order-1,entry) = vertices(j+1:cluster_order,i)
        self%incidence_template(entry) = modulo(i-1,ntemplates)+1
        cursor(cluster_order,site) = entry + 1
      end do
    end do
  end subroutine

  pure real(real64) function energy(self, spin)
    class(ce_interactions), intent(in) :: self
    integer, intent(in) :: spin(:)
    integer :: i
    energy = 0
    do i = 1, size(self%order)
      energy = energy + self%coefficient(i) * product(spin(self%sites(:self%order(i),i)))
    end do
  end function

  real(real64) function swap_delta(self, spin, a, b)
    class(ce_interactions), intent(in) :: self
    integer, intent(inout) :: spin(:)
    integer, intent(in) :: a, b
    real(real64) :: field_a, field_b
    swap_delta = 0
    if (spin(a) == spin(b)) return
    ! The first flip reverses the sign of any shared cluster in the second
    ! local field. Leave the configuration intact for the acceptance test.
    field_a = interaction_field(self,spin,a)
    spin(a) = -spin(a)
    field_b = interaction_field(self,spin,b)
    spin(a) = -spin(a)
    swap_delta = -2*spin(a)*((field_a-field_b)+(self%point_field(a)-self%point_field(b)))
  end function

  pure real(real64) function interaction_field(self, spin, site) result(field)
    class(ce_interactions), intent(in) :: self
    integer, intent(in) :: spin(:), site
    integer :: entry, cluster_order, j, sign_product
    field = 0
    do entry = self%first(2,site), self%first(3,site)-1
      field = field + self%incidence_coefficient(entry)*spin(self%partners(1,entry))
    end do
    do entry = self%first(3,site), self%first(4,site)-1
      sign_product = spin(self%partners(1,entry))*spin(self%partners(2,entry))
      field = field + self%incidence_coefficient(entry)*sign_product
    end do
    do cluster_order = 4, size(self%first,1)-1
      do entry = self%first(cluster_order,site), self%first(cluster_order+1,site)-1
        sign_product = 1
        do j = 1, cluster_order-1
          sign_product = sign_product*spin(self%partners(j,entry))
        end do
        field = field + self%incidence_coefficient(entry)*sign_product
      end do
    end do
  end function
end module
