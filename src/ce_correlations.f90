! Integer CE column sums evaluated on the same tiled instances as MC.
module ce_correlations
  use iso_fortran_env, only: int64, real64, error_unit
  use ce_orbits, only: ce_parent, ce_orbit
  use cemod, only: ce_template, tile_ce_instances, ce_site_index
  implicit none
  private
  public :: ce_features

  type ce_features
    private
    integer :: n_basis, n_cells, n_columns
    integer, allocatable :: orbit_of_template(:), order(:), vertices(:,:)
  contains
    procedure :: build
    procedure :: sums
  end type

contains
  subroutine build(self,parent,orbits,repeats)
    class(ce_features), intent(inout) :: self
    type(ce_parent), intent(in) :: parent
    type(ce_orbit), intent(in) :: orbits(:)
    integer, intent(in) :: repeats(3)
    type(ce_template), allocatable :: templates(:)
    integer :: i, j, t, count
    real(real64) :: half_width

    if (any(repeats < 1)) error stop 'Invalid CE feature repeats'
    self%n_basis = size(parent%basis,2)
    self%n_columns = size(orbits)+2
    half_width = 0.5_real64*minval(repeats/sqrt(sum(parent%inverse**2,dim=2)))
    count = 0
    do i = 1, size(orbits)
      if (orbits(i)%diameter >= half_width - 1.e-10_real64*max(1.0_real64,half_width)) then
        write(error_unit,'(a,a,a,3(1x,i0))') 'CE cluster ',orbits(i)%id(), &
          ' exceeds the strict half-width limit for repeats',repeats
        error stop 1
      end if
      count = count + size(orbits(i)%orientations,3)
    end do
    allocate(templates(count))
    if (allocated(self%orbit_of_template)) deallocate(self%orbit_of_template)
    allocate(self%orbit_of_template(count))
    t = 0
    do i = 1, size(orbits)
      do j = 1, size(orbits(i)%orientations,3)
        t = t+1
        templates(t)%basis = orbits(i)%orientations(1,:,j)
        templates(t)%translation = orbits(i)%orientations(2:,:,j)
        self%orbit_of_template(t) = i+2
      end do
    end do
    call tile_ce_instances(self%n_basis,repeats,templates,self%order,self%vertices)
    call validate_wrapped_templates(templates,self%n_basis,repeats)
    self%n_cells = product(repeats)
  end subroutine

  ! Identify periodic instances up to a common translation before expanding
  ! the table. A shorter translation period or overlapping template would
  ! make repeats * multiplicity overcount physical instances.
  subroutine validate_wrapped_templates(templates,n_basis,repeats)
    type(ce_template), intent(in) :: templates(:)
    integer, intent(in) :: n_basis, repeats(3)
    integer, allocatable :: keys(:,:), trial(:)
    integer :: t, anchor, j, k, order, image(3), site, same
    if (size(templates) == 0) return
    order = maxval([(size(templates(t)%basis),t=1,size(templates))])
    allocate(keys(order,size(templates)),trial(order))
    keys = 0
    do t = 1, size(templates)
      order = size(templates(t)%basis)
      same = 0
      do anchor = 1, order
        do j = 1, anchor-1
          if (all(modulo(templates(t)%translation(:,j)-templates(t)%translation(:,anchor),repeats) == 0)) exit
        end do
        if (j < anchor) cycle
        do j = 1, order
          image = modulo(templates(t)%translation(:,j)-templates(t)%translation(:,anchor),repeats)
          site = ce_site_index(templates(t)%basis(j),n_basis,image,repeats)
          k = j
          do while (k > 1)
            if (trial(k-1) <= site) exit
            trial(k) = trial(k-1)
            k = k-1
          end do
          trial(k) = site
        end do
        if (any(trial(:order-1) == trial(2:order))) error stop 'Repeated site in wrapped CE instance'
        if (anchor == 1) then
          keys(:order,t) = trial(:order)
          same = 1
          cycle
        end if
        do j = 1, order
          if (trial(j) /= keys(j,t)) exit
        end do
        if (j > order) then
          same = same+1
        else if (trial(j) < keys(j,t)) then
          keys(:order,t) = trial(:order)
          same = 1
        end if
      end do
      if (same /= 1) error stop 'Wrapped CE instance has a shorter translation period'
      do j = 1, t-1
        if (all(keys(:,j) == keys(:,t))) then
          write(error_unit,'(a,i0,a,i0)') 'Wrapped CE instances collide for templates ',j,' and ',t
          error stop 1
        end if
      end do
    end do
  end subroutine

  subroutine sums(self,spin,columns)
    class(ce_features), intent(in) :: self
    integer, intent(in) :: spin(:)
    integer(int64), intent(out) :: columns(:)
    integer :: i, j, col, sign
    if (size(spin) /= self%n_basis*self%n_cells .or. size(columns) /= self%n_columns) &
      error stop 'Incorrect CE feature dimensions'
    if (any(abs(spin) /= 1)) error stop 'Invalid CE spin'
    columns = 0
    columns(1) = self%n_cells
    columns(2) = sum(int(spin,int64))
    do i = 1, size(self%order)
      col = self%orbit_of_template(modulo(i-1,size(self%orbit_of_template))+1)
      sign = 1
      do j = 1, self%order(i)
        sign = sign*spin(self%vertices(j,i))
      end do
      columns(col) = columns(col) + sign
    end do
  end subroutine
end module
