! Finite-supercell cluster geometry shared by SQS and GQS.
module cluster_geometry
  use iso_fortran_env, only: real64
  use periodic_geometry, only: minimum_image_distance
  implicit none
  private
  public :: distance_matrix, canonical_instances, spin_correlation
  public :: read_cluster_cif, read_cluster_cutoffs
contains
  subroutine read_cluster_cif(sc_a, sc_b, sc_c, sc_alpha, sc_beta, sc_gamma, all_sym, all_frac, nat_total)
    real(real64), intent(out) :: sc_a, sc_b, sc_c, sc_alpha, sc_beta, sc_gamma, all_frac(:,:)
    character(len=*), intent(out) :: all_sym(:)
    integer, intent(out) :: nat_total
    integer :: iu, ios
    character(len=512) :: line
    character(len=20) :: label, typesym
    real(real64) :: fx, fy, fz
    logical :: in_atoms
    iu = 22
    open (unit=iu, file="supercell.cif", status='old', IOSTAT=ios)
    if (ios /= 0) then
      write (*, *) "Error: supercell.cif not found. Run combsod first."
      stop 1
    end if

    sc_a = 0.0_real64; sc_b = 0.0_real64; sc_c = 0.0_real64
    sc_alpha = 90.0_real64; sc_beta = 90.0_real64; sc_gamma = 90.0_real64
    nat_total = 0
    in_atoms = .false.

    do
      read (iu, '(A)', IOSTAT=ios) line
      if (ios /= 0) exit
      line = adjustl(line)

      if (.not. in_atoms) then
        if (index(line, '_cell_length_a') == 1) then
          read (line(15:), *) sc_a
        else if (index(line, '_cell_length_b') == 1) then
          read (line(15:), *) sc_b
        else if (index(line, '_cell_length_c') == 1) then
          read (line(15:), *) sc_c
        else if (index(line, '_cell_angle_alpha') == 1) then
          read (line(18:), *) sc_alpha
        else if (index(line, '_cell_angle_beta') == 1) then
          read (line(17:), *) sc_beta
        else if (index(line, '_cell_angle_gamma') == 1) then
          read (line(18:), *) sc_gamma
        else if (index(line, '_atom_site_fract_z') == 1) then
          in_atoms = .true.
        end if
      else
        if (len_trim(line) == 0) exit
        read (line, *, IOSTAT=ios) label, typesym, fx, fy, fz
        if (ios /= 0) exit
        nat_total = nat_total + 1
        if (nat_total > size(all_sym)) then
          write (*, '(a,i0)') " Error: too many atoms in supercell.cif; capacity=", size(all_sym)
          stop 1
        end if
        all_sym(nat_total) = adjustl(typesym)
        all_frac(nat_total, 1) = fx
        all_frac(nat_total, 2) = fy
        all_frac(nat_total, 3) = fz
      end if
    end do
    close (iu)

  end subroutine

  subroutine read_cluster_cutoffs(iu, max_order, cutoff_r, weight_k, omega, eps_tol)
    integer, intent(in) :: iu
    integer, intent(out) :: max_order
    real(real64), intent(out) :: cutoff_r(:), weight_k(:), omega, eps_tol
    integer :: k
    read (iu, *)
    read (iu, *) max_order
    if (max_order < 2 .or. max_order > size(cutoff_r)) then
      write (*, '(a,i0,a,i0)') " Error: MaxOrder must be 2..", size(cutoff_r), &
        ", got ", max_order
      stop 1
    end if

    read (iu, *)
    read (iu, *)
    cutoff_r = 0.0_real64
    read (iu, *) (cutoff_r(k), k = 2, max_order)

    read (iu, *)
    read (iu, *)
    weight_k = 0.0_real64
    read (iu, *) (weight_k(k), k = 2, max_order)

    read (iu, *)
    read (iu, *)
    read (iu, *) omega, eps_tol

  end subroutine

  subroutine distance_matrix(cellvec, coords, distances)
    real(real64), intent(in) :: cellvec(3,3), coords(:,:)
    real(real64), allocatable, intent(out) :: distances(:,:)
    integer :: i, j, n
    n = size(coords,1)
    allocate(distances(n,n))
    distances = 0
    do i = 1, n
      do j = i+1, n
        distances(i,j) = minimum_image_distance(cellvec, coords(i,:) - coords(j,:))
        distances(j,i) = distances(i,j)
      end do
    end do
  end subroutine

  ! Return zero for a noncanonical tuple. Keep first-seen operator order
  ! for the oriented SQS pair channels and the GQS output ordering.
  subroutine canonical_instances(tuple, operators, instances, count)
    integer, intent(in) :: tuple(:), operators(:,:)
    integer, intent(out) :: instances(:,:), count
    integer :: image(size(tuple)), op, j, k
    k = size(tuple)
    count = 0
    do op = 1, size(operators,2)
      image = operators(tuple,op)
      call isort(image,k)
      if (ilex_lt(image,tuple,k)) then
        count = 0
        return
      end if
      do j = 1, count
        if (all(instances(:k,j) == image)) exit
      end do
      if (j <= count) cycle
      count = count + 1
      instances(:k,count) = image
    end do
  end subroutine

  pure real(real64) function spin_correlation(sigma, instances)
    integer, intent(in) :: sigma(:), instances(:,:)
    integer :: j
    spin_correlation = 0
    do j = 1, size(instances,2)
      spin_correlation = spin_correlation + product(sigma(instances(:,j)))
    end do
    spin_correlation = spin_correlation / size(instances,2)
  end function

  subroutine isort(arr, nn)
    implicit none
    integer, intent(inout) :: arr(*)
    integer, intent(in) :: nn
    integer :: ia, ja, tmp
    do ia = 1, nn - 1
      do ja = ia + 1, nn
        if (arr(ja) < arr(ia)) then
          tmp = arr(ia); arr(ia) = arr(ja); arr(ja) = tmp
        end if
      end do
    end do
  end subroutine isort

  function ilex_lt(a, b, nn) result(res)
    implicit none
    integer, intent(in) :: a(*), b(*), nn
    logical :: res
    integer :: ia
    res = .false.
    do ia = 1, nn
      if (a(ia) < b(ia)) then
        res = .true.; return
      else if (a(ia) > b(ia)) then
        return
      end if
    end do
  end function ilex_lt

end module cluster_geometry
