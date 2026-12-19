program test_periodic_geometry
  use iso_fortran_env, only: real64
  use periodic_geometry, only: minimum_image_distance
  implicit none
  real(real64) :: a(3, 3), df(3), expected, actual, scale
  integer :: kind, i, j, k

  call cell(a, 8.822148_real64, 8.822148_real64, 8.822148_real64, &
            60.0_real64, 60.0_real64, 60.0_real64)
  call check(minimum_image_distance(a, [1.0_real64, 1.0_real64, 1.0_real64]/3), &
             8.822148_real64/sqrt(3.0_real64), 'rhombohedral body diagonal')

  do kind = 1, 5
    select case (kind)
    case (1)
      call cell(a, 2.0_real64, 3.0_real64, 4.0_real64, 90.0_real64, 90.0_real64, 90.0_real64)
    case (2)
      call cell(a, 3.0_real64, 3.0_real64, 4.0_real64, 90.0_real64, 90.0_real64, 120.0_real64)
    case (3)
      call cell(a, 2.1_real64, 3.2_real64, 4.3_real64, 65.0_real64, 75.0_real64, 40.0_real64)
    case (4, 5)
      a = 0.0_real64
      a(1, 1) = 1.0_real64
      a(2, 2) = 1.0_real64
      a(3, 3) = 1.0_real64
      if (kind == 4) a(1, 2) = 10.0_real64
      if (kind == 5) a(2, 3) = 10.0_real64
    end select
    ! Include faces/edges, near-boundary values and the origin. Cases 4 and
    ! 5 require translations beyond +/-1, in different search dimensions.
    do i = -2, 2
      do j = -2, 2
        do k = -2, 2
          df = [real(i, real64)/4, real(j, real64)*0.245_real64, real(k, real64)/4]
          expected = exhaustive(a, df)
          actual = minimum_image_distance(a, df)
          call check(actual, expected, 'exhaustive image search')
          call check(minimum_image_distance(a, -df), expected, 'pair reversal')
          call check(minimum_image_distance(a, df + [3.0_real64, -2.0_real64, 7.0_real64]), &
                     expected, 'lattice translation')
        end do
      end do
    end do
    do i = -3, 3, 6
      scale = 10.0_real64**i
      df = [0.49_real64, -0.37_real64, 0.29_real64]
      call check(minimum_image_distance(a*scale, df)/scale, exhaustive(a, df), 'length scaling')
    end do
  end do
  print '(a)', 'ok'
contains
  function exhaustive(lattice, fractional) result(distance)
    ! Independent oracle: a fixed, deliberately oversized integer box.
    ! These bounded test cells need at most five translations on any axis.
    real(real64), intent(in) :: lattice(3, 3), fractional(3)
    real(real64) :: distance, cart(3)
    integer :: x, y, z
    distance = huge(1.0_real64)
    do x = -12, 12
      do y = -12, 12
        do z = -12, 12
          cart = matmul(lattice, fractional - real([x, y, z], real64))
          distance = min(distance, sum(cart**2))
        end do
      end do
    end do
    distance = sqrt(distance)
  end function exhaustive

  subroutine check(got, want, label)
    real(real64), intent(in) :: got, want
    character(len=*), intent(in) :: label
    if (.not. (abs(got - want) < 1.0e-11_real64)) then
      print *, label, ': got ', got, ', expected ', want
      stop 1
    end if
  end subroutine check
end program test_periodic_geometry
