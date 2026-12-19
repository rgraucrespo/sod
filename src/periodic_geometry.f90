! Periodic distances shared by SQS and GQS.
module periodic_geometry
  use iso_fortran_env, only: real64
  implicit none
  private
  public :: minimum_image_distance
contains
  pure function minimum_image_distance(cellvec, fractional) result(distance)
    ! cellvec has lattice vectors in columns and is upper triangular, with
    ! positive diagonal, as returned by cell() in cell.f90.
    !
    ! Find min_n |cellvec * (fractional - n)| over integer translations n.
    ! Component-wise wrapping supplies an upper bound, not the answer for a
    ! skewed cell. The triangular form bounds n3 by the remaining z distance,
    ! then n2 by y and z. For each pair, the nearest n1 minimises x exactly.
    ! Thus every image that could improve the bound is considered, including
    ! images outside the 27 neighbouring cells of an unreduced lattice.
    real(real64), intent(in) :: cellvec(3, 3), fractional(3)
    real(real64) :: distance, df(3), dr(3), trial(3), best2, pad
    real(real64) :: z, y, yz2, center, radius
    integer :: n2, n3, lo3, hi3, lo2, hi2

    df = fractional - anint(fractional)
    dr = matmul(cellvec, df)
    best2 = sum(dr**2)
    if (cellvec(1, 2) == 0.0_real64 .and. cellvec(1, 3) == 0.0_real64 .and. &
        cellvec(2, 3) == 0.0_real64) then
      distance = sqrt(best2)
      return
    end if

    ! A nearest-plane candidate tightens the bound cheaply for skewed cells.
    trial = df
    trial(2) = df(2) - anint(df(2) + cellvec(2, 3)*trial(3)/cellvec(2, 2))
    trial(1) = df(1) - anint(df(1) + &
      (cellvec(1, 2)*trial(2) + cellvec(1, 3)*trial(3))/cellvec(1, 1))
    dr = matmul(cellvec, trial)
    best2 = min(best2, sum(dr**2))

    ! Widen search bounds for roundoff at the sphere boundary. Actual
    ! distances, and the minimum itself, are never rounded or padded.
    pad = 64.0_real64*epsilon(best2)*max(best2, maxval(abs(cellvec))**2)
    radius = sqrt(best2 + pad)/cellvec(3, 3)
    lo3 = ceiling(df(3) - radius)
    hi3 = floor(df(3) + radius)
    do n3 = lo3, hi3
      trial(3) = df(3) - real(n3, real64)
      z = cellvec(3, 3)*trial(3)
      if (z*z > best2 + pad) cycle
      center = df(2) + cellvec(2, 3)*trial(3)/cellvec(2, 2)
      radius = sqrt(max(0.0_real64, best2 + pad - z*z))/cellvec(2, 2)
      lo2 = ceiling(center - radius)
      hi2 = floor(center + radius)
      do n2 = lo2, hi2
        trial(2) = df(2) - real(n2, real64)
        y = cellvec(2, 2)*trial(2) + cellvec(2, 3)*trial(3)
        yz2 = y*y + z*z
        if (yz2 > best2 + pad) cycle
        center = df(1) + &
          (cellvec(1, 2)*trial(2) + cellvec(1, 3)*trial(3))/cellvec(1, 1)
        trial(1) = df(1) - anint(center)
        dr = matmul(cellvec, trial)
        best2 = min(best2, sum(dr**2))
      end do
    end do
    distance = sqrt(best2)
  end function minimum_image_distance
end module periodic_geometry
