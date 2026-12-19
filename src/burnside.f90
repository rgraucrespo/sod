!*******************************************************************************
!    Copyright (c) 2022 Ricardo Grau-Crespo and co-authors
!    This file is part of SOD and is distributed under GPL version 3 or later.
!    See <http://www.gnu.org/licenses/> for details.
!*******************************************************************************
! Exact orbit counts from the site permutations in EQMATRIX.
module burnside
  use iso_fortran_env, only: int64, real64
  implicit none
  private
  integer(int64), parameter :: base = 1000000000_int64
  public :: orbit_count
contains
  function orbit_count(eqmt, npos_t, counts, nk) result(decimal)
    ! A cycle of length L has one colour. The coefficient of the requested
    ! composition in product_cycles (1 + x_1**L + ... + x_k**L) is the number
    ! of configurations fixed by that operator on one target. Targets share
    ! the same operator, so multiply their fixed counts BEFORE group averaging.
    integer, intent(in) :: eqmt(:, :, :), npos_t(:), counts(:, :), nk(:)
    character(len=:), allocatable :: decimal
    integer :: ntarget, nop, ndigits, op, t, nd_t
    integer(int64), allocatable :: total(:), fixed(:), part(:), quotient(:)
    ntarget = size(npos_t)
    nop = size(eqmt, 3)
    ! At most six colours per site; two spare limbs cover the group sum.
    ndigits = 3 + ceiling(real(sum(npos_t), real64)*log10(6.0_real64)/9.0_real64)
    allocate(total(ndigits), fixed(ndigits), quotient(ndigits))
    total = 0
    do op = 1, nop
      fixed = 0
      fixed(1) = 1
      do t = 1, ntarget
        nd_t = 2 + ceiling(real(npos_t(t), real64)*log10(real(nk(t)+1, real64))/9.0_real64)
        part = fixed_on_target(eqmt(t, 1:npos_t(t), op), counts(t, 1:nk(t)), nd_t)
        fixed = multiply_big(fixed, part)
      end do
      call add_big(total, fixed)
    end do
    call divide_small(total, nop, quotient)
    decimal = decimal_string(quotient)
  end function orbit_count

  function fixed_on_target(permutation, wanted, ndigits) result(coefficient)
    integer, intent(in) :: permutation(:), wanted(:), ndigits
    integer(int64), allocatable :: coefficient(:), dp(:, :), next(:, :)
    integer, allocatable :: cycles(:), strides(:)
    logical, allocatable :: seen(:)
    integer :: nsites, ncycles, first, site, length, j, state, dest, nstates, k
    nsites = size(permutation)
    k = size(wanted)
    allocate(coefficient(ndigits), seen(nsites), cycles(nsites), strides(k))
    seen = .false.
    ncycles = 0
    do first = 1, nsites
      if (seen(first)) cycle
      site = first
      length = 0
      do
        if (site < 1 .or. site > nsites) error stop 'invalid EQMATRIX site index'
        if (seen(site)) then
          if (site /= first) error stop 'EQMATRIX operator is not a permutation'
          exit
        end if
        seen(site) = .true.
        length = length + 1
        site = permutation(site)
      end do
      ncycles = ncycles + 1
      cycles(ncycles) = length
    end do

    nstates = 1
    do j = 1, k
      if (wanted(j) < 0) error stop 'negative substitution count'
      if (nstates > huge(nstates)/(wanted(j)+1)) &
        error stop 'Burnside coefficient table is too large'
      strides(j) = nstates
      nstates = nstates*(wanted(j)+1)
    end do
    allocate(dp(ndigits, 0:nstates-1), next(ndigits, 0:nstates-1))
    dp = 0
    dp(1, 0) = 1
    do first = 1, ncycles
      length = cycles(first)
      next = dp  ! This cycle gets the remaining (parent) species.
      do state = 0, nstates-1
        do j = 1, k
          if (mod(state/strides(j), wanted(j)+1) + length > wanted(j)) cycle
          dest = state + length*strides(j)
          call add_big(next(:, dest), dp(:, state))
        end do
      end do
      dp = next
    end do
    coefficient = dp(:, nstates-1)
  end function fixed_on_target

  subroutine add_big(target, source)
    integer(int64), intent(inout) :: target(:)
    integer(int64), intent(in) :: source(:)
    integer(int64) :: value, carry
    integer :: i
    carry = 0
    do i = 1, size(target)
      value = target(i) + carry
      if (i <= size(source)) value = value + source(i)
      target(i) = mod(value, base)
      carry = value/base
    end do
    if (carry /= 0) error stop 'Burnside integer capacity exceeded'
  end subroutine add_big

  function multiply_big(left, right) result(product)
    integer(int64), intent(in) :: left(:), right(:)
    integer(int64) :: product(size(left)), value, carry
    integer :: i, j, width
    product = 0
    do i = 1, size(left)
      if (left(i) == 0) cycle
      carry = 0
      width = min(size(right), size(product)-i+1)
      do j = 1, width
        value = product(i+j-1) + left(i)*right(j) + carry
        product(i+j-1) = mod(value, base)
        carry = value/base
      end do
      if (i+width <= size(product)) then
        j = i+width
        do while (carry /= 0 .and. j <= size(product))
          value = product(j)+carry
          product(j) = mod(value, base)
          carry = value/base
          j = j+1
        end do
      end if
      if (carry /= 0) error stop 'Burnside integer capacity exceeded'
    end do
  end function multiply_big

  subroutine divide_small(dividend, divisor, quotient)
    integer(int64), intent(in) :: dividend(:)
    integer, intent(in) :: divisor
    integer(int64), intent(out) :: quotient(:)
    integer(int64) :: remainder, value
    integer :: i
    remainder = 0
    do i = size(dividend), 1, -1
      value = remainder*base + dividend(i)
      quotient(i) = value/int(divisor, int64)
      remainder = mod(value, int(divisor, int64))
    end do
    if (remainder /= 0) error stop 'nonintegral Burnside orbit count'
  end subroutine divide_small

  function decimal_string(digits) result(value)
    integer(int64), intent(in) :: digits(:)
    character(len=:), allocatable :: value
    character(len=32) :: chunk
    integer :: i
    i = size(digits)
    do while (i > 1 .and. digits(i) == 0)
      i = i-1
    end do
    write(chunk, '(i0)') digits(i)
    value = trim(chunk)
    do i = i-1, 1, -1
      write(chunk, '(i9.9)') digits(i)
      value = value//chunk(1:9)
    end do
  end function decimal_string
end module burnside
