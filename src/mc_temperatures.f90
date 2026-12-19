! Shared MC temperature parsing and integer-K directory conventions.
module mc_temperatures
  use iso_fortran_env, only: real64, iostat_end
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: read_mc_temperatures
contains
  subroutine read_mc_temperatures(filename,temperatures)
    character(*), intent(in) :: filename
    real(real64), allocatable, intent(out) :: temperatures(:)
    integer :: unit, ios, count, j, i
    real(real64) :: value
    character(256) :: line
    open(newunit=unit,file=filename,status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Could not open MC TEMPERATURES'
    count = 0
    allocate(temperatures(32))
    do
      read(unit,'(a)',iostat=ios) line
      if (ios == iostat_end) exit
      if (ios /= 0) error stop 'Could not read MC TEMPERATURES'
      j = index(line,'#')
      if (j > 0) line(j:) = ' '
      do j = 1,len_trim(line)
        if (line(j:j) == achar(9)) line(j:j) = ' '
      end do
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (verify(trim(line),'0123456789.eEdD+-') /= 0) error stop 'Invalid MC temperature'
      if (count == size(temperatures)) temperatures = [temperatures,temperatures]
      count = count+1
      value = 0
      read(line,*,iostat=ios) value
      if (ios /= 0 .or. .not. ieee_is_finite(value)) error stop 'Invalid MC temperature'
      if (value < tiny(value)/8.617333262e-5_real64 .or. value >= real(huge(i),real64)) error stop 'MC temperature out of range'
      j = count-1
      do while (j > 0)
        if (temperatures(j) >= value) exit
        temperatures(j+1) = temperatures(j)
        j = j-1
      end do
      temperatures(j+1) = value
    end do
    close(unit)
    if (count < 1) error stop 'MC TEMPERATURES contains no temperatures'
    temperatures = temperatures(:count)
    do i = 2,count
      if (int(temperatures(i)) == int(temperatures(i-1))) &
        error stop 'MC temperatures collide in the same integer-K output directory'
    end do
  end subroutine
end module
