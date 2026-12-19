! CRC-64/ECMA of a model file, used to detect accidental mixing of MC outputs.
module model_identity
  use iso_fortran_env, only: int64
  implicit none
  private
  public :: model_fingerprint, stream_fingerprint
contains
  function model_fingerprint(path) result(fingerprint)
    character(*), intent(in) :: path
    character(16) :: fingerprint
    integer :: unit,ios
    open(newunit=unit,file=path,access='stream',form='unformatted',status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Could not open MC file for fingerprinting'
    fingerprint = stream_fingerprint(unit)
    close(unit)
  end function

  function stream_fingerprint(unit) result(fingerprint)
    integer, intent(in) :: unit
    character(16) :: fingerprint
    integer(int64), parameter :: polynomial = int(z'42F0E1EBA9EA3693',int64)
    integer(int64) :: remaining,crc
    integer :: ios,i,j,n
    logical :: top
    character(8192) :: bytes
    rewind(unit)
    inquire(unit=unit,size=remaining,iostat=ios)
    if (ios /= 0 .or. remaining < 0) error stop 'Could not determine MC file size'
    crc = 0
    do while (remaining > 0)
      n = int(min(remaining,int(len(bytes),int64)))
      read(unit,iostat=ios) bytes(:n)
      if (ios /= 0) error stop 'Could not read MC file for fingerprinting'
      do i = 1,n
        crc = ieor(crc,ishft(int(iachar(bytes(i:i)),int64),56))
        do j = 1,8
          top = btest(crc,63)
          crc = ishft(crc,1)
          if (top) crc = ieor(crc,polynomial)
        end do
      end do
      remaining = remaining-n
    end do
    write(fingerprint,'(z16.16)') crc
  end function
end module
