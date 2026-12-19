! Cell list and output layout for canonical CE finite-size scans.
module ce_critical
  use iso_fortran_env, only: real64, iostat_end, error_unit
  use config_sampling, only: read_next_data_line
  implicit none
  private
  public :: read_ce_cells, ce_cell_path
contains
  subroutine read_ce_cells(path,cells)
    character(*), intent(in) :: path
    integer, allocatable, intent(out) :: cells(:,:)
    character(256) :: line,extra
    integer :: unit,ios,n,i,j

    open(newunit=unit,file=path,status='old',action='read',iostat=ios)
    if (ios /= 0) call bad_cells(path,'could not open the cell list')
    n = 0
    do
      call read_next_data_line(unit,line,ios)
      if (ios == iostat_end) exit
      if (ios /= 0) call bad_cells(path,'could not read the cell list')
      n = n+1
    end do
    if (n < 2) call bad_cells(path,'a critical scan needs at least two repeat triples')
    allocate(cells(3,n))
    rewind(unit)
    do i = 1,n
      call read_next_data_line(unit,line,ios)
      if (ios /= 0) call bad_cells(path,'cell list changed while reading')
      if (scan(line,',/*!'//achar(34)//achar(39)) /= 0) call bad_cells(path,'expected three positive repeats')
      read(line,*,iostat=ios) cells(:,i)
      if (ios /= 0) call bad_cells(path,'expected three positive repeats')
      if (any(cells(:,i) < 1)) call bad_cells(path,'expected three positive repeats')
      read(line,*,iostat=ios) cells(:,i),extra
      if (ios /= iostat_end) call bad_cells(path,'expected exactly three repeats per row')
      do j = 1,i-1
        if (all(cells(:,i) == cells(:,j))) call bad_cells(path,'duplicate repeat triple')
      end do
    end do
    call read_next_data_line(unit,line,ios)
    if (ios /= iostat_end) call bad_cells(path,'cell list changed while reading')
    close(unit)
  end subroutine

  function ce_cell_path(temperature,repeats) result(path)
    real(real64), intent(in) :: temperature
    integer, intent(in) :: repeats(3)
    character(:), allocatable :: path
    character(80) :: label
    write(label,'(a,i0,a,i0,a,i0,a,i0)') 'MCT_',int(temperature),'K/CE_cells/',repeats(1),'x',repeats(2),'x',repeats(3)
    path = trim(label)
  end function

  subroutine bad_cells(path,message)
    character(*), intent(in) :: path,message
    write(error_unit,'(a)') path//': '//message
    error stop 1
  end subroutine
end module
