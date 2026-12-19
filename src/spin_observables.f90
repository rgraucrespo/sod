! Shared binary observables and production-only block statistics.
module spin_observables
  use iso_fortran_env, only: real64, int64
  implicit none
  private
  public :: warren_cowley, wc_scale, random_spin_products, orbit_statistics
  type orbit_statistics
    integer(int64) :: stride, samples = 0, block_size, nblocks
    real(real64), allocatable :: totals(:), blocks(:,:)
  contains
    procedure :: reset, due, add, estimate, write_summary
  end type
contains
  pure real(real64) function wc_scale(x) result(scale)
    real(real64), intent(in) :: x
    scale = 4.0_real64*x*(1.0_real64-x)
  end function

  pure real(real64) function warren_cowley(pair,x) result(alpha)
    real(real64), intent(in) :: pair,x
    alpha = (pair-(1.0_real64-2.0_real64*x)**2)/wc_scale(x)
  end function

  pure subroutine random_spin_products(n,nsub,correlation)
    integer, intent(in) :: n,nsub
    real(real64), intent(out) :: correlation(0:)
    real(real64) :: total_spin
    integer :: k
    total_spin = real(n,real64)-2.0_real64*nsub
    correlation(0) = 1
    if (ubound(correlation,1) == 0) return
    correlation(1) = total_spin/n
    do k = 1,ubound(correlation,1)-1
      correlation(k+1) = (total_spin*correlation(k)-k*correlation(k-1))/(n-k)
    end do
  end subroutine

  subroutine reset(self,norbits,nprod,stride)
    class(orbit_statistics), intent(inout) :: self
    integer, intent(in) :: norbits,nprod
    integer(int64), intent(in) :: stride
    integer(int64) :: planned
    self%stride = stride
    self%samples = 0
    planned = max(1_int64,nprod/stride)
    self%nblocks = min(16_int64,planned/2)
    self%block_size = planned/max(1_int64,self%nblocks)
    if (allocated(self%totals)) deallocate(self%totals,self%blocks)
    allocate(self%totals(norbits),self%blocks(norbits,self%nblocks))
    self%totals = 0
    self%blocks = 0
  end subroutine

  pure logical function due(self,step,nprod)
    class(orbit_statistics), intent(in) :: self
    integer, intent(in) :: step,nprod
    due = modulo(int(step,int64),self%stride) == 0 .or. &
          (step == nprod .and. self%samples == 0)
  end function

  subroutine add(self,values,weight)
    class(orbit_statistics), intent(inout) :: self
    real(real64), intent(in) :: values(:)
    integer, optional, intent(in) :: weight
    integer(int64) :: block
    if (present(weight)) then
      self%samples = self%samples+weight
      self%totals = self%totals+values*weight
      return
    end if
    self%samples = self%samples+1
    self%totals = self%totals+values
    block = 1+(self%samples-1)/self%block_size
    if (block <= self%nblocks) self%blocks(:,block) = self%blocks(:,block)+values/self%block_size
  end subroutine

  subroutine estimate(self,i,mean,sem)
    class(orbit_statistics), intent(in) :: self
    integer, intent(in) :: i
    real(real64), intent(out) :: mean,sem
    real(real64) :: block_mean
    mean = self%totals(i)/self%samples
    sem = -1
    if (self%nblocks < 2) return
    block_mean = sum(self%blocks(i,:))/self%nblocks
    sem = sqrt(sum((self%blocks(i,:)-block_mean)**2)/(self%nblocks*(self%nblocks-1)))
  end subroutine

  subroutine write_summary(self,unit,ids,orders,multiplicities,distances,model_flags,n,nsub)
    class(orbit_statistics), intent(in) :: self
    integer, intent(in) :: unit,orders(:),multiplicities(:),model_flags(:),n,nsub
    character(*), intent(in) :: ids(:)
    real(real64), intent(in) :: distances(:)
    real(real64), allocatable :: random(:)
    real(real64) :: x,mean,sem
    character(32) :: error_text,alpha_text,alpha_error
    integer :: i
    if (size(ids) == 0) return
    allocate(random(0:maxval(orders)))
    call random_spin_products(n,nsub,random)
    x = real(nsub,real64)/n
    write(unit,'(a,1x,i0)') 'observable_samples',self%samples
    write(unit,'(a,1x,i0)') 'observable_stride',self%stride
    write(unit,'(a,1x,i0)') 'observable_blocks',self%nblocks
    write(unit,'(a,1x,i0)') 'observable_samples_per_block',self%block_size
    do i = 1,size(ids)
      call self%estimate(i,mean,sem)
      error_text = 'NA'
      if (sem >= 0) write(error_text,'(es24.16e3)') sem
      write(unit,'(a,1x,a,2(1x,i0),2(1x,es24.16e3),1x,a,1x,es24.16e3,1x,i0)') &
        'correlation',trim(ids(i)),orders(i),multiplicities(i),distances(i),mean, &
        trim(adjustl(error_text)),random(orders(i)),model_flags(i)
      if (orders(i) /= 2) cycle
      alpha_text = 'NA'
      alpha_error = 'NA'
      if (nsub > 0 .and. nsub < n) then
        write(alpha_text,'(es24.16e3)') warren_cowley(mean,x)
        if (self%nblocks >= 2) write(alpha_error,'(es24.16e3)') sem/wc_scale(x)
      end if
      write(unit,'(a,1x,a,2(1x,a))') 'warren_cowley',trim(ids(i)),trim(adjustl(alpha_text)),trim(adjustl(alpha_error))
    end do
  end subroutine
end module
