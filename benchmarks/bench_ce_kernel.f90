! Fixed-composition pair-model microbenchmark. One primitive site, three
! oriented nearest-neighbour bonds per cell on the simple cubic lattice.
program bench_ce_kernel
  use iso_fortran_env, only: real64, int64
  use cemod
  use mc_engine
  implicit none
  type(ce_interactions) :: model
  type(ce_template) :: pair(3)
  type(ce_chain) :: chain
  integer, parameter :: lengths(4) = [8,12,16,24]
  integer :: d, j, n, i, sweeps, accepted, seed_size
  integer, allocatable :: spins(:), seed(:)
  integer(int64) :: begin, finish, rate
  real(real64) :: elapsed
  call random_seed(size=seed_size)
  allocate(seed(seed_size))
  seed = 371
  call random_seed(put=seed)
  do d = 1, 3
    pair(d)%basis = [1,1]
    allocate(pair(d)%translation(3,2), source=0)
    pair(d)%translation(d,2) = 1
    pair(d)%coefficient = 0.01_real64
  end do
  print '(a)', 'L   trials/s     final energy (eV)'
  do j = 1, size(lengths)
    n = lengths(j)**3
    call model%tile(1,[lengths(j),lengths(j),lengths(j)],pair)
    spins = [(2*mod(i,2)-1,i=1,n)]
    call chain%start(model,spins)
    do i = 1, 10
      call chain%sweep(model,20.0_real64,accepted)
    end do
    sweeps = max(1,2000000/n)
    call system_clock(begin,rate)
    do i = 1, sweeps
      call chain%sweep(model,20.0_real64,accepted)
    end do
    call system_clock(finish)
    elapsed = real(finish-begin,real64)/rate
    print '(i2,2x,f12.0,2x,f12.3)', lengths(j), sweeps*n/elapsed, chain%energy()
  end do
end program
