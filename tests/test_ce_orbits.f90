program test_ce_orbits
  use iso_fortran_env, only: real64, int64
  use insod_reader, only: insod_t
  use ce_orbits
  use ce_correlations
  use cemod, only: ce_template, ce_interactions
  implicit none
  type(insod_t) :: input
  type(ce_parent) :: parent
  type(ce_orbit), allocatable :: orbits(:)
  type(ce_features) :: features
  type(ce_template), allocatable :: templates(:)
  type(ce_interactions) :: hamiltonian
  character(512) :: sgo, mode, p1
  integer, parameter :: repeats(3) = [3,4,5]
  integer :: pairs, triangles, second_shell, second_small, second_large
  integer :: t, i, j, nn_column, x, y, z, basis, source, wanted, spins(180), tiled(360)
  integer(int64), allocatable :: columns(:), doubled(:)

  integer(int64) :: direct
  real(real64) :: positions(3,180), delta(3)

  ! Cubic PbX3: three face-centred active sites and two spectator species.
  call get_command_argument(1,sgo)
  call get_command_argument(2,p1)
  call get_command_argument(3,mode)
  input%nsp = 3
  input%nat0 = 3
  input%natsp0 = [1,1,1]
  allocate(input%coords0(3,3))
  input%coords0(1,:) = [0.0_real64,0.0_real64,0.0_real64]
  input%coords0(2,:) = [0.5_real64,0.5_real64,0.5_real64]
  input%coords0(3,:) = [0.0_real64,0.5_real64,0.5_real64]
  input%ntarget = 1
  input%sptarget = 0
  input%sptarget(1) = 3
  input%nk = 1
  input%na = repeats(1)
  input%nb = repeats(2)
  input%nc = repeats(3)
  input%a1 = 1
  input%b1 = 1
  input%c1 = 1
  input%alpha = 90
  input%beta = 90
  input%gamma = 90
  call load_ce_parent(input,trim(sgo),parent)
  if (parent%first_site /= 121 .or. size(parent%basis,2) /= 3) error stop 'Incorrect active site block'
  do basis = 1, 3
    do x = 0, 2
      do y = 0, 3
        do z = 0, 4
          source = 121 + 60*(basis-1) + 20*x + 5*y + z
          wanted = basis + 3*(x + 3*y + 12*z)
          if (parent%ensemble_site(source) /= wanted) error stop 'Incorrect ENSEMBLE index mapping'
          if (parent%global_site(wanted) /= source) error stop 'Incorrect inverse ENSEMBLE index mapping'
          positions(:,wanted) = parent%basis(:,basis) + [x,y,z]
          spins(wanted) = merge(-1,1,x == 1 .and. y == 2 .and. basis == 2)
          tiled(basis+3*(x+6*y+24*z)) = spins(wanted)
          tiled(basis+3*(x+3+6*y+24*z)) = spins(wanted)
        end do
      end do
    end do
  end do
  call enumerate_orbits(parent,[1.01_real64,0.72_real64],orbits)
  if (trim(mode) == "alias") then
    call features%build(parent,orbits,[2,4,5])
    stop 0
  end if
  if (trim(mode) == "collision") then
    call features%build(parent,[orbits,orbits(1)],repeats)
    stop 0
  end if
  pairs = 0
  triangles = 0
  second_shell = 0
  second_small = 0
  second_large = 0
  do i = 1,size(orbits)
    if (size(orbits(i)%orientations,2) == 3) then
      triangles = triangles + size(orbits(i)%orientations,3)
    else if (orbits(i)%diameter < 0.8_real64) then
      nn_column = i+2
      pairs = pairs + size(orbits(i)%orientations,3)
    else
      second_shell = second_shell+1
      if (size(orbits(i)%orientations,3) == 3) second_small = second_small+1
      if (size(orbits(i)%orientations,3) == 6) second_large = second_large+1
    end if
  end do
  if (pairs /= 12 .or. triangles /= 8 .or. second_shell /= 2 .or. &
      second_small /= 1 .or. second_large /= 1) error stop 'Incorrect halide orbit multiplicities'

  allocate(columns(size(orbits)+2), doubled(size(orbits)+2))
  call features%build(parent,orbits,repeats)
  call features%sums(spins,columns)
  if (columns(1) /= 60 .or. columns(2) /= 170) error stop 'Incorrect constant or point term'
  direct = 0
  do i = 1, size(spins)-1
    do j = i+1, size(spins)
      delta = positions(:,i)-positions(:,j)
      delta = delta - repeats*anint(delta/repeats)
      if (abs(sum(delta**2)-0.5_real64) < 1.e-12_real64) direct = direct + spins(i)*spins(j)
    end do
  end do
  if (columns(nn_column) /= direct) error stop 'Nearest-neighbour sum disagrees with direct pair loop'
  call features%build(parent,orbits,[6,4,5])
  call features%sums(tiled,doubled)
  if (any(doubled /= 2*columns)) error stop 'Incorrect CE feature extensivity'

  ! The catalogue evaluated with a different coefficient for every orbit
  ! must agree with the compiled MC energy on the same occupations.
  allocate(templates(sum([(size(orbits(i)%orientations,3),i=1,size(orbits))])))
  t = 0
  do i = 1,size(orbits)
    do j = 1,size(orbits(i)%orientations,3)
      t = t+1
      templates(t)%basis = orbits(i)%orientations(1,:,j)
      templates(t)%translation = orbits(i)%orientations(2:,:,j)
      templates(t)%coefficient = i/8.0_real64
    end do
  end do
  call hamiltonian%tile(3,repeats,templates)
  if (hamiltonian%energy(spins) /= sum([(i*columns(i+2),i=1,size(orbits))])/8.0_real64) &
    error stop 'CE feature dot product disagrees with MC energy'

  ! A short vector in this skew lattice requires a translation beyond ±1.
  input%nsp = 1
  input%nat0 = 1
  input%natsp0 = [1]
  deallocate(input%coords0)
  allocate(input%coords0(1,3),source=0.0_real64)
  input%sptarget(1) = 1
  input%b1 = 3.05_real64
  input%c1 = 3.0_real64
  input%gamma = 10.0_real64
  call load_ce_parent(input,trim(p1),parent)
  call enumerate_orbits(parent,[0.6_real64],orbits)
  if (size(orbits) /= 1) error stop 'Skew lattice neighbor search missed a short image'
  if (maxval(abs(orbits(1)%orientations(2:,:,:))) /= 3) error stop 'Incorrect skew lattice translation'
end program
