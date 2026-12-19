! Six-site periodic ring with one oriented triangle and bond per parent cell.
program test_ce_delta
  use iso_fortran_env, only: real64
  use mc_integration
  use mc_engine
  use cemod
  implicit none
  integer, parameter :: n = 6
  type(ce_interactions) :: ce
  type(ce_chain) :: chain
  type(ce_template) :: templates(2)
  type(ce_template) :: mixed(6), points(2)
  integer :: spin(n), i, mask, counts(0:n)
  real(real64) :: ring_ecis(2)
  integer :: point, step, accepted, nseed
  integer, allocatable :: seed(:)
  real(real64) :: beta, mean_mc, exact, weight, partition
  real(real64) :: beta_grid(16), means(16), integrals(16), exact_log_z(16)
  templates(1)%basis = [1,1]
  templates(1)%translation = reshape([0,0,0,1,0,0],[3,2])
  templates(1)%coefficient = 0.25_real64
  templates(2)%basis = [1,1,1]
  templates(2)%translation = reshape([0,0,0,1,0,0,2,0,0],[3,3])
  templates(2)%coefficient = -0.125_real64
  call ce%tile(1,[n,1,1],templates)
  ring_ecis = templates%coefficient
  call check_energies()
  ring_ecis = [-0.375_real64,0.0625_real64]
  call ce%set_template_coefficients(ring_ecis)
  call check_energies()
  ring_ecis = templates%coefficient
  call ce%set_template_coefficients(ring_ecis)
  ! Compare the sampled U and integrated beta*F against the partition sum
  ! at composition 2/6, where the odd-order interaction contributes.
  call random_seed(size=nseed)
  allocate(seed(nseed))
  seed = 512
  call random_seed(put=seed)
  spin = [-1,-1,1,1,1,1]
  call chain%start(ce,spin)
  do point = 1, 16
    beta = point/8.0_real64
    exact = 0
    partition = 0
    do mask = 0, 2**n-1
      if (popcnt(mask) /= 2) cycle
      do i = 1, n
        spin(i) = merge(-1,1,btest(mask,i-1))
      end do
      weight = exp(-beta*ring_energy(spin))
      exact = exact + weight*ring_energy(spin)
      partition = partition + weight
    end do
    mean_mc = 0
    do step = 1, 21000
      call chain%sweep(ce,beta,accepted)
      if (step > 1000) mean_mc = mean_mc + chain%energy()
    end do
    mean_mc = mean_mc/20000
    if (abs(mean_mc-exact/partition) > 0.025_real64) error stop 'CE Monte Carlo U differs from exact U'
    means(point) = mean_mc
    beta_grid(point) = beta
    exact_log_z(point) = log(partition)
  end do
  call integrate_mc_energy(beta_grid,means,ce%random_energy(2),integrals)
  if (any(abs(integrals-log(real(counts(2),real64))+exact_log_z) > 0.02_real64)) &
    error stop 'Integrated CE free energy differs from exact F'
  call ce%tile(1,[2*n,1,1],templates)
  spin = [1,1,-1,1,-1,1]
  if (ce%energy([spin,spin]) /= 2*ring_energy(spin)) error stop 'CE energy fails tiling test'

  ! Exercise the generic partner loop and coefficient refresh on overlapping clusters.
  mixed(:2) = templates
  do i = 3,5
    allocate(mixed(i)%basis(i+1),source=1)
    allocate(mixed(i)%translation(3,i+1),source=0)
    mixed(i)%translation(1,:) = [(step-1,step=1,i+1)]
    mixed(i)%coefficient = real(i,real64)/32
  end do
  allocate(mixed(6)%basis(0),mixed(6)%translation(3,0))
  mixed(6)%coefficient = 64.0_real64
  call ce%tile(1,[n,1,1],mixed)
  call check_energies(reference_ring=.false.)
  call ce%set_template_coefficients([0.0625_real64, -0.5_real64, 0.25_real64, -0.125_real64, 0.125_real64, 16.0_real64])
  call check_energies(reference_ring=.false.)

  ! The general tiler permits inequivalent point coefficients. The coupling
  ! path drops these terms, including in the incidence data.
  do i = 1,2
    points(i)%basis = [i]
    allocate(points(i)%translation(3,1),source=0)
    points(i)%coefficient = 2.0_real64*i
  end do
  call ce%tile(2,[n/2,1,1],points)
  call check_energies(reference_ring=.false.)
  call ce%keep_interactions()
  if (ce%energy(spin) /= 0) error stop 'Point terms survived interaction-only CE setup'
  call check_energies(reference_ring=.false.)
  call check_rng_sequence(6)
  call check_rng_sequence(520)
contains
  subroutine check_rng_sequence(nsites)
    integer, intent(in) :: nsites
    type(ce_interactions) :: model
    type(ce_chain) :: sampler
    integer :: reference(nsites), observed(nsites), before(nseed), after(nseed), expected(nseed)
    integer, allocatable :: occupied(:), holes(:)
    integer :: site, sweep, trial, a, b, ia, ib, actual_accepts, expected_accepts
    real(real64) :: inverse_temperature, full, delta, u(2)

    call model%tile(1,[nsites,1,1],templates)
    reference = [(2*modulo(site,2)-1,site=1,nsites)]
    call sampler%start(model,reference)
    occupied = pack([(site,site=1,nsites)],reference == -1)
    holes = pack([(site,site=1,nsites)],reference == 1)
    full = model%energy(reference)
    call random_seed(put=seed)
    do sweep = 1,40
      inverse_temperature = modulo(sweep,5)*2.0_real64
      call random_seed(get=before)
      call sampler%sweep(model,inverse_temperature,actual_accepts)
      call random_seed(get=after)
      call sampler%copy_spins(observed)

      ! Reference consumption: two draws per proposal and one only uphill.
      call random_seed(put=before)
      expected_accepts = 0
      do trial = 1,nsites
        call random_number(u)
        ia = 1+int(u(1)*size(occupied))
        ib = 1+int(u(2)*size(holes))
        a = occupied(ia)
        b = holes(ib)
        delta = model%swap_delta(reference,a,b)
        if (.not. metropolis_accept(inverse_temperature,delta)) cycle
        expected_accepts = expected_accepts+1
        occupied(ia) = b
        holes(ib) = a
        reference(a) = 1
        reference(b) = -1
        full = full+delta
      end do
      call random_seed(get=expected)
      if (any(after /= expected)) error stop 'CE sweep changed RNG consumption'
      if (actual_accepts /= expected_accepts .or. any(observed /= reference) .or. sampler%energy() /= full) &
        error stop 'CE sweep changed the seeded trajectory'
    end do
  end subroutine

  subroutine check_energies(reference_ring)
    logical, optional, intent(in) :: reference_ring
    integer :: state, original(n), before(n), trial(n), a, b, level
    real(real64) :: totals(0:n), full, delta
    logical :: ring
    ring = .true.
    if (present(reference_ring)) ring = reference_ring
    totals = 0
    counts = 0
    do state = 0, 2**n-1
      do a = 1, n
        original(a) = merge(-1,1,btest(state,a-1))
      end do
      level = popcnt(state)
      full = ce%energy(original)
      totals(level) = totals(level) + full
      counts(level) = counts(level) + 1
      if (ring) then
        if (full /= ring_energy(original)) error stop 'Incorrect CE energy'
      end if
      before = original
      do a = 1, n
        do b = a+1, n
          trial = original
          trial([a,b]) = original([b,a])
          delta = ce%swap_delta(original,a,b)
          if (delta /= ce%energy(trial)-full) error stop 'Incorrect CE swap'
          if (any(original /= before)) error stop 'CE swap proposal changed the original state'
        end do
      end do
    end do
    do level = 0, n
      if (abs(ce%random_energy(level)-totals(level)/counts(level)) > 1.e-12_real64) error stop 'Incorrect random reference'
    end do
  end subroutine

  pure real(real64) function ring_energy(s)
    integer, intent(in) :: s(n)
    ring_energy = ring_ecis(1)*sum(s*cshift(s,1)) + ring_ecis(2)*sum(s*cshift(s,1)*cshift(s,2))
  end function
end program
