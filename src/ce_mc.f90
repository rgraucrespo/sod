! Compiled CE sampling on canonical temperature and coupling ladders.
module ce_mc
  use iso_fortran_env, only: real64, int64, error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use insod_reader, only: insod_t, read_insod
  use config_sampling, only: mc_random_subset, seed_rng_fixed, seed_rng_clock, to_lower
  use cpmemod, only: format_level_directory
  use ce_orbits, only: ce_parent, ce_orbit, load_ce_parent, enumerate_orbits, same_orientations
  use ce_model_io, only: load_ce_interactions, ce_eci_schedule
  use cemod, only: ce_interactions
  use mc_engine, only: ce_chain
  use ce_correlations, only: ce_features
  use mc_environments, only: environment_request, environment_observer, init_environments
  use ce_snapshots, only: snapshot_writer
  use mc_temperatures, only: read_mc_temperatures
  use model_identity, only: model_fingerprint
  use ce_coupling_io, only: ce_coupling, coupling_path, create_point_directory, write_coupling_ladder, open_staged, publish_staged
  use ce_coupling_io, only: lambda_job, lambda_prepare, lambda_publish, write_worker_result, read_worker_result
  use ce_critical, only: read_ce_cells, ce_cell_path
  use spin_observables, only: orbit_statistics
  implicit none
  private
  public :: run_ce_ladder, run_ce_critical
  real(real64), parameter :: kb = 8.617333262e-5_real64

contains

  subroutine run_ce_critical(model_override,n_equil,n_prod,seed,start,write_trace,n_meas, &
                             observe_cutoff,requests,snapshot_stride,list_cells)
    character(*), intent(in) :: model_override,start
    integer, intent(in) :: n_equil,n_prod,seed,write_trace,n_meas,snapshot_stride
    real(real64), intent(in) :: observe_cutoff
    type(environment_request), intent(in) :: requests(:)
    logical, intent(in) :: list_cells
    type(insod_t) :: input
    type(ce_parent) :: parent
    integer, allocatable :: cells(:,:)
    real(real64), allocatable :: temperatures(:)
    character(len(start)) :: mode
    integer :: reference_count,target,nsites,i,j

    mode = start
    call to_lower(mode)
    if (mode /= 'random') error stop 'critical_scan requires a random start in INMC'
    call read_ce_cells('CE_CELLS',cells)
    call read_mc_temperatures('TEMPERATURES',temperatures)
    if (size(temperatures) < 3) error stop 'critical_scan needs at least three temperatures'
    call read_insod('INSOD',input)
    call load_ce_parent(input,'SGO',parent)
    reference_count = size(parent%basis,2)*product(parent%repeats)
    target = input%nsubs_max
    if (input%nsubs_min /= target .or. target <= 0 .or. target >= reference_count) &
      error stop 'critical_scan requires one mixed composition in INSOD'
    do i = 1,size(cells,2)
      nsites = size(parent%basis,2)
      do j = 1,3
        if (nsites > huge(nsites)/cells(j,i)) error stop 'CE_CELLS repeat cell is too large'
        nsites = nsites*cells(j,i)
      end do
      if (modulo(int(target,int64)*nsites,int(reference_count,int64)) /= 0) then
        write(error_unit,'(a,3(1x,i0))') 'CE_CELLS cannot represent the exact INSOD composition at repeats',cells(:,i)
        error stop 1
      end if
    end do
    do i = 1,size(cells,2)
      if (list_cells) then
        write(*,'(a,3(1x,i0))') 'critical_cell',cells(:,i)
        cycle
      end if
      write(*,'(a,3(1x,i0))') '  CE critical scan repeats',cells(:,i)
      call run_ce_ladder(model_override,cells(:,i),n_equil,n_prod,seed,start,write_trace,n_meas, &
                         observe_cutoff,requests,snapshot_stride,0,critical_scan=.true.)
    end do
  end subroutine

  subroutine run_ce_ladder(model_override,repeats,n_equil,n_prod,seed,start,write_trace,n_meas, &
                           observe_cutoff,requests,snapshot_stride,lambda_steps,critical_scan,parallel_cell,coupling_job)
    character(*), intent(in) :: model_override, start
    integer, intent(in) :: repeats(3), n_equil, n_prod, seed, write_trace, n_meas
    real(real64), intent(in) :: observe_cutoff
    type(environment_request), intent(in) :: requests(:)
    integer, intent(in) :: snapshot_stride,lambda_steps
    logical, intent(in), optional :: critical_scan,parallel_cell
    type(lambda_job), intent(in), optional :: coupling_job
    type(environment_observer), allocatable :: environments(:)
    type(insod_t) :: input
    type(ce_parent) :: parent
    type(ce_interactions) :: model
    type(ce_eci_schedule) :: schedule
    type(ce_chain) :: chain
    type(ce_coupling) :: ladder
    type(lambda_job) :: job
    type(ce_features) :: features
    type(ce_orbit), allocatable :: catalogue(:), extra(:)
    character(320), allocatable :: orbit_ids(:)
    integer, allocatable :: orders(:), multiplicities(:), flags(:)
    real(real64), allocatable :: distances(:)
    logical, allocatable :: additional(:)
    integer, allocatable :: sites(:), spin(:)
    real(real64), allocatable :: temperatures(:)
    character(:), allocatable :: model_path,lambda_dir
    character(128) :: path
    character(32) :: level_dir
    character(16) :: fingerprint
    character(len(start)) :: initial_mode
    integer :: reference_count, nsites, nsub, target, i, j, site, ios, n_model, norbits
    integer :: npoints,first_point,point_seed
    integer(int64) :: numerator
    real(real64) :: random_energy,drift,temperature,lambda,mean,sem
    logical :: exists,coupled,by_size,worker

    by_size = .false.
    if (present(critical_scan)) by_size = critical_scan
    worker = .false.
    if (present(parallel_cell)) worker = parallel_cell
    if (present(coupling_job)) job = coupling_job

    call read_insod('INSOD',input)
    call load_ce_parent(input,'SGO',parent)
    reference_count = size(parent%basis,2)*product(parent%repeats)
    target = input%nsubs_max
    if (input%nsubs_min /= target .or. target < 0 .or. target > reference_count) &
      error stop 'CE needs one valid substitution count in INSOD'
    call format_level_directory(target,level_dir,reference_count)
    if (all(repeats > 0) .and. any(repeats /= parent%repeats)) then
      input%na = repeats(1)
      input%nb = repeats(2)
      input%nc = repeats(3)
      call load_ce_parent(input,'SGO',parent)
    end if
    nsites = size(parent%basis,2)*product(parent%repeats)
    numerator = int(target,int64)*nsites
    nsub = int((numerator + reference_count/2)/reference_count)
    if (len_trim(model_override) /= 0) then
      model_path = trim(model_override)
    else
      model_path = trim(level_dir)//'/ce.model'
      inquire(file=model_path,exist=exists)
      if (.not. exists) model_path = 'ce.model'
    end if
    inquire(file=model_path,exist=exists)
    if (.not. exists) then
      write(error_unit,'(a)') 'CE model not found: '//model_path
      error stop 1
    end if
    fingerprint = model_fingerprint(model_path)
    call load_ce_interactions(model_path,input,parent,model,catalogue,schedule)
    if (fingerprint /= model_fingerprint(model_path)) error stop 'CE model changed while loading'
    if (by_size .and. schedule%temperature_dependent) error stop 'critical_scan requires fixed ECIs'
    call read_mc_temperatures('TEMPERATURES',temperatures)
    coupled = lambda_steps > 0
    npoints = size(temperatures)
    first_point = 1
    point_seed = seed
    if (coupled) then
      if (npoints /= 1) error stop 'lambda_ladder requires exactly one temperature in TEMPERATURES'
      npoints = lambda_steps
      temperature = temperatures(1)
      if (.not. ieee_is_finite(1/(kb*temperature))) error stop 'Invalid inverse temperature for lambda_ladder'
      lambda_dir = trim(level_dir)//'/'//coupling_path(temperature)
      call schedule%apply(model,temperature)
      call model%keep_interactions()
      ladder%model = fingerprint
      ladder%slopes = schedule%sidecar_fingerprint()
      ladder%temperature = temperature
      ladder%repeats = parent%repeats
      ladder%nsites = nsites
      ladder%nsub = nsub
      ladder%random = model%random_energy(nsub)
      if (.not. ieee_is_finite(ladder%random)) error stop 'Non-finite coupling random reference'
      if (job%point == lambda_prepare) then
        ladder%point_directory = create_point_directory(lambda_dir)
        write(*,'(a,1x,a,1x,i0)') 'lambda_run',trim(ladder%point_directory),lambda_steps
        return
      end if
      if (job%point <= 0) then
        allocate(ladder%mean(0:lambda_steps),ladder%sem(0:lambda_steps))
        ladder%mean(0) = ladder%random
        ladder%sem(0) = 0
      end if
      if (job%point /= 0) then
        ladder%point_directory = job%directory
        ladder%input_fingerprints = model_fingerprint('INMC')//model_fingerprint('INSOD')// &
                                    model_fingerprint('SGO')//model_fingerprint('TEMPERATURES')
        if (job%point == lambda_publish) then
          do i = 1,lambda_steps
            write(path,'(4a,i0)') lambda_dir,'/',trim(job%directory),'/LAMBDA_',i
            call read_worker_result(trim(path)//'/RESULT',i,ladder)
          end do
          call write_coupling_ladder(lambda_dir//'/OUTMC',ladder)
          write(*,'(a)') '  Wrote '//lambda_dir//'/OUTMC'
          return
        end if
        first_point = job%point
        npoints = job%point
        worker = .true.
        ! Distinct fixed seeds on the positive integer range, independent
        ! of the worker count and the order in which points are dispatched.
        if (seed > 0) point_seed = 1+int(modulo(int(seed,int64)-1 + &
          104729_int64*(first_point-1),int(huge(seed),int64)))
      end if
    end if
    n_model = size(catalogue)
    if (observe_cutoff >= 0) then
      call enumerate_orbits(parent,[observe_cutoff],extra)
      allocate(additional(size(extra)))
      additional = .true.
      do i = 1,size(extra)
        do j = 1,n_model
          if (same_orientations(extra(i),catalogue(j))) additional(i) = .false.
        end do
      end do
      catalogue = [catalogue,pack(extra,additional)]
    end if
    norbits = size(catalogue)
    allocate(orbit_ids(norbits),orders(norbits),multiplicities(norbits),flags(norbits),distances(norbits))
    do i = 1,norbits
      orbit_ids(i) = catalogue(i)%id()
      orders(i) = size(catalogue(i)%orientations,2)
      multiplicities(i) = size(catalogue(i)%orientations,3)
      distances(i) = catalogue(i)%diameter
      flags(i) = merge(1,0,i <= n_model)
    end do
    if (norbits > 0) call features%build(parent,catalogue,parent%repeats)
    call init_environments(input,parent,requests,nsub,.true.,environments)
    if (point_seed > 0) then
      call seed_rng_fixed(point_seed)
    else if (worker) then
      ! Separate processes can start in the same clock tick.
      call random_seed()
    else
      call seed_rng_clock()
    end if

    allocate(spin(nsites),sites(nsub))
    spin = 1
    initial_mode = start
    call to_lower(initial_mode)
    if (initial_mode == 'random') then
      call mc_random_subset(nsites,nsub,sites)
      spin(sites) = -1
    else
      sites = 0
      read(start,*,iostat=ios) sites
      if (ios /= 0 .or. any(sites <= 0) .or. nsub == 0) error stop 'Invalid CE starting indices in INMC'
      do i = 1,nsub
        site = parent%ensemble_site(sites(i))
        if (spin(site) == -1) error stop 'Duplicate CE starting site in INMC'
        spin(site) = -1
      end do
    end if
    write(*,'(a)') '  CE model: '//model_path
    write(*,'(a,i0,a,i0,a,f12.8)') '  CE composition: ',nsub,' substitutions on ',nsites, &
      ' sites, x = ',real(nsub,real64)/nsites
    if (coupled .and. job%point == 0) ladder%point_directory = create_point_directory(lambda_dir)
    do i = first_point,npoints
      if (coupled) then
        lambda = real(i,real64)/lambda_steps
        random_energy = ladder%random
        write(path,'(4a,i0)') lambda_dir,'/',trim(ladder%point_directory),'/LAMBDA_',i
      else
        temperature = temperatures(i)
        lambda = 1
        call schedule%apply(model,temperature)
        if (i == 1 .or. schedule%temperature_dependent) random_energy = model%random_energy(nsub)
        if (by_size) then
          path = trim(level_dir)//'/'//ce_cell_path(temperature,parent%repeats)
        else
          write(path,'(a,a,i0,a)') trim(level_dir),'/MCT_',int(temperature),'K/CE'
        end if
      end if
      if (i == first_point) then
        call chain%start(model,spin)
      else if (.not. coupled .and. schedule%temperature_dependent) then
        ! The energy change from replacing the ECIs is separate from swap drift.
        call chain%resync(model,drift)
      end if
      call sample_temperature(chain,model,schedule,trim(path),model_path,fingerprint,parent%repeats,nsites,nsub, &
        temperature,n_equil,n_prod,write_trace,point_seed,random_energy,features,n_meas,orbit_ids,orders,multiplicities,distances,flags, &
        input,parent,environments,snapshot_stride,coupled,lambda,mean,sem)
      if (coupled .and. job%point == 0) then
        ladder%mean(i) = mean
        ladder%sem(i) = sem
      end if
    end do
    if (coupled) then
      if (job%point > 0) then
        call write_worker_result(trim(path)//'/RESULT',job%point,lambda_steps,mean,sem,ladder)
      else
        call write_coupling_ladder(lambda_dir//'/OUTMC',ladder)
        write(*,'(a)') '  Wrote '//lambda_dir//'/OUTMC'
      end if
    end if
  end subroutine

  subroutine sample_temperature(chain,model,schedule,path,model_path,fingerprint,repeats,nsites,nsub,temperature, &
                                n_equil,n_prod,trace,seed,random_energy,features,n_meas,ids,orders,multiplicities,distances,flags, &
                                input,parent,environments,snapshot_stride,coupled,lambda,mean,sem)
    type(ce_chain), intent(inout) :: chain
    type(ce_interactions), intent(in) :: model
    type(ce_eci_schedule), intent(in) :: schedule
    character(*), intent(in) :: path,model_path,fingerprint
    integer, intent(in) :: repeats(3), nsites, nsub, n_equil, n_prod, trace, seed
    real(real64), intent(in) :: temperature, random_energy
    type(ce_features), intent(in) :: features
    integer, intent(in) :: n_meas,orders(:),multiplicities(:),flags(:)
    character(*), intent(in) :: ids(:)
    real(real64), intent(in) :: distances(:)
    type(insod_t), intent(in) :: input
    type(ce_parent), intent(in) :: parent
    type(environment_observer), intent(inout) :: environments(:)
    integer, intent(in) :: snapshot_stride
    logical, intent(in) :: coupled
    real(real64), intent(in) :: lambda
    real(real64), intent(out) :: mean,sem
    type(snapshot_writer) :: snapshots
    integer, allocatable :: spins(:)
    logical :: probe_due,snapshot_due
    integer :: probe
    type(orbit_statistics) :: observations
    integer(int64), allocatable :: columns(:)
    real(real64), allocatable :: populations(:)
    character(:), allocatable :: energy_prefix,fluctuation_key,trace_header,sem_key,outmc,staged
    integer :: unit, trace_unit, ios, sweep, accepted, nblocks, block_size, block_index
    integer(int64) :: accepted_total, trials
    real(real64) :: beta,drift,max_drift,average,m2,energy,delta,variance,fraction
    real(real64) :: means(16), center, reported_mean

    energy_prefix = ''
    fluctuation_key = 'heat_capacity_eV_per_K'
    if (schedule%temperature_dependent) then
      energy_prefix = 'effective_'
      fluctuation_key = 'effective_fluctuation_eV_per_K'
    end if
    trace_header = '# phase sweep total_'//energy_prefix//'energy_eV accepted_swaps'
    sem_key = energy_prefix//'block_sem_eV'
    if (coupled) then
      trace_header = '# phase sweep dE_dlambda_eV accepted_swaps'
      sem_key = 'dE_dlambda_block_sem_eV'
    end if
    call execute_command_line('mkdir -p '//path,exitstat=ios)
    if (ios /= 0) error stop 'Could not create CE output directory'
    if (trace == 1) then
      open(newunit=trace_unit,file=trim(path)//'/MCTRACE',status='replace',action='write')
      write(trace_unit,'(a)') trace_header
    end if

    beta = 1/(kb*temperature)
    ! The model holds V(T) unscaled. Sampling beta*lambda times V(T) gives
    ! the same canonical weights as scaling the interactions by lambda.
    ! The incremental chain energy is then the derivative dE/dlambda.
    if (coupled) beta = lambda*beta
    max_drift = 0
    do sweep = 1,n_equil
      call chain%sweep(model,beta,accepted)
      if (modulo(sweep,100) == 0) then
        call chain%resync(model,drift)
        max_drift = max(max_drift,drift)
      end if
      if (trace == 1) write(trace_unit,'(a,1x,i0,1x,es26.17e3,1x,i0)') 'equil',sweep,chain%energy(),accepted
    end do
    call chain%resync(model,drift)
    max_drift = max(max_drift,drift)
    center = chain%energy()
    accepted_total = 0
    average = 0
    m2 = 0
    nblocks = min(16,n_prod/2)
    block_size = n_prod/max(1,nblocks)
    means = 0
    if (size(ids) > 0) then
      call observations%reset(size(ids),n_prod,int(n_meas,int64))
      allocate(columns(size(ids)+2),populations(size(ids)))
      populations = real(multiplicities,real64)*product(repeats)
    end if
    call snapshots%start(snapshot_stride,parent,nsites)
    if (size(environments) > 0 .or. snapshot_stride > 0) allocate(spins(nsites))
    do probe = 1,size(environments)
      call environments(probe)%reset(n_prod,int(n_meas,int64))
    end do
    do sweep = 1,n_prod
      call chain%sweep(model,beta,accepted)
      if (modulo(sweep,100) == 0 .or. sweep == n_prod) then
        call chain%resync(model,drift)
        max_drift = max(max_drift,drift)
      end if
      if (size(ids) > 0) then
        if (observations%due(sweep,n_prod)) then
          call chain%measure(features,columns)
          call observations%add(columns(3:)/populations)
        end if
      end if
      probe_due = .false.
      if (size(environments) > 0) probe_due = environments(1)%due(sweep,n_prod)
      snapshot_due = snapshots%due(sweep,n_prod)
      if (probe_due .or. snapshot_due) call chain%copy_spins(spins)
      if (probe_due) then
        do probe = 1,size(environments)
          call environments(probe)%add(spins)
        end do
      end if
      if (snapshot_due) call snapshots%add(parent,spins)
      accepted_total = accepted_total+accepted
      energy = chain%energy()-center
      delta = energy-average
      average = average+delta/sweep
      m2 = m2+delta*(energy-average)
      block_index = 1+(sweep-1)/block_size
      if (block_index <= nblocks) means(block_index) = means(block_index)+energy/block_size
      if (trace == 1) write(trace_unit,'(a,1x,i0,1x,es26.17e3,1x,i0)') 'prod',sweep,chain%energy(),accepted
    end do
    if (trace == 1) close(trace_unit)
    variance = max(0.0_real64,m2/n_prod)
    mean = average+center
    trials = int(n_prod,int64)*nsites
    if (nsub == 0 .or. nsub == nsites) trials = 0
    fraction = 0
    if (trials > 0) fraction = real(accepted_total,real64)/trials

    outmc = trim(path)//'/OUTMC'
    call open_staged(outmc,unit,staged)
    if (coupled) then
      write(unit,'(a)') 'SOD_CE_LAMBDA_POINT 1'
      write(unit,'(a,1x,es26.17e3)') 'lambda',lambda
    else
      write(unit,'(a)') 'SOD_CE_OUTMC 2'
    end if
    write(unit,'(a)') 'model '//model_path
    write(unit,'(a)') 'model_crc64 '//fingerprint
    call schedule%write_summary(unit,ids)
    write(unit,'(a)') 'energy_units eV_total_supercell'
    write(unit,'(a,3(1x,i0))') 'repeats',repeats
    write(unit,'(a,1x,es26.17e3)') 'temperature_K',temperature
    write(unit,'(a,1x,es26.17e3)') 'x',real(nsub,real64)/nsites
    write(unit,'(a,1x,i0)') 'active_sites',nsites
    write(unit,'(a,1x,i0)') 'substitutions',nsub
    write(unit,'(a,1x,i0)') 'random_seed',seed
    write(unit,'(a,1x,i0)') 'equil_sweeps',n_equil
    write(unit,'(a,1x,i0)') 'production_sweeps',n_prod
    write(unit,'(a,1x,i0)') 'write_trace',trace
    write(unit,'(a,1x,i0)') 'trials',trials
    write(unit,'(a,1x,i0)') 'accepted',accepted_total
    write(unit,'(a,1x,es26.17e3)') 'acceptance',fraction
    if (coupled) then
      write(unit,'(a,1x,es26.17e3)') 'mean_dE_dlambda_eV',mean
      write(unit,'(a,1x,es26.17e3)') 'random_dE_dlambda_eV',random_energy
      write(unit,'(a,1x,es26.17e3)') 'variance_dE_dlambda_eV2',variance
    else
      write(unit,'(a,1x,es26.17e3)') energy_prefix//'mean_energy_eV',mean
      write(unit,'(a,1x,es26.17e3)') energy_prefix//'mean_energy_eV_per_active_site',mean/nsites
      write(unit,'(a,1x,es26.17e3)') energy_prefix//'mean_energy_eV_per_parent_cell',mean/product(repeats)
      write(unit,'(a,1x,es26.17e3)') energy_prefix//'random_energy_eV',random_energy
      write(unit,'(a,1x,es26.17e3)') energy_prefix//'variance_eV2',variance
      write(unit,'(a,1x,es26.17e3)') fluctuation_key,kb*beta**2*variance
    end if
    write(unit,'(a,1x,es26.17e3)') 'max_energy_drift_eV',max_drift
    sem = -1
    if (nblocks >= 2) then
      reported_mean = sum(means(:nblocks))/nblocks
      sem = sqrt(sum((means(:nblocks)-reported_mean)**2)/(nblocks*(nblocks-1)))
      write(unit,'(a,1x,es26.17e3)') sem_key,sem
      write(unit,'(a,1x,i0)') 'sem_blocks',nblocks
      write(unit,'(a,1x,i0)') 'sem_sweeps_per_block',block_size
    else
      write(unit,'(a)') sem_key//' NA'
    end if
    if (size(ids) > 0) then
      write(unit,'(a)') 'orbit_multiplicity_scope parent_cell'
      call observations%write_summary(unit,ids,orders,multiplicities,distances,flags,nsites,nsub)
    end if
    do probe = 1,size(environments)
      call environments(probe)%write_summary(unit)
    end do
    call snapshots%finish(trim(path),input,parent,nsites,nsub,temperature,unit)
    if (coupled) then
      write(unit,'(a)') 'end_ce_lambda_point'
    else
      write(unit,'(a)') 'end_ce_outmc'
    end if
    close(unit)
    call publish_staged(outmc,staged)
    write(*,'(a)') '  Wrote '//outmc
  end subroutine
end module
