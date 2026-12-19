!*******************************************************************************
!    mcsod — Monte Carlo sampling with SOD CPME and CE Hamiltonians.
!
!    Runs a Metropolis MC chain at each temperature and writes output to nXX/MCT_TTTK/CPMEx/.
!    For uniform random sampling (energy-free, all moves accepted) use randomsod.
!
!    Required input files: INMC, INSOD, EQMATRIX, SGO, the CPME training data
!    (n00/ENERGIES, …) and TEMPERATURES.
!
!    Part of the SOD package (v0.91) — GNU GPL v3+.
!*******************************************************************************

program mcsod
  use iso_fortran_env, only: real64, int64, error_unit, iostat_end
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mc_temperatures, only: read_mc_temperatures
  use model_identity, only: model_fingerprint, stream_fingerprint
  use mc_engine, only: metropolis_accept
  use ce_mc, only: run_ce_ladder,run_ce_critical
  use ce_coupling_io, only: lambda_job,lambda_prepare,lambda_publish,valid_point_directory
  use insod_reader, only: insod_t, read_insod
  use ce_orbits, only: ce_parent, load_ce_parent
  use mc_environments, only: environment_request, environment_observer, init_environments
  use cpme_observables, only: cpme_observer
  use cpmemod
  use ensemble_io,     only: write_ensemble
  use config_sampling, only: mc_random_subset, seed_rng_clock, seed_rng_fixed, &
                             read_next_data_line, to_lower
  implicit none

  integer :: target_level, ios, iseed, isym_reduction, write_trace
  integer :: arg_count, mkdir_status, copy_status, iarg
  real(real64) :: restart_prob_in
  real(real64) :: requested_temperature,random_energy
  real(real64), allocatable :: temperatures(:)
  integer :: itemp,model_unit
  character(16) :: identity
  integer :: n_equil, n_prod, mc_repeats(3), n_meas
  real(real64) :: observe_cutoff
  integer :: snapshot_stride, lambda_steps, critical_cell(3), axis
  type(lambda_job) :: coupling_job
  type(environment_request), allocatable :: requests(:)
  type(environment_request) :: environment
  logical :: has_stride,critical_scan,list_cells
  logical :: use_symmetry_reduction, recal_ok, use_ce
  character(32) :: setting, hamiltonian, surplus
  character(:), allocatable :: ce_model_path
  character(len=32) :: seed_label, level_dir, cpme_variant, temp_dir
  character(32) :: worker_arg
  integer :: unit_in
  character(len=256) :: line, start_config_line, model_filename_arg
  character(len=256) :: output_dir, energies_dir

  write (*, '(A)') "SOD (Site-Occupancy Disorder) version 0.93 - mcsod"

  ! --- Read INMC ---
  open(newunit=unit_in, file='INMC', status='old', action='read', iostat=ios)
  if (ios /= 0) then
    write(error_unit, '(A)') ' Error: INMC file not found.'
    stop 1
  end if

  ! symmetry_reduction (0 = off, 1 = on)
  call read_next_data_line(unit_in, line, ios)
  if (ios /= 0) then
    write(error_unit, '(A)') ' Error: could not read symmetry_reduction from INMC'; stop 1
  end if
  read(line, *, iostat=ios) isym_reduction
  if (ios /= 0 .or. (isym_reduction /= 0 .and. isym_reduction /= 1)) then
    write(error_unit, '(A,A)') ' Error: invalid symmetry_reduction in INMC (0=off, 1=on): ', trim(line); stop 1
  end if
  use_symmetry_reduction = (isym_reduction == 1)

  ! n_prod (production steps)
  call read_next_data_line(unit_in, line, ios)
  if (ios /= 0) then
    write(error_unit, '(A)') ' Error: could not read n_prod from INMC'; stop 1
  end if
  read(line, *, iostat=ios) n_prod
  if (ios /= 0 .or. n_prod <= 0) then
    write(error_unit, '(A,A)') ' Error: invalid n_prod in INMC (must be > 0): ', trim(line); stop 1
  end if

  ! starting configuration ('random' or space-separated site indices)
  call read_next_data_line(unit_in, line, ios)
  if (ios /= 0) then
    write(error_unit, '(A)') ' Error: could not read starting configuration from INMC'; stop 1
  end if
  start_config_line = trim(adjustl(line))

  ! write_trace (0 = off, 1 = write output_dir/MCTRACE)
  call read_next_data_line(unit_in, line, ios)
  if (ios /= 0) then
    write(error_unit, '(A)') ' Error: could not read write_trace from INMC'; stop 1
  end if
  read(line, *, iostat=ios) write_trace
  if (ios /= 0 .or. (write_trace /= 0 .and. write_trace /= 1)) then
    write(error_unit, '(A,A)') ' Error: invalid write_trace in INMC (0 or 1): ', trim(line); stop 1
  end if

  ! n_equil (equilibration steps)
  call read_next_data_line(unit_in, line, ios)
  if (ios /= 0) then
    write(error_unit, '(A)') ' Error: could not read n_equil from INMC'; stop 1
  end if
  read(line, *, iostat=ios) n_equil
  if (ios /= 0 .or. n_equil < 0) then
    write(error_unit, '(A,A)') ' Error: invalid n_equil in INMC (must be >= 0): ', trim(line); stop 1
  end if

  ! restart_prob
  call read_next_data_line(unit_in, line, ios)
  if (ios /= 0) then
    write(error_unit, '(A)') ' Error: could not read restart_prob from INMC'; stop 1
  end if
  read(line, *, iostat=ios) restart_prob_in
  if (ios /= 0 .or. restart_prob_in < 0.0_real64 .or. restart_prob_in >= 1.0_real64) then
    write(error_unit, '(A,A)') ' Error: invalid restart_prob in INMC (0 <= p < 1): ', trim(line); stop 1
  end if

  ! random_seed (-1 = system clock, >0 = fixed)
  call read_next_data_line(unit_in, line, ios)
  if (ios /= 0) then
    write(error_unit, '(A)') ' Error: could not read random_seed from INMC'; stop 1
  end if
  read(line, *, iostat=ios) iseed
  if (ios /= 0 .or. iseed == 0 .or. iseed < -1) then
    write(error_unit, '(A,A)') &
      ' Error: invalid random_seed in INMC (-1 = system clock, >0 = fixed integer): ', trim(line)
    stop 1
  end if

  use_ce = .false.
  mc_repeats = 0
  n_meas = 10
  has_stride = .false.
  observe_cutoff = -1
  snapshot_stride = 0
  lambda_steps = 0
  critical_scan = .false.
  allocate(requests(0))
  call read_next_data_line(unit_in, line, ios)
  if (ios == 0) then
    setting = ''
    hamiltonian = ''
    read(line,*,iostat=ios) setting, hamiltonian
    call to_lower(setting)
    call to_lower(hamiltonian)
    if (ios /= 0 .or. setting /= 'hamiltonian') error stop 'Expected hamiltonian CE or CPME in INMC'
    select case (trim(hamiltonian))
    case ('ce')
      use_ce = .true.
    case ('cpme')
      continue
    case default
      error stop 'INMC Hamiltonian must be CE or CPME'
    end select
    do
      call read_next_data_line(unit_in,line,ios)
      if (ios == iostat_end) exit
      if (ios /= 0) error stop 'Invalid trailing INMC option'
      read(line,*,iostat=ios) setting
      if (ios /= 0) error stop 'Invalid INMC option'
      call to_lower(setting)
      select case (setting)
      case ('mc_cell')
        if (.not. use_ce .or. any(mc_repeats /= 0)) error stop 'mc_cell is a single CE-only INMC option'
        read(line,*,iostat=ios) setting, mc_repeats
        if (ios /= 0 .or. any(mc_repeats < 1)) error stop 'Expected mc_cell with three positive repeat counts in INMC'
        read(line,*,iostat=ios) setting, mc_repeats, surplus
      case ('n_meas')
        if (has_stride) error stop 'Duplicate n_meas in INMC'
        n_meas = 0
        read(line,*,iostat=ios) setting,n_meas
        if (ios /= 0 .or. n_meas < 1) error stop 'Expected positive n_meas in INMC'
        has_stride = .true.
        read(line,*,iostat=ios) setting,n_meas,surplus
      case ('environment')
        environment = environment_request()
        read(line,*,iostat=ios) setting,environment%symbol,environment%cutoff
        if (ios /= 0 .or. environment%symbol == '' .or. .not. ieee_is_finite(environment%cutoff) &
            .or. environment%cutoff <= 0) error stop 'Expected environment SYMBOL positive-cutoff in INMC'
        requests = [requests,environment]
        read(line,*,iostat=ios) setting,environment%symbol,environment%cutoff,surplus
      case ('snapshots')
        if (.not. use_ce .or. snapshot_stride /= 0) error stop 'snapshots is a single CE-only INMC option'
        read(line,*,iostat=ios) setting,snapshot_stride
        if (ios /= 0 .or. snapshot_stride < 1) error stop 'Expected positive snapshots stride in INMC'
        read(line,*,iostat=ios) setting,snapshot_stride,surplus
      case ('lambda_ladder')
        if (.not. use_ce .or. lambda_steps /= 0) error stop 'lambda_ladder is a single CE-only INMC option'
        if (scan(line,',/*!'//achar(34)//achar(39)) /= 0) error stop 'Expected lambda_ladder with one positive integer in INMC'
        read(line,*,iostat=ios) setting,lambda_steps
        if (ios /= 0 .or. lambda_steps < 1 .or. lambda_steps == huge(lambda_steps)) &
          error stop 'Expected lambda_ladder with one positive integer in INMC'
        read(line,*,iostat=ios) setting,lambda_steps,surplus
      case ('critical_scan')
        if (.not. use_ce .or. critical_scan) error stop 'critical_scan is a single CE-only INMC option'
        critical_scan = .true.
        read(line,*,iostat=ios) setting,surplus
      case ('observe_cutoffs')
        if (observe_cutoff >= 0) error stop 'Duplicate observe_cutoffs in INMC'
        read(line,*,iostat=ios) setting,observe_cutoff
        if (ios /= 0 .or. .not. ieee_is_finite(observe_cutoff) .or. observe_cutoff < 0) &
          error stop 'Expected one nonnegative pair cutoff in INMC observe_cutoffs'
        read(line,*,iostat=ios) setting,observe_cutoff,surplus
      case default
        error stop 'Unknown trailing INMC option'
      end select
      if (ios /= iostat_end) error stop 'Unexpected fields after INMC option'
    end do
  else if (ios /= iostat_end) then
    error stop 'Could not read INMC'
  end if
  ce_model_path = ''
  list_cells = .false.
  critical_cell = 0
  close(unit_in)

  ! Parse model selection and CE worker arguments.
  arg_count = command_argument_count()
  iarg = 1
  do while (iarg <= arg_count)
    call get_command_argument(iarg, model_filename_arg)
    select case (trim(model_filename_arg))
    case ('-model')
      if (iarg + 1 > arg_count) then
        write(error_unit,'(A)') ' Error: -model requires a filename argument.'
        stop 1
      end if
      iarg = iarg + 1
      call get_command_argument(iarg, model_filename_arg)
      if (use_ce) then
        ce_model_path = trim(model_filename_arg)
      else
        call cpme_set_model_filename(trim(model_filename_arg))
      end if
      write(*,'(A,A)') ' > Using model file: ', trim(model_filename_arg)
    case ('-list-critical-cells')
      list_cells = .true.
    case ('-critical-cell')
      if (iarg+3 > arg_count) error stop 'Missing critical cell repeat dimensions'
      do axis = 1,3
        call get_command_argument(iarg+axis,model_filename_arg)
        read(model_filename_arg,*,iostat=ios) critical_cell(axis)
        if (ios /= 0 .or. critical_cell(axis) < 1) error stop 'Invalid critical cell repeat dimension'
      end do
      iarg = iarg+3
    case ('-prepare-lambda')
      coupling_job%point = lambda_prepare
    case ('-lambda-point','-finish-lambda')
      coupling_job%point = lambda_publish
      if (trim(model_filename_arg) == '-lambda-point') then
        if (iarg+2 > arg_count) error stop 'Missing coupling worker directory or point'
        call get_command_argument(iarg+2,worker_arg,status=ios)
        if (ios /= 0) error stop 'Invalid coupling worker point'
        read(worker_arg,*,iostat=ios) coupling_job%point
        if (ios /= 0 .or. coupling_job%point < 1 .or. coupling_job%point > lambda_steps) &
          error stop 'Invalid coupling worker point'
      end if
      if (iarg+1 > arg_count) error stop 'Missing coupling worker directory'
      call get_command_argument(iarg+1,coupling_job%directory,status=ios)
      if (ios /= 0 .or. .not. valid_point_directory(coupling_job%directory)) error stop 'Invalid coupling worker directory'
      iarg = iarg+1
      if (coupling_job%point > 0) iarg = iarg+1
    case default
      write(error_unit,'(A,A)') ' Error: unexpected argument: ', trim(model_filename_arg)
      stop 1
    end select
    iarg = iarg + 1
  end do

  if ((list_cells .or. any(critical_cell /= 0)) .and. .not. critical_scan) &
    error stop 'Critical cell workers require critical_scan in INMC'
  if (coupling_job%point /= 0 .and. (.not. use_ce .or. lambda_steps == 0)) &
    error stop 'Coupling workers require lambda_ladder in INMC'
  if (use_ce) then
    if (use_symmetry_reduction .or. restart_prob_in /= 0.0_real64) &
      error stop 'For CE, set symmetry reduction and restart probability to zero in INMC'
    if (critical_scan) then
      if (any(mc_repeats /= 0) .or. lambda_steps /= 0) error stop 'critical_scan uses CE_CELLS for the temperature ladders'
      if (all(critical_cell > 0)) then
        write(*,'(a,3(1x,i0))') '  CE critical scan repeats',critical_cell
        call run_ce_ladder(ce_model_path,critical_cell,n_equil,n_prod,iseed,start_config_line,write_trace,n_meas, &
          observe_cutoff,requests,snapshot_stride,0,critical_scan=.true.,parallel_cell=.true.)
      else
        call run_ce_critical(ce_model_path,n_equil,n_prod,iseed,start_config_line,write_trace,n_meas, &
          observe_cutoff,requests,snapshot_stride,list_cells)
      end if
    else
      call run_ce_ladder(ce_model_path,mc_repeats,n_equil,n_prod,iseed,start_config_line,write_trace,n_meas, &
        observe_cutoff,requests,snapshot_stride,lambda_steps,coupling_job=coupling_job)
    end if
    stop
  end if

  call read_mc_temperatures('TEMPERATURES',temperatures)

  ! --- Print parameters ---
  write(*, '(A)') ' --- MC parameters ----------------------------------------------------------'
  write(*, '(A)')          '  Sampler           : Metropolis'
  write(*, '(A,I0)')       '  Equil. steps      : ', n_equil
  write(*, '(A,F6.4)')     '  Restart prob.     : ', restart_prob_in
  if (iseed < 0) then
    seed_label = 'system clock'
  else
    write(seed_label, '(I0)') iseed
  end if
  write(*, '(A,A)')        '  Random seed       : ', trim(seed_label)
  if (use_symmetry_reduction) then
    write(*, '(A)')          '  Symmetry          : on'
  else
    write(*, '(A)')          '  Symmetry          : off'
  end if
  write(*, '(A,I0)')         '  Production steps  : ', n_prod
  write(*, '(A,A)')          '  Start config      : ', trim(start_config_line)
  if (write_trace == 1) then
    write(*, '(A)')          '  Trace             : on (MCTRACE)'
  else
    write(*, '(A)')          '  Trace             : off'
  end if
  write(*, '(A)') ' ---------------------------------------------------------------------------'
  write(*, *)

  ! --- Seed the RNG (once before the temperature loop) ---
  if (iseed > 0) then
    call seed_rng_fixed(iseed)
  else
    call seed_rng_clock()
  end if

  ! --- Initialize CPME model ---
  call cpme_get_target_level_from_insod(target_level)
  call cpme_initialize_model(target_level)
  recal_ok = .true.
  if (cpme_energies_available()) call cpme_preload_recalibration(target_level, recal_ok)
  if (.not. recal_ok) error stop 'CPME calibration failed'
  call cpme_print_model_summary()
  open(newunit=model_unit,status='scratch',access='stream',form='unformatted',action='readwrite')
  call cpme_reference(model_unit,target_level,random_energy)
  if (.not. ieee_is_finite(random_energy)) error stop 'Invalid CPME random energy'
  identity = stream_fingerprint(model_unit)
  close(model_unit)

  call format_level_directory(target_level, level_dir)
  call format_cpme_variant_directory(cpme_get_choice(), cpme_variant)

  ! Start a fresh chain at each temperature without replaying the RNG stream.
  do itemp = size(temperatures),1,-1
    requested_temperature = temperatures(itemp)
    ! Output layout: nXX/MCT_TK/CPMEx/{ENSEMBLE,ENERGIES} (the walk is Hamiltonian-driven).
    call format_metropolis_directory(requested_temperature, temp_dir)
    output_dir   = trim(level_dir)//'/'//trim(temp_dir)//'/'//trim(cpme_variant)
    energies_dir = output_dir

    call execute_command_line('mkdir -p '//trim(output_dir), exitstat=mkdir_status)
    if (mkdir_status /= 0) then
      write(error_unit,'(A,A)') ' Error: could not create output directory ', trim(output_dir)
      stop 1
    end if
    call execute_command_line('cp INMC '//trim(output_dir)//'/INMC', exitstat=copy_status)
    if (copy_status /= 0) then
      write(*,'(A,A)') ' Warning: could not copy INMC to ', trim(output_dir)
    end if

    ! --- Run MC ---
    write(*, '(A,F10.2,A)') '  Running Metropolis MC at ', requested_temperature, ' K'
    write(*, *)
    call run_mc(target_level, requested_temperature, n_equil, n_prod, restart_prob_in, &
                use_symmetry_reduction, write_trace, &
                start_config_line, output_dir, energies_dir)

  end do

  ! --- Cleanup ---
  call cpme_finalize_model()

  write(*, '(A)') ' ============================================================================'
  write(*, '(A)') '  mcsod completed.'
  write(*, '(A)') ' ============================================================================'
  write(*, *)

contains

  subroutine format_cpme_variant_directory(choice, dirname)
    integer, intent(in) :: choice
    character(len=*), intent(out) :: dirname

    select case (choice)
    case (0)
      dirname = 'CPME0'
    case (1)
      dirname = 'CPME1'
    case default
      dirname = 'CPMEh'
    end select
  end subroutine format_cpme_variant_directory

  subroutine format_metropolis_directory(temperature, dirname)
    real(real64), intent(in) :: temperature
    character(len=*), intent(out) :: dirname
    integer :: temp_integer

    temp_integer = int(temperature)
    write(dirname, '(A,I0,A)') 'MCT_', temp_integer, 'K'
  end subroutine format_metropolis_directory

  ! =========================================================================
  !  Main MC procedure
  ! =========================================================================

  subroutine run_mc(target_level, temperature, n_equil, n_prod, restart_prob, &
                    use_symmetry_reduction, write_trace, &
                    start_config_line, output_dir, energies_dir)
    !  Runs n_equil equilibration steps (chain advances, no storage) followed by
    !  n_prod production steps (configurations stored, contribute to averages).
    !  Writes output_dir/{ENSEMBLE,OUTMC,ENERGIES} (energies_dir == output_dir).
    !  Optionally writes output_dir/MCTRACE (equil + prod steps, phase-labelled).
    integer,          intent(in) :: target_level, n_equil, n_prod, write_trace
    real(real64),     intent(in) :: temperature, restart_prob
    logical,          intent(in) :: use_symmetry_reduction
    character(len=*), intent(in) :: start_config_line, output_dir, energies_dir

    real(real64), parameter :: kB = 8.617333262e-5_real64  ! eV/K

    integer :: k, lev, npos_val, atini_val, max_lo, max_hi
    logical :: has_high
    real(real64) :: v0_lo, v0_hi, mu_lo(0:4), mu_hi(0:4), alpha_hybrid_val, eta_hybrid_val
    integer, allocatable :: subset(:), trial_subset(:), best_subset(:)
    real(real64) :: energy, trial_energy, best_energy
    real(real64) :: energy_low, energy_high, trial_low, trial_high
    real(real64) :: low_terms(4), high_terms(4)             ! running terms of current config
    real(real64) :: trial_low_terms(4), trial_high_terms(4) ! terms of the trial config
    real(real64) :: dlow_terms(4), dhigh_terms(4)           ! incremental change for a swap
    real(real64) :: delta_e, beta, rand_num
    integer :: n_accepted_equil, n_accepted_prod
    integer :: i_step, i, j
    integer :: removed_site, added_site, hole_pick, hole_count
    integer, allocatable :: cur_holes(:)   ! complement (hole) list of current config
    integer :: steps_since_resync
    ! Periodic full recompute to bound floating-point drift in the running
    ! term vectors (equivalence test B showed zero drift, but resync keeps it
    ! robust for larger models / longer chains). One full eval per n_resync steps.
    integer, parameter :: n_resync = 5000
    logical :: accepted, is_restart
    character(len=256) :: outmc_path, trace_path
    integer :: unit_out, unit_trace

    character(len=32) :: sampler_label
    character(len=64) :: symmetry_label
    character(len=128) :: ensemble_rows_label, omega_label, stats_weighting_label

    integer, allocatable :: current_canonical(:), trial_canonical(:)
    integer :: current_idx

    integer :: n_unique, max_unique
    integer, allocatable :: unique_subsets(:,:)
    integer, allocatable :: degeneracy(:)
    integer, allocatable :: visit_count(:)
    real(real64), allocatable :: unique_low(:,:), unique_high(:,:)
    real(real64), allocatable :: unique_e(:)
    logical :: found_match

    real(real64) :: sum_e, sum_ge, mean_e, std_e
    integer :: best_unique_idx, total_deg

    real(real64), allocatable :: energy_trace(:)
    integer, parameter :: n_block_sizes = 3
    integer, parameter :: block_sizes(n_block_sizes) = [8, 16, 32]
    real(real64) :: sem_vals(n_block_sizes)
    integer :: i_b, n_bs, n_block_steps, i_block
    real(real64) :: block_mean_e, block_mean_bar, block_ss
    logical :: do_block_sem
    integer(int64) :: total_omega

    type(cpme_observer) :: observer
    integer(int64) :: observation_stride
    type(environment_observer), allocatable :: environments(:)
    type(insod_t) :: observation_input
    type(ce_parent) :: observation_parent
    integer, allocatable :: environment_spin(:)
    integer :: probe

    lev       = target_level
    npos_val  = cpme_get_npos()
    atini_val = cpme_get_target_atini()
    max_lo    = cpme_get_max_low_order()
    max_hi    = cpme_get_max_high_order()
    has_high  = cpme_has_high_side()
    call cpme_get_v0(v0_lo, v0_hi)

    outmc_path = trim(output_dir)//'/OUTMC'

    if (observe_cutoff >= 0 .and. lev > 0 .and. lev < npos_val) then
      observation_stride = int(n_meas,int64)*npos_val
      call observer%init(observe_cutoff,n_prod,npos_val,observation_stride)
    end if

    if (size(requests) > 0 .and. lev > 0 .and. lev < npos_val) then
      call read_insod('INSOD',observation_input)
      call load_ce_parent(observation_input,'SGO',observation_parent)
      call init_environments(observation_input,observation_parent,requests,lev,.false.,environments)
      allocate(environment_spin(npos_val))
      do probe = 1,size(environments)
        call environments(probe)%reset(n_prod,int(n_meas,int64)*npos_val)
      end do
    end if

    if (lev == 0) then
      write(*, '(A)') ' > Level 0: single configuration — delegating to regular outputs.'
      call cpme_write_level_outputs(target_level)
      return
    end if

    if (lev >= npos_val) then
      write(error_unit,'(A,I0,A,I0,A)') &
        ' Error: substitution level (', lev, ') >= total sites (', npos_val, ').'
      write(error_unit,'(A)') ' MC requires at least one unoccupied site for swap moves.'
      stop 1
    end if

    block
      integer :: mkdir_status
      call execute_command_line('mkdir -p '//trim(output_dir), exitstat=mkdir_status)
      if (mkdir_status /= 0) then
        write(error_unit,'(A,A)') ' Error: could not create directory ', trim(output_dir)
        stop 1
      end if
    end block

    beta = 1.0_real64 / (kB * temperature)

    allocate(subset(lev), trial_subset(lev), best_subset(lev))
    hole_count = npos_val - lev          ! constant: substitution count is fixed
    allocate(cur_holes(max(1, hole_count)))

    ! --- Set mode labels ---
    sampler_label = 'Metropolis'
    stats_weighting_label = 'Omega/sum(Omega) (Metropolis sample already energy-biased)'

    if (use_symmetry_reduction) then
      symmetry_label = 'reduced (symmetry representatives)'
      ensemble_rows_label = 'symmetry representatives'
      omega_label = 'visits to representative, including rejected-step residence'
    else
      symmetry_label = 'full (no symmetry reduction)'
      ensemble_rows_label = 'explicit trajectory states, no global deduplication'
      omega_label = 'residence count for consecutive stays on same explicit configuration'
    end if

    write(*, '(A)') ' --- Sampling ---------------------------------------------------------------'
    write(*, '(A,I0,A,I0,A)') '  Level             : ', lev, ' substitutions in ', npos_val, ' positions'

    max_unique = n_prod
    allocate(current_canonical(lev), trial_canonical(lev))
    allocate(unique_subsets(lev, max_unique), degeneracy(max_unique))
    allocate(unique_low(4, max_unique), unique_high(4, max_unique))
    allocate(unique_e(max_unique), visit_count(max_unique))
    allocate(energy_trace(n_prod))
    visit_count = 0
    n_unique    = 0

    ! --- Parse starting configuration ---
    block
      integer :: buf(lev), ios_cfg
      character(len=256) :: cfg_lower

      cfg_lower = start_config_line
      call to_lower(cfg_lower)
      if (trim(cfg_lower) == 'random') then
        call mc_random_subset(npos_val, lev, subset)
        write(*, '(A)') '  Initial config    : random'
      else
        read(start_config_line, *, iostat=ios_cfg) buf(1:lev)
        if (ios_cfg == 0) then
          subset(1:lev) = buf(1:lev)
          call mc_insertion_sort(subset, lev)
          write(*,'(A,*(1X,I0))') '  Initial config    : from INMC:', subset(1:lev)
        else
          write(*,'(A)') '  Initial config    : INMC start config unreadable — using random'
          call mc_random_subset(npos_val, lev, subset)
        end if
      end if
    end block

    ! Hole list for the starting configuration (maintained incrementally below).
    call rebuild_hole_set(subset, lev, npos_val, cur_holes)

    call cpme_evaluate_configuration(subset(1:lev), lev, &
      energy, energy_low, energy_high, low_terms, high_terms)
    call apply_epsilon_energy(lev, low_terms, high_terms, energy)

    n_accepted_equil = 0
    n_accepted_prod  = 0
    steps_since_resync = 0

    if (write_trace == 1) then
      trace_path = trim(output_dir)//'/MCTRACE'
      open(newunit=unit_trace, file=trim(trace_path), status='replace', action='write')
      write(unit_trace,'(A)') '# phase       step        energy(eV)              stored_idx (0 during equil)'
    end if

    write(*, '(A,I0,A,I0,A)') '  Running           : ', n_equil, ' equil. + ', n_prod, ' production steps...'
    write(*, *)

    ! =================================================================
    ! Phase 1a: Equilibration
    ! =================================================================
    do i_step = 1, n_equil
      trial_subset = subset
      call random_number(rand_num)
      if (rand_num < restart_prob) then
        do
          call mc_random_subset(npos_val, lev, trial_subset)
          if (.not. all(trial_subset(1:lev) == subset(1:lev))) exit
        end do
        is_restart = .true.
        ! Restart replaces many sites at once — recompute the trial in full.
        call cpme_evaluate_configuration(trial_subset(1:lev), lev, &
          trial_energy, trial_low, trial_high, trial_low_terms, trial_high_terms)
      else
        is_restart = .false.
        call mc_swap_move(trial_subset, lev, cur_holes, hole_count, &
          removed_site, added_site, hole_pick)
        ! Single swap — update the term vectors incrementally from the current
        ! config, reusing the maintained hole list (no O(npos) rebuild).
        call cpme_evaluate_swap_delta(subset(1:lev), lev, removed_site, added_site, &
          dlow_terms, dhigh_terms, cur_holes, hole_count)
        trial_low_terms  = low_terms  + dlow_terms
        trial_high_terms = high_terms + dhigh_terms
      end if
      call apply_epsilon_energy(lev, trial_low_terms, trial_high_terms, trial_energy)

      delta_e = trial_energy - energy
      accepted = metropolis_accept(beta, delta_e)

      if (accepted) then
        n_accepted_equil = n_accepted_equil + 1
        subset     = trial_subset
        energy     = trial_energy
        low_terms  = trial_low_terms
        high_terms = trial_high_terms
        if (is_restart) then
          call rebuild_hole_set(subset, lev, npos_val, cur_holes)
        else
          ! O(1) hole-list update: added_site leaves the holes, removed_site joins.
          cur_holes(hole_pick) = removed_site
        end if
      end if

      ! Periodic full recompute to bound floating-point drift.
      steps_since_resync = steps_since_resync + 1
      if (steps_since_resync >= n_resync) then
        call cpme_evaluate_configuration(subset(1:lev), lev, &
          energy, energy_low, energy_high, low_terms, high_terms)
        call apply_epsilon_energy(lev, low_terms, high_terms, energy)
        steps_since_resync = 0
      end if

      if (write_trace == 1) then
        write(unit_trace,'(A5,2X,I10,2X,F22.10,2X,I6)') 'equil', i_step, energy, 0
      end if
    end do

    ! =================================================================
    ! Transition: full re-evaluation gives a clean resync of the running
    ! term vectors before production storage begins.
    ! =================================================================
    if (n_equil > 0) then
      call cpme_evaluate_configuration(subset(1:lev), lev, &
        energy, energy_low, energy_high, low_terms, high_terms)
      call apply_epsilon_energy(lev, low_terms, high_terms, energy)
      steps_since_resync = 0
    end if

    best_energy      = energy
    best_subset      = subset
    n_unique         = 1
    if (use_symmetry_reduction) then
      call canonicalize_config(subset, lev, current_canonical)
      unique_subsets(:, 1) = current_canonical
    else
      unique_subsets(:, 1) = subset
    end if
    unique_low(:, 1)  = low_terms
    unique_high(:, 1) = high_terms
    visit_count(1)    = 1
    current_idx       = 1

    energy_trace(1) = energy

    if (write_trace == 1) then
      write(unit_trace,'(A4,3X,I10,2X,F22.10,2X,I6)') 'prod', 1, energy, current_idx
    end if

    ! =================================================================
    ! Phase 1b: Production
    ! =================================================================
    if (observer%due(1,n_prod)) call observer%add(subset(:lev))
    call record_environments(1,n_prod,subset(:lev),environments,environment_spin)
    do i_step = 2, n_prod
      trial_subset = subset
      call random_number(rand_num)
      if (rand_num < restart_prob) then
        do
          call mc_random_subset(npos_val, lev, trial_subset)
          if (.not. all(trial_subset(1:lev) == subset(1:lev))) exit
        end do
        is_restart = .true.
        ! Restart replaces many sites at once — recompute the trial in full.
        call cpme_evaluate_configuration(trial_subset(1:lev), lev, &
          trial_energy, trial_low, trial_high, trial_low_terms, trial_high_terms)
      else
        is_restart = .false.
        call mc_swap_move(trial_subset, lev, cur_holes, hole_count, &
          removed_site, added_site, hole_pick)
        ! Single swap — incremental update from the current config, reusing the
        ! maintained hole list (no O(npos) rebuild).
        call cpme_evaluate_swap_delta(subset(1:lev), lev, removed_site, added_site, &
          dlow_terms, dhigh_terms, cur_holes, hole_count)
        trial_low_terms  = low_terms  + dlow_terms
        trial_high_terms = high_terms + dhigh_terms
      end if
      call apply_epsilon_energy(lev, trial_low_terms, trial_high_terms, trial_energy)

      delta_e = trial_energy - energy
      accepted = metropolis_accept(beta, delta_e)

      if (accepted) then
        n_accepted_prod = n_accepted_prod + 1
        subset     = trial_subset
        energy     = trial_energy
        low_terms  = trial_low_terms
        high_terms = trial_high_terms

        ! Keep the hole list in step with the accepted config.
        if (is_restart) then
          call rebuild_hole_set(subset, lev, npos_val, cur_holes)
        else
          cur_holes(hole_pick) = removed_site
        end if

        if (energy < best_energy) then
          best_energy = energy
          best_subset = subset
        end if

        if (use_symmetry_reduction) then
          call canonicalize_config(subset, lev, trial_canonical)
          if (.not. all(trial_canonical(1:lev) == current_canonical(1:lev))) then
            found_match = .false.
            do j = 1, n_unique
              if (all(trial_canonical(1:lev) == unique_subsets(1:lev, j))) then
                found_match = .true.
                current_idx = j
                exit
              end if
            end do
            if (.not. found_match) then
              if (n_unique < max_unique) then
                n_unique = n_unique + 1
                unique_subsets(:, n_unique) = trial_canonical
                unique_low(:, n_unique)     = low_terms
                unique_high(:, n_unique)    = high_terms
                current_idx                 = n_unique
              else
                write(error_unit,'(A)') ' Error: mcsod storage exhausted in symmetry-reduction path.'
                stop 1
              end if
            end if
            current_canonical = trial_canonical
          end if
        else
          if (n_unique >= max_unique) then
            write(error_unit,'(A)') ' Error: mcsod storage exhausted while appending full-space sample.'
            stop 1
          end if
          n_unique = n_unique + 1
          unique_subsets(:, n_unique) = subset
          unique_low(:, n_unique)     = low_terms
          unique_high(:, n_unique)    = high_terms
          visit_count(n_unique)       = 0
          current_idx                 = n_unique
        end if
      end if

      visit_count(current_idx) = visit_count(current_idx) + 1
      if (observer%due(i_step,n_prod)) call observer%add(subset(:lev))
      if (allocated(environments)) call record_environments(i_step,n_prod,subset(:lev),environments,environment_spin)

      energy_trace(i_step) = energy

      if (write_trace == 1) then
        write(unit_trace,'(A4,3X,I10,2X,F22.10,2X,I6)') 'prod', i_step, energy, current_idx
      end if

      ! Periodic full recompute to bound floating-point drift in the running term vectors.
      steps_since_resync = steps_since_resync + 1
      if (steps_since_resync >= n_resync) then
        call cpme_evaluate_configuration(subset(1:lev), lev, &
          energy, energy_low, energy_high, low_terms, high_terms)
        call apply_epsilon_energy(lev, low_terms, high_terms, energy)
        steps_since_resync = 0
      end if
    end do

    if (write_trace == 1) close(unit_trace)

    deallocate(current_canonical, trial_canonical)

    ! === Block-average SEM estimation from production energy trajectory ===
    ! SEM = std(block_means) / sqrt(n_blocks); blocks must be >> autocorrelation time.
    ! If SEM converges as n_blocks decreases (block size grows), the estimate is reliable.
    sem_vals = -1
    do_block_sem = n_prod >= block_sizes(n_block_sizes)
    if (do_block_sem) then
      do i_b = 1, n_block_sizes
        n_bs = block_sizes(i_b)
        n_block_steps = n_prod / n_bs
        block_mean_bar = 0.0_real64
        do i_block = 1, n_bs
          block_mean_e = sum(energy_trace((i_block-1)*n_block_steps+1 : i_block*n_block_steps)) &
                         / real(n_block_steps, real64)
          block_mean_bar = block_mean_bar + block_mean_e
        end do
        block_mean_bar = block_mean_bar / real(n_bs, real64)
        block_ss = 0.0_real64
        do i_block = 1, n_bs
          block_mean_e = sum(energy_trace((i_block-1)*n_block_steps+1 : i_block*n_block_steps)) &
                         / real(n_block_steps, real64)
          block_ss = block_ss + (block_mean_e - block_mean_bar)**2
        end do
        sem_vals(i_b) = sqrt(block_ss / real(n_bs - 1, real64)) / sqrt(real(n_bs, real64))
      end do
    end if
    deallocate(energy_trace)

    ! === Visit counts as weights ===
    total_omega = sum(int(visit_count(1:n_unique), int64))
    do i = 1, n_unique
      degeneracy(i) = visit_count(i)
    end do

    write(*, '(A)') ' --- Sampling statistics ----------------------------------------------------'
    if (n_equil > 0) then
      write(*, '(A,I0)')       '  Equil. steps      : ', n_equil
      write(*, '(A,F5.1,A)')   '  Equil. acceptance : ', &
        100.0_real64 * real(n_accepted_equil, real64) / real(max(1, n_equil), real64), ' %'
    end if
    write(*, '(A,I0)')         '  Production steps  : ', n_prod
    write(*, '(A,F10.2)')      '  Steps / site      : ', real(n_prod, real64) / real(npos_val, real64)
    write(*, '(A,I0)')         '  Stored configs    : ', n_unique
    write(*, '(A,I0,A,F5.1,A)') '  Accepted (prod.)  : ', n_accepted_prod, &
      '  (', 100.0_real64 * real(n_accepted_prod, real64) / real(max(1, n_prod-1), real64), ' %)'
    write(*, '(A)') ' ---------------------------------------------------------------------------'
    write(*, *)

    ! === Compute final calibrated energies and report ===
    do i = 1, n_unique
      call apply_epsilon_energy(lev, unique_low(:, i), unique_high(:, i), unique_e(i))
    end do

    ! === Canonical ensemble average (degeneracy-weighted mean) ===
    total_deg = sum(degeneracy(1:n_unique))
    sum_e  = 0.0_real64
    sum_ge = 0.0_real64
    do i = 1, n_unique
      sum_e  = sum_e  + real(degeneracy(i), real64) * unique_e(i)
      sum_ge = sum_ge + real(degeneracy(i), real64) * unique_e(i)**2
    end do
    mean_e = sum_e / real(total_deg, real64)
    std_e  = sqrt(max(0.0_real64, sum_ge / real(total_deg, real64) - mean_e**2))

    best_unique_idx = 1
    do i = 2, n_unique
      if (unique_e(i) < unique_e(best_unique_idx)) best_unique_idx = i
    end do
    best_energy = unique_e(best_unique_idx)
    best_subset = unique_subsets(:, best_unique_idx)

    write(*, '(A)') ' --- Results ----------------------------------------------------------------'
    write(*, '(A,F22.10,A)') '  E_min             = ', best_energy, ' eV'
    write(*, '(A,F22.10,A)') '  E_ave (sample)    = ', mean_e,      ' eV'
    write(*, '(A,F22.10,A)') '  E_std             = ', std_e,       ' eV'
    if (do_block_sem) then
      write(*, '(A)') ' --- Block-average SEM ------------------------------------------------------'
      do i_b = 1, n_block_sizes
        n_bs         = block_sizes(i_b)
        n_block_steps = n_prod / n_bs
        write(*, '(A,I2,A,F22.10,A,I0,A)') &
          '  SEM (', n_bs, ' blocks)    = ', sem_vals(i_b), ' eV  (', n_block_steps, ' steps/block)'
      end do
      write(*, '(A)') '  Note: if SEM(8) ≈ SEM(16), blocks are independent; trust that estimate.'
      write(*, '(A)') '        If SEM grows as n_blocks decreases, increase n_prod or n_equil.'
    end if
    write(*, '(A)') ' ---------------------------------------------------------------------------'
    write(*, *)

    ! === Write ENSEMBLE ===
    block
      character(len=256) :: ensemble_path, energies_path
      integer :: unit_ensemble, unit_energies

      ensemble_path = trim(output_dir)//'/ENSEMBLE'
      energies_path = trim(energies_dir)//'/ENERGIES'

      open(newunit=unit_ensemble, file=trim(ensemble_path), status='replace', action='write')
      block
        integer, allocatable :: mc_ic(:,:), mc_dg(:)
        integer :: ic_i
        character(len=10) :: orig_sym_mc, sym_new_mc, sym_rem_mc
        character(len=10) :: syms_mc(1,2)
        character(len=10) :: orig_arr(1)
        allocate(mc_ic(n_unique, max(1, lev)), mc_dg(n_unique))
        call cpme_get_newsymbol(orig_sym_mc, sym_new_mc, sym_rem_mc)
        syms_mc(1,1) = sym_new_mc; syms_mc(1,2) = sym_rem_mc
        orig_arr(1)  = orig_sym_mc
        mc_dg = degeneracy(1:n_unique)
        mc_ic = 0
        do ic_i = 1, n_unique
          if (lev > 0) mc_ic(ic_i, 1:lev) = unique_subsets(1:lev, ic_i)
        end do
        call write_ensemble(unit_ensemble, 1, [1], [lev], [npos_val], [atini_val], &
                            n_unique, mc_ic, mc_dg, 'metropolis', orig_arr, syms_mc, &
                            tsampling=temperature)
      end block
      close(unit_ensemble)

      ! === Write ENERGIES (energies_dir == output_dir, already created) ===
      open(newunit=unit_energies, file=trim(energies_path), status='replace', action='write')
      do i = 1, n_unique
        write(unit_energies,'(I0,2X,F22.10)') i, unique_e(i)
      end do
      close(unit_energies)

    end block

    ! === Write OUTMC (summary only; config table is in ENSEMBLE + ENERGIES) ===
    call cpme_get_epsilon(mu_lo, mu_hi)
    call cpme_get_alpha_eta(alpha_hybrid_val, eta_hybrid_val)

    open(newunit=unit_out, file=trim(outmc_path), status='replace', action='write')
    write(unit_out,'(A)') ' ================================================================='
    write(unit_out,'(A)') '  SOD CPME — Monte Carlo sampling summary'
    write(unit_out,'(A)') ' ================================================================='
    write(unit_out,'(A,A)')       '  Sampler           : ', trim(sampler_label)
    write(unit_out,'(A,A)')       '  Symmetry mode     : ', trim(symmetry_label)
    write(unit_out,'(A,A)')       '  ENSEMBLE rows     : ', trim(ensemble_rows_label)
    write(unit_out,'(A,A)')       '  ENSEMBLE omega    : ', trim(omega_label)
    write(unit_out,'(A,A)')       '  Stats weighting   : ', trim(stats_weighting_label)
    write(unit_out,'(A,I0)')      '  Level (nsubs)     : ', lev
    write(unit_out,'(A,I0)')      '  Total sites       : ', npos_val
    write(unit_out,'(A,F14.4,A)') '  Temperature       : ', temperature, ' K'
    write(unit_out,'(A,I0)')      '  Equil. steps      : ', n_equil
    write(unit_out,'(A,I0)')      '  Production steps  : ', n_prod
    write(unit_out,'(A,I0)')      '  Stored configs    : ', n_unique
    write(unit_out,'(A,I0,A,F5.1,A)') '  Accepted (equil.) : ', n_accepted_equil, &
      '  (', 100.0_real64 * real(n_accepted_equil, real64) / real(max(1, n_equil), real64), ' %)'
    write(unit_out,'(A,I0,A,F5.1,A)') '  Accepted (prod.)  : ', n_accepted_prod, &
      '  (', 100.0_real64 * real(n_accepted_prod, real64) / real(max(1, n_prod-1), real64), ' %)'
    write(unit_out,'(A)') ' -----------------------------------------------------------------'
    write(unit_out,'(A)',advance='no') '  eps_low           :'
    do k = 0, max(1, max_lo)
      write(unit_out,'(1X,F10.6)',advance='no') mu_lo(k)
    end do
    write(unit_out,*)
    if (has_high) then
      write(unit_out,'(A)',advance='no') '  eps_high          :'
      do k = 0, max(1, max_hi)
        write(unit_out,'(1X,F10.6)',advance='no') mu_hi(k)
      end do
      write(unit_out,*)
      write(unit_out,'(A,F10.6)')       '  alpha (hybrid)    : ', alpha_hybrid_val
      write(unit_out,'(A,F10.6)')       '  eta   (hybrid)    : ', eta_hybrid_val
    end if
    write(unit_out,'(A)') ' -----------------------------------------------------------------'
    write(unit_out,'(A,F22.10,A)') '  E_min             =', best_energy, ' eV'
    write(unit_out,'(A,F22.10,A)') '  E_ave (sample)    =', mean_e,      ' eV'
    write(unit_out,'(A,F22.10,A)') '  E_std             =', std_e,       ' eV'
    if (do_block_sem) then
      write(unit_out,'(A)') ' -----------------------------------------------------------------'
      write(unit_out,'(A)') '  Block-average SEM (standard error of the mean):'
      do i_b = 1, n_block_sizes
        n_bs          = block_sizes(i_b)
        n_block_steps = n_prod / n_bs
        write(unit_out,'(A,I2,A,F22.10,A,I0,A)') &
          '  SEM (', n_bs, ' blocks)    =', sem_vals(i_b), ' eV  (', n_block_steps, ' steps/block)'
      end do
      write(unit_out,'(A)') &
        '  Note: if SEM(8) ~ SEM(16), blocks are independent; trust that estimate.'
      write(unit_out,'(A)') &
        '        If SEM grows as n_blocks decreases, increase n_prod or n_equil.'
    end if
    write(unit_out,'(A)') ' ================================================================='
    call observer%write_summary(unit_out,lev)
    if (allocated(environments)) then
      do probe = 1,size(environments)
        call environments(probe)%write_summary(unit_out)
      end do
    end if
    write(unit_out,'(a,4(1x,a),3(1x,i0),3(1x,es25.16e3))') 'cpme_ti_v1',trim(cpme_variant),identity, &
      model_fingerprint(trim(output_dir)//'/ENSEMBLE'),model_fingerprint(trim(output_dir)//'/ENERGIES'), &
      npos_val,lev,n_prod,temperature,random_energy,sem_vals(1)
    close(unit_out)

    ! === Output files summary ===
    block
      character(len=256) :: ensemble_path2, energies_path2

      ensemble_path2    = trim(output_dir)//'/ENSEMBLE'
      energies_path2  = trim(energies_dir)//'/ENERGIES'

      write(*, '(A)') ' --- Output files -----------------------------------------------------------'
      write(*, '(A,A)') '  ENSEMBLE          : ', trim(ensemble_path2)
      write(*, '(A,A)') '  ENERGIES          : ', trim(energies_path2)
      write(*, '(A,A)') '  OUTMC             : ', trim(outmc_path)
      if (write_trace == 1) then
        write(*, '(A,A)') '  MCTRACE           : ', trim(trace_path)
      end if
      write(*, '(A)') ' ---------------------------------------------------------------------------'
      write(*, *)
    end block

    deallocate(subset, trial_subset, best_subset)
    deallocate(cur_holes)
    deallocate(unique_subsets, degeneracy, unique_low, unique_high, unique_e)
    deallocate(visit_count)
  end subroutine run_mc

  subroutine record_environments(step,nprod,sites,environments,spin)
    integer, intent(in) :: step,nprod,sites(:)
    type(environment_observer), allocatable, intent(inout) :: environments(:)
    integer, allocatable, intent(inout) :: spin(:)
    integer :: p
    if (.not. allocated(environments)) return
    if (.not. environments(1)%due(step,nprod)) return
    spin = 1
    spin(sites) = -1
    do p = 1,size(environments)
      call environments(p)%add(spin)
    end do
  end subroutine


  ! =========================================================================
  !  MC helpers
  ! =========================================================================

  subroutine mc_swap_move(subset, level, holes, hole_count, removed_site, added_site, hole_pick)
    !  Propose a swap: remove a random occupied site and add a random hole drawn
    !  directly from the maintained complement (hole) list — both O(1), with no
    !  rejection loop and no membership scan. Reports the removed/added sites (for
    !  the incremental energy update) and hole_pick (the index of added_site in
    !  holes, so the caller can update the hole list in O(1) on accept).
    integer, intent(inout) :: subset(:)
    integer, intent(in) :: level, hole_count
    integer, intent(in) :: holes(:)
    integer, intent(out) :: removed_site, added_site, hole_pick
    integer :: remove_idx
    real(real64) :: r

    call random_number(r)
    remove_idx = min(int(r * real(level, real64)) + 1, level)
    removed_site = subset(remove_idx)

    call random_number(r)
    hole_pick = min(int(r * real(hole_count, real64)) + 1, hole_count)
    added_site = holes(hole_pick)

    subset(remove_idx) = added_site
    call mc_insertion_sort(subset, level)
  end subroutine mc_swap_move

  subroutine rebuild_hole_set(subset, level, npos_val, holes)
    !  Rebuild the complement (hole) list = the npos_val-level sites not in
    !  subset(1:level). O(npos). Used for the initial config and after a restart
    !  move (which replaces many sites at once); single swaps update holes in O(1).
    integer, intent(in)  :: subset(:), level, npos_val
    integer, intent(out) :: holes(:)
    logical :: occ(npos_val)
    integer :: i, idx

    occ = .false.
    do i = 1, level
      occ(subset(i)) = .true.
    end do
    idx = 0
    do i = 1, npos_val
      if (.not. occ(i)) then
        idx = idx + 1
        holes(idx) = i
      end if
    end do
  end subroutine rebuild_hole_set

end program mcsod
