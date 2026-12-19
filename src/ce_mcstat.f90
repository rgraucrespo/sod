! CE thermodynamic integration of the SRO correction.
module ce_mcstat
  use iso_fortran_env, only: real64,int64,error_unit,iostat_end
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mc_temperatures, only: read_mc_temperatures
  use mc_integration, only: integrate_mc_energy, quadratic_interval, propagated, integrate_mc_ladder
  use ce_coupling_io, only: ce_coupling,coupling_path,read_coupling_ladder,open_staged,publish_staged,optional_real_text
  use ce_critical, only: read_ce_cells,ce_cell_path
  implicit none
  private
  public :: integrate_ce_ladder,integrate_ce_coupling,find_ce_peaks
  real(real64), parameter :: kb = 8.617333262e-5_real64
  character(*), parameter :: filename = 'thermodynamics_ce.dat'
  type ce_summary
    character(16) :: model
    integer :: repeats(3),nsites,nsub
    real(real64) :: temperature,x,mean,random,sem,capacity = -1
  end type
  type ce_peak
    integer :: active_sites
    real(real64) :: capacity,sampled = -1,below = -1,above = -1,interpolated = -1
    character(12) :: status
  end type

contains
  subroutine read_summary(path,summary,require_capacity)
    character(*), intent(in) :: path
    type(ce_summary), intent(out) :: summary
    logical, optional, intent(in) :: require_capacity
    character(4096) :: line
    character(40) :: key
    character(32) :: value
    logical :: seen(13),heat_capacity
    integer :: unit,ios,read_status,field,fields,j
    logical :: token_start

    heat_capacity = .false.
    if (present(require_capacity)) heat_capacity = require_capacity
    open(newunit=unit,file=path,status='old',action='read',iostat=ios)
    if (ios /= 0) call invalid(path,'missing CE summary')
    read(unit,'(a)',iostat=ios) line
    if (ios /= 0 .or. trim(line) /= 'SOD_CE_OUTMC 2') &
      call invalid(path,'expected a version 2 CE summary with model provenance; rerun sod_mc.sh')
    seen = .false.
    do
      read(unit,'(a)',iostat=ios) line
      if (ios == iostat_end) exit
      if (ios /= 0) call invalid(path,'cannot read CE summary')
      if (seen(12)) call invalid(path,'unexpected data after CE summary terminator')
      if (len_trim(line) == 0) cycle
      key = ''
      value = ''
      read(line,*,iostat=read_status) key
      if (read_status /= 0) call invalid(path,'could not parse CE summary record')
      select case (key)
      case ('model_crc64')
        field = 1
        read(line,*,iostat=read_status) key,value
        if (read_status /= 0 .or. len_trim(value) /= 16 .or. verify(trim(value),'0123456789ABCDEF') /= 0) &
          call invalid(path,'invalid CE model fingerprint')
        summary%model = value
      case ('ce_hamiltonian')
        field = 2
        read(line,*,iostat=read_status) key,value
        if (heat_capacity .and. value /= 'fixed') call invalid(path,'critical scan requires fixed ECIs')
        if (read_status /= 0 .or. value /= 'fixed') call invalid(path,'temperature integration requires fixed ECIs')
      case ('energy_units')
        field = 3
        read(line,*,iostat=read_status) key,value
        if (read_status /= 0 .or. value /= 'eV_total_supercell') call invalid(path,'expected total eV for the MC cell')
      case ('temperature_K')
        field = 4
        read(line,*,iostat=read_status) key,summary%temperature
      case ('repeats')
        field = 5
        read(line,*,iostat=read_status) key,summary%repeats
      case ('active_sites')
        field = 6
        read(line,*,iostat=read_status) key,summary%nsites
      case ('substitutions')
        field = 7
        read(line,*,iostat=read_status) key,summary%nsub
      case ('x')
        field = 8
        read(line,*,iostat=read_status) key,summary%x
      case ('mean_energy_eV')
        field = 9
        read(line,*,iostat=read_status) key,summary%mean
      case ('random_energy_eV')
        field = 10
        read(line,*,iostat=read_status) key,summary%random
      case ('block_sem_eV')
        field = 11
        read(line,*,iostat=read_status) key,value
        if (read_status /= 0) call invalid(path,'invalid block_sem_eV')
        summary%sem = -1
        if (value /= 'NA') then
          read(value,*,iostat=read_status) summary%sem
          if (read_status /= 0 .or. .not. ieee_is_finite(summary%sem) .or. summary%sem < 0) &
            call invalid(path,'invalid block_sem_eV')
        end if
      case ('end_ce_outmc')
        field = 12
        if (trim(line) /= 'end_ce_outmc') call invalid(path,'invalid CE summary terminator')
      case ('heat_capacity_eV_per_K')
        if (.not. heat_capacity) cycle
        field = 13
        read(line,*,iostat=read_status) key,summary%capacity
      case default
        cycle
      end select
      if (scan(line,',/*!') /= 0) call invalid(path,'invalid field separator in '//trim(key))
      fields = 0
      token_start = .true.
      do j = 1,len_trim(line)
        if (line(j:j) == ' ' .or. line(j:j) == achar(9)) then
          token_start = .true.
        else if (token_start) then
          fields = fields+1
          token_start = .false.
        end if
      end do
      if (fields /= 2 .and. field /= 5 .and. field /= 12) call invalid(path,'wrong field count for '//trim(key))
      if (field == 5 .and. fields /= 4) call invalid(path,'wrong field count for repeats')
      if (read_status /= 0) call invalid(path,'invalid value for '//trim(key))
      if (seen(field)) call invalid(path,'duplicate '//trim(key))
      seen(field) = .true.
    end do

    if (.not. all(seen(:12))) call invalid(path,'incomplete CE summary')
    close(unit)
    if (heat_capacity) then
      if (.not. seen(13)) call invalid(path,'missing CE heat capacity')
      if (.not. ieee_is_finite(summary%capacity) .or. summary%capacity < 0) &
        call invalid(path,'invalid CE heat capacity')
    end if

    if (.not. all(ieee_is_finite([summary%temperature,summary%x,summary%mean,summary%random]))) &
      call invalid(path,'non-finite CE summary values')
    if (summary%temperature <= 0 .or. any(summary%repeats < 1) .or. summary%nsites < 1 .or. &
        summary%nsub < 0 .or. summary%nsub > summary%nsites) call invalid(path,'invalid CE cell or composition')
    if (abs(summary%x-real(summary%nsub,real64)/summary%nsites) > 1.e-12_real64) &
      call invalid(path,'x disagrees with the substitution count')
  end subroutine

  subroutine find_ce_peaks()
    character(*), parameter :: output = 'critical_ce.dat'
    integer, allocatable :: cells(:,:)
    real(real64), allocatable :: temperatures(:),capacity(:)
    type(ce_peak), allocatable :: peaks(:)
    character(:), allocatable :: path,staged
    character(24) :: sample_text,low_text,high_text,fit_text
    type(ce_summary) :: sample,reference,first_cell
    integer :: i,j,n,k,ncells,basis_count,unit

    call read_ce_cells('../CE_CELLS',cells)
    call read_mc_temperatures('../TEMPERATURES',temperatures)
    n = size(temperatures)
    if (n < 3) error stop 'CE critical analysis needs at least three temperatures'
    allocate(capacity(n),peaks(size(cells,2)))
    do i = 1,size(cells,2)
      do j = 1,n
        path = ce_cell_path(temperatures(j),cells(:,i))//'/OUTMC'
        call read_summary(path,sample,require_capacity=.true.)
        if (abs(sample%temperature-temperatures(j)) > 1.e-12_real64*max(1.0_real64,temperatures(j))) &
          call invalid(path,'temperature differs from TEMPERATURES')
        if (any(sample%repeats /= cells(:,i))) call invalid(path,'repeats differ from CE_CELLS')
        if (j == 1) then
          reference = sample
          ncells = parent_cells(path,sample%repeats,sample%nsites)
          peaks(i)%active_sites = sample%nsites
          if (sample%nsub == 0 .or. sample%nsub == sample%nsites) call invalid(path,'critical scan requires a mixed composition')
          if (i == 1) then
            first_cell = sample
            basis_count = sample%nsites/ncells
          else
            if (sample%nsites/ncells /= basis_count) call invalid(path,'active sites per parent cell differ across sizes')
            if (int(sample%nsub,int64)*first_cell%nsites /= int(first_cell%nsub,int64)*sample%nsites) &
              call invalid(path,'composition differs across sizes')
          end if
        else
          if (sample%nsites /= reference%nsites .or. sample%nsub /= reference%nsub) &
            call invalid(path,'cell or composition differs across temperatures')
        end if
        if (sample%model /= first_cell%model) call invalid(path,'model fingerprint differs across the critical scan')
        capacity(j) = sample%capacity/ncells
      end do
      k = maxloc(capacity,dim=1)
      peaks(i)%capacity = capacity(k)
      if (count(capacity == capacity(k)) /= 1) then
        peaks(i)%status = 'tied'
      else if (k == 1 .or. k == n) then
        peaks(i)%status = 'edge'
        peaks(i)%sampled = temperatures(k)
      else
        peaks(i)%status = 'bracketed'
        peaks(i)%sampled = temperatures(k)
        peaks(i)%below = temperatures(k+1)
        peaks(i)%above = temperatures(k-1)
        peaks(i)%interpolated = peak_vertex(temperatures(k+1:k-1:-1),capacity(k+1:k-1:-1))
      end if
    end do

    call open_staged(output,unit,staged)
    write(unit,'(a)') '# SOD_CE_CRITICAL 1'
    write(unit,'(a)') '# model_crc64 '//first_cell%model
    write(unit,'(a,1x,es24.16e3)') '# x',first_cell%x
    write(unit,'(a)') '# Canonical finite-cell peaks. The bracket gives adjacent sampled temperatures.'
    write(unit,'(a)') '# na nb nc active_sites Cv_peak_eV_per_K_per_parent_cell T_sample_K T_low_K T_high_K T_quadratic_K status'
    do i = 1,size(cells,2)
      call optional_real_text(peaks(i)%sampled,sample_text)
      call optional_real_text(peaks(i)%below,low_text)
      call optional_real_text(peaks(i)%above,high_text)
      call optional_real_text(peaks(i)%interpolated,fit_text)
      write(unit,'(4(i0,1x),es24.16e3,5(1x,a))') cells(:,i),peaks(i)%active_sites,peaks(i)%capacity, &
        trim(adjustl(sample_text)),trim(adjustl(low_text)),trim(adjustl(high_text)),trim(adjustl(fit_text)),trim(peaks(i)%status)
    end do
    close(unit)
    call publish_staged(output,staged)
    write(*,'(a)') '  Written: '//output
  end subroutine

  pure real(real64) function peak_vertex(temperature,capacity) result(vertex)
    real(real64), intent(in) :: temperature(3),capacity(3)
    real(real64) :: position,left,right,curvature,estimate
    ! Rescale to a unit temperature interval and use differences from the peak.
    vertex = -1
    position = (temperature(2)-temperature(1))/(temperature(3)-temperature(1))
    if (position <= 0 .or. position >= 1) return
    left = ((capacity(2)-capacity(1))/capacity(2))/position
    right = ((capacity(3)-capacity(2))/capacity(2))/(1-position)
    curvature = right-left
    if (curvature >= 0) return
    estimate = (position-left/curvature)/2
    if (estimate > 0 .and. estimate < 1) vertex = temperature(1)+estimate*(temperature(3)-temperature(1))
  end function

  subroutine invalid(path,reason)
    character(*), intent(in) :: path,reason
    write(error_unit,'(a)') trim(path)//': '//reason
    error stop 1
  end subroutine

  subroutine integrate_ce_ladder()
    real(real64), allocatable :: temperatures(:),beta(:),u(:),delta(:),sem(:),trap(:), &
      f(:),s(:),error_f(:),error_s(:)
    type(ce_summary) :: sample,reference
    character(128) :: path
    character(24) :: error_e_text,error_f_text,error_s_text
    integer :: i,n,ncells,unit,ios
    real(real64) :: diagnostic

    call read_mc_temperatures('../TEMPERATURES',temperatures)
    n = size(temperatures)
    if (n < 2) error stop 'CE integration needs at least two temperatures'
    allocate(beta(0:n),delta(0:n),u(n),sem(n),trap(n), &
      f(n),s(n),error_f(n),error_s(n))
    beta(0) = 0
    delta(0) = 0
    do i = 1,n
      write(path,'(a,i0,a)') 'MCT_',int(temperatures(i)),'K/CE/OUTMC'
      call read_summary(trim(path),sample)
      if (abs(sample%temperature-temperatures(i)) > 1.e-12_real64*max(1.0_real64,temperatures(i))) &
        call invalid(trim(path),'temperature differs from TEMPERATURES')
      if (i == 1) then
        reference = sample
        ncells = parent_cells(trim(path),sample%repeats,sample%nsites)
      else
        if (sample%model /= reference%model) call invalid(trim(path),'model fingerprint differs across the ladder')
        if (any(sample%repeats /= reference%repeats) .or. sample%nsites /= reference%nsites .or. &
            sample%nsub /= reference%nsub) call invalid(trim(path),'MC cell or composition differs across the ladder')
        if (abs(sample%random-reference%random) > 1.e-12_real64*max(1.0_real64,abs(reference%random))) &
          call invalid(trim(path),'exact random reference differs across the ladder')
      end if
      beta(i) = 1/(kb*temperatures(i))
      if (.not. ieee_is_finite(beta(i)) .or. beta(i) <= beta(i-1)) call invalid(trim(path),'invalid inverse temperature grid')
      u(i) = sample%mean/ncells
      delta(i) = (sample%mean-reference%random)/ncells
      sem(i) = sample%sem/ncells
    end do

    call integrate_mc_ladder(temperatures,beta,delta,sem,f,s,trap,error_f,error_s)
    diagnostic = beta(1)*abs(delta(1))*ncells
    if (.not. all(ieee_is_finite([f,s,trap,error_f,error_s,diagnostic]))) &
      error stop 'Non-finite CE integration result'

    open(newunit=unit,file=filename//'.tmp',status='replace',action='write')
    write(unit,'(a)') '# SOD_CE_THERMODYNAMICS 1'
    write(unit,'(a,a)') '# model_crc64 ',reference%model
    write(unit,'(a,3(1x,i0))') '# repeats',reference%repeats
    write(unit,'(a,2(1x,i0),1x,es24.16e3)') '# active_sites substitutions x',reference%nsites,reference%nsub,reference%x
    write(unit,'(a)') '# Energies and entropies per parent cell. Random reference is exact at fixed composition.'
    write(unit,'(a)') '# Quadrature: local quadratic in beta, with deltaE(0) = 0. dF_quadrature = quadratic minus trapezoid.'
    write(unit,'(a)') '# SEMs assume independent temperature samples. Covariance across warm starts is unavailable.'
    write(unit,'(a,1x,es24.16e3)') '# first_interval_beta_times_abs_deltaE_total',diagnostic
    write(unit,'(a,1x,es24.16e3)') '# max_abs_quadrature_difference_eV_per_parent_cell',maxval(abs(f-trap))
    write(unit,'(a)') '# T_K U_eV E_rand_eV dE_eV dF_eV dS_eV_per_K sem_dE_eV sem_dF_eV sem_dS_eV_per_K dF_trap_eV dF_quadrature_eV'
    do i = n,1,-1
      call optional_real_text(sem(i),error_e_text)
      call optional_real_text(error_f(i),error_f_text)
      call optional_real_text(error_s(i),error_s_text)
      write(unit,'(6(es24.16e3,1x),3(a,1x),2(es24.16e3,1x))') temperatures(i),u(i),reference%random/ncells, &
        delta(i),f(i),s(i),trim(adjustl(error_e_text)),trim(adjustl(error_f_text)),trim(adjustl(error_s_text)), &
        trap(i),f(i)-trap(i)
    end do
    close(unit)
    call execute_command_line('mv -f -- '//filename//'.tmp '//filename,exitstat=ios)
    if (ios /= 0) error stop 'Could not publish CE thermodynamic integration'
    write(*,'(a,es13.5)') '  First interval beta*abs(deltaE_total): ',diagnostic
    write(*,'(a,es13.5,a)') '  Maximum quadratic/trapezoid difference: ',maxval(abs(f-trap)),' eV per parent cell'
    write(*,'(a)') '  Written: '//filename
  end subroutine

  subroutine integrate_ce_coupling()
    character(*), parameter :: output = 'thermodynamics_ce_lambda.dat'
    type(ce_coupling) :: ladder
    real(real64), allocatable :: temperatures(:),grid(:),delta(:),weights(:),sem(:),trap(:)
    character(:), allocatable :: path,staged
    character(24) :: sem_v_text,sem_f_text,quadrature_text
    integer :: n,k,last,ncells,unit
    real(real64) :: free_energy,error_f,temperature

    call read_mc_temperatures('../TEMPERATURES',temperatures)
    if (size(temperatures) /= 1) error stop 'CE coupling integration requires exactly one temperature in TEMPERATURES'
    temperature = temperatures(1)
    path = coupling_path(temperature)//'/OUTMC'
    call read_coupling_ladder(path,ladder)
    if (abs(ladder%temperature-temperature) > 1.e-12_real64*max(1.0_real64,temperature)) &
      call invalid(path,'target temperature differs from TEMPERATURES')
    ncells = parent_cells(path,ladder%repeats,ladder%nsites)

    n = ubound(ladder%mean,1)
    allocate(grid(0:n),delta(0:n),weights(0:n),sem(0:n),trap(n))
    grid = [(real(k,real64)/n,k=0,n)]
    delta = (ladder%mean-ladder%random)/ncells
    sem = ladder%sem/ncells
    call integrate_mc_energy(grid(1:),delta(1:),delta(0),trap)
    if (n == 1) then
      weights = 0.5_real64
    else
      weights = 0
      last = n
      if (modulo(n,2) == 1) then
        ! Simpson's 3/8 rule covers the remaining three intervals.
        last = n-3
        weights(last:n) = (3.0_real64/(8*n))*[1,3,3,1]
      end if
      do k = 2,last,2
        weights(k-2:k) = weights(k-2:k)+quadratic_interval(grid(k-2:k),grid(k-2),grid(k))
      end do
    end if
    free_energy = dot_product(weights,delta)
    error_f = propagated(weights,sem)
    if (.not. all(ieee_is_finite([free_energy,delta(n),trap(n),error_f]))) &
      error stop 'Non-finite CE coupling integration result'
    call optional_real_text(sem(n),sem_v_text)
    call optional_real_text(error_f,sem_f_text)
    quadrature_text = 'NA'
    if (n > 1) write(quadrature_text,'(es24.16e3)') free_energy-trap(n)

    call open_staged(output,unit,staged)
    write(unit,'(a)') '# SOD_CE_COUPLING_THERMODYNAMICS 1'
    write(unit,'(a)') '# model_crc64 '//ladder%model
    write(unit,'(a)') '# eci_slope_crc64 '//trim(ladder%slopes)
    write(unit,'(a)') '# point_directory '//trim(ladder%point_directory)
    write(unit,'(a,3(1x,i0))') '# repeats',ladder%repeats
    write(unit,'(a,2(1x,i0),1x,es24.16e3)') '# active_sites substitutions x', &
      ladder%nsites,ladder%nsub,real(ladder%nsub,real64)/ladder%nsites
    write(unit,'(a)') '# All energies are per parent cell. V is the effective interaction energy at the target temperature.'
    write(unit,'(a)') '# Quadrature: composite Simpson (trapezoid for one interval). dF_quadrature = Simpson minus trapezoid.'
    write(unit,'(a)') '# SEM assumes independent coupling points. The exact random endpoint has zero statistical error.'
    write(unit,'(a)') '# T_K steps V_lambda1_eV V_rand_eV dV_eV dF_eV sem_dV_eV sem_dF_eV dF_trap_eV dF_quadrature_eV'
    write(unit,'(es24.16e3,1x,i0,4(1x,es24.16e3),2(1x,a),1x,es24.16e3,1x,a)') &
      temperature,n,ladder%mean(n)/ncells,ladder%random/ncells,delta(n),free_energy, &
      trim(adjustl(sem_v_text)),trim(adjustl(sem_f_text)),trap(n),trim(adjustl(quadrature_text))
    close(unit)
    call publish_staged(output,staged)
    write(*,'(a,es13.5,a)') '  CE coupling free energy: ',free_energy,' eV per parent cell'
    write(*,'(a)') '  Written: '//output
  end subroutine

  integer function parent_cells(path,repeats,nsites) result(ncells)
    character(*), intent(in) :: path
    integer, intent(in) :: repeats(3),nsites
    integer(int64) :: cells
    integer :: j
    cells = 1
    do j = 1,3
      cells = cells*repeats(j)
      if (cells > nsites) call invalid(path,'too many parent cells for the active site count')
    end do
    ncells = int(cells)
    if (modulo(nsites,ncells) /= 0) call invalid(path,'site count disagrees with parent cell count')
  end function

end module
