! Thermodynamic integration of CE and CPME temperature ladders.
! Part of the SOD package — GNU GPL v3+.
program mcstatsod
  use iso_fortran_env, only: real64,int64,error_unit,iostat_end
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use ensemble_io, only: read_energies_file
  use mc_temperatures, only: read_mc_temperatures
  use mc_integration, only: integrate_mc_ladder
  use ce_mcstat, only: integrate_ce_ladder,integrate_ce_coupling,find_ce_peaks
  use ce_coupling_io, only: optional_real_text
  use cpmemod, only: cpme_variant_dir_from_model
  use model_identity, only: model_fingerprint
  implicit none

  real(real64), parameter :: kb = 8.617333262e-5_real64
  character(5), parameter :: variants(3) = ['CPME0','CPME1','CPMEh']
  character(32) :: mode,variant,dirname,label
  character(16) :: identity
  character(128) :: composition
  character(24) :: errors(3)
  logical :: ok,exists
  integer :: n,i,npos,lev,unit_out,diag
  real(real64), allocatable :: temp(:),u(:),sem(:),beta(:),delta(:),trap(:),f(:),s(:),error_f(:),error_s(:)
  real(real64) :: u_inf,ln_omega,s_inf

  write (*, '(A)') "SOD (Site-Occupancy Disorder) version 0.93 - mcstatsod"

  if (command_argument_count() > 0) then
    call get_command_argument(1,mode)
    if (command_argument_count() /= 1) error stop 'Unexpected Monte Carlo statistics mode'
    select case (mode)
    case ('CE')
      call integrate_ce_ladder()
    case ('CE_LAMBDA')
      call integrate_ce_coupling()
    case ('CE_CRITICAL')
      call find_ce_peaks()
    case default
      error stop 'Unexpected Monte Carlo statistics mode'
    end select
    stop
  end if

  call read_mc_temperatures('../TEMPERATURES',temp)
  n = size(temp)
  if (n < 2) error stop 'Thermodynamic integration requires at least two temperatures'
  call cpme_variant_dir_from_model('../cpme.model',variant,ok)
  if (.not. ok) then
    inquire(file='../cpme.model',exist=exists)
    if (exists) error stop 'Invalid variant in ../cpme.model'
    variant = ''
    write(dirname,'(a,i0,a)') 'MCT_',int(temp(1)),'K/'
    do i = 1,size(variants)
      inquire(file=trim(dirname)//variants(i)//'/OUTMC',exist=exists)
      if (.not. exists) cycle
      if (variant /= '') error stop 'Multiple CPME variants found. Select one in ../cpme.model'
      variant = variants(i)
    end do
    if (variant == '') error stop 'No CPME OUTMC found. Rerun sod_mc.sh'
  end if

  allocate(u(n),sem(n),beta(0:n),delta(0:n),trap(n),f(n),s(n),error_f(n),error_s(n))
  do i = 1,n
    write(dirname,'(a,i0,a)') 'MCT_',int(temp(i)),'K/'//trim(variant)//'/'
    call read_point(trim(dirname),i)
  end do
  ln_omega = log_gamma(real(npos,real64)+1) - log_gamma(real(lev,real64)+1) &
           - log_gamma(real(npos-lev,real64)+1)
  s_inf = kb*ln_omega
  beta(0) = 0
  beta(1:) = 1/(kb*temp)
  if (.not. all(ieee_is_finite(beta)) .or. any(beta(1:) <= beta(:n-1))) error stop 'Invalid inverse temperature grid'
  delta(0) = 0
  delta(1:) = u-u_inf
  call integrate_mc_ladder(temp,beta,delta,sem,f,s,trap,error_f,error_s)
  f = f + (u_inf-ln_omega/beta(1:))
  trap = trap + (u_inf-ln_omega/beta(1:))
  s = s + s_inf
  if (.not. all(ieee_is_finite([f,s,trap,error_f,error_s]))) error stop 'Non-finite CPME integration result'

  open(newunit=diag,file='thermodynamics_cpme.dat',status='replace',action='write')
  write(diag,'(a)') '# T_K F_trap_eV F_quadrature_eV SEM_U_eV SEM_F_eV SEM_S_eV_per_K'
  do i = n,1,-1
    call optional_real_text(sem(i),errors(1))
    call optional_real_text(error_f(i),errors(2))
    call optional_real_text(error_s(i),errors(3))
    write(diag,'(3(es25.16e3,1x),3(a,1x))') temp(i),trap(i),f(i)-trap(i),errors
  end do
  close(diag)

  open(newunit=unit_out,file='thermodynamics.dat',status='replace',action='write')
  write(unit_out,'(a)') '# mcstatsod: thermodynamic integration over MC temperatures'
  write(unit_out,'(a,i0,a,i0,a,es12.4)') '# System: ',lev,' subs in ',npos,' sites;  ln(Omega) = ',ln_omega
  write(unit_out,'(a)') '# F and S from Gibbs-Helmholtz TI with T=inf reference; U from MC trajectory averages'
  write(unit_out,'(a)') '      T/K            E/eV            F/eV         S/(eV/K)'
  do i = n,1,-1
    if (temp(i) == anint(temp(i)*10)/10) then
      write(label,'(f13.1)') temp(i)
    else
      write(label,'(es25.16e3)') temp(i)
    end if
    write(unit_out,'(a,2x,2(f14.6,2x),es14.6)') trim(label),u(i),f(i),s(i)
  end do
  write(unit_out,'(a10,2x,f14.6,8x,a3,7x,es14.6)') 'Infinite  ',u_inf,' - ',s_inf
  close(unit_out)
  write(*,'(a)') '  Written thermodynamics.dat and thermodynamics_cpme.dat'

contains

  subroutine invalid(path,reason)
    character(*), intent(in) :: path,reason
    write(error_unit,'(a)') path//': '//reason//'. Rerun sod_mc.sh'
    error stop 1
  end subroutine

  subroutine read_point(path,k)
    character(*), intent(in) :: path
    integer, intent(in) :: k
    character(512) :: line
    character(32) :: tag,choice
    character(*), parameter :: prefix = 'Metropolis ensemble ('
    character(16) :: model,ensemble_crc,energy_crc
    real(real64) :: t,reference
    real(real64), allocatable :: energies(:)
    integer :: unit,ios,sites,subs,samples,rows,m,idx,count,missing,pos
    integer(int64) :: visits
    logical :: valid

    open(newunit=unit,file=path//'OUTMC',status='old',action='read',iostat=ios)
    if (ios /= 0) call invalid(path,'Missing OUTMC')
    do
      read(unit,'(a)',iostat=ios) line
      if (ios /= 0) call invalid(path,'Missing CPME integration record in OUTMC')
      if (index(line,'cpme_ti_v1 ') == 1) exit
    end do
    close(unit)
    if (scan(line,',/*') /= 0) call invalid(path,'Invalid OUTMC fields')
    read(line,*,iostat=ios) tag,choice,model,ensemble_crc,energy_crc,sites,subs,samples,t,reference,sem(k)
    if (ios /= 0) call invalid(path,'Invalid OUTMC record')
    if (verify(model//ensemble_crc//energy_crc,'0123456789ABCDEF') /= 0) call invalid(path,'Invalid fingerprint')
    if (choice /= variant .or. t /= temp(k)) call invalid(path,'Wrong variant or temperature')
    if (sites <= 0 .or. subs < 0 .or. subs > sites .or. samples <= 0) call invalid(path,'Invalid counts')
    if ((samples >= 32 .and. sem(k) < 0) .or. (samples < 32 .and. sem(k) /= -1)) call invalid(path,'Invalid block SEM')
    if (.not. all(ieee_is_finite([reference,sem(k)]))) call invalid(path,'Invalid energy or SEM')
    if (k == 1) then
      identity = model
      u_inf = reference
      npos = sites
      lev = subs
    end if
    if (model /= identity .or. reference /= u_inf) call invalid(path,'Inconsistent CPME Hamiltonian')
    if (sites /= npos .or. subs /= lev) call invalid(path,'Inconsistent composition')
    if (model_fingerprint(path//'ENSEMBLE') /= ensemble_crc) call invalid(path,'ENSEMBLE differs from OUTMC')
    if (model_fingerprint(path//'ENERGIES') /= energy_crc) call invalid(path,'ENERGIES differs from OUTMC')

    open(newunit=unit,file=path//'ENSEMBLE',status='old',action='read')
    read(unit,'(a)',iostat=ios) line
    pos = index(line,' K):')
    if (ios /= 0 .or. index(line,prefix) /= 1 .or. pos <= len(prefix)+1) call invalid(path,'Expected Metropolis data')
    read(line(len(prefix)+1:pos-1),*,iostat=ios) t
    if (ios /= 0 .or. abs(t-temp(k)) > 0.050001_real64) call invalid(path,'Wrong ENSEMBLE temperature')
    read(line(pos+4:),*,iostat=ios) rows
    if (ios /= 0 .or. rows < 1 .or. rows > samples) call invalid(path,'Invalid ENSEMBLE row count')
    read(line(index(line,'=')+1:),*,iostat=ios) visits
    if (ios /= 0 .or. visits /= samples) call invalid(path,'Wrong ENSEMBLE sample count')
    read(unit,'(a)',iostat=ios) line
    if (k == 1) composition = line
    if (ios /= 0 .or. line /= composition) call invalid(path,'Inconsistent ENSEMBLE composition')
    pos = index(line,' sites ->')
    if (pos == 0) call invalid(path,'Missing substitution target')
    read(line,*,iostat=ios) sites
    if (ios /= 0) call invalid(path,'Missing site count')
    read(line(pos+9:),*,iostat=ios) subs
    if (ios /= 0 .or. sites /= npos .or. subs /= lev) call invalid(path,'Wrong ENSEMBLE composition')
    read(unit,'(a)',iostat=ios) line
    if (ios /= 0 .or. index(line,'# Configuration') /= 1) call invalid(path,'Invalid ENSEMBLE columns')
    allocate(energies(rows))
    call read_energies_file(path//'ENERGIES',rows,energies,valid,missing)
    if (.not. valid .or. missing /= 0) call invalid(path,'Invalid or incomplete ENERGIES')
    visits = 0
    u(k) = 0
    do m = 1,rows
      read(unit,*,iostat=ios) idx,count
      if (ios /= 0 .or. idx /= m .or. count <= 0) call invalid(path,'Invalid configuration index or visit count')
      visits = visits+count
      u(k) = u(k)+energies(m)*count
    end do
    read(unit,'(a)',iostat=ios) line
    close(unit)
    if (ios /= iostat_end .or. visits /= samples) call invalid(path,'Inconsistent ENSEMBLE visits')
    u(k) = u(k)/samples
  end subroutine
end program mcstatsod
