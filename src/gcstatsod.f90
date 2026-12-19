!*******************************************************************************
!    Copyright (c) 2014 Ricardo Grau-Crespo and co-authors
!
!    This file is part of the SOD package.
!
!    SOD is free software: you can redistribute it and/or modify
!    it under the terms of the GNU General Public License as published by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.
!
!    SOD is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU General Public License for more details.
!
!    You should have received a copy of the GNU General Public License
!    along with SOD.  If not, see <http://www.gnu.org/licenses/>.
!
!******************************************************************************

program gcstatsod

  use iso_fortran_env, only: real64, error_unit, iostat_end, iostat_eor
  use ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use ensemble_io,     only: read_energies_file
  implicit none

  integer, parameter :: npointsmax = 800, ntempmax = 1000, nensemblesmax = 1000, nbismax = 1000
  ! CODATA: k_B = 1.380649e-23 J/K divided by e = 1.602176634e-19 C, both
  ! exact since the 2019 SI redefinition.  mcsod and mcstatsod have always
  ! used this value; statsod, gcstatsod, gqssod and combsod carried
  ! 8.61734e-5 until 0.93, which differs by 8e-7 relative.
  real(real64), parameter :: kb = 8.617333262e-5_real64, composition_tol = 1.0e-10_real64, tolminspec = 1.0e-6_real64, eva3togpa = 160.2176621_real64
  integer :: m, auxm, ncol, col, tt, ntt, nsubs, nbis, npoints, point
  integer :: iostatus
  real(real64) :: emin, maxspec, energy_origin, thermal_energy, partition
  integer :: nsubsmin, nsubsmax, nconfigmax
  real(real64), dimension(:), allocatable :: e, f, s
  real(real64) :: t(ntempmax)
  real(real64) :: einf, sinf
  real(real64), dimension(:, :, :), allocatable :: data
  real(real64), allocatable :: avedata(:,:), avedatainf(:)
  real(real64), dimension(:, :, :), allocatable :: spec
  real(real64), dimension(npointsmax, ntempmax) :: avespec
  real(real64), dimension(:), allocatable :: xspec, avespecinf

  logical :: temperatures_exists, data_exists, ingc_exists, spectra_exists, booldata, boolspec
  real(real64) :: xormuvalue, x, xeq, mu, nx
  character(len=2) :: xormu
  character(len=11) :: filenameout
  integer :: kpos_gc, kpos2_gc
  character(len=11) :: filenameene
  character(len=200) :: ensemble_line
  character(len=9), dimension(:), allocatable :: filenamedat
  character(len=12), dimension(:), allocatable :: filenamespec
  integer :: nsubsread, npos, n_missing
  logical :: ene_ok
  integer, dimension(:, :), allocatable :: omega
  real(real64), dimension(:, :), allocatable :: ene, enemun, enemunrel
  integer, dimension(:), allocatable:: mm
!REAL (kind=8),DIMENSION(0:NENSEMBLESMAX,NCONFMAX,NTEMPMAX)  :: p
  real(real64), dimension(:, :, :), allocatable  :: p
  real(real64), dimension(0:nensemblesmax, ntempmax)  :: pn
  real(real64), dimension(0:nensemblesmax) :: qninf, winf
  real(real64) :: logqinf, logqa, logqb, finfa, finfb, finfm, shiftinf, zinf
  real(real64), dimension(:, :), allocatable :: pinf
  real(real64), parameter :: tolq = 1.0e-10_real64
  real(real64) lambda, v0, v1, bv, bm0, bm1, bb, vol, bm, voln, xn, eta
  real(real64), dimension(0:nensemblesmax)  :: evsc

  write (*, '(A)') "SOD (Site-Occupancy Disorder) version 0.93 - gcstatsod"
  write (*, *) " > Grand-canonical statistical analysis..."
  write (*, *) ""

  !Reading the TEMPERATURES files (checking first if it exists)

  inquire (file="TEMPERATURES", exist=temperatures_exists)

  if (temperatures_exists) then
    call load_temperatures()
  else
    write (*, *) " > TEMPERATURES file not found: analysis will be done at 300 K and 1000 K."
    ntt = 2
    t(1:ntt) = [300.0_real64, 1000.0_real64]
  end if

!Allocating arrays with tt as index
  allocate (e(1:ntt))
  allocate (f(1:ntt))
  allocate (s(1:ntt))

  !Reading the INGC input file

  inquire (file="INGC", exist=ingc_exists)
  if (ingc_exists) then
    write (*, *) " > INGC file found."
    open (unit=14, file="INGC")
  else
    write (*, *) "ERROR: INGC file does not exist, but it is needed for grand-canonical analysis."
    stop 1
  end if

  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !      Read the INGC file
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  read (14, *)
  read (14, *) nsubsmin, nsubsmax
  read (14, *)
  read (14, *) xormu, xormuvalue
  read (14, *)
  read (14, *) lambda
  if (lambda > 0) then
    read (14, *)
    read (14, *) v0, v1, bv
    read (14, *)
    read (14, *) bm0, bm1, bb
  end if
  close (14)

  if (xormu == "x ") then
    x = xormuvalue
  else
    mu = xormuvalue
  end if

  !Allocating arrays including nsubs as index
  allocate (filenamedat(0:nsubsmax))
  allocate (filenamespec(0:nsubsmax))
  allocate (mm(0:nsubsmax))
  ! Levels below nsubsmin are never read, so initialise: nconfigmax below
  ! takes maxval over the whole array and would otherwise size every other
  ! allocation from whatever happened to be in memory.
  mm = 0

  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !      Read the ENSEMBLE_xx files
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  do nsubs = nsubsmin, nsubsmax
    if (nsubs < 10) then
      write (filenameout, "(a10,I1)") "ENSEMBLE_0", nsubs
      open (unit=100 + nsubs, file=trim(filenameout), status='old')
    else
      write (filenameout, "(a9,I2)") "ENSEMBLE_", nsubs
      open (unit=100 + nsubs, file=trim(filenameout), status='old')
    end if
  end do

  do nsubs = nsubsmin, nsubsmax

    ! Read first non-blank line: v3 header "... ensemble ...: nic configurations"
    do
      read (100 + nsubs, '(a)') ensemble_line
      if (len_trim(ensemble_line) > 0) exit
    end do

    if (index(ensemble_line, 'configurations') == 0 .or. ensemble_line(1:1) == '#') then
      write (*, *) 'ERROR: ENSEMBLE_xx for nsubs =', nsubs, ' is not a version 3 ENSEMBLE.'
      write (*, *) '       Version 2 ENSEMBLE files are no longer supported;'
      write (*, *) '       regenerate the levels with sod_comb.sh. Aborting.'
      stop 1
    end if

    ! v3: first line is "... ensemble ...: nic configurations"
    kpos_gc  = index(ensemble_line, ':', back=.true.)
    kpos2_gc = index(ensemble_line, 'configurations')
    if (kpos_gc > 0 .and. kpos2_gc > kpos_gc) then
      read (ensemble_line(kpos_gc+1:kpos2_gc-1), *, iostat=iostatus) mm(nsubs)
      if (iostatus /= 0) then
        write (*, *) 'ERROR: could not parse ENSEMBLE_xx configuration count.'
        stop 1
      end if
    end if
    ! Read target line(s) and column-header comment; abort if multi-target
    nsubsread = -1
    npos = -1
    do
      read (100 + nsubs, '(a)', iostat=iostatus) ensemble_line
      if (iostatus /= 0) exit
      if (len_trim(ensemble_line) == 0) cycle
      if (ensemble_line(1:1) == '#') exit   ! column-header comment — file now at first data row
      if (index(ensemble_line, 'sites') > 0 .and. index(ensemble_line, '->') > 0) then
        if (nsubsread >= 0) then
          write (*, *) 'ERROR: grand-canonical analysis supports only single-site binary substitutions.'
          write (*, *) '       Multi-target ENSEMBLE detected. Aborting.'
          stop 1
        end if
        read (ensemble_line, *, iostat=iostatus) npos
        kpos_gc = index(ensemble_line, '->')
        read (ensemble_line(kpos_gc+2:), *, iostat=iostatus) nsubsread
      end if
    end do
    if (nsubsread /= nsubs) then
      write (*, *) 'ERROR: ENSEMBLE_xx nsubs mismatch or multi-nary substitution detected.'
      stop 1
    end if

    write (*, '(a, i4, a, i10)') "   - Level nsubs =", nsubs, ": ", mm(nsubs), " independent configurations"
  end do

  ! Only the levels actually read; mm is dimensioned from 0 but filled from
  ! nsubsmin, and an INGC that starts above 0 (examples/example05/test_gcstat
  ! starts at 10) left the rest undefined. The symptom was a multi-gigabyte
  ! allocation, intermittent because it depended on the contents of memory.
  nconfigmax = maxval(mm(nsubsmin:nsubsmax))

  !Allocating arrays including also m as index
  allocate (omega(0:nsubsmax, 1:nconfigmax))
  allocate (ene(0:nsubsmax, 1:nconfigmax))
  allocate (enemun(0:nsubsmax, 1:nconfigmax))
  allocate (enemunrel(0:nsubsmax, 1:nconfigmax))
  allocate (p(0:nsubsmax, 1:nconfigmax, 1:ntt))
  allocate (pinf(0:nsubsmax, 1:nconfigmax))

  do nsubs = nsubsmin, nsubsmax

    if (mm(nsubs) < 1) error stop 'Grand-canonical composition level has no configurations'
    do m = 1, mm(nsubs)
      read (100 + nsubs, *) auxm, omega(nsubs, m)
      if (omega(nsubs, m) < 1) error stop 'Grand-canonical degeneracies must be positive'
    end do
    close (100 + nsubs)

  end do

  if (npos < 1) error stop 'Grand-canonical substitution site count must be positive'
  if (xormu == "x ") then
    if (.not. ieee_is_finite(x) .or. x <= real(nsubsmin, real64)/npos .or. x >= real(nsubsmax, real64)/npos) then
      write (error_unit, '(a,g0,a,g0,a)') 'Error: x must be strictly between ', real(nsubsmin, real64)/npos, &
        ' and ', real(nsubsmax, real64)/npos, ' for the selected composition range.'
      stop 1
    end if
  end if

  !Reading ENERGIES_xx files

  do nsubs = nsubsmin, nsubsmax
    if (nsubs < 10) then
      write (filenameene, "(a10,I1)") "ENERGIES_0", nsubs
    else
      write (filenameene, "(a9,I2)") "ENERGIES_", nsubs
    end if
    call read_energies_file(trim(filenameene), mm(nsubs), ene(nsubs, :), ene_ok, n_missing)
    if (.not. ene_ok) then
      write (*, '(A,A)') "Error: could not open or read ", trim(filenameene)
      stop 1
    end if
    if (n_missing > 0) then
      write (*, '(A,I0,A,A)') "Error: missing energies for ", n_missing, &
        " configuration(s) in ", trim(filenameene)
      stop 1
    end if
  end do

  !Reading DATA_xx files

  do nsubs = nsubsmin, nsubsmax
    if (nsubs < 10) then
      write (filenamedat(nsubs), "(a6,I1)") "DATA_0", nsubs
    else
      write (filenamedat(nsubs), "(a5,I2)") "DATA_", nsubs
    end if
  end do

  data_exists = .true.
  do nsubs = nsubsmin, nsubsmax
    inquire (file=filenamedat(nsubs), exist=booldata)
    data_exists = (booldata .and. data_exists)
  end do

  if (data_exists) then
    write (*, *) " > DATA files found: averaging of observables will be performed."
    call load_observables()
  end if

  !Reading SPECTRA_xx files

  do nsubs = nsubsmin, nsubsmax
    if (nsubs < 10) then
      write (filenamespec(nsubs), "(a9,I1)") "SPECTRA_0", nsubs
    else
      write (filenamespec(nsubs), "(a8,I2)") "SPECTRA_", nsubs
    end if
  end do

  spectra_exists = .true.
  do nsubs = nsubsmin, nsubsmax
    inquire (file=filenamespec(nsubs), exist=boolspec)
    if (boolspec) then
      open (unit=400 + nsubs, file=trim(filenamespec(nsubs)), status='old')
      read (400 + nsubs, *) npoints
    end if
    spectra_exists = (boolspec .and. spectra_exists)
  end do

  if (spectra_exists) then
    write (*, *) " > SPECTRA files found: averaging of spectra will be performed."
    allocate (spec(0:nsubsmax, 1:nconfigmax, 1:npoints))
    allocate (xspec(1:npoints))
    do nsubs = nsubsmin, nsubsmax
      do m = 1, mm(nsubs)
        read (400 + nsubs, *) spec(nsubs, m, 1:npoints)
      end do
      close (400 + nsubs)
    end do
    open (unit=15, file="XSPEC")
    do point = 1, npoints
      read (15, *) xspec(point)
    end do
    maxspec = maxval(spec)
    close (15)
  end if
  write (*, *) ""

  !Opening output files
  open (unit=20, file="probabilities.dat")
  open (unit=21, file="thermodynamics.dat")
  write (*, *) " > Writing probabilities.dat and thermodynamics.dat..."
  if (data_exists) then
    open (unit=22, file="ave_data.dat")
  end if
  if (spectra_exists) then
    open (unit=23, file="ave_spectra.dat")
  end if

  !Starting to write thermodynamics.dat file
  write (21, *) "      T/K            E/eV            F/eV         S/(eV/K)"

  !Starting to write ave_data.dat file
  if (data_exists) then
    write (22, *) "       T    Average data"
  end if

  !Starting to write ave_spectra.dat file
  if (spectra_exists) then
!       WRITE(fmtemplist,'(a4,i1,a15)') "(a6,",Ntt,adjustl("(f13.1,2x),a12)")
!       write(23,fmtemplist) "x   ",     T(1:Ntt),"    Infinity"
!       FIX THIS
    write (23, *) "x   ", t(1:ntt)
  end if

  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !       This starts the loop over all temperature values
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  ! A common energy shift avoids losing small energy differences when
  ! evaluating the composition and the final Boltzmann distribution.
  energy_origin = ene(nsubsmin, 1)
  evsc = 0.0_real64
  if (xormu == "x " .and. lambda /= 0.0_real64) then
    vol = v0*(1 - x) + v1*x + bv*x*(1 - x)
    bm = (bm0*(1 - x) + bm1*x + bb*x*(1 - x))/eva3togpa
    do nsubs = nsubsmin, nsubsmax
      xn = real(nsubs, real64)/npos
      voln = v0*(1 - xn) + v1*xn + bv*xn*(1 - xn)
      eta = (vol/voln)**(2.0_real64/3.0_real64)
      evsc(nsubs) = (9.0_real64/8.0_real64)*vol*bm*(eta - 1.0_real64)**2
    end do
  end if

  do tt = 1, ntt
    write (*, '(a, f10.2, a)') " > Processing T =", t(tt), " K..."
    thermal_energy = kb*t(tt)
    if (thermal_energy == 0.0_real64) error stop 'TEMPERATURES entry is too small to form kT'

    if (xormu == "x ") call solve_fixed_composition(thermal_energy, x, mu)

    emin = huge(emin)
    do nsubs = nsubsmin, nsubsmax
      enemun(nsubs, :mm(nsubs)) = ene(nsubs, :mm(nsubs)) + evsc(nsubs) - nsubs*mu
      enemunrel(nsubs, :mm(nsubs)) = (ene(nsubs, :mm(nsubs)) - energy_origin) + evsc(nsubs) - nsubs*mu
      emin = min(emin, minval(enemunrel(nsubs, :mm(nsubs))))
    end do

    partition = 0.0_real64
    do nsubs = nsubsmin, nsubsmax
      do m = 1, mm(nsubs)
        p(nsubs, m, tt) = omega(nsubs, m)*exp(-(enemunrel(nsubs, m) - emin)/thermal_energy)
        partition = partition + p(nsubs, m, tt)
      end do
    end do

    xeq = 0.0_real64
    do nsubs = nsubsmin, nsubsmax
      p(nsubs, :mm(nsubs), tt) = p(nsubs, :mm(nsubs), tt)/partition
      xeq = xeq + (real(nsubs, real64)/npos)*sum(p(nsubs, :mm(nsubs), tt))
    end do

    if (xormu == "x ") then
      ! Check the composition of the actual probabilities that will be written.
      if (.not. ieee_is_finite(xeq) .or. abs(xeq - x) > composition_tol) call composition_failure(t(tt), x, xeq)
      write (*, '(a, f12.6, a)') "   - Converged mu =", mu, " eV"
    else
      x = xeq
    end if
    write (*, '(a, f12.6)') "   - Equilibrium composition x =", xeq

    write (20, *)
    write (20, *) "____________________________________________________________________________________________"
    write (20, *) "Temperature: T = ", t(tt), "K"
    write (20, *) "Chemical potential: mu = ", mu, "eV"
    write (20, *) "Composition: x = ", xeq
    write (20, *)

    write (20, *) " n      m omega(n,m)               E(n,m)            E-n*mu         prob(n,m,T)   prob(n,m,T)/omega"
    do nsubs = nsubsmin, nsubsmax
      pn(nsubs, tt) = 0.0
      do m = 1, mm(nsubs)
        write (20, 101) nsubs, m, omega(nsubs, m), ene(nsubs, m), enemun(nsubs, m), p(nsubs, m, tt), p(nsubs, m, tt)/omega(nsubs, m)
! e12.6 gave six significant figures, which is not enough to average with:
! a grand-canonical run spans every level in the nsubs range, so the row
! count is in the tens of thousands and the truncation no longer cancels.
! sod2cif reads these as the ensemble weights rather than recomputing them.
! The e3 forces Fortran to keep the 'E' of a three-digit exponent, which it
! otherwise drops, writing 5.6E-303 as an unreadable 5.6-303.
101     format(i3, 1x, i6, 1x, i8, 5x, 2(4x, f14.5), 2(4x, es16.8e3))
        pn(nsubs, tt) = pn(nsubs, tt) + p(nsubs, m, tt)
      end do
    end do

    write (20, *) "------------------------------"
    write (20, *) " n      Cumulative prob(n,T) "
    do nsubs = nsubsmin, nsubsmax
      write (20, 102) nsubs, pn(nsubs, tt)
102   format(i6, 5x, es16.8e3)
    end do
    write (20, *) "------------------------------"

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!      Calculate the energy (E), free energy (F), entropy (S)
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

    e(tt) = 0.0
    s(tt) = 0.0

    do nsubs = nsubsmin, nsubsmax
      do m = 1, mm(nsubs)
        e(tt) = e(tt) + ene(nsubs, m)*p(nsubs, m, tt)
        if (p(nsubs, m, tt) > 0.0_real64) then
          s(tt) = s(tt) - kb*p(nsubs, m, tt)*(log(p(nsubs, m, tt)) - log(real(omega(nsubs, m), real64)))
        end if
      end do
    end do

    f(tt) = e(tt) - t(tt)*s(tt)
    if (.not. all(ieee_is_finite([e(tt), f(tt), s(tt), mu, xeq]))) then
      write (error_unit, '(a,g0,a)') 'Error: non-finite grand-canonical result at ', t(tt), ' K.'
      stop 1
    end if

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!      Calculate the average data
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

    if (data_exists) then

      avedata(1:ncol, tt) = 0.0

      do col = 1, ncol
        do nsubs = nsubsmin, nsubsmax
          do m = 1, mm(nsubs)
            avedata(col, tt) = avedata(col, tt) + data(nsubs, m, col)*p(nsubs, m, tt)
          end do
        end do
      end do

    end if

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!      Calculate the average spectra
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

    if (spectra_exists) then

      avespec(1:npoints, tt) = 0.0

      do point = 1, npoints
        do nsubs = nsubsmin, nsubsmax
          do m = 1, mm(nsubs)
            avespec(point, tt) = avespec(point, tt) + spec(nsubs, m, point)*p(nsubs, m, tt)
          end do
        end do
        if (avespec(point, tt)/maxspec < tolminspec) then
          avespec(point, tt) = 0.0
        end if
      end do

    end if

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!          Write thermodynamic information for each temperature T
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

    write (21, 200) t(tt), e(tt), f(tt), s(tt)
200 format(f10.1, 2x, 2(f14.4, 2x), e12.6)

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!       Writing ave_data for each temperature
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

    if (data_exists) then
      write (22, 201) t(tt), avedata(1:ncol, tt)
201   format(f10.1, 2x, *(f10.4, 2x))
    end if

    !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
    !       This ends the loop over all temperature values
    !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  end do

  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !      Calculate the limit of full disorder
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !
  !      The same polynomial as at every finite temperature, with the Boltzmann
  !      factors set to one -- which is what T -> infinity means.  The
  !      coefficients are then the level degeneracies alone,
  !
  !         sum_n (n/npos - x) * omega_tot(n) * q**n = 0,    q = exp(mu/kT)
  !
  !      and p(n,m) = omega(n,m) q**n / Z.  Exact for any range, and every
  !      weight positive by construction: the coefficients change sign once, so
  !      the polynomial has exactly one positive root.
  !
  !      Before 0.93 this was a linear renormalisation of the binomial,
  !      p = (alpha + beta*n) * C(npos,n) x**n (1-x)**(npos-n), with alpha and
  !      beta matching its zeroth and first moments over the range.  That is
  !      exact for the full range -- where the answer is the binomial itself and
  !      this solve returns q = x/(1-x) -- but for a truncated range it is the
  !      linearisation of the solution above, and alpha + beta*n crosses zero:
  !      range 12..16 at x = 0.80 gave p(16) = -0.00936, a negative probability
  !      that still satisfied both moment conditions, which is why nothing
  !      caught it.  src/momenta.f90 held the six moment functions and is gone.
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  do nsubs = nsubsmin, nsubsmax
    qninf(nsubs) = 0.0
    do m = 1, mm(nsubs)
      qninf(nsubs) = qninf(nsubs) + real(omega(nsubs, m), real64)
    end do
  end do

  if (xormu == "mu") then

    ! At fixed mu, q = exp(mu/kT) -> 1 as T -> infinity: the weights are the
    ! degeneracies over the range and mu has stopped mattering.  Nothing to
    ! solve, and the composition is whatever the degeneracies imply.
    logqinf = 0.0

  else

    ! Bisection in log(q) rather than q: the function is monotone in it, the
    ! bracket is symmetric, and a wide bracket cannot overflow because only the
    ! sign of the polynomial matters and its largest term is factored out.
    logqa = -60.0
    logqb = 60.0
    finfa = polyinf(logqa)
    finfb = polyinf(logqb)
    if (finfa*finfb > 0.0) then
      write (*, *)
      write (error_unit, '(a)') " Error: no ideal-disorder solution for this x."
      write (error_unit, '(a, f10.6, a, i0, a, i0, a)') "        x =", x, &
        " is not strictly inside the range nsubs = ", nsubsmin, " to ", nsubsmax, "."
      write (error_unit, '(a)') "        As T -> infinity the mean substitution count can only"
      write (error_unit, '(a)') "        reach the ends of the range in the limits q -> 0 and"
      write (error_unit, '(a)') "        q -> infinity, so an x on or outside the boundary has no"
      write (error_unit, '(a)') "        solution. Widen the range in INGC, or ask for an x inside it."
      stop 1
    end if
    do nbis = 1, nbismax
      logqinf = (logqa + logqb)/2
      finfm = polyinf(logqinf)
      if (finfm*finfa > 0.0) then
        logqa = logqinf
        finfa = finfm
      else
        logqb = logqinf
      end if
      if (abs(logqb - logqa) < tolq) exit
    end do
    logqinf = (logqa + logqb)/2
    write (*, '(a, es16.8e3)') "   - Ideal-disorder q = exp(mu/kT) =", exp(logqinf)

  end if

  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !      Calculate probabilities and equilibrium concentration
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !      The largest q**n is factored out before the sum, so a q far from 1 --
  !      which a strongly truncated range needs -- cannot overflow.
  shiftinf = max(nsubsmin*logqinf, nsubsmax*logqinf)
  zinf = 0.0
  do nsubs = nsubsmin, nsubsmax
    winf(nsubs) = exp(nsubs*logqinf - shiftinf)
    zinf = zinf + qninf(nsubs)*winf(nsubs)
  end do

  nx = 0.0
  do nsubs = nsubsmin, nsubsmax
    do m = 1, mm(nsubs)
      pinf(nsubs, m) = omega(nsubs, m)*winf(nsubs)/zinf
      nx = nx + nsubs*pinf(nsubs, m)
    end do
  end do

  xeq = nx/npos

  write (*, *) " > Processing T = infinity (ideal disorder limit)..."
  write (*, '(a, f12.6)') "   - Composition x =", xeq

  if (xormu == "mu") then
    x = xeq
  end if

  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !          Write probabilities in the limit of infinite temperature
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  write (20, *)
  write (20, *) "____________________________________________________________________________________________"
  write (20, *) "Ideal disorder limit"
  write (20, *) "Composition: x = ", xeq
  write (20, *) " n      m omega(n,m)               E(n,m)                         prob(n,m,T)   prob(n,m,T)/omega"
  do nsubs = nsubsmin, nsubsmax
    do m = 1, mm(nsubs)
      write (20, 103) nsubs, m, omega(nsubs, m), ene(nsubs, m), pinf(nsubs, m), pinf(nsubs, m)/omega(nsubs, m)
103   format(i3, 1x, i6, 1x, i8, 5x, 4x, f14.5, 16x, 2(4x, es16.8e3))
    end do
  end do

  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !          Calculate and write results in the limit of infinite temperature
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  einf = 0.0
  do nsubs = nsubsmin, nsubsmax
    do m = 1, mm(nsubs)
      einf = einf + ene(nsubs, m)*pinf(nsubs, m)
    end do
  end do

  !      From the distribution, exactly as every finite-temperature row is
  !      computed.  The closed form -kb*(x ln x + (1-x) ln(1-x))*npos that stood
  !      here is the entropy of the *untruncated* binomial: it cannot see a
  !      restricted range, and for range 12..16 at x = 0.80 it read 0.689942e-3
  !      eV/K where the distribution gives 0.000657 -- truncation removes
  !      configurations, so it has to lower the entropy.
  sinf = 0.0
  do nsubs = nsubsmin, nsubsmax
    do m = 1, mm(nsubs)
      if (pinf(nsubs, m) > 0.0) then
        sinf = sinf - kb*pinf(nsubs, m)*(log(pinf(nsubs, m)) - log(real(omega(nsubs, m), real64)))
      end if
    end do
  end do

  ! Write thermodynamics.dat
  if (.not. all(ieee_is_finite([einf, sinf]))) error stop 'Non-finite grand-canonical ideal-disorder result'
  write (21, 300) "Infinite", einf, " - ", sinf
300 format(a10, 2x, f14.4, 8x, a3, 7x, e12.6)

  ! Calculate and write avedatainf
  if (data_exists) then
    avedatainf(1:ncol) = 0.0
    do col = 1, ncol
      do nsubs = nsubsmin, nsubsmax
        do m = 1, mm(nsubs)
          avedatainf(col) = avedatainf(col) + data(nsubs, m, col)*pinf(nsubs, m)
        end do
      end do
    end do
    write (22, 301) adjustr("Infinite"), avedatainf(1:ncol)
301 format(a10, 2x, *(f10.4, 2x))
  end if

  ! Calculate avespecinf
  if (spectra_exists) then
    allocate (avespecinf(1:npoints))
    avespecinf(1:npoints) = 0.0
    do point = 1, npoints
      do nsubs = nsubsmin, nsubsmax
        do m = 1, mm(nsubs)
          avespecinf(point) = avespecinf(point) + spec(nsubs, m, point)*pinf(nsubs, m)
        end do
      end do
      if (avespecinf(point)/maxspec < tolminspec) then
        avespecinf(point) = 0.0
      end if
    end do
  end if

  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !       Writing ave_spectra for all temperatures
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  if (spectra_exists) then
    do point = 1, npoints
      write (23, 302) xspec(point), avespec(point, 1:ntt), avespecinf(point)
302   format(1(f10.3, 2x), 8(e12.6, 2x))
    end do
  end if

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  close (20)
  close (21)
  if (data_exists) close (22)
  if (spectra_exists) close (23)

  write (*, *) ""
  write (*, *) " > Grand-canonical analysis completed."
  write (*, *) ""

contains

  subroutine solve_fixed_composition(kt, target, chemical_potential)
    real(real64), intent(in) :: kt, target
    real(real64), intent(out) :: chemical_potential
    real(real64) :: free_energy(nsubsmin:nsubsmax), potential(nsubsmin:nsubsmax)
    real(real64) :: weight(nsubsmin:nsubsmax), fractions(nsubsmin:nsubsmax)
    real(real64) :: minimum, lower, upper, actual
    integer :: level, iteration

    ! Group the Boltzmann weights by composition in energy units. Subtracting
    ! each level's minimum keeps its internal partition sum finite at low T.
    do level = nsubsmin, nsubsmax
      minimum = minval(ene(level, :mm(level)))
      free_energy(level) = (minimum - energy_origin) + evsc(level) - kt*log( &
        sum(omega(level, :mm(level))*exp(-(ene(level, :mm(level)) - minimum)/kt)))
      fractions(level) = real(level, real64)/npos
    end do

    ! Adjacent levels exchange stability at their free-energy differences.
    ! Beyond the extremes of those differences, each step away from the
    ! favoured endpoint costs at least 64 kT.
    potential(nsubsmin+1:) = free_energy(nsubsmin+1:) - free_energy(:nsubsmax-1)
    lower = minval(potential(nsubsmin+1:)) - 64*kt
    upper = maxval(potential(nsubsmin+1:)) + 64*kt

    do iteration = 1, nbismax
      chemical_potential = 0.5_real64*lower + 0.5_real64*upper
      do level = nsubsmin, nsubsmax
        potential(level) = free_energy(level) - level*chemical_potential
      end do
      weight = exp(-(potential - minval(potential))/kt)
      actual = sum(fractions*weight)/sum(weight)
      if (.not. ieee_is_finite(actual)) exit
      if (abs(actual - target) <= composition_tol/10) return
      if (chemical_potential == lower .or. chemical_potential == upper) exit
      if (actual < target) then
        lower = chemical_potential
      else
        upper = chemical_potential
      end if
    end do
    call composition_failure(t(tt), target, actual)
  end subroutine solve_fixed_composition

  subroutine composition_failure(temperature, target, actual)
    real(real64), intent(in) :: temperature, target, actual

    write (error_unit, '(a,g0,a,g0,a,g0)') 'Error: could not match the requested composition at ', &
      temperature, ' K. Requested x = ', target, ', calculated x = ', actual
    stop 1
  end subroutine composition_failure

  subroutine load_temperatures()
    integer :: unit, ios, line_number
    character(:), allocatable :: line
    real(real64) :: value

    write (*, *) ' > TEMPERATURES file found.'
    open (newunit=unit, file='TEMPERATURES', status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'Could not open TEMPERATURES'
    ntt = 0
    line_number = 0
    do
      call read_record(unit, line, ios)
      if (ios == iostat_end) exit
      line_number = line_number + 1
      if (ios /= 0) error stop 'Could not read TEMPERATURES'
      if (len(line) == 0) cycle
      value = 0.0_real64
      read (line, *, iostat=ios) value
      if (ios /= 0 .or. verify(line, '+-0123456789.eEdD') /= 0 .or. &
          .not. ieee_is_finite(value) .or. value <= 0.0_real64) then
        write (error_unit, '(a,i0,a)') 'Error: TEMPERATURES line ', line_number, &
          ' must contain one finite, strictly positive temperature in K.'
        stop 1
      end if
      if (ntt == size(t)) then
        write (error_unit, '(a,i0,a)') 'Error: TEMPERATURES supports at most ', size(t), ' entries.'
        stop 1
      end if
      ntt = ntt + 1
      t(ntt) = value
    end do
    close (unit)
    if (ntt == 0) error stop 'TEMPERATURES contains no temperatures'
  end subroutine load_temperatures

  subroutine load_observables()
    integer :: level, config, units(nsubsmin:nsubsmax), width, ios
    character(:), allocatable :: path, line
    real(real64), allocatable :: values(:)

    do level = nsubsmin, nsubsmax
      path = trim(filenamedat(level))
      open (newunit=units(level), file=path, status='old', action='read', iostat=ios)
      if (ios /= 0) error stop 'Could not open '//path
      call read_record(units(level), line, ios)
      if (ios /= 0 .or. verify(line, '+0123456789') /= 0) error stop 'Invalid column count in '//path
      read (line, *, iostat=ios) width
      if (ios /= 0) error stop 'Invalid column count in '//path
      if (width < 1) error stop 'Invalid column count in '//path
      if (level == nsubsmin) ncol = width
      if (width /= ncol) then
        write (error_unit, '(a,i0,a,i0)') 'Error: '//path//' declares ', width, ' columns. Expected ', ncol
        stop 1
      end if
    end do

    allocate (data(0:nsubsmax, 1:nconfigmax, 1:ncol), avedata(ncol, ntt), avedatainf(ncol), values(ncol+1))
    do level = nsubsmin, nsubsmax
      path = trim(filenamedat(level))
      do config = 1, mm(level)
        call read_record(units(level), line, ios)
        if (ios /= 0) error stop 'Missing or unreadable configuration row in '//path
        values = ieee_value(0.0_real64, ieee_quiet_nan)
        ! Read one extra slot. Exactly ncol finite values exhaust the internal
        ! record while leaving that slot unfilled. The read cannot cross rows.
        read (line, *, iostat=ios) values
        if (ios /= iostat_end .or. .not. all(ieee_is_finite(values(:ncol)))) then
          write (error_unit, '(a,i0,a,i0,a)') 'Error: '//path//' configuration ', config, &
            ' must contain exactly ', ncol, ' finite values.'
          stop 1
        end if
        data(level, config, :) = values(:ncol)
      end do
      do
        call read_record(units(level), line, ios)
        if (ios == iostat_end) exit
        if (ios /= 0 .or. len(line) /= 0) error stop 'Unexpected data after the configuration rows in '//path
      end do
      close (units(level))
    end do
  end subroutine load_observables

  subroutine read_record(unit, line, ios)
    integer, intent(in) :: unit
    character(:), allocatable, intent(out) :: line
    integer, intent(out) :: ios
    character(256) :: chunk
    integer :: count, comment, i

    line = ''
    do
      read (unit, '(a)', advance='no', size=count, iostat=ios) chunk
      line = line // chunk(:count)
      if (ios /= 0) exit
    end do
    if (ios /= iostat_eor) return
    ios = 0
    comment = index(line, '!')
    if (comment > 0) line = line(:comment-1)
    do i = 1, len(line)
      if (line(i:i) == achar(9)) line(i:i) = ' '
    end do
    line = trim(adjustl(line))
  end subroutine read_record

  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  !      The ideal-disorder polynomial, sum_n (n/npos - x) omega_tot(n) q**n,
  !      evaluated at q = exp(logq) with its largest term factored out.
  !
  !      Scaled because the bisection brackets log(q) over +/-60: the value
  !      would overflow long before the root is found, and only its sign is
  !      used.  Dividing every term by the same positive constant cannot change
  !      that sign.
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  real(real64) function polyinf(logq)
    real(real64), intent(in) :: logq
    real(real64) :: shift
    integer :: n

    shift = max(nsubsmin*logq, nsubsmax*logq)
    polyinf = 0.0
    do n = nsubsmin, nsubsmax
      polyinf = polyinf + (real(n, real64)/real(npos, real64) - x)* &
                qninf(n)*exp(n*logq - shift)
    end do
  end function polyinf

end
