!*******************************************************************************
!    Copyright (c) 2022 Ricardo Grau-Crespo and co-authors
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
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
!    GNU General Public License for more details.
!
!    You should have received a copy of the GNU General Public License
!    along with SOD. If not, see <http://www.gnu.org/licenses/>.
!*******************************************************************************
! Symmetry analysis for a SOD project, independent of configuration enumeration.
program symsod
  use iso_fortran_env, only: real64
  use insod_reader, only: insod_t, read_insod
  use burnside, only: orbit_count
  implicit none

  integer, parameter :: nspmax = 10, natmax = 10000, nopmax = 10000
  integer, parameter :: ntargetmax = 5, nkmax = 5
  real(real64), parameter :: tol0 = 0.001_real64
  integer :: i, j, t, ina, inb, inc, ierr, op1, nop1, op, nop, op1new, nop1new
  integer :: sp, nsp, cumnatsp, ntarget, sptarget(ntargetmax)
  integer :: nk(ntargetmax), nsubs_t(ntargetmax, nkmax), npos_t(ntargetmax)
  integer :: atini_t(ntargetmax), atfin_t(ntargetmax), npos_max, t_A
  integer :: at0, nat0, at1, nat1, nat1r, at, nat, at1r, at1i, attmp, att, atsp
  integer :: na, nb, nc, nsubs_min, nsubs_max, atini, atfin, pos, npos
  integer :: op1good(nopmax), spat0(natmax), spat1(natmax), spat1r(natmax)
  integer :: natsp0(nspmax), natsp1(nspmax), natsp(nspmax)
  real(real64) :: mgroup1(nopmax, 3, 3), mgroup1new(nopmax, 3, 3)
  real(real64) :: vgroup1(nopmax, 3), vgroup1new(nopmax, 3)
  real(real64), allocatable :: mgroup(:, :, :), vgroup(:, :), coords(:, :), vt(:, :)
  real(real64) :: coords0(natmax, 3), coords1(natmax, 3), coords1r(natmax, 3)
  real(real64) :: coordstemp(3), a1, b1, c1, alpha, beta, gamma, a, b, c, prod
  real(real64), external :: cc
  integer, allocatable :: fulleqmatrix(:, :), eqmt(:, :, :), spat(:)
  character(len=3) :: symbol(nspmax)
  type(insod_t) :: insod
  logical :: found

  open(unit=12, file='SGO', status='old', action='read', iostat=ierr)
  if (ierr /= 0) then
    write(*, '(a)') 'Error: SGO file not found.'
    stop 1
  end if
  call read_sgo()
  close(12)
  call read_insod('INSOD', insod)
  a1 = insod%a1; b1 = insod%b1; c1 = insod%c1
  alpha = insod%alpha; beta = insod%beta; gamma = insod%gamma
  nsp = insod%nsp
  symbol(1:nsp) = insod%symbol
  natsp0(1:nsp) = insod%natsp0
  nat0 = insod%nat0
  if (nat0 > natmax) then
    write(*, '(a,i0,a,i0)') 'Error: nat0 = ', nat0, ' exceeds natmax = ', natmax
    stop 1
  end if
  coords0(1:nat0, 1:3) = insod%coords0
  na = insod%na; nb = insod%nb; nc = insod%nc
  ntarget = insod%ntarget
  sptarget(1:ntarget) = insod%sptarget(1:ntarget)
  nk(1:ntarget) = insod%nk(1:ntarget)
  nsubs_t = insod%nsubs_t
  nsubs_min = insod%nsubs_min
  nsubs_max = insod%nsubs_max

  write(*, '(a)') 'SOD (Site-Occupancy Disorder) version 0.93 - symsod'
  call build_supercell()
  do t = 1, ntarget
    npos_t(t) = natsp(sptarget(t))
  end do
  call validate_counts()
  open(unit=26, file='EQMATRIX', status='replace')
  open(unit=31, file='supercell.cif', status='replace')
  open(unit=46, file='OPERATORS', status='replace')
  call write_supercell_cif()
  call build_symmetry()
  call write_orbit_counts()
  write(*, '(a)') ' > Symmetry files written.'
contains
  ! Read unit-cell symmetry operators from SGO file (unit 12).
  ! ---------------------------------------------------------------------------
  subroutine read_sgo()
    read (12, *)
    read (12, *) op1
    do while (op1 > 0)
      do i = 1, 3
        read (12, *) (mgroup1(op1, i, j), j=1, 3), vgroup1(op1, i)
      end do
      nop1 = op1
      read (12, *) op1
    end do
  end subroutine read_sgo

  ! ---------------------------------------------------------------------------
  ! Build the supercell: spat0 array, redundant UC, dedup UC, filter symmetry
  ! operators for non-cubic expansion, translation vectors, supercell coords.
  ! ---------------------------------------------------------------------------
  subroutine build_supercell()
    write (*, *) ""
    write (*, *) "Generating the supercell..."
    write (*, *) ""

    do at0 = 1, natsp0(1)
      spat0(at0) = 1
      cumnatsp = natsp0(1)
    end do
    do sp = 2, nsp
      do at0 = cumnatsp + 1, cumnatsp + natsp0(sp)
        spat0(at0) = sp
      end do
      cumnatsp = cumnatsp + natsp0(sp)
    end do

    at1r = 0
    do at0 = 1, nat0
      do op1 = 1, nop1
        at1r = at1r + 1
        coords1r(at1r, 1:3) = matmul(mgroup1(op1, 1:3, 1:3), coords0(at0, 1:3)) + vgroup1(op1, 1:3)
        coords1r(at1r, 1) = cc(coords1r(at1r, 1))
        coords1r(at1r, 2) = cc(coords1r(at1r, 2))
        coords1r(at1r, 3) = cc(coords1r(at1r, 3))
        spat1r(at1r) = spat0(at0)
      end do
    end do
    nat1r = at1r

    coords1(1, :) = coords1r(1, :)
    at1r = 1
    at1 = 1
    coords1(1, :) = coords1r(1, :)
    spat1(1) = spat1r(1)
    do at1r = 2, nat1r
      found = .false.
      do at1i = 1, at1
        prod = dot_product(coords1r(at1r, :) - coords1(at1i, :), &
                           coords1r(at1r, :) - coords1(at1i, :))
        if (prod <= tol0) found = .true.
      end do
      if (.not. found) then
        at1 = at1 + 1
        coords1(at1, :) = coords1r(at1r, :)
        spat1(at1) = spat1r(at1r)
      end if
    end do
    nat1 = at1

    do sp = 1, nsp
      natsp1(sp) = 0
    end do
    do at1 = 1, nat1
      natsp1(spat1(at1)) = natsp1(spat1(at1)) + 1
    end do
    natsp(:) = na*nb*nc*natsp1(:)

    allocate (vt(na*nb*nc, 3))
    t = 0
    do ina = 0, na - 1
      do inb = 0, nb - 1
        do inc = 0, nc - 1
          t = t + 1
          vt(t, 1) = real(ina)/real(na)
          vt(t, 2) = real(inb)/real(nb)
          vt(t, 3) = real(inc)/real(nc)
        end do
      end do
    end do

    do op1 = 1, nop1
      op1good(op1) = 1
    end do

    if (.not. (na == nb .and. na == nc)) then
      if (na == nb) then
        do op1 = 1, nop1
          do i = 1, 3
            if ((mgroup1(op1, 1, 3) /= 0) .or. (mgroup1(op1, 3, 1) /= 0) .or. &
                (mgroup1(op1, 2, 3) /= 0) .or. (mgroup1(op1, 3, 2) /= 0)) then
              op1good(op1) = 0
            end if
          end do
        end do
      else
        if (na == nc) then
          do op1 = 1, nop1
            do i = 1, 3
              if ((mgroup1(op1, 1, 2) /= 0) .or. (mgroup1(op1, 2, 1) /= 0) .or. &
                  (mgroup1(op1, 3, 2) /= 0) .or. (mgroup1(op1, 2, 3) /= 0)) then
                op1good(op1) = 0
              end if
            end do
          end do
        end if
        if (nb == nc) then
          do op1 = 1, nop1
            do i = 1, 3
              if ((mgroup1(op1, 2, 1) /= 0) .or. (mgroup1(op1, 1, 2) /= 0) .or. &
                  (mgroup1(op1, 3, 1) /= 0) .or. (mgroup1(op1, 1, 3) /= 0)) then
                op1good(op1) = 0
              end if
            end do
          end do
        end if
        if ((nb /= nc) .and. (na /= nc)) then
          do op1 = 1, nop1
            do i = 1, 3
              if ((mgroup1(op1, 2, 1) /= 0) .or. (mgroup1(op1, 1, 2) /= 0) .or. &
                  (mgroup1(op1, 3, 1) /= 0) .or. (mgroup1(op1, 1, 3) /= 0) .or. &
                  (mgroup1(op1, 3, 2) /= 0) .or. (mgroup1(op1, 2, 3) /= 0)) then
                op1good(op1) = 0
              end if
            end do
          end do
        end if
      end if
    end if

    op1new = 0
    do op1 = 1, nop1
      if (op1good(op1) == 1) then
        op1new = op1new + 1
        mgroup1new(op1new, :, :) = mgroup1(op1, :, :)
        vgroup1new(op1new, :) = vgroup1(op1, :)
      end if
    end do
    nop1new = op1new

    nop1 = nop1new
    do op1 = 1, nop1
      mgroup1(op1, :, :) = mgroup1new(op1, :, :)
      vgroup1(op1, :) = vgroup1new(op1, :)
    end do

    a = na*a1
    b = nb*b1
    c = nc*c1

    nat = nat1 * na * nb * nc
    allocate (coords(nat, 3))
    allocate (spat(nat))
    at = 0
    do at1 = 1, nat1
      do t = 1, na*nb*nc
        at = at + 1
        coords(at, 1) = vt(t, 1) + coords1(at1, 1)/na
        coords(at, 2) = vt(t, 2) + coords1(at1, 2)/nb
        coords(at, 3) = vt(t, 3) + coords1(at1, 3)/nc
        spat(at) = spat1(at1)
      end do
    end do
  end subroutine build_supercell

  ! ---------------------------------------------------------------------------
  ! Write supercell.cif with P1 symmetry to unit 31.
  ! ---------------------------------------------------------------------------
  subroutine write_supercell_cif()
    write (31, '(a)') "data_supercell"
    write (31, '(a)') " "
    write (31, '(a, f12.6)') "_cell_length_a     ", a
    write (31, '(a, f12.6)') "_cell_length_b     ", b
    write (31, '(a, f12.6)') "_cell_length_c     ", c
    write (31, '(a, f12.6)') "_cell_angle_alpha  ", alpha
    write (31, '(a, f12.6)') "_cell_angle_beta   ", beta
    write (31, '(a, f12.6)') "_cell_angle_gamma  ", gamma
    write (31, '(a)') " "
    write (31, '(a)') "_symmetry_space_group_name_H-M  'P 1'"
    write (31, '(a)') "_symmetry_Int_Tables_number      1"
    write (31, '(a)') " "
    write (31, '(a)') "loop_"
    write (31, '(a)') "_symmetry_equiv_pos_as_xyz"
    write (31, '(a)') "'x, y, z'"
    write (31, '(a)') " "
    write (31, '(a)') "loop_"
    write (31, '(a)') "_atom_site_label"
    write (31, '(a)') "_atom_site_type_symbol"
    write (31, '(a)') "_atom_site_fract_x"
    write (31, '(a)') "_atom_site_fract_y"
    write (31, '(a)') "_atom_site_fract_z"
    atsp = 0
    do at = 1, nat
      if (at == 1) then
        atsp = 0
      else if (spat(at) /= spat(at - 1)) then
        atsp = 0
      end if
      atsp = atsp + 1
      write (31, '(a, i0, 2x, a, 3(2x, f11.7))') trim(symbol(spat(at))), atsp, &
            trim(symbol(spat(at))), coords(at, 1), coords(at, 2), coords(at, 3)
    end do
  end subroutine write_supercell_cif

  ! ---------------------------------------------------------------------------
  ! Compute supercell symmetry operators (→ OPERATORS unit 46), build the
  ! full equivalence matrix, derive per-target eqmt (→ EQMATRIX unit 26),
  ! and set atini_t/atfin_t/npos_t/atini/atfin/npos for all target species.
  ! ---------------------------------------------------------------------------
  subroutine build_symmetry()
    nop = nop1 * na * nb * nc
    allocate (mgroup(nop, 3, 3))
    allocate (vgroup(nop, 3))
    op = 0
    do op1 = 1, nop1
      do t = 1, na*nb*nc
        op = op + 1
        mgroup(op, :, :) = mgroup1(op1, :, :)
        vgroup(op, 1) = vgroup1(op1, 1)/na + vt(t, 1)
        vgroup(op, 2) = vgroup1(op1, 2)/nb + vt(t, 2)
        vgroup(op, 3) = vgroup1(op1, 3)/nc + vt(t, 3)
      end do
    end do

    allocate (fulleqmatrix(1:nop, 1:nat), stat=ierr)
    if (ierr /= 0) then
      write (*, *) "Error: problem too large for SOD - insufficient memory (fulleqmatrix)"
      stop 1
    end if

    write (46, *) nop
    do op = 1, nop
      write (46, *) "Operator number ", op
      do i = 1, 3
        write (46, *) mgroup(op, i, 1:3), vgroup(op, i)
      end do
    end do

    write (*, *) " > Composition of the parent supercell:"
    do sp = 1, nsp
      write (*, '(a, a, i10)') "    - ", symbol(sp), natsp(sp)
    end do
    write (*, *) ""
    write (*, '(a, i10)') " > Number of symmetry operators in the supercell: ", nop
    write (*, *) ""

    coordstemp(:) = matmul(mgroup(1, :, :), coords(1, :)) + vgroup(1, :)

    do op = 1, nop
      do at = 1, nat
        coordstemp(:) = matmul(mgroup(op, :, :), coords(at, :)) + vgroup(op, :)
        coordstemp(1) = cc(coordstemp(1))
        coordstemp(2) = cc(coordstemp(2))
        coordstemp(3) = cc(coordstemp(3))
        found = .false.
        attmp = 0
        do while ((.not. found) .and. (attmp < nat))
          attmp = attmp + 1
          if ((abs(coordstemp(1) - coords(attmp, 1)) < tol0) .and. &
              (abs(coordstemp(2) - coords(attmp, 2)) < tol0) .and. &
              (abs(coordstemp(3) - coords(attmp, 3)) < tol0)) &
            found = .true.
        end do
        if ((attmp == nat) .and. (.not. found)) then
          write (*, *) "Error!!! Operator", &
            op, "applied on atom", at, "does not produce another atom in the list!!!"
          attmp = 0
        end if
        fulleqmatrix(op, at) = attmp
      end do
    end do

    do t_A = 1, ntarget
      atini_t(t_A) = 1
      do sp = 1, sptarget(t_A) - 1
        atini_t(t_A) = atini_t(t_A) + natsp(sp)
      end do
      atfin_t(t_A) = atini_t(t_A) + natsp(sptarget(t_A)) - 1
      npos_t(t_A) = natsp(sptarget(t_A))
    end do

    atini = atini_t(1)
    atfin = atfin_t(1)
    npos  = npos_t(1)

    npos_max = maxval(npos_t(1:ntarget))
    allocate (eqmt(1:ntarget, 1:npos_max, 1:nop), stat=ierr)
    if (ierr /= 0) then
      write (*, *) "Error: problem too large for SOD - insufficient memory (eqmt)"
      stop 1
    end if
    do t = 1, ntarget
      do op = 1, nop
        att = 0
        do at = atini_t(t), atfin_t(t)
          att = att + 1
          eqmt(t, att, op) = fulleqmatrix(op, at) - atini_t(t) + 1
        end do
      end do
      write (26, *) nop, npos_t(t)
      do op = 1, nop
        write (26, *) (eqmt(t, pos, op), pos=1, npos_t(t))
      end do
    end do

    deallocate (fulleqmatrix)
    flush (26)
    flush (31)
    flush (46)
    close (26)
    close (31)
    close (46)
  end subroutine build_symmetry

  subroutine validate_counts()
    integer :: q
    do q = 1, ntarget
      if (ntarget == 1 .and. nk(1) == 1) then
        if (nsubs_min > npos_t(1) .or. nsubs_max > npos_t(1)) then
          write(*, '(a)') 'Error: nsubs_max exceeds number of available sites.'
          stop 1
        end if
      else if (sum(nsubs_t(q, 1:nk(q))) > npos_t(q)) then
        write(*, '(a,i0)') 'Error: total substitutions exceed available sites on target ', q
        stop 1
      end if
    end do
  end subroutine validate_counts

  subroutine write_orbit_counts()
    integer :: iu, level, q, species, composition(ntargetmax, nkmax)
    character(len=120) :: level_name
    character(len=16) :: part
    character(len=:), allocatable :: count_text
    open(newunit=iu, file='OUTSYM', status='replace', action='write')
    write(iu, '(a,i0)') '# Supercell symmetry operators: ', nop
    write(iu, '(a)') '# Level  Symmetry-independent configurations (Burnside)'
    do level = nsubs_min, nsubs_max
      composition = nsubs_t
      if (ntarget == 1 .and. nk(1) == 1) composition(1, 1) = level
      level_name = 'n'
      do q = 1, ntarget
        do species = 1, nk(q)
          if (q > 1 .or. species > 1) level_name = trim(level_name)//'_'
          write(part, '(i0)') composition(q, species)
          level_name = trim(level_name)//repeat('0', max(0, max(2, len_trim(decimal_int(npos_max))) &
            - len_trim(part)))//trim(part)
        end do
      end do
      count_text = orbit_count(eqmt, npos_t(1:ntarget), composition, nk(1:ntarget))
      write(iu, '(a,2x,a)') trim(level_name), count_text
      write(*, '(a,a,a,a)') ' > ', trim(level_name), ': ', count_text
      if (ntarget > 1 .or. nk(1) > 1) exit
    end do
    close(iu)
    write(*, '(a)') ' > Orbit counts written to OUTSYM.'
  end subroutine write_orbit_counts

  function decimal_int(number) result(value)
    integer, intent(in) :: number
    character(len=16) :: value
    write(value, '(i0)') number
  end function decimal_int
end program symsod
