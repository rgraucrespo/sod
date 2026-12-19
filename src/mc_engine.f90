! Metropolis acceptance and fixed-composition site lists.
module mc_engine
  use iso_fortran_env, only: real64, int64
  use cemod, only: ce_interactions
  use ce_correlations, only: ce_features
  implicit none
  private
  public :: metropolis_accept, ce_chain
  integer, parameter :: draw_batch = 512
  type ce_chain
    private
    integer, allocatable :: spin(:), occupied(:), holes(:)
    real(real64) :: total = 0
  contains
    procedure :: start, sweep, energy, resync, measure, copy_spins
  end type
contains
  logical function metropolis_accept(beta, delta)
    real(real64), intent(in) :: beta, delta
    real(real64) :: u
    metropolis_accept = delta <= 0.0_real64
    if (.not. metropolis_accept) then
      call random_number(u)
      metropolis_accept = u < exp(-beta*delta)
    end if
  end function

  subroutine start(self, model, initial)
    class(ce_chain), intent(inout) :: self
    type(ce_interactions), intent(in) :: model
    integer, intent(in) :: initial(:)
    integer :: i
    if (any(abs(initial) /= 1)) error stop 'CE spins must be +1 or -1'
    self%spin = initial
    self%occupied = pack([(i,i=1,size(initial))],initial == -1)
    self%holes = pack([(i,i=1,size(initial))],initial == 1)
    self%total = model%energy(initial)
  end subroutine

  subroutine sweep(self, model, beta, accepted)
    class(ce_chain), intent(inout) :: self
    type(ce_interactions), intent(in) :: model
    real(real64), intent(in) :: beta
    integer, intent(out) :: accepted
    integer :: j, ia, ib, a, b, sites, cursor, last, left
    real(real64) :: draws(draw_batch), delta
    accepted = 0
    if (size(self%occupied) == 0 .or. size(self%holes) == 0) return
    sites = size(self%spin)
    cursor = 1
    last = 0
    do j = 1, sites
      if (cursor >= last) then
        ! Never prefetch beyond the mandatory proposal draws that remain.
        ! A single unused draw becomes the first of the new batch.
        left = last-cursor+1
        if (left == 1) draws(1) = draws(last)
        last = 2*min(draw_batch/2,sites-j+1)
        call random_number(draws(left+1:last))
        cursor = 1
      end if
      ia = 1 + int(draws(cursor)*size(self%occupied))
      ib = 1 + int(draws(cursor+1)*size(self%holes))
      cursor = cursor + 2
      ! Two certain swaps per sweep would always restore the initial state.
      ! The occupied index is a singleton, leaving its draw free for a self-loop.
      if (sites == 2 .and. draws(cursor-2) < 0.5_real64) cycle
      a = self%occupied(ia)
      b = self%holes(ib)
      delta = model%swap_delta(self%spin,a,b)
      if (.not. (delta <= 0.0_real64)) then
        if (cursor > last) then
          ! The uphill acceptance draw is now mandatory as well.
          last = min(draw_batch,1+2*min(draw_batch/2,sites-j))
          call random_number(draws(:last))
          cursor = 1
        end if
        cursor = cursor+1
        if (.not. (draws(cursor-1) < exp(-beta*delta))) cycle
      end if
      accepted = accepted + 1
      self%occupied(ia) = b
      self%holes(ib) = a
      self%spin(a) = 1
      self%spin(b) = -1
      self%total = self%total + delta
    end do
  end subroutine

  subroutine resync(self, model, drift)
    class(ce_chain), intent(inout) :: self
    type(ce_interactions), intent(in) :: model
    real(real64), intent(out) :: drift
    real(real64) :: full_energy
    full_energy = model%energy(self%spin)
    drift = abs(full_energy-self%total)
    self%total = full_energy
  end subroutine

  subroutine measure(self,features,columns)
    class(ce_chain), intent(in) :: self
    type(ce_features), intent(in) :: features
    integer(int64), intent(out) :: columns(:)
    call features%sums(self%spin,columns)
  end subroutine

  pure subroutine copy_spins(self,spin)
    class(ce_chain), intent(in) :: self
    integer, intent(out) :: spin(:)
    spin = self%spin
  end subroutine

  pure real(real64) function energy(self)
    class(ce_chain), intent(in) :: self
    energy = self%total
  end function
end module
