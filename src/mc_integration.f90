! Gibbs-Helmholtz integration of total energies on an increasing beta grid.
module mc_integration
  use iso_fortran_env, only: real64
  implicit none
  private
  public :: integrate_mc_energy, quadratic_interval, propagated, integrate_mc_ladder
contains
  pure subroutine integrate_mc_energy(beta, energy, random_energy, integral)
    real(real64), intent(in) :: beta(:), energy(:), random_energy
    real(real64), intent(out) :: integral(:)
    integer :: k
    integral(1) = 0.5_real64 * (random_energy + energy(1)) * beta(1)
    do k = 2, size(beta)
      integral(k) = integral(k-1) + &
        0.5_real64 * (energy(k-1) + energy(k)) * (beta(k) - beta(k-1))
    end do
  end subroutine

  ! Integral weights for the unique quadratic through three nodes. Scale
  ! the coordinate to [0,1] over the integration interval before evaluating
  ! the Lagrange basis, so large absolute inverse temperatures cancel out.
  pure function quadratic_interval(nodes,left,right) result(weights)
    real(real64), intent(in) :: nodes(3),left,right
    real(real64) :: weights(3),scaled(3),width
    integer :: i,j,k
    width = right-left
    scaled = (nodes-left)/width
    do i = 1,3
      j = modulo(i,3)+1
      k = modulo(i+1,3)+1
      weights(i) = width*(1.0_real64/3-(scaled(j)+scaled(k))/2+scaled(j)*scaled(k))/ &
        ((scaled(i)-scaled(j))*(scaled(i)-scaled(k)))
    end do
  end function

  ! Integrate energy relative to the exact random reference. The caller
  ! adds the ideal free energy and entropy when absolute values are needed.
  pure subroutine integrate_mc_ladder(temperatures,beta,delta,sem,f,s,trap,error_f,error_s)
    real(real64), intent(in) :: temperatures(:),beta(0:),delta(0:),sem(:)
    real(real64), intent(out) :: f(:),s(:),trap(:),error_f(:),error_s(:)
    real(real64) :: weights(0:size(temperatures)),weights_s(size(temperatures))
    integer :: n,i,j
    n = size(temperatures)
    call integrate_mc_energy(beta(1:),delta(1:),0.0_real64,trap)
    weights = 0
    do i = 1,n
      j = max(0,i-2)
      weights(j:j+2) = weights(j:j+2)+quadratic_interval(beta(j:j+2),beta(i-1),beta(i))
      f(i) = dot_product(weights,delta)/beta(i)
      s(i) = (delta(i)-f(i))/temperatures(i)
      error_f(i) = propagated(weights(1:)/beta(i),sem)
      ! ΔS shares the energy estimate at this T with ΔF. Combine their
      ! coefficients before summing variances.
      weights_s = -weights(1:)/beta(i)
      weights_s(i) = weights_s(i)+1
      error_s(i) = propagated(weights_s/temperatures(i),sem)
    end do
    trap = trap/beta(1:)
  end subroutine

  pure real(real64) function propagated(weights,sem) result(error)
    real(real64), intent(in) :: weights(:),sem(:)
    if (any(weights /= 0 .and. sem < 0)) then
      error = -1
    else
      error = norm2(weights*sem)
    end if
  end function

end module
