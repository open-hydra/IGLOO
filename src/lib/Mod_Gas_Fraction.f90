!> What each material finds in the gas around its parcels, from the species of the gas blocks:
!>
!>   x = sum_s a_s rho_s / sum_s b_s rho_s,   in [0, 1]
!>
!> with the weights a and b a coupler gives each material (IGLOO_Mod_Exchange's set_gas_fraction):
!>   an evaporating material   the mass fraction of its vapour: a = 1 on the vapour, b = 1 on every species
!>   combustion = Beckstead    the effective oxidiser mole fraction sum_s w_s X_s: a_s = w_s/M_s, b_s = 1/M_s
!> A material without weights reads NOT_SET, which its model takes as a dry gas (0) or a pure oxidiser (1): IGLOO
!> alone. The value sits in slot igf of the gas vector that gasProperties fills, so the order-2 interpolation carries it
!> as it carries the temperature.
module IGLOO_Mod_Gas_Fraction
  use, intrinsic :: iso_fortran_env, only: R8 => real64
  implicit none
  private
  public :: set_fraction_weights, clear_fraction_weights, gas_fraction, fraction_or

  !> The slot of the fraction in the gas vector, after rho, u (3), T, mu, gamma, R, k
  integer,  parameter, public :: igf = 10
  !> The value of a material without weights
  real(R8), parameter, public :: NOT_SET = -1._R8

  real(R8), allocatable :: fracA(:,:), fracB(:,:)   ! (species, material)
  logical,  allocatable :: fracSet(:)               ! (material)

contains

  !> The weights of material m (1..nmat), one per species of the gas blocks, in their order.
  subroutine set_fraction_weights(nmat, m, a, b)
    integer,  intent(in) :: nmat, m
    real(R8), intent(in) :: a(:), b(:)

    if (.not. allocated(fracSet)) then
      allocate(fracA(size(a), nmat), fracB(size(a), nmat), fracSet(nmat))
      fracA = 0._R8; fracB = 0._R8; fracSet = .false.
    endif
    fracA(:,m) = a
    fracB(:,m) = b
    fracSet(m) = .true.
  end subroutine set_fraction_weights


  !> Every material back to NOT_SET.
  subroutine clear_fraction_weights()
    if (allocated(fracSet)) deallocate(fracA, fracB, fracSet)
  end subroutine clear_fraction_weights


  !> The fraction material m finds in a gas of species densities rho; NOT_SET without weights. A gas whose weighted
  !> density is not positive (a vacuum, or round-off in a ghost) holds none.
  pure real(R8) function gas_fraction(m, rho) result(x)
    integer,  intent(in) :: m
    real(R8), intent(in) :: rho(:)
    real(R8) :: den

    x = NOT_SET
    if (.not. allocated(fracSet)) return
    if (m < 1 .or. m > size(fracSet)) return
    if (.not. fracSet(m)) return
    if (size(rho) /= size(fracA, 1)) return
    den = dot_product(fracB(:,m), rho)
    x = 0._R8
    if (.not. den > 0._R8) return
    x = min(max(dot_product(fracA(:,m), rho)/den, 0._R8), 1._R8)
  end function gas_fraction


  !> The fraction of a gas sample, or `alone` where the material has no weights (the sample holds NOT_SET, or a value
  !> the interpolation took from NOT_SET nodes).
  pure real(R8) function fraction_or(x, alone) result(f)
    real(R8), intent(in) :: x, alone
    f = x
    if (x < 0._R8) f = alone
  end function fraction_or

end module IGLOO_Mod_Gas_Fraction
