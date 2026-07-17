! =============================================================================
! iapws_r1124.f90
!
! IAPWS R11-24 — Ionization Constant of H2O (Bandura-Lvov model).
!
! Kw governs water self-dissociation (H2O <-> H+ + OH-), i.e. how much of the
! water is ionized at a given temperature and density. Not currently consumed
! by the steam network solver (no water chemistry / pH tracking in scope) but
! kept as part of the library's IAPWS release coverage.
!
! Build order position: 05 (depends only on iapws_common)
! =============================================================================
module iapws__r1124
    !! Module for IAPWS R11-24.
use iapws__common, only: int32, dp, ieee_value, ieee_quiet_nan
implicit none(type,external)
private

! =========================================================================
! Model constants (IAPWS R11-24, Table 1 / Eq. 5-6)
! =========================================================================
integer(int32), parameter :: n = 6       ! Ion coordination number (dimensionless)
real(dp), parameter :: Mw = 18.015268_dp ! Molar mass of water, g.mol^{-1}
real(dp), parameter :: a0 = -0.702132_dp ! Z(T,rho) coefficient, -
real(dp), parameter :: a1 = +8681.05_dp  ! Z(T,rho) coefficient, K
real(dp), parameter :: a2 = -24145.1_dp  ! Z(T,rho) coefficient, K^2(g.cm^{-3})^{-2/3}
real(dp), parameter :: b0 = +0.813876_dp ! pKw density term coefficient, cm^3.g^{-1}
real(dp), parameter :: b1 = -51.4471_dp  ! pKw density term coefficient, K cm^3 g^{-1}
real(dp), parameter :: b2 = -0.469920_dp ! pKw density term coefficient, cm^6.g^{-2}
real(dp), parameter :: Tlim1 = 273.15_dp ! Lower validity bound, K
real(dp), parameter :: Tlim2 = 1273.15_dp! Upper validity bound, K

public :: pKw

contains
!=======================================================================
! Z()
!=======================================================================
pure elemental function Z(T, rhow)result(res)
!! Empirical function in Bandura-Lvov model, g.cm^{-3}.
!! Internal helper for pKw(); not part of the public API.

! Arguments
real(dp), intent(in) :: T     !! Temperature in K.
real(dp), intent(in) :: rhow  !! Mass density, g.cm^{-3}

! Returns
real(dp) :: res               !! Empirical value of temperature and water density

res = rhow * exp(a0 + a1/T + (a2/T**2.0_dp)*rhow**(2.0_dp/3.0_dp))
end function Z
!=======================================================================


!=======================================================================
! pKwG()
!=======================================================================
pure elemental function pKwG(T)result(res)
!! Equilibrium constant of the ionization reaction in the ideal-gas state.
!! Internal helper for pKw(); not part of the public API.

! Arguments
real(dp), intent(in) :: T     !! Temperature in K.

! Returns
real(dp) :: res               !! Ideal-gas-state pKw contribution, dimensionless.
res = 0.61415_dp + 48251.33_dp/T - 67707.93_dp/T**2.0_dp + 10102100.0_dp/T**3.0_dp
end function pKwG
!=======================================================================


!=======================================================================
! pKw()
!=======================================================================
pure elemental function pKw(T, rhow)result(res)
!! Ionization constant of water (-log10 of the mass-action-law constant Kw).
!! Validity range 273.13 K <= T <= 1273.15 K and 0 <= p <= 1000 MPa.
!! Returns NaN outside the validity range. See iapws_api's Kw() for the
!! Kw = 10**(-pKw) conversion.

! Arguments
real(dp), intent(in) :: T     !! Temperature in K.
real(dp), intent(in) :: rhow  !! Mass density in g.cm^{-3}.

! Returns
real(dp) :: res                !! pKw, dimensionless. NaN if T outside [Tlim1, Tlim2].

res = ieee_value(1.0_dp, ieee_quiet_nan)

if((T>=Tlim1) .and. (T<=Tlim2))then
    res = -2.0_dp*n* ( &
    log10(1+Z(T, rhow)) - Z(T, rhow)/(Z(T, rhow)+1) * rhow * (b0 + b1/T + b2*rhow) &
    ) + pKwG(T) + 2.0_dp*log10(Mw/1000.0_dp)
endif
end function pKw
!=======================================================================

end module iapws__r1124
