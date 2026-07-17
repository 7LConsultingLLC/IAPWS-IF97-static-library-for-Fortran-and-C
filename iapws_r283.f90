! =============================================================================
! iapws_r283.f90
!
! IAPWS R2-83 — Critical-point constants for H2O and D2O, and the
! IAPWS R1-76 (revised 2014) surface tension equation for H2O.
!
! Build order position: 02 (depends only on iapws_common)
! =============================================================================
module iapws__r283

    use iapws__common, only: dp, c_double
    implicit none(type,external)
    private

    ! =========================================================================
    ! Critical-point constants
    !
    ! These are the internationally agreed values for the thermodynamic
    ! critical point of water (H2O) and heavy water (D2O).  At the critical
    ! point the liquid and vapour phases become indistinguishable.
    !
    ! They are used throughout the library:
    !   Tc_H2O  — upper bound of the saturation curve; also normalises T in the
    !             surface-tension and viscosity/conductivity correlations.
    !   pc_H2O  — upper bound of the saturation curve.
    !   rhoc_H2O — also the reference density (rho*) used by the R12-08 viscosity
    !              and R15-11 thermal-conductivity correlations: both release
    !              documents specify rho* = 322.0 kg/m3 explicitly (Eq. 2 and
    !              Eq. 3 respectively), which is the same value as rhoc_H2O, not
    !              a separate constant. (An earlier version of this comment said
    !              those correlations used a different value, 317.763 kg/m3 --
    !              that was the bug fixed 2026-07-11 in iapws_visc.f90 and
    !              iapws_thcond.f90; see mu_rho_star / lam_rho_star there.)
    ! =========================================================================
    real(dp), parameter :: Tc_H2O   = 647.096_dp  ! Critical temperature, H2O, K
    real(dp), parameter :: Tc_D2O   = 643.847_dp  ! Critical temperature, D2O, K
    real(dp), parameter :: pc_H2O   =  22.064_dp  ! Critical pressure,    H2O, MPa
    real(dp), parameter :: pc_D2O   =  21.671_dp  ! Critical pressure,    D2O, MPa
    real(dp), parameter :: rhoc_H2O =   322.0_dp  ! Critical density,     H2O, kg/m3
    real(dp), parameter :: rhoc_D2O =   356.0_dp  ! Critical density,     D2O, kg/m3

    ! C-binding variables — these expose the constants to C/C++ callers via
    ! the iapws_capi interface without going through a function call.
    real(c_double), protected, bind(C, name="iapws_r283_Tc_H2O")   :: capi_Tc_H2O   = Tc_H2O
    real(c_double), protected, bind(C, name="iapws_r283_Tc_D2O")   :: capi_Tc_D2O   = Tc_D2O
    real(c_double), protected, bind(C, name="iapws_r283_pc_H2O")   :: capi_pc_H2O   = pc_H2O
    real(c_double), protected, bind(C, name="iapws_r283_pc_D2O")   :: capi_pc_D2O   = pc_D2O
    real(c_double), protected, bind(C, name="iapws_r283_rhoc_H2O") :: capi_rhoc_H2O = rhoc_H2O
    real(c_double), protected, bind(C, name="iapws_r283_rhoc_D2O") :: capi_rhoc_D2O = rhoc_D2O

    public :: Tc_H2O, Tc_D2O, pc_H2O, pc_D2O, rhoc_H2O, rhoc_D2O
    public :: capi_Tc_H2O, capi_Tc_D2O, capi_pc_H2O, capi_pc_D2O
    public :: capi_rhoc_H2O, capi_rhoc_D2O
    public :: sigma_H2O

contains

    ! =========================================================================
    ! sigma_H2O — Surface tension of saturated H2O
    !
    ! Source: IAPWS Release R1-76 (revised 2014), Eq. (1)
    !
    ! Physical meaning:
    !   Surface tension σ is the energy per unit area at the liquid-vapour
    !   interface (SI unit: N/m).  It governs bubble formation, droplet
    !   behaviour, and the Laplace pressure inside small bubbles — all
    !   relevant to two-phase flow in steam piping networks.
    !
    ! Formula:
    !   σ(T) = B * τ^μ * (1 − b * τ)
    !   where τ = 1 − T/Tc  (dimensionless temperature distance from critical point)
    !         B  = 235.8 mN/m,  μ = 1.256,  b = 0.625
    !
    ! As T → Tc,  τ → 0 and σ → 0 (liquid and vapour become identical).
    ! As T → 0.01 °C (273.16 K), σ → ~75.6 mN/m (ice-point value).
    !
    ! Validity: 273.16 K (0.01 °C) ≤ T ≤ 647.096 K (critical point)
    ! Result:   N/m   (multiply by 1000 to get mN/m for display)
    ! =========================================================================
    pure elemental function sigma_H2O(T) result(res)
        real(dp), intent(in) :: T   ! Temperature in K
        real(dp) :: res             ! Surface tension in N/m
        real(dp) :: tau

        ! tau = distance below the critical point, normalised to [0, 1].
        ! tau = 1 at the triple point (~273 K),  tau = 0 at the critical point.
        tau = 1.0_dp - T / Tc_H2O

        res = 235.8e-3_dp * tau**1.256_dp * (1.0_dp - 0.625_dp * tau)

    end function sigma_H2O

end module iapws__r283
