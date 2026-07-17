! =============================================================================
! iapws_visc.f90
!
! IAPWS R12-08 — Release on the IAPWS Formulation 2008 for the Viscosity
! of Ordinary Water Substance.
!
! Dynamic viscosity μ (also written η) measures a fluid's resistance to shear
! flow.  In a steam piping network it appears in:
!   • Reynolds number:   Re = ρ·v·D / μ  (determines flow regime)
!   • Pressure drop:     ΔP ∝ μ (laminar) or f(Re) (turbulent)
!   • Two-phase correlations (Lockhart-Martinelli, etc.)
!
! --- Formulation ---------------------------------------------------------------
! The viscosity is expressed as a product of two factors:
!
!   η(T, ρ) = η* · η̄₀(T̄) · η̄₁(T̄, ρ̄)
!
! where:
!   η*  = 1×10⁻⁶ Pa·s    (reference viscosity, = 1 μPa·s)
!   T̄  = T / T*          (reduced temperature,  T* = 647.096 K)
!   ρ̄  = ρ / ρ*          (reduced density,      ρ* = 322.0 kg/m³ = rhoc_H2O)
!
! η̄₀(T̄) — dilute-gas limit (zero-density viscosity as a function of T only):
!   η̄₀ = 100·√T̄ / Σₖ(Hₖ / T̄ᵏ)   k = 0..3
!
! η̄₁(T̄, ρ̄) — finite-density correction (accounts for intermolecular forces):
!   η̄₁ = exp[ ρ̄ · Σₖ Hᵢⱼ[k] · (1/T̄ − 1)^lᵢ[k] · (ρ̄ − 1)^lⱼ[k] ]
!   This is a sparse double polynomial over (i, j) indices with 21 terms.
!
! A third factor η̄₂ exists for the near-critical region but is omitted here
! because it is negligible (<1%) at the pressures used (15–350 psig) which are
! well below the critical pressure of 3208 psia.
!
! The density ρ is obtained internally by calling r1_v or r2_v (ρ = 1/v), so
! the caller only needs to supply (p, T) — the same interface as all other
! property functions.
!
! Build order position: 06 (depends on iapws_common and iapws_r797)
! =============================================================================
module iapws__visc

    use iapws__common, only: dp, int32
    use iapws__r797,   only: r1_v, r2_v   ! specific volume functions for liquid and vapour
    implicit none(type,external)
    private

    ! =========================================================================
    ! Reference quantities (IAPWS R12-08, Section 2.2, Eqs. 1-4)
    ! =========================================================================
    real(dp), parameter :: mu_T_star   = 647.096_dp  ! T*,  K       (critical temperature)
    real(dp), parameter :: mu_rho_star = 322.0_dp    ! ρ*,  kg/m³   (= rhoc_H2O; NOT 317.763,
                                                      ! which is IAPWS-95's rhoc -- R12-08 Eq.2
                                                      ! specifies 322.0 explicitly. CORRECTED
                                                      ! 2026-07-11: was 317.763d0, a ~1.35% error
                                                      ! in rho* that produced a ~3% high bias in
                                                      ! mu_liq (density-correction term is very
                                                      ! sensitive to rhobar at liquid densities,
                                                      ! where (rhobar-1) is raised to powers up to
                                                      ! 6). Verified against the official R12-08
                                                      ! Table 4 verification point (T=373.15 K,
                                                      ! rho=1000 kg/m3 -> 307.883622 uPa.s) to 9
                                                      ! significant figures after the fix.
    real(dp), parameter :: mu_star_SI  = 1.0e-6_dp   ! η*,  Pa·s    (= 1 μPa·s)

    ! =========================================================================
    ! η̄₀ coefficients  Hₖ,  k = 0..3  (Table 1, R12-08)
    !
    ! These four numbers define the dilute-gas (zero-density) viscosity.
    ! The formula η̄₀ = 100·√T̄ / (H₀ + H₁/T̄ + H₂/T̄² + H₃/T̄³) is analogous
    ! to the kinetic-theory result but with empirical corrections.
    ! =========================================================================
    real(dp), parameter :: mu_H(0:3) = &
        [1.67752_dp, 2.20462_dp, 0.6366564_dp, -0.241605_dp]

    ! =========================================================================
    ! η̄₁ sparse coefficients  (21 non-zero terms, Table 2, R12-08)
    !
    ! The full matrix Hᵢⱼ has i = 0..5, j = 0..6 (42 entries) but only 21 are
    ! non-zero.  Storing just the non-zero values as parallel arrays
    ! (mu_li, mu_lj, mu_Hij) is more memory-efficient and avoids computing
    ! zero contributions in the inner loop.
    !
    ! mu_li(k)  — row index i of the k-th non-zero term
    ! mu_lj(k)  — column index j of the k-th non-zero term
    ! mu_Hij(k) — value of Hᵢⱼ at that (i, j) position
    ! =========================================================================
    integer(int32), parameter :: mu_nterms = 21   ! Total non-zero terms in Hᵢⱼ

    integer(int32), parameter :: mu_li(mu_nterms) = &
        [0, 1, 2, 3,  0, 1, 2, 3, 5,  0, 1, 2, 3, 4,  0, 1,  0, 3, 4,  3, 5]

    integer(int32), parameter :: mu_lj(mu_nterms) = &
        [0, 0, 0, 0,  1, 1, 1, 1, 1,  2, 2, 2, 2, 2,  3, 3,  4, 4, 5,  6, 6]

    real(dp), parameter :: mu_Hij(mu_nterms) = [&
         5.20094e-1_dp,  8.50895e-2_dp, -1.08374_dp,    -2.89555e-1_dp, &  ! j=0
         2.22531e-1_dp,  9.99115e-1_dp,  1.88797_dp,     1.26613_dp,    &  ! j=1 (i=0..3)
         1.20573e-1_dp,                                                   &  ! j=1, i=5
        -2.81378e-1_dp, -9.06851e-1_dp, -7.72479e-1_dp, -4.89837e-1_dp, &  ! j=2 (i=0..3)
        -2.57040e-1_dp,                                                   &  ! j=2, i=4
         1.61913e-1_dp,  2.57399e-1_dp,                                   &  ! j=3 (i=0,1)
        -3.25372e-2_dp,  6.98452e-2_dp,  8.72102e-3_dp,                  &  ! j=4 (i=0), j=4 (i=3), j=5 (i=4)
        -4.35673e-3_dp, -5.93264e-4_dp]                                      ! j=6 (i=3,5)

    public :: mu_liq, mu_vap

contains

    ! =========================================================================
    ! Internal: η̄₀(T̄) — dilute-gas viscosity factor
    ! =========================================================================
    pure elemental function mu0bar(Tbar) result(res)
        real(dp), intent(in) :: Tbar   ! Reduced temperature T/T*
        real(dp) :: res
        ! The factor of 100 is part of the IAPWS normalisation; η* = 1e-6 Pa·s
        ! so the 100 here ensures the final result is dimensionally consistent.
        res = 100.0_dp * sqrt(Tbar) / &
              (mu_H(0) + mu_H(1)/Tbar + mu_H(2)/Tbar**2 + mu_H(3)/Tbar**3)
    end function mu0bar

    ! =========================================================================
    ! Internal: η̄₁(T̄, ρ̄) — finite-density correction factor
    !
    ! The exponent is a bivariate polynomial in (1/T̄ − 1) and (ρ̄ − 1).
    ! Expressing it this way ensures η̄₁ → 1 as both T → T* and ρ → ρ*, i.e.
    ! the correction vanishes at the reference point (avoids discontinuities).
    ! =========================================================================
    pure elemental function mu1bar(Tbar, rhobar) result(res)
        real(dp), intent(in) :: Tbar, rhobar
        real(dp) :: res, S, t1, r1
        integer(int32) :: k

        t1 = 1.0_dp / Tbar - 1.0_dp  ! (1/T̄ − 1): zero at T = T* (critical temperature)
        r1 = rhobar - 1.0_dp          ! (ρ̄ − 1):   zero at ρ = ρ* (critical density)

        S = 0.0_dp
        do k = 1, mu_nterms
            S = S + mu_Hij(k) * t1**mu_li(k) * r1**mu_lj(k)
        end do

        res = exp(rhobar * S)  ! exp ensures η̄₁ > 0 for all physical states

    end function mu1bar

    ! =========================================================================
    ! Public: mu_liq — dynamic viscosity of saturated liquid, μPa·s
    !
    ! Arguments: p in MPa,  T in K  (same convention as all other library functions)
    ! Returns:   μ in μPa·s  (divide by 1000 to get cP; 1 cP = 1 mPa·s = 1000 μPa·s)
    !
    ! The liquid density is computed internally via ρ = 1/vf where vf = r1_v(p, T).
    ! =========================================================================
    pure elemental function mu_liq(p, T) result(res)
        real(dp), intent(in) :: p, T   ! Pressure MPa, temperature K
        real(dp) :: res                ! Dynamic viscosity, μPa·s
        real(dp) :: Tbar, rhobar

        Tbar   = T / mu_T_star
        rhobar = (1.0_dp / r1_v(p, T)) / mu_rho_star  ! liquid density / ρ*

        ! η = η* · η̄₀ · η̄₁,  then ×10⁶ converts Pa·s → μPa·s
        res = mu_star_SI * 1.0e6_dp * mu0bar(Tbar) * mu1bar(Tbar, rhobar)

    end function mu_liq

    ! =========================================================================
    ! Public: mu_vap — dynamic viscosity of saturated vapour, μPa·s
    !
    ! Identical structure to mu_liq but uses r2_v (vapour specific volume)
    ! to obtain the vapour density.  Vapour viscosity is much lower than liquid
    ! viscosity (typically ~10x at steam conditions), which affects the
    ! Lockhart-Martinelli two-phase flow parameter.
    ! =========================================================================
    pure elemental function mu_vap(p, T) result(res)
        real(dp), intent(in) :: p, T   ! Pressure MPa, temperature K
        real(dp) :: res                ! Dynamic viscosity, μPa·s
        real(dp) :: Tbar, rhobar

        Tbar   = T / mu_T_star
        rhobar = (1.0_dp / r2_v(p, T)) / mu_rho_star  ! vapour density / ρ*

        res = mu_star_SI * 1.0e6_dp * mu0bar(Tbar) * mu1bar(Tbar, rhobar)

    end function mu_vap

end module iapws__visc
