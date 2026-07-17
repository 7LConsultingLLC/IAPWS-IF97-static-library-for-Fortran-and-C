! =============================================================================
! iapws_thcond.f90
!
! IAPWS R15-11 — Release on the IAPWS Formulation 2011 for the Thermal
! Conductivity of Ordinary Water Substance.
!
! Thermal conductivity λ (also written k) measures how readily heat flows
! through the fluid.  In a steam piping network it appears in:
!   • Nusselt number:   Nu = h·D / λ   (heat-transfer coefficient)
!   • Prandtl number:   Pr = μ·cp / λ  (relates momentum and thermal diffusion)
!   • Both Nu and Pr appear in convection correlations (Dittus-Boelter, etc.)
!
! --- Formulation ---------------------------------------------------------------
! The thermal conductivity is expressed as a product of two factors:
!
!   λ(T, ρ) = λ* · λ̄₀(T̄) · λ̄₁(T̄, ρ̄)
!
! where:
!   λ*  = 1 mW/(m·K)     (reference conductivity — chosen so λ̄ values are ~O(1))
!   T̄  = T / T*          (reduced temperature,  T* = 647.096 K)
!   ρ̄  = ρ / ρ*          (reduced density,      ρ* = 322.0 kg/m³ = rhoc_H2O)
!
! λ̄₀(T̄) — dilute-gas limit (conductivity at zero density):
!   λ̄₀ = √T̄ / Σₖ(Lₖ / T̄ᵏ)   k = 0..4
!
! λ̄₁(T̄, ρ̄) — finite-density correction (same mathematical form as η̄₁):
!   λ̄₁ = exp[ ρ̄ · Σₖ nᵢⱼ[k] · (1/T̄ − 1)^lᵢ[k] · (ρ̄ − 1)^lⱼ[k] ]
!   This sparse polynomial has 28 non-zero terms (Table 1, R15-11).
!
! A third critical-enhancement factor Δλ̄ exists near the critical point but
! is omitted here because it contributes <1% at pressures below 350 psig.
!
! The density ρ is obtained internally via ρ = 1/v, calling r1_v or r2_v,
! so the caller only supplies (p, T).
!
! Build order position: 07 (depends on iapws_common and iapws_r797)
! =============================================================================
module iapws__thcond

    use iapws__common, only: dp, int32
    use iapws__r797,   only: r1_v, r2_v   ! specific volume for liquid and vapour
    implicit none(type,external)
    private

    ! =========================================================================
    ! Reference quantities (IAPWS R15-11, Section 2.2, Eqs. 1-6)
    ! =========================================================================
    real(dp), parameter :: lam_T_star   = 647.096_dp  ! T*,  K       (critical temperature)
    real(dp), parameter :: lam_rho_star = 322.0_dp    ! ρ*,  kg/m³   (= rhoc_H2O; R15-11 Eq.3
                                                       ! specifies 322.0 explicitly. CORRECTED
                                                       ! 2026-07-11: was 317.763d0 -- same bug as
                                                       ! iapws_visc.f90's mu_rho_star, same root
                                                       ! cause and fix. Verified against the
                                                       ! official R15-11 Table 4 verification point
                                                       ! (T=298.15 K, rho=998 kg/m3, lambda2=0 ->
                                                       ! 607.712868 mW/(m.K)) to 9 significant
                                                       ! figures after the fix.

    ! λ* = 1 mW/(m·K) by definition — this is why results come out in mW/(m·K)
    ! without any additional scale factor.  (Contrast with viscosity, where
    ! an explicit 1e6 factor converts Pa·s to μPa·s.)

    ! =========================================================================
    ! λ̄₀ coefficients  Lₖ,  k = 0..4  (Eq. 16, R15-11)
    !
    ! λ̄₀ = √T̄ / Σₖ(Lₖ / T̄ᵏ)
    !
    ! Stored as a 0-indexed array so lam_Lk(k) corresponds to the k-th power
    ! denominator term.  The formula has the same kinetic-theory form as η̄₀
    ! but uses five coefficients rather than four.
    ! =========================================================================
    real(dp), parameter :: lam_Lk(0:4) = [&
         2.443221e-3_dp,  1.323095e-2_dp,  6.770357e-3_dp, &
        -3.454586e-3_dp,  4.096266e-4_dp]

    ! =========================================================================
    ! λ̄₁ sparse coefficients nᵢⱼ  (28 non-zero terms, Table 1, R15-11)
    !
    ! The full matrix nᵢⱼ has i = 0..4, j = 0..5 (30 entries) but only 28 are
    ! non-zero.  Stored as parallel arrays of row index, column index, and value.
    !
    ! lam_li(k)  — row index i
    ! lam_lj(k)  — column index j
    ! lam_nij(k) — value of nᵢⱼ
    ! =========================================================================
    integer(int32), parameter :: lam_nterms = 28

    integer(int32), parameter :: lam_li(lam_nterms) = &
        [0,0,0,0,0,0,  1,1,1,1,1,1,  2,2,2,2,2,2,  3,3,3,3,  4,4,4,4,4,4]

    integer(int32), parameter :: lam_lj(lam_nterms) = &
        [0,1,2,3,4,5,  0,1,2,3,4,5,  0,1,2,3,4,5,  0,1,2,3,  0,1,2,3,4,5]

    real(dp), parameter :: lam_nij(lam_nterms) = [&
        !  i=0  (all 6 j values present)
         1.60397357_dp,  -0.646013523_dp,   0.111443906_dp,   0.102997357_dp,  &
        -0.0504123634_dp, 0.00609859258_dp,                                      &
        !  i=1
         2.33771842_dp,  -2.78843778_dp,    1.53616167_dp,   -0.463045512_dp,  &
         0.0832827019_dp,-0.00719201245_dp,                                      &
        !  i=2
         2.19650529_dp,  -4.54580785_dp,    3.55777244_dp,   -1.40944978_dp,   &
         0.275418278_dp, -0.0205938816_dp,                                       &
        !  i=3  (only 4 j values present; j=4,5 are zero and omitted)
        -1.21051378_dp,   1.60812989_dp,   -0.621178141_dp,   0.0716373224_dp, &
        !  i=4
        -2.7203370_dp,    4.57586331_dp,   -3.18369245_dp,    1.1168348_dp,    &
        -0.19268305_dp,   0.012913842_dp]

    public :: thcond_liq, thcond_vap

contains

    ! =========================================================================
    ! Internal: λ̄₀(T̄) — dilute-gas conductivity factor
    ! =========================================================================
    pure elemental function lam0bar(Tbar) result(res)
        real(dp), intent(in) :: Tbar   ! Reduced temperature T/T*
        real(dp) :: res, denom

        ! Denominator is a polynomial in 1/T̄ (same form as the viscosity denominator)
        denom = lam_Lk(0)           + lam_Lk(1)/Tbar    + lam_Lk(2)/Tbar**2 &
              + lam_Lk(3)/Tbar**3   + lam_Lk(4)/Tbar**4

        res = sqrt(Tbar) / denom   ! λ̄₀; result is dimensionless (~O(1))

    end function lam0bar

    ! =========================================================================
    ! Internal: λ̄₁(T̄, ρ̄) — finite-density correction factor
    !
    ! Identical in structure to the viscosity η̄₁ but uses the 28-term nᵢⱼ
    ! matrix instead of the 21-term Hᵢⱼ matrix.
    ! =========================================================================
    pure elemental function lam1bar(Tbar, rhobar) result(res)
        real(dp), intent(in) :: Tbar, rhobar
        real(dp) :: res, S, t1, r1
        integer(int32) :: k

        t1 = 1.0_dp / Tbar - 1.0_dp  ! (1/T̄ − 1): zero at T = T* (critical temperature)
        r1 = rhobar - 1.0_dp          ! (ρ̄ − 1):   zero at ρ = ρ* (critical density)

        S = 0.0_dp
        do k = 1, lam_nterms
            S = S + lam_nij(k) * t1**lam_li(k) * r1**lam_lj(k)
        end do

        res = exp(rhobar * S)   ! exp ensures λ̄₁ > 0 for all physical states

    end function lam1bar

    ! =========================================================================
    ! Public: thcond_liq — thermal conductivity of saturated liquid, mW/(m·K)
    !
    ! Arguments: p in MPa,  T in K
    ! Returns:   λ in mW/(m·K)  (multiply by 5.77789e-4 to get BTU/(h·ft·°F))
    !
    ! Liquid conductivity is ~10× higher than vapour conductivity at typical
    ! steam conditions, reflecting the much denser molecular packing in liquid.
    ! =========================================================================
    pure elemental function thcond_liq(p, T) result(res)
        real(dp), intent(in) :: p, T   ! Pressure MPa, temperature K
        real(dp) :: res                ! Thermal conductivity, mW/(m·K)
        real(dp) :: Tbar, rhobar

        Tbar   = T / lam_T_star
        rhobar = (1.0_dp / r1_v(p, T)) / lam_rho_star  ! liquid density / ρ*

        ! λ = λ* · λ̄₀ · λ̄₁;  since λ* = 1 mW/(m·K), result is directly in mW/(m·K)
        res = lam0bar(Tbar) * lam1bar(Tbar, rhobar)

    end function thcond_liq

    ! =========================================================================
    ! Public: thcond_vap — thermal conductivity of saturated vapour, mW/(m·K)
    !
    ! Identical structure to thcond_liq but uses r2_v (vapour specific volume).
    ! =========================================================================
    pure elemental function thcond_vap(p, T) result(res)
        real(dp), intent(in) :: p, T   ! Pressure MPa, temperature K
        real(dp) :: res                ! Thermal conductivity, mW/(m·K)
        real(dp) :: Tbar, rhobar

        Tbar   = T / lam_T_star
        rhobar = (1.0_dp / r2_v(p, T)) / lam_rho_star  ! vapour density / ρ*

        res = lam0bar(Tbar) * lam1bar(Tbar, rhobar)

    end function thcond_vap

end module iapws__thcond
