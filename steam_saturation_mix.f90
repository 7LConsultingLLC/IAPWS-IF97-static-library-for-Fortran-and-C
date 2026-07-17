! =============================================================================
! steam_saturation_mix.f90
!
! Two-phase (saturated liquid/vapor mixture) property helpers, built on top
! of iapws_api. This is solver-side logic, not an IAPWS release -- it does
! not belong in the iapws_* release modules.
!
! All quantities here are SI (MPa, K, m3/kg, kJ/kg, kJ/(kg.K), microPa.s,
! mW/(m.K)), matching the rest of the library. Conversion to imperial units
! is strictly a display-boundary concern (console, JSON, disk file) and must
! never happen inside this module.
!
! --- Why this module exists ------------------------------------------------
! The auto region classifier (wp/wr in iapws_api) is ambiguous exactly on the
! saturation boundary: find_region() in iapws_r797.f90 tests Region 1
! (p >= ps) then Region 2 (p <= ps) in sequence, so at p == ps(T) the Region-2
! test always overwrites the Region-1 result. wp/wr therefore silently return
! vapor-side (Region 2) properties even when saturated-liquid properties were
! wanted, and never return a distinct "Region 4" value at all (there is no
! such branch -- correctly so, since IF-97 Region 4 is only the saturation
! curve ps(T)/Ts(p), not a property surface).
!
! This module sidesteps the ambiguity entirely by calling the region-specific
! functions r1_* (liquid, x=0) and r2_* (vapor, x=1) directly at the same
! (P, Tsat(P)) state point -- the same pattern already validated in
! steam_table_lookup.f90.
!
! --- What is, and is not, quality-interpolated ------------------------------
! v, h, u, s are linear in quality x by definition:
!     prop(x) = (1-x)*prop_f + x*prop_g
! cp, cv, w, viscosity, and thermal conductivity are NOT quality-interpolated
! here. They have no standard linear-in-x definition in the two-phase region,
! and the intended two-phase pressure-drop method (Lockhart-Martinelli) wants
! muf and mug separately (each phase's single-phase pressure drop is computed
! on its own, then combined via the two-phase multiplier), not a mixture
! value. sat_transport() therefore returns muf/mug and kf/kg as pairs.
!
! quality_from_h() is the inverse used by the condensate march: given a
! computed enthalpy, back out x. It does NOT clamp -- x outside [0,1] means
! the state is single-phase (subcooled liquid or superheated vapor), and the
! caller's regime-switching logic must detect that and re-evaluate with the
! actual T rather than Tsat(P).
!
! Build order position: 09, after iapws_api (depends on it for r1_*, r2_*,
! Tsat, mu_liq/mu_vap, thcond_liq/thcond_vap). See steam_table_lookup.f90 for
! the full iapws.lib build order.
! =============================================================================
module steam_saturation_mix

    use iapws__common, only: dp
    use iapws__api,    only: Tsat, r1_v, r1_h, r1_u, r1_s, &
                                      r2_v, r2_h, r2_u, r2_s, &
                                      mu_liq, mu_vap, thcond_liq, thcond_vap
    implicit none(type,external)
    private

    public :: sat_props, sat_transport, mix_x, quality_from_h

contains

    ! =========================================================================
    ! sat_props -- saturated liquid (f) and vapor (g) properties at pressure P
    !
    ! Returns T = Tsat(P) so the caller has a self-consistent state point to
    ! pass on to sat_transport() or elsewhere, without a second Tsat lookup.
    ! =========================================================================
    subroutine sat_props(P, T, vf, vg, hf, hg, uf, ug, sf, sg)
        real(dp), intent(in)  :: P                !! Saturation pressure, MPa (abs).
        real(dp), intent(out) :: T                !! Saturation temperature, K.
        real(dp), intent(out) :: vf, vg            !! Specific volume, m3/kg (liquid, vapor).
        real(dp), intent(out) :: hf, hg            !! Enthalpy, kJ/kg.
        real(dp), intent(out) :: uf, ug            !! Internal energy, kJ/kg.
        real(dp), intent(out) :: sf, sg            !! Entropy, kJ/(kg.K).

        real(dp) :: p_work(1), T_work(1)

        p_work(1) = P
        call Tsat(p_work, T_work)
        T = T_work(1)

        vf = r1_v(P, T);   vg = r2_v(P, T)
        hf = r1_h(P, T);   hg = r2_h(P, T)
        uf = r1_u(P, T);   ug = r2_u(P, T)
        sf = r1_s(P, T);   sg = r2_s(P, T)
    end subroutine sat_props

    ! =========================================================================
    ! sat_transport -- saturated liquid/vapor viscosity and thermal
    ! conductivity at (P, T). T should be Tsat(P), e.g. as returned by
    ! sat_props(). Values are returned as f/g pairs, never mixed -- see the
    ! module header for why.
    ! =========================================================================
    pure subroutine sat_transport(P, T, muf, mug, kf, kg)
        real(dp), intent(in)  :: P, T              !! Pressure MPa, temperature K.
        real(dp), intent(out) :: muf, mug          !! Dynamic viscosity, microPa.s (liquid, vapor).
        real(dp), intent(out) :: kf, kg            !! Thermal conductivity, mW/(m.K).

        muf = mu_liq(P, T);      mug = mu_vap(P, T)
        kf  = thcond_liq(P, T);  kg  = thcond_vap(P, T)
    end subroutine sat_transport

    ! =========================================================================
    ! mix_x -- quality-weighted mixture: prop = (1-x)*propf + x*propg.
    ! Valid only for v, h, u, s. Do not use for cp, cv, w, mu, or thermal
    ! conductivity (see module header).
    ! =========================================================================
    pure elemental function mix_x(propf, propg, x) result(prop)
        real(dp), intent(in) :: propf, propg      !! Saturated liquid / vapor property value.
        real(dp), intent(in) :: x                 !! Quality (vapor mass fraction), nominally 0..1.
        real(dp) :: prop

        prop = (1.0_dp - x) * propf + x * propg
    end function mix_x

    ! =========================================================================
    ! quality_from_h -- inverse of mix_x for enthalpy: x = (h - hf)/(hg - hf).
    ! Does NOT clamp to [0,1]. A result outside that range means the state is
    ! single-phase, not two-phase -- the caller must detect this and switch to
    ! a single-phase evaluation at the actual T.
    ! =========================================================================
    pure elemental function quality_from_h(h, hf, hg) result(x)
        real(dp), intent(in) :: h, hf, hg
        real(dp) :: x

        x = (h - hf) / (hg - hf)
    end function quality_from_h

end module steam_saturation_mix
