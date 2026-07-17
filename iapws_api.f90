! =============================================================================
! iapws_api.f90
!
! Public API module — the single entry point for all steam property calculations.
!
! External callers (including steam_table_lookup.f90 and the future piping
! network program) should USE only this module.  They do not need to know
! which internal module provides each function; this module re-exports
! everything through a clean, stable interface.
!
! --- Functions available to callers -------------------------------------------
!
! Saturation curve (Region 4):
!   psat(Ts, ps)   — saturation pressure ps [MPa] at temperature Ts [K]
!   Tsat(ps, Ts)   — saturation temperature Ts [K] at pressure ps [MPa]
!
! Saturated liquid properties  (Region 1, subscript f):
!   r1_v, r1_h, r1_u, r1_s, r1_cp, r1_cv, r1_w
!   — specific volume [m³/kg], enthalpy [kJ/kg], internal energy [kJ/kg],
!     entropy [kJ/(kg·K)], isobaric cp [kJ/(kg·K)], isochoric cv [kJ/(kg·K)],
!     speed of sound [m/s]
!
! Saturated vapour properties  (Region 2, subscript g):
!   r2_v, r2_h, r2_u, r2_s, r2_cp, r2_cv, r2_w  — same units as Region 1
!
! Transport properties:
!   mu_liq(p, T)      — liquid dynamic viscosity    [μPa·s]   (R12-08)
!   mu_vap(p, T)      — vapour dynamic viscosity    [μPa·s]   (R12-08)
!   thcond_liq(p, T)  — liquid thermal conductivity [mW/(m·K)] (R15-11)
!   thcond_vap(p, T)  — vapour thermal conductivity [mW/(m·K)] (R15-11)
!   sigma_H2O(T)      — surface tension             [N/m]      (R1-76 rev. 2014)
!
! General-purpose dispatcher:
!   wp(p, T, prop, res) — computes any property 'prop' at (p, T),
!                         selecting Region 1 or 2 automatically.
!
!   CAUTION: wp/wr/wph are ambiguous exactly ON the saturation curve
!   (p == psat(T)). The Region 1 (liquid) vs Region 2 (vapour) classification
!   in find_region resolves to Region 2 at that boundary regardless of which
!   phase was wanted — see the CAUTION note on find_region in iapws_r797.f90.
!   Do not use wp/wr/wph to get saturated-LIQUID properties. For saturation
!   and two-phase (quality-mixed) properties, use steam_saturation_mix.f90
!   (sat_props, sat_transport, mix_x, quality_from_h), which calls r1_*/r2_*
!   directly and sidesteps this ambiguity.
!
! Gas solubility (G704) and ionisation constant (R1124) are also re-exported
! but are not needed for steam piping network calculations.
!
! --- All array arguments -------------------------------------------------------
! The psat/Tsat, wp, wr, wph subroutines accept array arguments so the caller
! can compute properties at multiple states in a single call.  The scalar
! property functions (r1_v, r2_h, mu_liq, etc.) are elemental, meaning they
! also work on arrays automatically when called with array arguments.
!
! Build order position: 08 (must be compiled after all other modules)
! =============================================================================
module iapws__api

    use iapws__common                                        ! dp, int32, NaN utilities
    use iapws__g704                                          ! Gas-water solubility (G704)
    use iapws__r797                                          ! IF97 Regions 1, 2, 4
    use iapws__r1124                                         ! Ionisation constant (R1124)
    use iapws__r283,   only: sigma_H2O                      ! Surface tension (R1-76)
    use iapws__visc,   only: mu_liq, mu_vap                 ! Dynamic viscosity (R12-08)
    use iapws__thcond, only: thcond_liq, thcond_vap         ! Thermal conductivity (R15-11)
    private

    ! Module-level storage used by the gases() and gases2() functions
    character(len=:), allocatable, target :: version_f
    type(gas_type), allocatable, target   :: f_gases(:)
    character(len=:), allocatable, target :: f_gases_str

    ! Gas solubility exports (G704)
    public :: kd, gases, gases2, ngases, gas_type

    ! IF97 property exports — all scalar elemental functions (Region 1: liquid)
    public :: r1_v, r1_u, r1_s, r1_h, r1_cp, r1_cv, r1_w
    ! IF97 property exports — all scalar elemental functions (Region 2: vapour)
    public :: r2_v, r2_u, r2_s, r2_h, r2_cp, r2_cv, r2_w
    ! Saturation curve subroutines (accept arrays)
    public :: psat, Tsat
    ! General-purpose property dispatcher and region/phase identifiers
    public :: wp, wr, wph

    ! Ionisation constant (R1124)
    public :: Kw

    ! Transport and interfacial properties (needed for two-phase flow)
    public :: sigma_H2O                  ! Surface tension,          N/m
    public :: mu_liq, mu_vap             ! Dynamic viscosity,        μPa·s
    public :: thcond_liq, thcond_vap     ! Thermal conductivity,     mW/(m·K)

contains

    ! =========================================================================
    ! kd — Vapour-liquid distribution constant for dissolved gases
    !
    ! kd = y_gas / x_gas  (ratio of mole fractions in vapour and liquid)
    ! Used for predicting how non-condensable gases (O2, N2, CO2, etc.) partition
    ! between steam and water in a boiler or deaerator.
    ! =========================================================================
    pure subroutine kd(T, gas, heavywater, k)
        real(dp), intent(in), contiguous  :: T(:)          ! Temperature, K
        character(len=*), intent(in)      :: gas           ! Gas name string
        integer(int32), intent(in)        :: heavywater    ! 0=H2O solvent, 1=D2O solvent
        real(dp), intent(out), contiguous :: k(:)          ! kd value (NaN if gas not found)
        integer(int32) :: i

        if (heavywater > 0) then
            i = findgas_efgh(gas, efgh_D2O)
            k = merge(f_kd_D2O(T, efgh_D2O(i)), &
                      ieee_value(1.0_dp, ieee_quiet_nan), i /= 0)
        else
            i = findgas_efgh(gas, efgh_H2O)
            k = merge(f_kd_H2O(T, efgh_H2O(i)), &
                      ieee_value(1.0_dp, ieee_quiet_nan), i /= 0)
        end if
    end subroutine

    pure function ngases(heavywater) result(n)
        !! Returns the number of gases available for solubility calculations.
        integer(int32), intent(in) :: heavywater   ! 0=H2O, 1=D2O
        integer(int32) :: n
        n = merge(ngas_D2O, ngas_H2O, heavywater > 0)
    end function

    function gases(heavywater) result(list_gases)
        !! Returns an array of gas_type records listing all available gases.
        integer(int32), intent(in) :: heavywater
        type(gas_type), pointer :: list_gases(:)
        integer(int32) :: i, n

        if (allocated(f_gases)) deallocate(f_gases)

        if (heavywater > 0) then
            allocate(f_gases(ngas_D2O))
            do i = 1, ngas_D2O
                if (allocated(f_gases(i)%gas)) deallocate(f_gases(i)%gas)
                n = len(trim(abc_D2O(i)%gas))
                allocate(character(len=n) :: f_gases(i)%gas)
                f_gases(i)%gas = trim(abc_D2O(i)%gas)
            end do
        else
            allocate(f_gases(ngas_H2O))
            do i = 1, ngas_H2O
                if (allocated(f_gases(i)%gas)) deallocate(f_gases(i)%gas)
                n = len(trim(abc_H2O(i)%gas))
                allocate(character(len=n) :: f_gases(i)%gas)
                f_gases(i)%gas = trim(abc_H2O(i)%gas)
            end do
        end if
        list_gases => f_gases
    end function

    function gases2(heavywater) result(str_gases)
        !! Returns the available gases as a comma-delimited string.
        integer(int32), intent(in) :: heavywater
        character(len=:), pointer :: str_gases
        integer(int32) :: i, j, k, ngas
        type(gas_type), pointer :: f_gases_list(:)

        f_gases_list => gases(heavywater)
        ngas = size(f_gases_list)

        k = 0
        do i = 1, ngas
            k = k + len(f_gases_list(i)%gas)
        end do

        if (allocated(f_gases_str)) deallocate(f_gases_str)
        allocate(character(len=k+ngas) :: f_gases_str)

        i = 1;  j = 1;  k = 1
        do i = 1, ngas
            do j = 1, len(f_gases_list(i)%gas)
                f_gases_str(k:k) = f_gases_list(i)%gas(j:j)
                k = k + 1
            end do
            f_gases_str(k:k) = ','
            k = k + 1
        end do
        f_gases_str(len(f_gases_str):len(f_gases_str)) = ''
        str_gases => f_gases_str
    end function

    ! =========================================================================
    ! psat — Saturation pressure at temperature Ts
    !
    ! Wraps r4_ps() to accept and return arrays.
    ! Inputs Ts(:) in K;  outputs ps(:) in MPa.
    ! Results are NaN for temperatures outside [273.15 K, 647.096 K].
    ! =========================================================================
    pure subroutine psat(Ts, ps)
        real(dp), intent(in),  contiguous :: Ts(:)  ! Saturation temperature, K
        real(dp), intent(out), contiguous :: ps(:)  ! Saturation pressure, MPa
        ps = r4_ps(Ts)
    end subroutine

    ! =========================================================================
    ! Tsat — Saturation temperature at pressure ps
    !
    ! Wraps r4_Ts() to accept and return arrays.
    ! Inputs ps(:) in MPa;  outputs Ts(:) in K.
    ! Results are NaN for pressures outside [611 Pa, 22.064 MPa].
    ! =========================================================================
    pure subroutine Tsat(ps, Ts)
        real(dp), intent(in),  contiguous :: ps(:)  ! Saturation pressure, MPa
        real(dp), intent(out), contiguous :: Ts(:)  ! Saturation temperature, K
        Ts = r4_Ts(ps)
    end subroutine

    ! =========================================================================
    ! wp — General-purpose property dispatcher
    !
    ! Automatically determines which IF97 region applies to each (p, T) point,
    ! then calls the corresponding region subroutine (r1 or r2).
    !
    ! Inputs:  p(:) in MPa,  T(:) in K,  prop = property string
    ! Output:  res(:) in the property's native SI unit
    ! Property strings: 'v', 'u', 's', 'h', 'cp', 'cv', 'w'
    !
    ! If the region is not yet implemented (3, 5) the result element is NaN.
    ! =========================================================================
    pure subroutine wp(p, T, prop, res)
        real(dp), intent(in)         :: p(:), T(:)
        character(len=*), intent(in) :: prop
        real(dp), intent(out)        :: res(:)
        logical :: is1r
        integer(int32) :: i
        integer(int32) :: regions(size(p))
        procedure(rai), pointer :: fptr

        res = ieee_value(1.0_dp, ieee_quiet_nan)

        regions = find_region(p, T)
        is1r    = is1region(regions)   ! true if all points are in the same region

        if (is1r) then
            ! Optimised path: call once for the whole array
            fptr => get_r(regions(1))
            if (associated(fptr)) call fptr(p, T, prop, res)
        else
            ! Mixed regions: call element-by-element
            do i = 1, size(regions)
                fptr => get_r(regions(i))
                if (associated(fptr)) call fptr(p(i:i), T(i:i), prop, res(i:i))
            end do
        end if
    end subroutine

    ! =========================================================================
    ! wr — Return the IF97 region number for each (p, T) point
    ! =========================================================================
    pure subroutine wr(p, T, res)
        real(dp), intent(in)        :: p(:), T(:)
        integer(int32), intent(out) :: res(:)       ! 1..5, or -1 if outside all regions
        res = find_region(p, T)
    end subroutine

    ! =========================================================================
    ! wph — Return the thermodynamic phase for each (p, T) point
    ! =========================================================================
    pure subroutine wph(p, T, res)
        real(dp), intent(in)          :: p(:), T(:)
        character(len=1), intent(out) :: res(:)   ! 'l','v','c','s', or 'n'
        res = find_phase(p, T)
    end subroutine

    ! =========================================================================
    ! Kw — Ionisation constant of water
    !
    ! log₁₀(Kw) is returned;  Kw = [H⁺][OH⁻] / [H₂O]².
    ! Validity: 273.15 K ≤ T ≤ 1273.15 K,  0 ≤ p ≤ 1000 MPa.
    ! Not needed for steam piping network analysis but provided for completeness.
    ! =========================================================================
    pure subroutine Kw(T, rhow, k)
        real(dp), intent(in)  :: T(:)      ! Temperature, K
        real(dp), intent(in)  :: rhow(:)   ! Density, g/cm³
        real(dp), intent(out) :: k(:)      ! Ionisation constant (dimensionless)
        k = 10.0_dp**(-pKw(T, rhow))
    end subroutine

end module iapws__api
