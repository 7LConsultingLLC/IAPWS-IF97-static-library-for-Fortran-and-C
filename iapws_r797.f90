! =============================================================================
! iapws_r797.f90
!
! IAPWS-IF97 — Industrial Formulation 1997 for the Thermodynamic Properties
! of Water and Steam (IAPWS Release R7-97).
!
! This is the core thermodynamic module.  It implements:
!   Region 1  — Compressed liquid  (0 °C to 350 °C, up to 100 MPa)
!   Region 2  — Steam / vapour     (0 °C to 800 °C, low pressure)
!   Region 4  — Saturation curve   (0.01 °C to 374.14 °C critical point)
!               provides psat(T) and Tsat(p) directly without iteration
!
! Regions 3 and 5 are defined in the standard but not yet implemented here.
!
! --- How the formulation works -----------------------------------------------
! IAPWS-IF97 expresses all thermodynamic properties through a single
! dimensionless Gibbs free energy function γ(π, τ), where:
!
!   π = p / p*       (reduced pressure,    p* is a region-specific scale)
!   τ = T* / T       (reduced temperature, T* is a region-specific scale)
!
! Using dimensionless variables keeps the polynomial coefficients in a
! numerically well-conditioned range (~0 to ~100) and lets the same
! mathematical structure work across different pressure/temperature ranges.
!
! All thermodynamic properties are then analytical derivatives of γ:
!
!   Specific volume:         v  = (RT/p) · π · γ_π            [m³/kg]
!   Specific enthalpy:       h  = RT · τ · γ_τ                [kJ/kg]
!   Specific internal energy: u = RT · (τ·γ_τ − π·γ_π)       [kJ/kg]
!   Specific entropy:        s  = R · (τ·γ_τ − γ)             [kJ/(kg·K)]
!   Isobaric heat capacity:  cp = −R · τ² · γ_ττ             [kJ/(kg·K)]
!   Isochoric heat capacity: cv = f(γ_π, γ_ππ, γ_τ, γ_πτ, γ_ττ)
!   Speed of sound:          w  = f(same derivatives)          [m/s]
!
! where γ_π = ∂γ/∂π,  γ_τ = ∂γ/∂τ,  γ_ππ = ∂²γ/∂π²,  etc.
!
! Build order position: 03 (depends on iapws_common, iapws_r283)
! =============================================================================
module iapws__r797

    use iapws__common, only: int32, dp, T_KELVIN, ieee_value, ieee_quiet_nan
    use iapws__r283,   only: Tc_H2O, pc_H2O, rhoc_H2O
    implicit none(type,external)
    private

    ! =========================================================================
    ! PUBLIC — symbols visible to other modules
    ! =========================================================================
    public :: find_region, find_phase, is1region, get_r, rai
    public :: r1_v, r1_u, r1_s, r1_h, r1_cp, r1_cv, r1_w, r1  ! Region 1 (liquid)
    public :: r2_v, r2_u, r2_s, r2_h, r2_cp, r2_cv, r2_w, r2  ! Region 2 (vapour)
    public :: r4_ps, r4_Ts                                       ! Region 4 (saturation)

    ! =========================================================================
    ! SHARED PHYSICAL CONSTANTS
    ! =========================================================================
    real(dp), parameter :: Tc   = Tc_H2O     ! Critical temperature, 647.096 K
    real(dp), parameter :: pc   = pc_H2O     ! Critical pressure,     22.064 MPa
    real(dp), parameter :: rhoc = rhoc_H2O   ! Critical density,       322.0 kg/m³

    ! Specific gas constant for water: R = R_universal / M_water
    !   R_universal = 8.314472 J/(mol·K),  M_water = 18.01528 g/mol
    ! Used in RT/p to convert dimensionless gamma derivatives to physical units.
    real(dp), parameter :: R = 0.461526_dp   ! kJ/(kg·K)

    ! =========================================================================
    ! REGION 1 PARAMETERS — Compressed / saturated liquid
    !
    ! Validity: 273.15 K ≤ T ≤ 623.15 K (0 °C to 350 °C)
    !           p_sat(T) ≤ p ≤ 100 MPa
    !
    ! Scale factors for the reduced variables:
    !   π = p / p*   with p* = 16.53 MPa  (chosen to centre the liquid region)
    !   τ = T* / T   with T* = 1386 K     (= 2 × 693 K, chosen similarly)
    !
    ! The Gibbs free energy γ is expressed as a sum over 34 (I, J, n) triplets:
    !   γ(π, τ) = Σ nᵢ · (7.1 − π)^Iᵢ · (τ − 1.222)^Jᵢ
    ! The offsets 7.1 and 1.222 shift the expansions to a point near the
    ! middle of the region, improving numerical accuracy.
    ! =========================================================================
    real(dp), parameter :: r1_ps   = 16.53_dp    ! p*, pressure scale,     MPa
    real(dp), parameter :: r1_Ts   = 1386.0_dp   ! T*, temperature scale,  K
    real(dp), parameter :: r1_Tmin = 273.15_dp   ! Lower T bound,          K (0 °C)
    real(dp), parameter :: r1_Tmax = 623.15_dp   ! Upper T bound,          K (350 °C)
    real(dp), parameter :: r1_pmax = 100.0_dp    ! Upper p bound,          MPa

    ! Coefficient table for Region 1 Gibbs free energy.
    ! Each row: [ I  (power of π term),  J  (power of τ term),  n (coefficient) ]
    ! 34 rows in total (IAPWS-IF97 Table 2).
    real(dp) :: r1_IJn_g(34, 3) = transpose(reshape([&
          +0.0_dp,  -2.0_dp, +0.14632971213167d0,   &
          +0.0_dp,  -1.0_dp, -0.84548187169114d0,   &
          +0.0_dp,   0.0_dp, -0.37563603672040d1,   &
          +0.0_dp,  +1.0_dp, +0.33855169168385d1,   &
          +0.0_dp,  +2.0_dp, -0.95791963387872d0,   &
          +0.0_dp,  +3.0_dp, +0.15772038513228d0,   &
          +0.0_dp,  +4.0_dp, -0.16616417199501d-1,  &
          +0.0_dp,  +5.0_dp, +0.81214629983568d-3,  &
          +1.0_dp,  -9.0_dp, +0.28319080123804d-3,  &
          +1.0_dp,  -7.0_dp, -0.60706301565874d-3,  &
          +1.0_dp,  -1.0_dp, -0.18990068218419d-1,  &
          +1.0_dp,   0.0_dp, -0.32529748770505d-1,  &
          +1.0_dp,  +1.0_dp, -0.21841717175414d-1,  &
          +1.0_dp,  +3.0_dp, -0.52838357969930d-4,  &
          +2.0_dp,  -3.0_dp, -0.47184321073267d-3,  &
          +2.0_dp,   0.0_dp, -0.30001780793026d-3,  &
          +2.0_dp,  +1.0_dp, +0.47661393906987d-4,  &
          +2.0_dp,  +3.0_dp, -0.44141845330846d-5,  &
          +2.0_dp, +17.0_dp, -0.72694996297594d-15, &
          +3.0_dp,  -4.0_dp, -0.31679644845054d-4,  &
          +3.0_dp,   0.0_dp, -0.28270797985312d-5,  &
          +3.0_dp,  +6.0_dp, -0.85205128120103d-9,  &
          +4.0_dp,  -5.0_dp, -0.22425281908000d-5,  &
          +4.0_dp,  -2.0_dp, -0.65171222895601d-6,  &
          +4.0_dp, +10.0_dp, -0.14341729937924d-12, &
          +5.0_dp,  -8.0_dp, -0.40516996860117d-6,  &
          +8.0_dp, -11.0_dp, -0.12734301741641d-8,  &
          +8.0_dp,  -6.0_dp, -0.17424871230634d-9,  &
         +21.0_dp, -29.0_dp, -0.68762131295531d-18, &
         +23.0_dp, -31.0_dp, +0.14478307828521d-19, &
         +29.0_dp, -38.0_dp, +0.26335781662795d-22, &
         +30.0_dp, -39.0_dp, -0.11947622640071d-22, &
         +31.0_dp, -40.0_dp, +0.18228094581404d-23, &
         +32.0_dp, -41.0_dp, -0.93537087292458d-25  &
    ], [3, 34]))

    ! =========================================================================
    ! REGION 2 PARAMETERS — Steam / superheated and saturated vapour
    !
    ! Validity: 273.15 K ≤ T ≤ 1073.15 K,  0 < p ≤ p_sat(T)
    !           (split internally into sub-regions 2a, 2b, 2c — not needed
    !            for the saturation-curve application of this library)
    !
    ! Scale factors:
    !   π = p / p*   with p* = 1 MPa
    !   τ = T* / T   with T* = 540 K
    !
    ! The Gibbs free energy is split into ideal-gas and residual parts:
    !   γ(π, τ) = γ₀(π, τ) + γᵣ(π, τ)
    !
    ! Ideal-gas part (9 terms, Table 10 in the IAPWS-IF97 release document --
    ! not Table 15, which is the Region 1/2 computer-program verification table):
    !   γ₀ = ln(π) + Σ n⁰ᵢ · τ^J⁰ᵢ
    !   This is the contribution of a perfect gas at the same T, p.
    !
    ! Residual part (43 terms, Table 11 in the release document -- not Table 16,
    ! which is a different, 13-term table for the metastable-vapor extension):
    !   γᵣ = Σ nᵢ · π^Iᵢ · (τ − 0.5)^Jᵢ
    !   This corrects the ideal-gas model for real-gas intermolecular forces.
    !   CORRECTED 2026-07-11: r2_IJn_gr row 1 (I=1,J=0) had n = -1.7731742473213d-2,
    !   an exponent off by 10x from the released -1.7731742473213d-3. Found via a
    !   NIST WebBook comparison sweep showing v_g increasingly low with pressure
    !   (-0.3% at 15 psig to -4.6% at 350 psig) -- consistent with this term, since
    !   J=0 makes it a temperature-independent constant added to gamma_r_pi, whose
    !   relative effect on v grows as 1/pi shrinks with increasing pressure.
    !   Verified against both the official IAPWS-IF97 PDF (Table 11) and the
    !   independent open-source jjgomera/iapws implementation; all other 42
    !   coefficients matched exactly.
    ! =========================================================================
    real(dp), parameter :: r2_T1min =  273.15_dp  ! Sub-region 2a lower bound, K
    real(dp), parameter :: r2_T1max =  623.15_dp  ! Sub-region 2a upper bound, K
    real(dp), parameter :: r2_T2min = r2_T1max    ! Sub-region 2b lower bound, K
    real(dp), parameter :: r2_T2max =  863.15_dp  ! Sub-region 2b upper bound, K
    real(dp), parameter :: r2_T3min = r2_T2max    ! Sub-region 2c lower bound, K
    real(dp), parameter :: r2_T3max = 1073.15_dp  ! Sub-region 2c upper bound, K
    real(dp), parameter :: r2_pmin  =   0.000_dp  ! Lower p bound, MPa
    real(dp), parameter :: r2_pmax  = 100.0_dp    ! Upper p bound, MPa
    real(dp), parameter :: r2_ps    =   1.0_dp    ! p*, pressure scale,     MPa
    real(dp), parameter :: r2_Ts    = 540.0_dp    ! T*, temperature scale,  K

    ! Ideal-gas part coefficients: columns are (J0, n0), 9 terms (Table 10)
    real(dp) :: r2_Jn0(9, 2) = transpose(reshape([ &
         0.0_dp, -9.6927686500217d0,   &
         1.0_dp,  1.0086655968018d1,   &
        -5.0_dp, -5.6087911283020d-3,  &
        -4.0_dp,  7.1452738081455d-2,  &
        -3.0_dp, -4.0710498223928d-1,  &
        -2.0_dp,  1.4240819171444d0,   &
        -1.0_dp, -4.3839511319450d0,   &
         2.0_dp, -2.8408632460772d-1,  &
         3.0_dp,  2.1268463753307d-2   &
    ], [2, 9]))

    ! Residual part coefficients: columns are (I, J, n), 43 terms (Table 11)
    real(dp) :: r2_IJn_gr(43, 3) = transpose(reshape([ &
         1.0_dp,  0.0_dp, -1.7731742473213d-3,  &
         1.0_dp,  1.0_dp, -1.7834862292358d-2,  &
         1.0_dp,  2.0_dp, -4.5996013696365d-2,  &
         1.0_dp,  3.0_dp, -5.7581259083432d-2,  &
         1.0_dp,  6.0_dp, -5.0325278727930d-2,  &
         2.0_dp,  1.0_dp, -3.3032641670203d-5,  &
         2.0_dp,  2.0_dp, -1.8948987516315d-4,  &
         2.0_dp,  4.0_dp, -3.9392777243355d-3,  &
         2.0_dp,  7.0_dp, -4.3797295650573d-2,  &
         2.0_dp, 36.0_dp, -2.6674547914087d-5,  &
         3.0_dp,  0.0_dp,  2.0481737692309d-8,  &
         3.0_dp,  1.0_dp,  4.3870667284435d-7,  &
         3.0_dp,  3.0_dp, -3.2277677238570d-5,  &
         3.0_dp,  6.0_dp, -1.5033924542148d-3,  &
         3.0_dp, 35.0_dp, -4.0668253562649d-2,  &
         4.0_dp,  1.0_dp, -7.8847309559367d-10, &
         4.0_dp,  2.0_dp,  1.2790717852285d-8,  &
         4.0_dp,  3.0_dp,  4.8225372718507d-7,  &
         5.0_dp,  7.0_dp,  2.2922076337661d-6,  &
         6.0_dp,  3.0_dp, -1.6714766451061d-11, &
         6.0_dp, 16.0_dp, -2.1171472321355d-3,  &
         6.0_dp, 35.0_dp, -2.3895741934104d1,   &
         7.0_dp,  0.0_dp, -5.9059564324270d-18, &
         7.0_dp, 11.0_dp, -1.2621808899101d-6,  &
         7.0_dp, 25.0_dp, -3.8946842435739d-2,  &
         8.0_dp,  8.0_dp,  1.1256211360459d-11, &
         8.0_dp, 36.0_dp, -8.2311340897998d0,   &
         9.0_dp, 13.0_dp,  1.9809712802088d-8,  &
        10.0_dp,  4.0_dp,  1.0406965210174d-19, &
        10.0_dp, 10.0_dp, -1.0234747095929d-13, &
        10.0_dp, 14.0_dp, -1.0018179379511d-9,  &
        16.0_dp, 29.0_dp, -8.0882908646985d-11, &
        16.0_dp, 50.0_dp,  1.0693031879409d-1,  &
        18.0_dp, 57.0_dp, -3.3662250574171d-1,  &
        20.0_dp, 20.0_dp,  8.9185845355421d-25, &
        20.0_dp, 35.0_dp,  3.0629316876232d-13, &
        20.0_dp, 48.0_dp, -4.2002467698208d-6,  &
        21.0_dp, 21.0_dp, -5.9056029685639d-26, &
        22.0_dp, 53.0_dp,  3.7826947613457d-6,  &
        23.0_dp, 39.0_dp, -1.2768608934681d-15, &
        24.0_dp, 26.0_dp,  7.3087610595061d-29, &
        24.0_dp, 40.0_dp,  5.5414715350778d-17, &
        24.0_dp, 58.0_dp, -9.4369707241210d-7   &
    ], [3, 43]))

    ! =========================================================================
    ! REGION 3 PARAMETERS — Supercritical / near-critical (not yet implemented)
    ! =========================================================================
    real(dp), parameter :: r3_Tmin = 623.15_dp   ! Lower T bound, K
    real(dp), parameter :: r3_pmax = 100.0_dp    ! Upper p bound, MPa

    ! =========================================================================
    ! REGION 4 PARAMETERS — Saturation curve (the two-phase boundary)
    !
    ! Region 4 is the phase boundary between liquid (Region 1) and vapour
    ! (Region 2).  Along this curve, liquid and vapour coexist at the same
    ! T and p.  This library uses Region 4 to convert between saturation
    ! pressure and saturation temperature without any iteration.
    !
    ! Two explicit equations are provided (IAPWS-IF97, Eqs. 30 and 31):
    !   psat(T)  — saturation pressure given temperature
    !   Tsat(p)  — saturation temperature given pressure
    !
    ! Both use the same 10 empirical coefficients n(1..10).
    ! =========================================================================
    real(dp) :: r4_n(10) = [  &
        +0.11670521452767e4_dp,   &  ! n1
        -0.72421316703206e6_dp,   &  ! n2
        -0.1707384694009292e2_dp, &  ! n3
        +0.12020824702470e5_dp,   &  ! n4
        -0.32325550322333e7_dp,   &  ! n5
        +0.14915108613530e2_dp,   &  ! n6
        -0.48232657361591e4_dp,   &  ! n7
        +0.40511340542057e6_dp,   &  ! n8
        -0.23855557567849_dp,     &  ! n9  — appears in the θ expression
        +0.65017534844798e3_dp    &  ! n10 — appears in the θ expression
    ]

    ! Validity bounds for the Region 4 saturation functions
    real(dp), parameter :: r4_Tmin  = 273.15_dp      ! Lower T bound for psat(T), K  (0 °C)
    real(dp), parameter :: r4_Tmax  = 647.096_dp     ! Upper T bound for psat(T), K  (critical point)
    real(dp), parameter :: r4_pmin  = 611.213e-6_dp  ! Lower p bound for Tsat(p), MPa  (611 Pa, triple point)
    real(dp), parameter :: r4_pmax  = 22.064_dp      ! Upper p bound for Tsat(p), MPa  (critical point)
    real(dp), parameter :: r4_Tstar = 1.0_dp         ! T* = 1 K  (coefficients absorb the scale)
    real(dp), parameter :: r4_Pstar = 1.0_dp         ! p* = 1 MPa

    ! =========================================================================
    ! REGION 5 PARAMETERS — High-temperature steam (not yet implemented)
    ! =========================================================================
    real(dp), parameter :: r5_Tmin = 1073.15_dp  ! Lower T bound, K
    real(dp), parameter :: r5_Tmax = 2273.15_dp  ! Upper T bound, K
    real(dp), parameter :: r5_pmin =    0.000_dp ! Lower p bound, MPa
    real(dp), parameter :: r5_pmax =   50.0_dp   ! Upper p bound, MPa

    ! =========================================================================
    ! ABSTRACT INTERFACE — type of procedure pointer used by wp() dispatcher
    !
    ! rai defines the call signature shared by r1() and r2() dispatch routines.
    ! wp() in iapws_api selects the correct region routine via a procedure
    ! pointer of this type, avoiding a large if/select in the public API.
    ! =========================================================================
    abstract interface
        pure subroutine rai(p, T, prop, res)
            use iapws__common, only: dp
            implicit none(type,external)
            real(dp), intent(in)         :: p(:)
            real(dp), intent(in)         :: T(:)
            character(len=*), intent(in) :: prop
            real(dp), intent(out)        :: res(:)
        end subroutine rai
    end interface

contains

    ! =========================================================================
    ! FIND_REGION — identify which IAPWS-IF97 region a (p, T) point falls in
    !
    ! Returns: 1 (liquid), 2 (vapour/steam), 3 (supercritical), 4 (saturation),
    !          5 (high-temperature steam), or -1 (outside all defined regions).
    !
    ! Note: Region 4 is the saturation CURVE (a line in p-T space), not an area.
    ! find_region cannot return 4 because a random (p, T) point is never exactly
    ! on the curve.  Region 4 is handled separately via psat/Tsat.
    !
    ! CAUTION — boundary asymmetry when p IS exactly on the saturation curve
    ! (e.g. p = r4_ps(T), which is deliberate, not random, whenever a caller
    ! evaluates properties at a saturation state): the Region 1 test below
    ! runs first (p >= ps -> 1), then the Region 2 test runs after and
    ! overwrites it (p <= ps -> 2) because both conditions are true at
    ! p == ps. The Region 2 (vapour) result therefore always wins at exact
    ! saturation, and Region 1 (liquid) is unreachable there. Do not rely on
    ! find_region/wp/wr to obtain saturated-LIQUID properties: call r1_* and
    ! r2_* directly at (p, T) instead, as steam_saturation_mix.f90 does.
    ! =========================================================================
    pure elemental function find_region(p, T) result(res)
        real(dp), intent(in) :: p   ! Pressure in MPa
        real(dp), intent(in) :: T   ! Temperature in K
        integer(int32) :: res
        real(dp) :: ps, p23, T23

        res = -1
        ps = r4_ps(T)  ! Saturation pressure at this temperature — used to
                        ! decide if we are above (liquid) or below (vapour) the curve

        ! Region 1: compressed / saturated liquid
        if ((T >= r1_Tmin) .and. (T <= r1_Tmax)) then
            if ((p >= ps) .and. (p <= r1_pmax)) res = 1
        end if

        ! Region 2: vapour — sub-region 2a (T up to 350 °C)
        if ((T >= r2_T1min) .and. (T <= r2_T1max)) then
            if ((p > r2_pmin) .and. (p <= ps))   res = 2
        end if

        ! Region 2: vapour — sub-region 2b (350 °C to 590 °C)
        if ((T >= r2_T2min) .and. (T <= r2_T2max)) then
            ! TODO: replace with actual boundary equation B23(T) between Regions 2 and 3
            p23 = 100.0_dp
            if ((p > r2_pmin) .and. (p <= p23))  res = 2
        end if

        ! Region 2: vapour — sub-region 2c (590 °C to 800 °C)
        if ((T >= r2_T3min) .and. (T <= r2_T3max)) then
            if ((p > r2_pmin) .and. (p <= r2_pmax)) res = 2
        end if

        ! Region 3: supercritical / near-critical fluid
        ! TODO: replace T23/p23 with actual B23 boundary equation
        T23 = 1073.15_dp
        p23 =   10.0_dp
        if ((T >= r3_Tmin) .and. (T <= T23)) then
            if ((p >= p23) .and. (p <= r3_pmax)) res = 3
        end if

        ! Region 5: high-temperature steam
        if ((T >= r5_Tmin) .and. (T <= r5_Tmax)) then
            if ((p >= r5_pmin) .and. (p <= r5_pmax)) res = 5
        end if

    end function find_region

    ! =========================================================================
    ! FIND_PHASE — return a single character identifying the thermodynamic phase
    ! =========================================================================
    pure elemental function find_phase(p, T) result(res)
        real(dp), intent(in) :: p   ! Pressure in MPa
        real(dp), intent(in) :: T   ! Temperature in K
        character(len=1) :: res     ! 'l'=liquid, 'v'=vapour, 'c'=supercritical,
                                    ! 's'=saturation, 'n'=unknown
        integer(int32) :: region
        region = find_region(p, T)
        select case (region)
            case (1);       res = 'l'
            case (2);       res = 'v'
            case (3);       res = 'c'
            case (4);       res = 's'
            case (5);       res = 'v'
            case default;   res = 'n'
        end select
    end function find_phase

    ! =========================================================================
    ! IS1REGION — intended to return .true. only if all elements of the
    ! regions array are the same region number (used to enable an optimised
    ! single-dispatch path in wp(), vs. looping per-element for a mixed-region
    ! array call).
    !
    ! SUSPECTED BUG: the comparison below is `regions(i) /= regions(i)`, i.e.
    ! each element compared to itself, which is always false. As written this
    ! function always returns .true. regardless of input (the likely intent
    ! was `regions(i) /= regions(1)`). Net effect on wp(): the "all regions
    ! identical" fast path is always taken, but wp()'s slow path loops over
    ! get_r() per element anyway, so array calls spanning mixed regions still
    ! resolve correctly per-element -- this has not been confirmed to cause
    ! incorrect output, but the function does not do what its name/comment
    ! claim. Left unchanged pending confirmation/fix in a dedicated pass.
    ! =========================================================================
    pure function is1region(regions) result(res)
        integer(int32), intent(in) :: regions(:)
        logical :: res
        integer(int32) :: i
        res = .true.
        do i = 2, size(regions)
            if (regions(i) /= regions(i)) then
                res = .false.
                exit
            end if
        end do
    end function is1region

    ! =========================================================================
    ! GET_R — return a procedure pointer to the correct region subroutine
    !
    ! The wp() dispatcher in iapws_api calls this so it can call r1() or r2()
    ! through a single pointer without a hard-coded select case.
    ! Returns null() for regions that are not yet implemented (3, 5).
    ! =========================================================================
    pure function get_r(region) result(fptr)
        integer(int32), intent(in) :: region
        procedure(rai), pointer :: fptr
        nullify(fptr)
        select case (region)
            case (1);   fptr => r1
            case (2);   fptr => r2
            case default; fptr => null()
        end select
    end function get_r

    ! =========================================================================
    ! REGION 1 — Compressed / saturated liquid
    !
    ! Internal γ functions (dimensionless Gibbs free energy and its derivatives):
    !   r1_g   = γ           (Gibbs free energy itself — used only for entropy)
    !   r1_gp  = ∂γ/∂π       (first derivative w.r.t. reduced pressure)
    !   r1_gt  = ∂γ/∂τ       (first derivative w.r.t. reduced temperature)
    !   r1_gpp = ∂²γ/∂π²     (second derivative w.r.t. π — needed for cv and w)
    !   r1_gtt = ∂²γ/∂τ²     (second derivative w.r.t. τ — needed for cp, cv, w)
    !   r1_gpt = ∂²γ/∂π∂τ   (mixed derivative — needed for cv and w)
    ! =========================================================================

    pure elemental function r1_g(p, T) result(res)
        ! Dimensionless Gibbs free energy γ(π, τ) for Region 1.
        ! Sum of 34 polynomial terms from IAPWS-IF97 Table 2.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        tau = r1_Ts / T       ! reduced temperature  τ = T*/T
        pi  = p  / r1_ps      ! reduced pressure     π = p/p*
        res = sum(r1_IJn_g(:,3) * (7.1_dp - pi)**r1_IJn_g(:,1) * &
                                  (tau - 1.222_dp)**r1_IJn_g(:,2))
    end function r1_g

    pure elemental function r1_gp(p, T) result(res)
        ! ∂γ/∂π — used to compute specific volume and internal energy.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        tau = r1_Ts / T
        pi  = p  / r1_ps
        res = sum(-r1_IJn_g(:,3) * r1_IJn_g(:,1) * &
                   (7.1_dp - pi)**(r1_IJn_g(:,1) - 1.0_dp) * &
                   (tau - 1.222_dp)**r1_IJn_g(:,2))
    end function r1_gp

    pure elemental function r1_gt(p, T) result(res)
        ! ∂γ/∂τ — used to compute enthalpy, entropy, and internal energy.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        tau = r1_Ts / T
        pi  = p  / r1_ps
        res = sum(r1_IJn_g(:,3) * (7.1_dp - pi)**r1_IJn_g(:,1) * &
                  r1_IJn_g(:,2) * (tau - 1.222_dp)**(r1_IJn_g(:,2) - 1.0_dp))
    end function r1_gt

    pure elemental function r1_gpp(p, T) result(res)
        ! ∂²γ/∂π² — second derivative w.r.t. pressure; used in cv and speed of sound.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        tau = r1_Ts / T
        pi  = p  / r1_ps
        res = sum(r1_IJn_g(:,3) * r1_IJn_g(:,1) * (r1_IJn_g(:,1) - 1.0_dp) * &
                  (7.1_dp - pi)**(r1_IJn_g(:,1) - 2.0_dp) * &
                  (tau - 1.222_dp)**r1_IJn_g(:,2))
    end function r1_gpp

    pure elemental function r1_gtt(p, T) result(res)
        ! ∂²γ/∂τ² — second derivative w.r.t. temperature; used in cp, cv, and speed of sound.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        tau = r1_Ts / T
        pi  = p  / r1_ps
        res = sum(r1_IJn_g(:,3) * (7.1_dp - pi)**r1_IJn_g(:,1) * &
                  r1_IJn_g(:,2) * (r1_IJn_g(:,2) - 1.0_dp) * &
                  (tau - 1.222_dp)**(r1_IJn_g(:,2) - 2.0_dp))
    end function r1_gtt

    pure elemental function r1_gpt(p, T) result(res)
        ! ∂²γ/∂π∂τ — mixed derivative; used in cv and speed of sound.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        tau = r1_Ts / T
        pi  = p  / r1_ps
        res = sum(-r1_IJn_g(:,3) * r1_IJn_g(:,1) * &
                   (7.1_dp - pi)**(r1_IJn_g(:,1) - 1.0_dp) * &
                   r1_IJn_g(:,2) * (tau - 1.222_dp)**(r1_IJn_g(:,2) - 1.0_dp))
    end function r1_gpt

    ! -----------------------------------------------------------------------
    ! Region 1 public property functions
    ! All return SI-compatible units — same as Region 2 functions below.
    ! -----------------------------------------------------------------------

    pure elemental function r1_v(p, T) result(res)
        ! Specific volume, m³/kg.
        ! Formula: v = (RT/p) · π · γ_π · 10⁻³
        ! The 10⁻³ factor converts from L/kg (since R is in kJ/(kg·K) and
        ! p is in MPa, the ratio RT/p has units of kJ/MPa = L/kg = 10⁻³ m³/kg).
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi
        pi  = p / r1_ps
        res = R * T / p * pi * r1_gp(p, T) * 1.0d-3
    end function r1_v

    pure elemental function r1_u(p, T) result(res)
        ! Specific internal energy, kJ/kg.
        ! u = RT · (τ·γ_τ − π·γ_π)
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        pi  = p  / r1_ps
        tau = r1_Ts / T
        res = R * T * (tau * r1_gt(p, T) - pi * r1_gp(p, T))
    end function r1_u

    pure elemental function r1_s(p, T) result(res)
        ! Specific entropy, kJ/(kg·K).
        ! s = R · (τ·γ_τ − γ)
        real(dp), intent(in) :: p, T
        real(dp) :: res, tau
        tau = r1_Ts / T
        res = R * (tau * r1_gt(p, T) - r1_g(p, T))
    end function r1_s

    pure elemental function r1_h(p, T) result(res)
        ! Specific enthalpy, kJ/kg.
        ! h = RT · τ · γ_τ
        real(dp), intent(in) :: p, T
        real(dp) :: res, tau
        tau = r1_Ts / T
        res = R * T * tau * r1_gt(p, T)
    end function r1_h

    pure elemental function r1_cp(p, T) result(res)
        ! Specific isobaric heat capacity, kJ/(kg·K).
        ! cp = −R · τ² · γ_ττ
        real(dp), intent(in) :: p, T
        real(dp) :: res, tau
        tau = r1_Ts / T
        res = -R * tau**2.0_dp * r1_gtt(p, T)
    end function r1_cp

    pure elemental function r1_cv(p, T) result(res)
        ! Specific isochoric (constant-volume) heat capacity, kJ/(kg·K).
        ! cv = R · [−τ²·γ_ττ + (γ_π − τ·γ_πτ)² / γ_ππ]
        ! This differs from cp because cp assumes constant pressure while cv
        ! assumes constant volume; the second term corrects for compressibility.
        real(dp), intent(in) :: p, T
        real(dp) :: res, tau
        tau = r1_Ts / T
        res = R * (-tau**2.0_dp * r1_gtt(p, T) + &
                   (r1_gp(p, T) - tau * r1_gpt(p, T))**2.0_dp / r1_gpp(p, T))
    end function r1_cv

    pure elemental function r1_w(p, T) result(res)
        ! Speed of sound, m/s.
        ! w² = 1000·RT · γ_π² / [γ_π² − γ_ππ · (γ_π − τ·γ_πτ)² / (τ²·γ_ττ)]
        ! The 1000 factor converts R from kJ/(kg·K) to J/(kg·K) so the result
        ! of √(RT) is in m/s rather than (m/s)/√1000.
        real(dp), intent(in) :: p, T
        real(dp) :: res, tau
        tau = r1_Ts / T
        res = 1.0d3 * R * T * (r1_gp(p, T)**2.0_dp / &
              ((r1_gp(p, T) - tau * r1_gpt(p, T))**2.0_dp / &
               (tau**2.0_dp * r1_gtt(p, T)) - r1_gpp(p, T)))
        res = sqrt(res)
    end function r1_w

    ! Region 1 array dispatch subroutine — selects the correct scalar function
    ! based on a property name string and applies it to the p(:), T(:) arrays.
    pure subroutine r1(p, T, prop, res)
        real(dp), intent(in)         :: p(:), T(:)
        character(len=*), intent(in) :: prop
        real(dp), intent(out)        :: res(:)
        select case (prop)
            case ('v');     res = r1_v (p, T)
            case ('u');     res = r1_u (p, T)
            case ('s');     res = r1_s (p, T)
            case ('h');     res = r1_h (p, T)
            case ('cp');    res = r1_cp(p, T)
            case ('cv');    res = r1_cv(p, T)
            case ('w');     res = r1_w (p, T)
            case default;   res = ieee_value(1.0_dp, ieee_quiet_nan)
        end select
    end subroutine r1

    ! =========================================================================
    ! REGION 2 — Steam / saturated and superheated vapour
    !
    ! γ = γ₀(π, τ) + γᵣ(π, τ)
    !
    ! Ideal-gas part derivatives are functions of τ only (plus ln π in γ₀).
    ! Residual part derivatives depend on both π and τ.
    ! =========================================================================

    ! -- Ideal-gas part -------------------------------------------------------

    pure elemental function r2_g0(p, T) result(res)
        ! γ₀ = ln(π) + Σ n⁰ᵢ · τ^J⁰ᵢ  (ideal-gas Gibbs free energy)
        real(dp), intent(in) :: p, T
        real(dp) :: res, tau
        tau = r2_Ts / T
        res = log(p / r2_ps) + sum(r2_Jn0(:,2) * tau**r2_Jn0(:,1))
    end function r2_g0

    pure elemental function r2_g0t(T) result(res)
        ! ∂γ₀/∂τ  (ideal-gas part, first derivative w.r.t. τ)
        ! Note: no pressure argument — the ln(π) term in γ₀ drops out on differentiation.
        real(dp), intent(in) :: T
        real(dp) :: res, tau
        tau = r2_Ts / T
        res = sum(r2_Jn0(:,2) * r2_Jn0(:,1) * tau**(r2_Jn0(:,1) - 1.0_dp))
    end function r2_g0t

    pure elemental function r2_g0tt(T) result(res)
        ! ∂²γ₀/∂τ²  (ideal-gas part, second derivative w.r.t. τ)
        real(dp), intent(in) :: T
        real(dp) :: res, tau
        tau = r2_Ts / T
        res = sum(r2_Jn0(:,2) * r2_Jn0(:,1) * (r2_Jn0(:,1) - 1.0_dp) * &
                  tau**(r2_Jn0(:,1) - 2.0_dp))
    end function r2_g0tt

    ! -- Residual part --------------------------------------------------------

    pure elemental function r2_gr(p, T) result(res)
        ! γᵣ = Σ nᵢ · π^Iᵢ · (τ − 0.5)^Jᵢ  (residual Gibbs free energy)
        ! The offset 0.5 in (τ − 0.5) centres the expansion around τ ≈ 0.5,
        ! which corresponds roughly to 1080 K — the middle of Region 2.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        pi  = p  / r2_ps
        tau = r2_Ts / T
        res = sum(r2_IJn_gr(:,3) * pi**r2_IJn_gr(:,1) * &
                  (tau - 0.5_dp)**r2_IJn_gr(:,2))
    end function r2_gr

    pure elemental function r2_grp(p, T) result(res)
        ! ∂γᵣ/∂π — residual part, first derivative w.r.t. reduced pressure.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        pi  = p  / r2_ps
        tau = r2_Ts / T
        res = sum(r2_IJn_gr(:,3) * r2_IJn_gr(:,1) * &
                  pi**(r2_IJn_gr(:,1) - 1.0_dp) * (tau - 0.5_dp)**r2_IJn_gr(:,2))
    end function r2_grp

    pure elemental function r2_grpp(p, T) result(res)
        ! ∂²γᵣ/∂π² — residual part, second derivative w.r.t. π.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        pi  = p  / r2_ps
        tau = r2_Ts / T
        res = sum(r2_IJn_gr(:,3) * r2_IJn_gr(:,1) * (r2_IJn_gr(:,1) - 1.0_dp) * &
                  pi**(r2_IJn_gr(:,1) - 2.0_dp) * (tau - 0.5_dp)**r2_IJn_gr(:,2))
    end function r2_grpp

    pure elemental function r2_grt(p, T) result(res)
        ! ∂γᵣ/∂τ — residual part, first derivative w.r.t. τ.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        pi  = p  / r2_ps
        tau = r2_Ts / T
        res = sum(r2_IJn_gr(:,3) * pi**r2_IJn_gr(:,1) * r2_IJn_gr(:,2) * &
                  (tau - 0.5_dp)**(r2_IJn_gr(:,2) - 1.0_dp))
    end function r2_grt

    pure elemental function r2_grtt(p, T) result(res)
        ! ∂²γᵣ/∂τ² — residual part, second derivative w.r.t. τ.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        pi  = p  / r2_ps
        tau = r2_Ts / T
        res = sum(r2_IJn_gr(:,3) * pi**r2_IJn_gr(:,1) * r2_IJn_gr(:,2) * &
                  (r2_IJn_gr(:,2) - 1.0_dp) * (tau - 0.5_dp)**(r2_IJn_gr(:,2) - 2.0_dp))
    end function r2_grtt

    pure elemental function r2_grpt(p, T) result(res)
        ! ∂²γᵣ/∂π∂τ — residual part, mixed second derivative.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        pi  = p  / r2_ps
        tau = r2_Ts / T
        res = sum(r2_IJn_gr(:,3) * r2_IJn_gr(:,1) * &
                  pi**(r2_IJn_gr(:,1) - 1.0_dp) * r2_IJn_gr(:,2) * &
                  (tau - 0.5_dp)**(r2_IJn_gr(:,2) - 1.0_dp))
    end function r2_grpt

    ! -- Region 2 public property functions -----------------------------------
    ! All properties use (γ₀ + γᵣ) and their derivatives.
    ! Notation: g0t = ∂γ₀/∂τ,  grt = ∂γᵣ/∂τ,  etc.

    pure elemental function r2_v(p, T) result(res)
        ! Specific volume, m³/kg.
        ! v = (RT/p) · (1 + π·γᵣ_π) · 10⁻³
        ! For ideal gas: γᵣ = 0 and γ₀_π = 1/π, giving v = RT/p (ideal gas law).
        ! The residual term π·γᵣ_π corrects for real-gas behaviour.
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi
        pi  = p / r2_ps
        res = R * T / p * (1.0_dp + pi * r2_grp(p, T)) * 1.0d-3
    end function r2_v

    pure elemental function r2_h(p, T) result(res)
        ! Specific enthalpy, kJ/kg.
        ! h = RT · τ · (γ₀_τ + γᵣ_τ)
        real(dp), intent(in) :: p, T
        real(dp) :: res, tau
        tau = r2_Ts / T
        res = R * T * tau * (r2_g0t(T) + r2_grt(p, T))
    end function r2_h

    pure elemental function r2_u(p, T) result(res)
        ! Specific internal energy, kJ/kg.
        ! u = h − pv = RT · [τ·(γ₀_τ + γᵣ_τ) − (1 + π·γᵣ_π)]
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau
        pi  = p  / r2_ps
        tau = r2_Ts / T
        res = R * T * (tau * (r2_g0t(T) + r2_grt(p, T)) - (1.0_dp + pi * r2_grp(p, T)))
    end function r2_u

    pure elemental function r2_s(p, T) result(res)
        ! Specific entropy, kJ/(kg·K).
        ! s = R · [τ·(γ₀_τ + γᵣ_τ) − (γ₀ + γᵣ)]
        real(dp), intent(in) :: p, T
        real(dp) :: res, tau
        tau = r2_Ts / T
        res = R * (tau * (r2_g0t(T) + r2_grt(p, T)) - (r2_g0(p, T) + r2_gr(p, T)))
    end function r2_s

    pure elemental function r2_cp(p, T) result(res)
        ! Specific isobaric heat capacity, kJ/(kg·K).
        ! cp = −R · τ² · (γ₀_ττ + γᵣ_ττ)
        real(dp), intent(in) :: p, T
        real(dp) :: res, tau
        tau = r2_Ts / T
        res = -R * tau**2.0_dp * (r2_g0tt(T) + r2_grtt(p, T))
    end function r2_cp

    pure elemental function r2_cv(p, T) result(res)
        ! Specific isochoric heat capacity, kJ/(kg·K).
        ! cv = R · [−τ²·(γ₀_ττ + γᵣ_ττ) − (1 + π·γᵣ_π − τ·π·γᵣ_πτ)² / (1 − π²·γᵣ_ππ)]
        ! The second term is the compressibility correction (zero for ideal gas).
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau, grp, grpt, grpp, g0tt_grtt
        pi        = p  / r2_ps
        tau       = r2_Ts / T
        grp       = r2_grp (p, T)
        grpt      = r2_grpt(p, T)
        grpp      = r2_grpp(p, T)
        g0tt_grtt = r2_g0tt(T) + r2_grtt(p, T)
        res = R * (-tau**2.0_dp * g0tt_grtt - &
                   (1.0_dp + pi * grp - tau * pi * grpt)**2.0_dp / &
                   (1.0_dp - pi**2.0_dp * grpp))
    end function r2_cv

    pure elemental function r2_w(p, T) result(res)
        ! Speed of sound, m/s.
        ! w² = 1000·RT · num/den  where:
        !   num = (1 + 2π·γᵣ_π + π²·γᵣ_π²)
        !   den = (1 − π²·γᵣ_ππ) + (1 + π·γᵣ_π − τπ·γᵣ_πτ)² / (τ²·(γ₀_ττ + γᵣ_ττ))
        real(dp), intent(in) :: p, T
        real(dp) :: res, pi, tau, grp, grpt, grpp, g0tt_grtt, num, den
        pi        = p  / r2_ps
        tau       = r2_Ts / T
        grp       = r2_grp (p, T)
        grpt      = r2_grpt(p, T)
        grpp      = r2_grpp(p, T)
        g0tt_grtt = r2_g0tt(T) + r2_grtt(p, T)
        num = 1.0_dp + 2.0_dp * pi * grp + pi**2.0_dp * grp**2.0_dp
        den = (1.0_dp - pi**2.0_dp * grpp) + &
              (1.0_dp + pi * grp - tau * pi * grpt)**2.0_dp / (tau**2.0_dp * g0tt_grtt)
        res = sqrt(1.0d3 * R * T * num / den)
    end function r2_w

    ! Region 2 array dispatch subroutine — mirrors the r1() interface.
    pure subroutine r2(p, T, prop, res)
        real(dp), intent(in)         :: p(:), T(:)
        character(len=*), intent(in) :: prop
        real(dp), intent(out)        :: res(:)
        select case (prop)
            case ('v');     res = r2_v (p, T)
            case ('u');     res = r2_u (p, T)
            case ('s');     res = r2_s (p, T)
            case ('h');     res = r2_h (p, T)
            case ('cp');    res = r2_cp(p, T)
            case ('cv');    res = r2_cv(p, T)
            case ('w');     res = r2_w (p, T)
            case default;   res = ieee_value(1.0_dp, ieee_quiet_nan)
        end select
    end subroutine r2

    ! =========================================================================
    ! REGION 4 — Saturation curve
    !
    ! r4_ps : saturation pressure as a function of temperature  [psat(T)]
    ! r4_Ts : saturation temperature as a function of pressure  [Tsat(p)]
    !
    ! These are EXPLICIT equations — no iteration required.  They are derived
    ! from the same 10-coefficient polynomial but solved in opposite directions.
    !
    ! The equations use intermediate variables θ (in r4_ps) and β (in r4_Ts)
    ! that are dimensionless forms of T and p respectively.  The quadratic
    ! formed by A, B, C (or D, E, F, G) is solved analytically.
    !
    ! Out-of-range inputs return NaN rather than a garbage value so the caller
    ! can detect invalid conditions via ieee_is_nan().
    ! =========================================================================

    pure elemental function r4_ps(Ts) result(value)
        ! Saturation pressure in MPa at temperature Ts (K).
        ! Validity: 273.15 K (0 °C) ≤ Ts ≤ 647.096 K (critical point).
        real(dp), intent(in) :: Ts      ! Saturation temperature, K
        real(dp) :: value               ! Saturation pressure, MPa  (NaN if out of range)
        real(dp) :: theta, Ts_K, A, B, C

        if (Ts < r4_Tmin .or. Ts > r4_Tmax) then
            value = ieee_value(1.0_dp, ieee_quiet_nan)
            return
        end if

        Ts_K  = Ts / r4_Tstar   ! r4_Tstar = 1 K, so Ts_K = Ts numerically

        ! θ is a shifted, reduced temperature that makes the polynomial
        ! well-conditioned across the full saturation range.
        theta = Ts_K + r4_n(9) / (Ts_K - r4_n(10))

        ! Coefficients of the quadratic in the pressure variable (Eq. 30)
        A = theta**2           + r4_n(1) * theta + r4_n(2)
        B = r4_n(3) * theta**2 + r4_n(4) * theta + r4_n(5)
        C = r4_n(6) * theta**2 + r4_n(7) * theta + r4_n(8)

        ! Solve for psat from the quadratic; the (2C / −B + √(B²−4AC))^4 form
        ! is the numerically stable root chosen by IAPWS.
        value = r4_Pstar * (2.0_dp * C / (-B + sqrt(B**2 - 4.0_dp * A * C)))**4

    end function r4_ps

    pure elemental function r4_Ts(ps) result(value)
        ! Saturation temperature in K at pressure ps (MPa).
        ! Validity: 611.213×10⁻⁶ MPa (triple point) ≤ ps ≤ 22.064 MPa (critical).
        real(dp), intent(in) :: ps      ! Saturation pressure, MPa
        real(dp) :: value               ! Saturation temperature, K  (NaN if out of range)
        real(dp) :: beta, D, E, F, G

        if (ps < r4_pmin .or. ps > r4_pmax) then
            value = ieee_value(1.0_dp, ieee_quiet_nan)
            return
        end if

        ! β = (p/p*)^0.25 — the fourth-root mapping makes the equation linear
        ! in β for ideal gases; the polynomial captures real-fluid corrections.
        beta = (ps / r4_Pstar)**0.25_dp

        E = beta**2     + r4_n(3) * beta + r4_n(6)
        F = r4_n(1) * beta**2 + r4_n(4) * beta + r4_n(7)
        G = r4_n(2) * beta**2 + r4_n(5) * beta + r4_n(8)

        ! D is the intermediate variable that maps back to temperature.
        D = 2.0_dp * G / (-F - sqrt(F**2 - 4.0_dp * E * G))

        ! Final quadratic gives Tsat.  The negative root of the inner square-root
        ! selects the physically meaningful solution (the other root gives Tc < T).
        value = r4_Tstar * (r4_n(10) + D - &
                sqrt((r4_n(10) + D)**2 - 4.0_dp * (r4_n(9) + r4_n(10) * D))) / 2.0_dp

    end function r4_Ts

end module iapws__r797
