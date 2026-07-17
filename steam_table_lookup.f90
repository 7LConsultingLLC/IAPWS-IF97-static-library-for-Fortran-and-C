! =============================================================================
! steam_table_lookup.f90
!
! Saturated Steam Property Lookup — Windows Console Application
!
! Purpose:
!   Interactive tool for computing saturated steam properties at a given
!   saturation pressure (psig), saturation temperature (°F), or a two-phase
!   (pressure + quality) state.  Results are printed in US customary
!   engineering units for comparison against published steam tables.
!
! Usage:
!   Run the compiled executable from a Windows console.
!   Enter P to look up by pressure, T to look up by temperature,
!   M for a quality-mixed two-phase state (P + x), Q to quit.
!   The program loops indefinitely until the user selects Q.
!
! Library dependency:
!   Links against iapws.lib (the static library built from the files in this
!   directory).  The lib must be compiled in the order shown below before
!   linking this program.
!
! Build order for iapws.lib:
!   01 iapws_common   02 iapws_r283     03 iapws_r797
!   04 iapws_g704     05 iapws_r1124    06 iapws_visc
!   07 iapws_thcond   08 iapws_api      09 steam_saturation_mix
!   10 iapws_capi
! =============================================================================
program steam_table_lookup

    ! iapws__common supplies the dp (double-precision) kind parameter.
    use iapws__common, only: dp

    ! iapws__api is the single public face of the library.
    ! We import only the functions actually used here to keep the dependency explicit.
    use iapws__api,    only: psat, Tsat,                                    &
                             r1_v, r1_h, r1_u, r1_s, r1_cp, r1_cv, r1_w,  &  ! liquid props
                             r2_v, r2_h, r2_u, r2_s, r2_cp, r2_cv, r2_w,  &  ! vapour props
                             mu_liq, mu_vap,                                &  ! viscosity
                             thcond_liq, thcond_vap,                        &  ! thermal conductivity
                             sigma_H2O                                         ! surface tension

    ! steam_saturation_mix supplies the quality-weighted mixing arithmetic for
    ! the M (two-phase) menu option -- see that module's header for why v,h,u,s
    ! are mixed here but cp,cv,w,mu,thcond are not.
    use steam_saturation_mix, only: mix_x, quality_from_h

    ! output_unit = 6 (standard output) — used with FLUSH() to force output
    ! to the console before the READ statement blocks waiting for user input.
    use, intrinsic :: iso_fortran_env, only: output_unit

    ! ieee_is_nan() detects the NaN sentinel values returned by psat/Tsat
    ! when the user enters an out-of-range pressure or temperature.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan

    implicit none

    ! =========================================================================
    ! Unit conversion factors
    !
    ! All IAPWS library functions work in SI units.  These constants convert
    ! the SI results to US customary units for display.
    ! =========================================================================

    ! Pressure conversions
    real(dp), parameter :: PSI_TO_MPA = 0.0068947572932_dp  ! 1 psi  = 0.006895 MPa
    real(dp), parameter :: MPA_TO_PSI = 1.0_dp / PSI_TO_MPA ! 1 MPa  = 145.038 psi
    ! Standard atmosphere in psia.  psig (gauge) + 14.696 psia = psia (absolute).
    ! The library uses absolute pressure, so we add 14.696 when converting from psig.
    real(dp), parameter :: PSIA_ATM   = 14.696_dp            ! 1 atm  = 14.696 psia

    ! Enthalpy and internal energy: kJ/kg → BTU/lb
    ! 1 BTU = 1.055056 kJ,  1 lb = 0.453592 kg  →  1 kJ/kg = 0.42992 BTU/lb
    real(dp), parameter :: KJ_TO_BTU = 0.42992261392_dp

    ! Specific volume: m³/kg → ft³/lb
    ! 1 m³ = 35.3147 ft³,  1 kg = 2.20462 lb  →  1 m³/kg = 16.018 ft³/lb
    real(dp), parameter :: M3_TO_FT3 = 16.018463374_dp

    ! Entropy and heat capacity: kJ/(kg·K) → BTU/(lb·°R)
    ! Temperature intervals: 1 K = 1 °C = 1.8 °R  →  1 kJ/(kg·K) = 0.23885 BTU/(lb·°R)
    real(dp), parameter :: KJKK_TO_BTURF = 0.23884589663_dp

    ! Speed of sound: m/s → ft/s
    real(dp), parameter :: MS_TO_FTS = 3.2808398950_dp

    ! Dynamic viscosity: μPa·s → centipoise (cP)
    ! 1 cP = 1 mPa·s = 1000 μPa·s  →  1 μPa·s = 0.001 cP
    real(dp), parameter :: UPAS_TO_CP = 1.0e-3_dp

    ! Thermal conductivity: mW/(m·K) → BTU/(h·ft·°F)
    ! 1 BTU/(h·ft·°F) = 1730.73 mW/(m·K)  →  1 mW/(m·K) = 5.77789e-4 BTU/(h·ft·°F)
    real(dp), parameter :: MW_MK_TO_BTU = 5.77789e-4_dp

    ! Surface tension: N/m → mN/m (millinewtons per metre)
    ! 1 N/m = 1000 mN/m  (mN/m is the conventional unit for surface tension tables)
    real(dp), parameter :: NM_TO_MNM = 1.0e3_dp

    ! =========================================================================
    ! Working variables
    ! =========================================================================

    ! Input buffer — large enough for any reasonable user entry.
    ! Using a full-line buffer (rather than reading one character at a time) is
    ! necessary on Windows/IFX because read(*,'(a1)') leaves the Enter key in
    ! the input buffer on some runtime versions, breaking the next read.
    character(len=132) :: line

    character(len=1) :: choice        ! First non-blank character from the input line
    integer          :: ios, i        ! ios = I/O status (0 = success, non-zero = error)

    real(dp) :: input_val             ! User-supplied numeric value (p or T)

    ! Internal SI-unit working variables
    real(dp) :: p_mpa                 ! Absolute pressure,    MPa
    real(dp) :: T_K                   ! Temperature,          K
    real(dp) :: p_psig                ! Gauge pressure,       psig (for display)
    real(dp) :: T_F                   ! Temperature,          °F   (for display)

    ! psat/Tsat are subroutines that operate on arrays, so we wrap scalar
    ! inputs in length-1 arrays.
    real(dp) :: p_work(1), T_work(1)

    ! Saturated liquid (subscript f) properties in SI units
    real(dp) :: vf, hf, uf, sf, cpf, cvf, wf

    ! Saturated vapour (subscript g) properties in SI units
    real(dp) :: vg, hg, ug, sg, cpg, cvg, wg

    ! Derived and transport properties
    real(dp) :: hfg    ! Latent heat of vaporisation = hg − hf  [kJ/kg]
    real(dp) :: muf    ! Liquid dynamic viscosity  [μPa·s]
    real(dp) :: mug    ! Vapour dynamic viscosity  [μPa·s]
    real(dp) :: kf     ! Liquid thermal conductivity  [mW/(m·K)]
    real(dp) :: kg     ! Vapour thermal conductivity  [mW/(m·K)]
    real(dp) :: sigma  ! Surface tension  [N/m]

    ! ---- M (two-phase mixture) branch working variables ----
    logical  :: is_mix              ! .true. only when the M branch was taken this iteration
    real(dp) :: x                   ! Quality (vapour mass fraction), user-entered, 0..1
    real(dp) :: v_mix, h_mix, u_mix, s_mix   ! Quality-mixed properties, SI units
    real(dp) :: x_check, x_err      ! Round-trip self-check: quality_from_h(mix_x(hf,hg,x)) vs x

    ! Visual separator lines for formatted output
    character(len=*), parameter :: SEP1 = &
        ' =================================================================='
    character(len=*), parameter :: SEP2 = &
        ' ------------------------------------------------------------------'

    ! =========================================================================
    ! MAIN LOOP — accepts repeated P/T queries until the user types Q
    ! =========================================================================
    do

        ! Print the menu at the start of every iteration
        write(*,'(/,a)') SEP1
        write(*,'(a)')   '            SATURATED STEAM PROPERTY LOOKUP'
        write(*,'(a)')   SEP1
        write(*,'(a)')   '  Select input type:'
        write(*,'(a)')   '    P  -  Saturation Pressure     (psig)'
        write(*,'(a)')   '    T  -  Saturation Temperature  (deg F)'
        write(*,'(a)')   '    M  -  Two-Phase Mixture       (psig + quality x)'
        write(*,'(a)')   '    Q  -  Quit'
        write(*,'(a)')   '  Choice:'
        flush(output_unit)   ! Force the prompt to appear before the READ blocks

        ! Read the user's choice as a full line, strip carriage returns,
        ! then extract the first meaningful character.
        call read_line(line)
        line   = adjustl(line)        ! Remove any leading spaces
        if (len_trim(line) == 0) cycle ! Empty input — re-display menu
        choice = line(1:1)

        ! Only the M branch below sets this back to .true.
        is_mix = .false.

        ! ---- Branch on selection ----------------------------------------

        select case (choice)

        ! ----- P branch: user supplies pressure in psig ------------------
        case ('P','p')

            write(*,'(a)') '  Enter saturation pressure (psig):'
            flush(output_unit)
            call read_line(line)

            ! Convert the text line to a number using an internal read.
            ! iostat /= 0 means the user typed something non-numeric.
            read(line, *, iostat=ios) input_val
            if (ios /= 0) then
                write(*,'(/,a)') '  ERROR: Please enter a valid number.'
                cycle
            end if

            p_psig = input_val

            ! Convert psig (gauge) to MPa (absolute) — the library always
            ! uses absolute pressure.
            p_mpa = (p_psig + PSIA_ATM) * PSI_TO_MPA

            ! Look up the saturation temperature at this pressure.
            ! psat/Tsat use length-1 array wrappers (required by the subroutine interface).
            p_work(1) = p_mpa
            call Tsat(p_work, T_work)
            T_K = T_work(1)

            ! A NaN result means the pressure was outside [0, 3200 psia].
            if (ieee_is_nan(T_K)) then
                write(*,'(/,a,/)') &
                    '  ERROR: Pressure is outside the valid range (0 to 3200 psia).'
                cycle
            end if

            ! Convert K → °F for display
            T_F = (T_K - 273.15_dp) * 9.0_dp / 5.0_dp + 32.0_dp

        ! ----- T branch: user supplies temperature in °F -----------------
        case ('T','t')

            write(*,'(a)') '  Enter saturation temperature (deg F):'
            flush(output_unit)
            call read_line(line)

            read(line, *, iostat=ios) input_val
            if (ios /= 0) then
                write(*,'(/,a)') '  ERROR: Please enter a valid number.'
                cycle
            end if

            T_F = input_val

            ! Convert °F → K
            T_K = (T_F - 32.0_dp) * 5.0_dp / 9.0_dp + 273.15_dp

            ! Look up the saturation pressure at this temperature.
            T_work(1) = T_K
            call psat(T_work, p_work)
            p_mpa = p_work(1)

            ! A NaN result means the temperature was outside [32 °F, 705.1 °F].
            if (ieee_is_nan(p_mpa)) then
                write(*,'(/,a,/)') &
                    '  ERROR: Temperature is outside the valid range (32 to 705.1 deg F).'
                cycle
            end if

            ! Convert MPa (absolute) → psig (gauge) for display
            p_psig = p_mpa * MPA_TO_PSI - PSIA_ATM

        ! ----- M branch: user supplies pressure (psig) and quality x -----
        case ('M','m')

            is_mix = .true.

            write(*,'(a)') '  Enter saturation pressure (psig):'
            flush(output_unit)
            call read_line(line)
            read(line, *, iostat=ios) input_val
            if (ios /= 0) then
                write(*,'(/,a)') '  ERROR: Please enter a valid number.'
                cycle
            end if
            p_psig = input_val
            p_mpa  = (p_psig + PSIA_ATM) * PSI_TO_MPA

            write(*,'(a)') '  Enter quality x (0.0 - 1.0):'
            flush(output_unit)
            call read_line(line)
            read(line, *, iostat=ios) x
            if (ios /= 0) then
                write(*,'(/,a)') '  ERROR: Please enter a valid number.'
                cycle
            end if
            if (x < 0.0_dp .or. x > 1.0_dp) then
                write(*,'(/,a)') &
                    '  WARNING: x outside [0,1] is not a physical two-phase state --' // &
                    ' proceeding anyway (linear extrapolation).'
            end if

            ! Saturation temperature at this pressure, same as the P branch.
            p_work(1) = p_mpa
            call Tsat(p_work, T_work)
            T_K = T_work(1)

            if (ieee_is_nan(T_K)) then
                write(*,'(/,a,/)') &
                    '  ERROR: Pressure is outside the valid range (0 to 3200 psia).'
                cycle
            end if

            T_F = (T_K - 273.15_dp) * 9.0_dp / 5.0_dp + 32.0_dp

        ! ----- Q branch: exit the program --------------------------------
        case ('Q','q')
            write(*,'(/,a,/)') '  Goodbye.'
            stop

        ! ----- Anything else: re-display menu ---------------------------
        case default
            write(*,'(/,a)') '  Invalid selection. Please enter P, T, or Q.'
            cycle

        end select

        ! ====================================================================
        ! At this point p_mpa and T_K are set consistently (from whichever
        ! input branch was taken).  Evaluate all properties at this state.
        ! ====================================================================

        ! Region 1 — saturated liquid properties  (p in MPa, T in K)
        vf  = r1_v (p_mpa, T_K);   vg  = r2_v (p_mpa, T_K)   ! m³/kg
        hf  = r1_h (p_mpa, T_K);   hg  = r2_h (p_mpa, T_K)   ! kJ/kg
        uf  = r1_u (p_mpa, T_K);   ug  = r2_u (p_mpa, T_K)   ! kJ/kg
        sf  = r1_s (p_mpa, T_K);   sg  = r2_s (p_mpa, T_K)   ! kJ/(kg·K)
        cpf = r1_cp(p_mpa, T_K);   cpg = r2_cp(p_mpa, T_K)   ! kJ/(kg·K)
        cvf = r1_cv(p_mpa, T_K);   cvg = r2_cv(p_mpa, T_K)   ! kJ/(kg·K)
        wf  = r1_w (p_mpa, T_K);   wg  = r2_w (p_mpa, T_K)   ! m/s

        ! Latent heat: energy required to convert saturated liquid → dry saturated steam
        hfg = hg - hf   ! kJ/kg

        ! Transport properties (same p, T)
        muf   = mu_liq   (p_mpa, T_K)   ! μPa·s
        mug   = mu_vap   (p_mpa, T_K)   ! μPa·s
        kf    = thcond_liq(p_mpa, T_K)  ! mW/(m·K)
        kg    = thcond_vap(p_mpa, T_K)  ! mW/(m·K)
        sigma = sigma_H2O(T_K)          ! N/m  (surface tension depends on T only)

        ! Quality-mixed properties (M branch only). v,h,u,s are linear in x by
        ! definition; cp,cv,w,mu,thcond are NOT mixed -- see steam_saturation_mix.f90.
        if (is_mix) then
            v_mix = mix_x(vf, vg, x)
            h_mix = mix_x(hf, hg, x)
            u_mix = mix_x(uf, ug, x)
            s_mix = mix_x(sf, sg, x)

            ! Round-trip self-check: recovering x from the mixed enthalpy should
            ! reproduce the input x. Confirms the mixing/inverse arithmetic is
            ! self-consistent; it is not a check against external reference data.
            x_check = quality_from_h(h_mix, hf, hg)
            x_err   = abs(x_check - x)
        end if

        ! ====================================================================
        ! Print results in US customary units
        !
        ! Column layout:  Property name / units / Liquid value / Vapour value
        ! ====================================================================
        write(*,'(/,a)')  SEP2
        write(*,'(a)')    '  RESULTS'
        write(*,'(a)')    SEP2
        write(*,'(a,f9.2,a)')         '  Saturation Temperature  :  ', T_F,    '  deg F'
        write(*,'(a,f9.3,a,f7.4,a)')  '  Saturation Pressure     :  ', p_psig, &
                                       '  psig  (', p_mpa, ' MPa abs.)'
        write(*,'(a)')    SEP2
        write(*,'(a)')    '  Property                    Units          Liquid (f)    Vapour (g)'
        write(*,'(a)')    SEP2

        ! Specific volume: multiply SI m³/kg by 16.018 to get ft³/lb
        write(*,'(2x,a,2f14.6)') 'Specific Volume       ft3/lb  ', vf*M3_TO_FT3,      vg*M3_TO_FT3
        ! Enthalpy: multiply kJ/kg by 0.42992 to get BTU/lb
        write(*,'(2x,a,2f14.3)') 'Enthalpy              BTU/lb  ', hf*KJ_TO_BTU,      hg*KJ_TO_BTU
        ! Internal energy
        write(*,'(2x,a,2f14.3)') 'Internal Energy       BTU/lb  ', uf*KJ_TO_BTU,      ug*KJ_TO_BTU
        ! Entropy: multiply kJ/(kg·K) by 0.23885 to get BTU/(lb·°R)
        write(*,'(2x,a,2f14.5)') 'Entropy         BTU/lb/degR   ', sf*KJKK_TO_BTURF,  sg*KJKK_TO_BTURF
        ! Isobaric heat capacity
        write(*,'(2x,a,2f14.5)') 'Cp              BTU/lb/degR   ', cpf*KJKK_TO_BTURF, cpg*KJKK_TO_BTURF
        ! Isochoric heat capacity
        write(*,'(2x,a,2f14.5)') 'Cv              BTU/lb/degR   ', cvf*KJKK_TO_BTURF, cvg*KJKK_TO_BTURF
        ! Speed of sound: multiply m/s by 3.28084 to get ft/s
        write(*,'(2x,a,2f14.2)') 'Speed of Sound        ft/s    ', wf*MS_TO_FTS,      wg*MS_TO_FTS
        ! Dynamic viscosity: multiply μPa·s by 0.001 to get cP
        write(*,'(2x,a,2f14.4)') 'Dyn. Viscosity        cP      ', muf*UPAS_TO_CP,    mug*UPAS_TO_CP
        ! Thermal conductivity: multiply mW/(m·K) by 5.77789e-4 to get BTU/(h·ft·°F)
        write(*,'(2x,a,2f14.6)') 'Thermal Cond. BTU/h/ft/degF   ', kf*MW_MK_TO_BTU,   kg*MW_MK_TO_BTU

        write(*,'(a)')    SEP2
        ! Latent heat (vapour only has meaning as hfg = hg − hf)
        write(*,'(2x,a,f14.3)')  'Latent Heat h_fg      BTU/lb  ', hfg*KJ_TO_BTU
        ! Surface tension: multiply N/m by 1000 to get mN/m (the conventional unit)
        write(*,'(2x,a,f14.4)')  'Surface Tension       mN/m    ', sigma*NM_TO_MNM

        ! ====================================================================
        ! Two-phase mixture block (M branch only)
        ! ====================================================================
        if (is_mix) then
            write(*,'(a)')    SEP2
            write(*,'(a,f9.4)') '  Quality x               :  ', x
            write(*,'(a)')    SEP2
            write(*,'(a)')    '  Mixed Property               Units          Value'
            write(*,'(a)')    SEP2
            write(*,'(2x,a,f14.6)') 'Specific Volume       ft3/lb  ', v_mix*M3_TO_FT3
            write(*,'(2x,a,f14.3)') 'Enthalpy              BTU/lb  ', h_mix*KJ_TO_BTU
            write(*,'(2x,a,f14.3)') 'Internal Energy       BTU/lb  ', u_mix*KJ_TO_BTU
            write(*,'(2x,a,f14.5)') 'Entropy         BTU/lb/degR   ', s_mix*KJKK_TO_BTURF
            write(*,'(a)')    SEP2
            write(*,'(a,f9.6,a)') '  Round-trip check: quality_from_h(mix_x(hf,hg,x)) - x = ', &
                x_err, merge('  [OK] ', ' [FAIL]', x_err < 1.0e-10_dp)
        end if

        write(*,'(a)')    SEP1

        ! Loop back to the menu for another calculation

    end do

contains

    ! =========================================================================
    ! read_line — read one complete line from stdin, stripping carriage returns
    !
    ! Why this is needed:
    !   On Windows, the Intel IFX Fortran runtime may include the carriage-
    !   return character (ASCII 13, \r) at the end of each input record when
    !   reading from the console with read(*,'(a)').  If that \r is then passed
    !   to an internal numeric read (read(line, *, iostat=...)), the runtime
    !   treats \r as a non-numeric character and returns ios /= 0 (error), even
    !   though the digits themselves are valid.
    !
    !   Replacing every \r with a space before further processing ensures that
    !   both character-choice parsing and numeric parsing work correctly on
    !   every iteration of the main loop.
    !
    ! Note: read(*,'(a)') with a character(len=N) variable reads exactly one
    ! complete record (one line) from stdin, padding with spaces to length N.
    ! This is why the buffer approach is reliable — there is no leftover data
    ! between successive calls.
    ! =========================================================================
    subroutine read_line(buf)
        character(len=*), intent(out) :: buf
        integer :: j

        read(*, '(a)') buf

        ! Replace any CR character (ASCII 13) with a space.
        ! iachar() converts a character to its ASCII integer code.
        do j = 1, len(buf)
            if (iachar(buf(j:j)) == 13) buf(j:j) = ' '
        end do

    end subroutine read_line

end program steam_table_lookup
