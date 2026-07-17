! =============================================================================
! iapws_common.f90
!
! Shared type aliases and physical constants used throughout the IAPWS library.
! Every other module USEs this module, so it must be the first file compiled.
!
! Build order position: 01 (compiled first — no dependencies)
! =============================================================================
module iapws__common

    use, intrinsic :: iso_fortran_env, only: real64, real32, int32, int64

    ! ieee_arithmetic provides the ability to produce IEEE 754 NaN (Not-a-Number)
    ! values. Functions that receive out-of-range inputs return NaN rather than
    ! crashing so the caller can detect and handle the error gracefully.
    use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan, ieee_value

    ! iso_c_binding exposes type kinds compatible with C — needed by iapws_capi.f90
    ! which provides the C-callable interface to the library.
    use, intrinsic :: iso_c_binding, only: c_double, c_int, c_ptr, c_f_pointer, &
                      c_char, c_size_t, c_null_char, c_loc

    implicit none(type,external)
    public

    ! -------------------------------------------------------------------------
    ! Floating-point precision aliases.
    ! All steam property calculations use dp (double precision, 64-bit) to
    ! preserve the accuracy of the IAPWS-IF97 polynomial coefficients, which
    ! have up to 17 significant digits.
    ! -------------------------------------------------------------------------
    integer, parameter :: dp = real64   ! Double precision kind (64-bit, ~15 sig. digits)
    integer, parameter :: sp = real32   ! Single precision kind (32-bit, ~7 sig. digits)

    ! -------------------------------------------------------------------------
    ! 0 degrees Celsius expressed in Kelvin.
    ! IAPWS formulas work entirely in absolute (Kelvin) temperatures.
    ! This constant is used when converting user-supplied Celsius values to K.
    ! -------------------------------------------------------------------------
    real(dp), parameter :: T_KELVIN = 273.15_dp  ! K  (= 0 deg C)

end module iapws__common
