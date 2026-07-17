# IAPWS IF-97 Steam Properties Library

A Fortran implementation of the IAPWS Industrial Formulation 1997 (IF-97) for
the thermodynamic and transport properties of water and steam, packaged as a
static library (`IAWPSStaticLibrary`) with a companion interactive validation
program (`TestIAWPSLibrary`).

The goal is to provide a single, reusable, IAPWS-compliant properties engine
that other programs (e.g. a steam piping network solver) can link against,
rather than re-implementing steam property correlations in each consumer.

## Repository layout

```
library files/
├── README.md
├── LICENSE
├── .gitignore
├── iapws_common.f90          Shared types & constants
├── iapws_r283.f90             Critical-point constants, surface tension
├── iapws_r797.f90             IF-97 core: Regions 1, 2, 4
├── iapws_g704.f90             Gas solubility
├── iapws_r1124.f90            Ionization constant of water
├── iapws_visc.f90             Viscosity (R12-08)
├── iapws_thcond.f90           Thermal conductivity (R15-11)
├── iapws_api.f90              Public Fortran API (single entry point)
├── steam_saturation_mix.f90   Two-phase (quality-mixed) helpers
├── iapws_capi.f90             C-callable (bind(C)) wrappers
├── IAWPSStaticLibrary/         Static library project (builds IAWPSStaticLibrary.lib)
└── TestIAWPSLibrary/          Interactive console validation program
    └── iapws_validation_report.pdf   NIST comparison — see Validation section below
```

All ten `iapws_*`/`steam_*` source files are compiled into a single static
library project, `IAWPSStaticLibrary`, whose `.vfproj` references them via
relative paths (`..\iapws_api.f90`, etc.) — the sources live one level up
from the project file, in `library files/` itself.

## Units convention

Every function in the library works exclusively in SI units:

| Quantity              | Unit          |
|------------------------|---------------|
| Pressure                | MPa (absolute) |
| Temperature             | K              |
| Specific volume         | m³/kg          |
| Enthalpy, internal energy | kJ/kg        |
| Entropy, cp, cv          | kJ/(kg·K)     |
| Speed of sound          | m/s           |
| Dynamic viscosity        | μPa·s         |
| Thermal conductivity     | mW/(m·K)      |
| Surface tension          | N/m           |

Unit conversion to any other system (e.g. US customary/imperial) is strictly
a display-boundary concern for the calling program — it never happens inside
the library itself. `steam_table_lookup.f90` is the reference example of
doing this conversion correctly at the console-output boundary.

## Static library: `IAWPSStaticLibrary`

### Build order

The modules have a strict dependency chain and must be compiled in this
order (enforced by the `.vfproj` file list and documented in each module's
header comment):

| # | Module | Depends on | Purpose |
|---|--------|-----------|---------|
| 01 | `iapws_common` | — | Precision kinds (`dp`), physical constants, IEEE NaN helpers, C interop kinds |
| 02 | `iapws_r283` | common | IAPWS R2-83 critical-point constants (Tc, pc, ρc) for H₂O/D₂O; IAPWS R1-76 (rev. 2014) surface tension |
| 03 | `iapws_r797` | common, r283 | IAPWS-IF97 core: Region 1 (compressed liquid), Region 2 (steam/vapour), Region 4 (saturation curve `psat`/`Tsat`) |
| 04 | `iapws_g704` | common, r283 | IAPWS G7-04 gas solubility (Henry's constant, vapour-liquid distribution constant) for dissolved gases in H₂O/D₂O |
| 05 | `iapws_r1124` | common | IAPWS R11-24 ionization constant of water (Bandura-Lvov model) |
| 06 | `iapws_visc` | common, r283 | IAPWS R12-08 dynamic viscosity |
| 07 | `iapws_thcond` | common, r283 | IAPWS R15-11 thermal conductivity |
| 08 | `iapws_api` | all of the above | Public API — single entry point re-exporting every function above through a stable interface |
| 09 | `steam_saturation_mix` | api | Two-phase (quality-mixed) property helpers — solver-side convenience logic, not part of any IAPWS release |
| 10 | `iapws_capi` | api | C-callable (`bind(C)`) wrapper layer |

### Validity ranges

| Region | Coverage | Range |
|--------|----------|-------|
| Region 1 (liquid) | Compressed/subcooled liquid | 0–350 °C, up to 100 MPa |
| Region 2 (vapour) | Steam/superheated vapour | 0–800 °C, low pressure |
| Region 4 (saturation) | `psat(T)` / `Tsat(p)` | 0.01–374.14 °C (up to the critical point) |
| Region 3 (near-critical liquid/gas) | **Not implemented** | — |
| Region 5 (high-temperature steam, >800 °C) | **Not implemented** | — |

Calls into unimplemented regions, or with out-of-range inputs, return IEEE
NaN rather than raising an error, so callers can check with
`ieee_is_nan()`.

### Public Fortran API (`iapws_api`)

This is the only module external callers should `use`. It re-exports
everything needed for steam property calculations through one stable
interface:

- **Saturation curve (Region 4):** `psat(Ts, ps)`, `Tsat(ps, Ts)`
- **Saturated liquid (Region 1):** `r1_v, r1_h, r1_u, r1_s, r1_cp, r1_cv, r1_w`
- **Saturated vapour (Region 2):** `r2_v, r2_h, r2_u, r2_s, r2_cp, r2_cv, r2_w`
- **Transport properties:** `mu_liq`, `mu_vap` (viscosity, R12-08);
  `thcond_liq`, `thcond_vap` (thermal conductivity, R15-11);
  `sigma_H2O` (surface tension, R1-76)
- **General-purpose dispatcher:** `wp(p, T, prop, res)` — auto-selects
  Region 1 or 2 based on `(p, T)` and computes the requested property;
  `wr(p, T, res)` returns the region number; `wph(p, T, res)` returns the
  phase (`'l'`, `'v'`, `'c'`, `'s'`, `'n'`)
- **Gas solubility (G7-04):** `kd`, `gases`, `gases2`, `ngases`, `gas_type`
- **Ionization constant (R11-24):** `Kw`

All scalar property functions (`r1_v`, `r2_h`, `mu_liq`, …) are `elemental`
and therefore work transparently on arrays. `psat`/`Tsat`/`wp`/`wr`/`wph`
are explicitly array-valued subroutines, so a single call can evaluate many
state points at once.

**Saturation-boundary caveat:** `wp`/`wr`/`wph` are ambiguous exactly on the
saturation curve (`p == psat(T)`). The region classifier tests Region 1 then
Region 2 in sequence, so at that boundary the Region 2 (vapour) result
always wins — `wp` cannot return saturated-liquid properties there. For
saturation or two-phase (quality-mixed) properties, use
`steam_saturation_mix` instead, which calls `r1_*`/`r2_*` directly and
sidesteps the ambiguity.

### Two-phase helpers (`steam_saturation_mix`)

Solver-side convenience module, not an IAPWS release module in its own
right. Provides:

- `sat_props(P, T, vf, vg, hf, hg, uf, ug, sf, sg)` — saturated liquid/vapour
  properties at pressure `P`, also returning `T = Tsat(P)`
- `sat_transport(P, T, muf, mug, kf, kg)` — saturated liquid/vapour
  viscosity and thermal conductivity as f/g pairs
- `mix_x(propf, propg, x)` — quality-weighted mixture,
  `prop = (1-x)·propf + x·propg`. Valid only for `v, h, u, s`, which are
  linear in quality by definition. **Not** valid for `cp, cv, w`, viscosity,
  or thermal conductivity — these have no standard linear-in-x definition in
  the two-phase region.
- `quality_from_h(h, hf, hg)` — inverse of `mix_x` for enthalpy. Does not
  clamp to `[0,1]`; a result outside that range means the state is actually
  single-phase, and the caller must detect and handle that.

### C API (`iapws_capi`)

A `bind(C)`/`iso_c_binding` wrapper layer exposing a subset of the library
to non-Fortran callers (e.g. C, C++, or any language that can call a C ABI).
**Currently unused** — the existing Fortran consumers (`steam_table_lookup`
and the planned piping-network solver) call `iapws_api` directly — but it is
kept as a ready-made interface for a future non-Fortran caller.

| C function | Wraps | Description |
|---|---|---|
| `iapws_g704_kd` | `kd` | Vapour-liquid distribution constant for a dissolved gas |
| `iapws_g704_ngases` | `ngases` | Number of gases available for solubility calculations |
| `iapws_g704_gases` | `gases` | Available gases as a null-terminated `char**` array |
| `iapws_g704_gases2` | `gases2` | Available gases as one comma-delimited C string |
| `iapws_r797_psat` | `psat` | Saturation pressure at temperature(s) |
| `iapws_r797_Tsat` | `Tsat` | Saturation temperature at pressure(s) |
| `iapws_r797_wp` | `wp` | General-purpose property dispatcher |
| `iapws_r797_wr` | `wr` | Region classifier |
| `iapws_r797_wph` | `wph` | Phase classifier |
| `iapws_r1124_Kw` | `Kw` | Ionization constant of water |

All array-valued functions take an explicit size argument (`N`/`size_T`)
following C calling convention. String arguments (`gas`, `prop`) are passed
as a `c_ptr` plus an explicit length and converted to Fortran character data
internally. Returned string data is backed by module-level storage that
remains valid until the next call to the same function — callers should copy
results out before calling again.

It does **not** currently expose `mu_liq`, `mu_vap`, `thcond_liq`,
`thcond_vap`, or the `steam_saturation_mix` functions, since no consumer of
this path needs them yet.

## Validation program: `TestIAWPSLibrary`

Despite the "Test" name, this is not an automated test suite — it is
`steam_table_lookup.f90`, an interactive Windows console application for
manually spot-checking the library's saturation and two-phase output against
published steam tables. It links against the compiled `IAWPSStaticLibrary.lib`
and displays results in US customary engineering units (the SI→US conversion
happens entirely at this display boundary, never inside the library).

### Usage

Run the compiled executable and choose an input mode at the menu:

| Key | Mode | Input | Output |
|-----|------|-------|--------|
| `P` | Pressure lookup | Saturation pressure (psig) | Corresponding saturation temperature and all liquid/vapour properties |
| `T` | Temperature lookup | Saturation temperature (°F) | Corresponding saturation pressure and all liquid/vapour properties |
| `M` | Two-phase mixture | Pressure (psig) + quality `x` (0–1) | Quality-mixed `v, h, u, s`, plus a round-trip self-check (`quality_from_h(mix_x(...))` should reproduce the input `x`) |
| `Q` | Quit | — | — |

The program loops until `Q` is selected, so multiple states can be checked
in one session.

### Output includes

Specific volume, enthalpy, internal energy, entropy, cp, cv, speed of sound,
dynamic viscosity, and thermal conductivity for both saturated liquid and
saturated vapour, plus latent heat (`hfg`) and surface tension. Pressures
outside 0–3200 psia and temperatures outside 32–705.1 °F are rejected with
an explicit range error, since these fall outside the Region 1/2/4 validity
range implemented by the library.

## Building

Both projects are Intel Fortran (`.vfproj`) projects for Visual Studio,
targeting the `ifx` compiler on x64 (the older `ifort` toolchain is also
configured for Win32). Build order:

1. Build `IAWPSStaticLibrary` first — produces `IAWPSStaticLibrary.lib` under
   `IAWPSStaticLibrary/x64/Debug/` (or `Release/`).
2. Build `TestIAWPSLibrary` — its project settings reference the static
   library's output directory for both the include path (`.mod` files) and
   the library path, and link against `IAWPSStaticLibrary.lib`.

Both projects currently build clean (Debug|x64, ifx) with no compiler errors.

## Validation

`TestIAWPSLibrary/iapws_validation_report.pdf` documents a spot-check of the
static library's saturation-state output against NIST Chemistry WebBook
(IAPWS-95 basis) at ten states spanning 15–350 psig, run via
`steam_table_lookup.f90`. Two real bugs were found and fixed during that
process (both now reflected in the source, with `CORRECTED 2026-07-11`
comments at the fix sites):

- **Region 2 specific volume:** a coefficient exponent in the Region 2
  residual table (`r2_IJn_gr` in `iapws_r797.f90`) was off by 10× — this
  produced vapour specific volume errors growing to -4.6% at 350 psig.
  Fixed; now agrees with NIST to within 0.01% at every point checked.
- **Liquid viscosity / thermal conductivity:** `iapws_visc.f90` (R12-08) and
  `iapws_thcond.f90` (R15-11) used the wrong reference density constant
  (317.763 kg/m³ instead of the 322.0 kg/m³ specified by both release
  documents, which is the same value as `rhoc_H2O`). This produced a ~3%
  high bias in liquid viscosity and 1.5–2.3% in thermal conductivity. Fixed;
  both now agree with the official release documents' verification points to
  9 significant figures.

All other checked quantities (`Tsat`, `vf`, `hf`, `hg`, `sf`, surface
tension) agreed with NIST to within 0.03% before any fix was needed.

## License

MIT — see LICENSE.
