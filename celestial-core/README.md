# celestial-core

The IAU 2000/2006 building blocks for astronomical coordinate transforms, in pure Rust.

[![Crates.io](https://img.shields.io/crates/v/celestial-core)](https://crates.io/crates/celestial-core)
[![Documentation](https://docs.rs/celestial-core/badge.svg)](https://docs.rs/celestial-core)
[![License: MIT OR Apache-2.0](https://img.shields.io/crates/l/celestial-core)](https://github.com/gaker/celestial)

Turning a catalog position into where a star appears tonight takes a chain of models:
frame bias, precession, nutation, the CIO locator and Earth orientation. ERFA and SOFA
are the reference implementations, but they're C or Fortran, so a Rust project
otherwise needs FFI and a C toolchain. This crate implements those models in Rust,
with no FFI, and its tests compare results to ERFA output with exact equality.

It is the bottom layer of the Celestial workspace and depends on no other Celestial
crate. `celestial-time` and `celestial-coords` build on it.

```rust
use celestial_core::angle::Angle;
use celestial_core::constants::J2000_JD;
use celestial_core::errors::AstroError;
use celestial_core::nutation::NutationIAU2006A;

fn main() -> Result<(), AstroError> {
    // Nutation at J2000.0 TT
    let nutation = NutationIAU2006A::new().compute(J2000_JD, 0.0)?;
    let dpsi = Angle::from_radians(nutation.delta_psi).arcseconds();
    let deps = Angle::from_radians(nutation.delta_eps).arcseconds();
    println!("Δψ = {dpsi:.6}″, Δε = {deps:.6}″"); // Δψ = -13.932003″, Δε = -5.769398″
    Ok(())
}
```

## Installation

```toml
[dependencies]
celestial-core = "0.5"
```

## What you get

- **Two-part Julian Dates.** Model functions take a date as `(jd1, jd2)` with
  `jd1 + jd2 = JD`. A single `f64` Julian Date near 2.45 million keeps only about
  40 microseconds of resolution. Splitting it keeps far finer resolution in `jd2`.
  The usual split is `jd1 = 2451545.0` (J2000.0) with `jd2` as days from that epoch.
- **Radians everywhere.** Models take and return radians. The `Angle` type converts to
  and from degrees, hours and sexagesimal strings at the edges of your code.
- **Calculators without state.** Nutation and precession calculators hold no data
  between calls. Build one once and call `compute(jd1, jd2)` for any epoch.
- **Errors for bad input.** The models, the angle wrapping and validation functions,
  and `RotationMatrix3::from_array` return an `AstroError` for NaN or infinite input.
  The models also reject epochs more than 20 centuries from J2000.0, the limit set by
  `constants::MAX_CENTURIES_FROM_J2000`.
- **No platform math library.** Trigonometry goes through the pure-Rust `libm` crate,
  and the crate defines its own constants instead of using `std::f64::consts`.

## Modules

Import from the module that defines an item, such as
`celestial_core::matrix::RotationMatrix3`. The crate root re-exports nothing.

| Module       | Contents                                                                 |
| ------------ | ------------------------------------------------------------------------ |
| `angle`      | `Angle`, HMS/DMS parsing and formatting, wrapping, range validation      |
| `matrix`     | `RotationMatrix3` and `Vector3`                                          |
| `nutation`   | IAU 2000A, 2000B and 2006A nutation                                      |
| `precession` | IAU 2000 and IAU 2006 precession, Fukushima-Williams angles (IAU 2006)   |
| `cio`        | CIP coordinates, CIO locator `s`, equation of the origins, GCRS to CIRS  |
| `obliquity`  | Mean obliquity of the ecliptic, IAU 1980 and IAU 2006                    |
| `ecliptic`   | Conversion between the VSOP2013 ecliptic frame and ICRS                  |
| `location`   | Observer geodetic coordinates on WGS84, geocentric conversion            |
| `math`       | `fmod` and `angular_separation`                                          |
| `utils`      | `jd_to_centuries`                                                        |
| `constants`  | J2000.0, WGS84, unit conversions, `PI` and related values                |
| `errors`     | `AstroError` and `AstroResult`                                           |

## Features

- **`serde`**: `Serialize` and `Deserialize` for `Angle`, `Location`, `Vector3` and
  `RotationMatrix3`. Deserializing a `Location` or `RotationMatrix3` runs the same
  validation as its constructor.
- **`test-support`**: exposes test helpers and nutation internals to the workspace's own
  test suites. It is not a stable API.

## License

Licensed under either of:

- Apache License, Version 2.0
- MIT License

## Contributing

See the [repository](https://github.com/gaker/celestial) for contribution guidelines.
