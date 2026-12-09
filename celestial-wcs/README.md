# celestial-wcs

FITS World Coordinate System (WCS) transformations in pure Rust: convert between pixel positions in an image and sky coordinates.

[![Crates.io](https://img.shields.io/crates/v/celestial-wcs)](https://crates.io/crates/celestial-wcs)
[![Documentation](https://docs.rs/celestial-wcs/badge.svg)](https://docs.rs/celestial-wcs)
[![License: MIT OR Apache-2.0](https://img.shields.io/crates/l/celestial-wcs)](https://github.com/gaker/celestial)

A plate-solved FITS image carries a WCS in its header: a reference pixel, the sky position at that pixel, a scale and rotation matrix, and a projection. With those you can find the RA and Dec of any star you measure in the image, or work out where a catalog star should land on the sensor. This crate reads those keywords, builds the transformation, and runs it in both directions. It has no C or FFI dependencies.

```rust
use celestial_wcs::builder::WcsBuilder;
use celestial_wcs::coordinate::PixelCoord;
use celestial_wcs::header::KeywordMap;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut header = KeywordMap::new();
    header
        .set_string("CTYPE1", "RA---TAN")
        .set_string("CTYPE2", "DEC--TAN")
        .set_float("CRPIX1", 512.0)
        .set_float("CRPIX2", 512.0)
        .set_float("CRVAL1", 180.0)
        .set_float("CRVAL2", 45.0)
        .set_float("CDELT1", -0.001)
        .set_float("CDELT2", 0.001);

    let wcs = WcsBuilder::from_header(&header)?.build()?;

    let sky = wcs.pixel_to_celestial(PixelCoord::new(256.0, 256.0))?;
    println!("RA {:.4}°, Dec {:.4}°", sky.alpha_deg(), sky.delta_deg());
    // RA 180.3604°, Dec 44.7434°

    let pixel = wcs.celestial_to_pixel(sky)?;
    println!("x {:.3}, y {:.3}", pixel.x(), pixel.y());
    // x 256.000, y 256.000
    Ok(())
}
```

`KeywordMap` is a small in-memory header for examples and tests. In real code you implement `header::KeywordProvider` for your FITS reader, and `WcsBuilder::from_header` reads the keywords through it.

## Installation

```toml
[dependencies]
celestial-wcs = "0.5"
```

## What you get

- **The Paper II projections.** All 26 celestial projection codes from FITS WCS Paper II, listed below.
- **SIP and TPV distortion.** A `-SIP` suffix on CTYPE or the `TPV` projection code turns on the matching polynomial correction. The sky-to-pixel direction inverts the polynomial by Newton iteration. SIP's AP and BP coefficients, when present, only give it a starting point.
- **Header parsing that follows the FITS conventions.** CD, PC with CDELT, and the older CROTA2 form all work. CUNIT values other than degrees are converted. A header that puts the latitude axis first is read correctly.
- **Writing a header back.** `Wcs::to_keywords` returns the keywords that describe the transformation, so you can store a WCS you built or fitted.

## Units and conventions

Sky coordinates are `f64` degrees throughout. `CelestialCoord::new(alpha_deg, delta_deg)` takes degrees, and `alpha_deg()` and `delta_deg()` return them. `alpha()` and `delta()` return `celestial_core::angle::Angle` values for code that works in `Angle`.

`pixel_to_celestial` returns longitude in [0°, 360°] when CRVAL1 is zero or positive, and in [-360°, 0°] when it is negative, so the reference pixel always maps back to CRVAL1. A point exactly on the 0° meridian can come back as either end of the range. Reduce the value yourself if you need RA in [0°, 360°). `celestial_to_pixel` accepts a longitude in any range.

Pixel coordinates follow FITS: the centre of the first pixel is (1, 1). `PixelCoord::to_array_index` and `PixelCoord::from_array_index` convert to and from zero-based (row, column) array indices.

## Building a WCS directly

When you have the parameters from a fit rather than a header, set them on the builder:

```rust
use celestial_wcs::builder::WcsBuilder;
use celestial_wcs::coordinate::CelestialCoord;
use celestial_wcs::spherical::Projection;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let wcs = WcsBuilder::new()
        .crpix(512.0, 512.0)
        .crval(180.0, 45.0)
        .cd_matrix([[-0.001, 0.0], [0.0, 0.001]])
        .projection(Projection::tan())
        .build()?;

    let pixel = wcs.celestial_to_pixel(CelestialCoord::new(180.1, 45.1))?;
    println!("x {:.3}, y {:.3}", pixel.x(), pixel.y()); // x 441.413, y 612.044
    Ok(())
}
```

`build` needs a reference point (`crpix` and `crval`), a matrix (`cd_matrix` or `pc_cdelt`) and a projection. `WcsBuilder::validate` checks for all three without building. `lonpole`, `latpole` and `pv` set the optional pole and projection parameters, `coord_type` picks the sky system, and `distortion` attaches a `distortion::DistortionModel`.

## Projections

| Family            | Codes                                       |
|-------------------|---------------------------------------------|
| Zenithal          | TAN, SIN, ARC, STG, ZEA, AZP, SZP, ZPN, AIR |
| Cylindrical       | CAR, MER, CEA, CYP                          |
| Pseudocylindrical | SFL, PAR, MOL, AIT                          |
| Conic             | COP, COE, COD, COO                          |
| Polyconic         | BON, PCO                                    |
| Quadcube          | TSC, CSC, QSC                               |

Each code has a constructor on `spherical::Projection` named after it, e.g. `Projection::zea()`. Projections with parameters take them as arguments, e.g. `Projection::azp(mu, gamma)` and `Projection::cop(theta_a, eta)`. From a header, the parameters come from the `PVi_m` keywords.

## Sky systems

`builder::CoordType` names the sky system from the CTYPE prefix:

| `CoordType`     | CTYPE prefixes |
|-----------------|----------------|
| `Equatorial`    | RA, DEC        |
| `Galactic`      | GLON, GLAT     |
| `Ecliptic`      | ELON, ELAT     |
| `Helioecliptic` | HLON, HLAT     |
| `Supergalactic` | SLON, SLAT     |
| `Generic`       | any other pair |

The transformation is the same for every system. `CoordType` only controls which prefixes `to_keywords` writes. A `Generic` WCS read from a header writes the header's own prefixes back.

## Modules

| Module       | Contents                                                           |
|--------------|--------------------------------------------------------------------|
| `builder`    | `WcsBuilder`, `Wcs`, `CoordType` and the `WcsKeyword` output type  |
| `coordinate` | `PixelCoord`, `IntermediateCoord`, `NativeCoord`, `CelestialCoord` |
| `header`     | The `KeywordProvider` trait and the `KeywordMap` implementation    |
| `linear`     | `LinearTransform`: CRPIX with a CD matrix or PC and CDELT          |
| `spherical`  | `Projection` and `SphericalRotation`                               |
| `distortion` | `DistortionModel`, `sip::SipDistortion` and `tpv::TpvDistortion`   |
| `error`      | `WcsError` and `WcsResult`                                         |

## License

Licensed under either of:

- Apache License, Version 2.0
- MIT License

## Contributing

See the [repository](https://github.com/gaker/celestial) for contribution guidelines.
