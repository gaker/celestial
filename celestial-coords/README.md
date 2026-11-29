# celestial-coords

Astronomical coordinate frames and the IAU 2006/2000A transformations between them, in pure Rust.

[![Crates.io](https://img.shields.io/crates/v/celestial-coords)](https://crates.io/crates/celestial-coords)
[![Documentation](https://docs.rs/celestial-coords/badge.svg)](https://docs.rs/celestial-coords)
[![License: MIT OR Apache-2.0](https://img.shields.io/crates/l/celestial-coords)](https://github.com/gaker/celestial)

A catalog gives you a star's ICRS position. A telescope needs to know where that star is in the sky right now, from your site. Between the two are light deflection, aberration, precession, nutation, the Earth's rotation and polar motion. This crate handles each of those steps.

Each frame is its own type, so you can't pass an apparent place where the code expects a catalog place:

```rust
use celestial_coords::distance::Distance;
use celestial_coords::frames::icrs::ICRSPosition;
use celestial_time::scales::tt::TT;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let distance = Distance::from_parallax_milliarcsec(379.21)?;
    let sirius = ICRSPosition::from_degrees_with_distance(101.287, -16.716, distance)?;

    let galactic = sirius.to_galactic(&TT::j2000())?;
    println!(
        "l = {:.2}°, b = {:.2}°",
        galactic.longitude().degrees(),
        galactic.latitude().degrees()
    ); // l = 227.23°, b = -8.89°

    if let Some(d) = galactic.distance() {
        println!("{:.2} pc", d.parsecs()); // 2.64 pc
    }
    Ok(())
}
```

The distance travels with the position through the conversion. Positions without one return `None` from `distance()`.

## Installation

```toml
[dependencies]
celestial-coords = "0.1"
```

## What you get

- **One type per frame.** `ICRSPosition`, `CIRSPosition` and `TopocentricPosition` are different types, so a missing correction step is a compile error.
- **The full catalog-to-horizon chain.** ICRS to GCRS to CIRS to TIRS to ITRS, plus hour angle and azimuth/elevation for an observer.
- **Bundled Earth orientation data.** IERS C04 and finals2000A tables ship with the crate, so polar motion and UT1-UTC work offline.
- **Refraction, airmass and parallax** on topocentric positions.
- **Solar and lunar orientation.** Carrington rotation, B0/L0/P angles and lunar libration.

## Coordinate frames

| Frame                    | Description                                                                               |
|--------------------------|-------------------------------------------------------------------------------------------|
| `ICRSPosition`           | International Celestial Reference System: catalog positions                               |
| `GCRSPosition`           | Geocentric Celestial Reference System: ICRS plus light deflection and aberration          |
| `CIRSPosition`           | Celestial Intermediate Reference System: GCRS plus bias, precession and nutation          |
| `TIRSPosition`           | Terrestrial Intermediate Reference System (Cartesian x, y, z)                             |
| `ITRSPosition`           | International Terrestrial Reference System, Earth-fixed (Cartesian x, y, z)               |
| `GalacticPosition`       | Galactic (l, b), with the north Galactic pole at RA 192.85948°, Dec 27.12825° (Hipparcos) |
| `EclipticPosition`       | Ecliptic and equinox of date, IAU 2006                                                    |
| `TopocentricPosition`    | Azimuth (from north through east) and elevation for an observer                           |
| `HourAnglePosition`      | Hour angle and declination for an observer                                                |
| `HeliographicStonyhurst` | Solar surface, Stonyhurst grid                                                            |
| `HeliographicCarrington` | Solar surface, rotating with the Sun (Carrington)                                         |
| `SelenographicPosition`  | Lunar surface                                                                             |

Each type is in the `frames` module under its own name, e.g. `celestial_coords::frames::cirs::CIRSPosition` and `celestial_coords::frames::topocentric::TopocentricPosition`.

## Find a star in your sky

This example takes Sirius from the catalog to azimuth and elevation at Keck, at UTC MJD 60000.35:

```rust
use celestial_coords::eop::EopProvider;
use celestial_coords::frames::cirs::CIRSPosition;
use celestial_coords::frames::icrs::ICRSPosition;
use celestial_coords::transforms::CoordinateFrame;
use celestial_core::constants::MJD_ZERO_POINT;
use celestial_core::location::Location;
use celestial_time::julian::JulianDate;
use celestial_time::scales::conversions::{ToTAI, ToTT};
use celestial_time::scales::utc::UTC;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // EOP tables are indexed by UTC MJD; precession and nutation take TT.
    let mjd = 60000.35;
    let utc = UTC::from_julian_date(JulianDate::new(MJD_ZERO_POINT, mjd));
    let epoch = utc.to_tai()?.to_tt()?;
    let eop = EopProvider::bundled()?.get(mjd)?;
    let keck = Location::from_degrees(19.8283, -155.4783, 4145.0)?;

    let sirius = ICRSPosition::from_hours_degrees(6.7525, -16.716)?;
    let cirs = CIRSPosition::from_icrs(&sirius, &epoch)?;
    let hour_angle = cirs.to_hour_angle(&keck, &eop)?;
    let horizon = hour_angle.to_topocentric()?;

    println!(
        "HA = {:.3} h, az = {:.2}°, el = {:.2}°",
        hour_angle.hour_angle().hours(),
        horizon.azimuth().degrees(),
        horizon.elevation().degrees()
    ); // HA = 1.595 h, az = 214.36°, el = 46.53°
    Ok(())
}
```

The result is the geocentric apparent place turned to the observer's horizon. It has no refraction applied. Pass it to `with_refraction` (see [Topocentric observations](#topocentric-observations)) to get the observed elevation.

## Transformation chain

Every celestial frame converts through ICRS. The geocentric and terrestrial frames form one chain:

```text
ICRS (catalog)
  | annual parallax, when the position has a distance (up to 0.77")
  | light deflection by the Sun (up to about 1.75" at the solar limb)
  | annual aberration (about 20.5")
  v
GCRS (geocentric apparent)
  | frame bias, precession and nutation (IAU 2006/2000A), CIO locator s
  v
CIRS
  | Earth rotation angle (needs UT1-UTC)
  v
TIRS
  | polar motion (needs x_p, y_p)
  v
ITRS (Earth-fixed)
```

From CIRS you can also go to `HourAnglePosition` with `CIRSPosition::to_hour_angle(observer, eop)`, and from there to `TopocentricPosition` with `to_topocentric()`. The hour angle and declination include polar motion from `eop`, so they are measured about the ITRS pole, as ERFA's `eraAtioq` measures them.

The parallax step uses the observer's barycentric position. `CIRSPosition::to_icrs` and `GCRSPosition::to_icrs` remove it again when the position has a distance, so a round trip returns the catalog place. ERFA's `eraAticq` takes no parallax and leaves it in.

### The `CoordinateFrame` trait

Frames that need only an epoch to reach ICRS implement `CoordinateFrame`:

```rust
pub trait CoordinateFrame: Sized {
    fn to_icrs(&self, epoch: &TT) -> CoordResult<ICRSPosition>;
    fn from_icrs(icrs: &ICRSPosition, epoch: &TT) -> CoordResult<Self>;
}
```

Eight frames implement it: `ICRSPosition`, `GCRSPosition`, `CIRSPosition`, `GalacticPosition`, `EclipticPosition`, `HeliographicStonyhurst`, `HeliographicCarrington` and `SelenographicPosition`. `GCRSPosition` and `CIRSPosition` store their own epoch, and their `to_icrs` uses that epoch in place of the argument.

`TIRSPosition`, `ITRSPosition`, `TopocentricPosition` and `HourAnglePosition` don't implement it. They need Earth orientation parameters or an observer location as well as an epoch, so they have their own methods: `CIRSPosition::to_tirs(eop)`, `TIRSPosition::to_itrs(eop)`, `HourAnglePosition::to_cirs(eop)` and so on.

### Converting many positions at one epoch

Each `CoordinateFrame` call for GCRS or CIRS builds the epoch's Earth state and precession-nutation matrix from scratch. To convert a whole catalog at one epoch, build an `astrom::Astrom` once and call its methods instead:

```rust
use celestial_coords::astrom::Astrom;

let astrom = Astrom::new(&epoch)?;
for star in &catalog {
    let cirs = astrom.icrs_to_cirs(star)?;
    // ...
}
```

`Astrom::with_eop` adds the observed celestial pole offsets (dX, dY) from EOP data. `Astrom::for_site` also places the observer at a site, which adds diurnal aberration of up to 0.32".

## Earth orientation parameters

The CIRS to TIRS and TIRS to ITRS steps need UT1-UTC and polar motion. The bundled tables cover these without a network connection:

```rust
use celestial_coords::eop::EopProvider;

let provider = EopProvider::bundled()?;
let params = provider.get(60000.0)?; // UTC MJD

println!("UT1-UTC = {:.4} s", params.ut1_utc); // seconds
println!("x_p = {:.6}\", y_p = {:.6}\"", params.x_p, params.y_p); // arcseconds
```

`bundled()` uses IERS C04 where it has data and finals2000A values after C04 ends, including predictions. The other constructors:

```rust
// IERS C04 only, without finals2000A or predictions
let provider = EopProvider::bundled_c04()?;

// A finals2000A file from disk
let provider = EopProvider::from_finals_file("/path/to/finals2000A.data")?;

// Bundled data, extended past the end of C04 by a newer finals2000A file
let provider = EopProvider::bundled_with_update("/path/to/finals2000A.data")?;

// finals2000A text already in memory
let provider = EopProvider::from_finals_str(&text)?;
```

The Earth rotation steps reject an `EopParameters` record whose MJD is more than one day from the position's epoch. UT1-UTC changes by up to a few milliseconds a day, so a stale record would put the Earth rotation angle in the wrong place.

## Topocentric observations

```rust
use celestial_coords::distance::Distance;
use celestial_coords::frames::topocentric::refraction::Refraction;
use celestial_coords::frames::topocentric::TopocentricPosition;
use celestial_core::angle::Angle;
use celestial_core::location::Location;
use celestial_time::scales::tt::TT;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let keck = Location::from_degrees(19.8283, -155.4783, 4145.0)?;
    let moon = TopocentricPosition::with_distance(
        Angle::from_degrees(180.0),
        Angle::from_degrees(45.0),
        keck,
        TT::j2000(),
        Distance::from_kilometers(384_400.0)?,
    )?;

    // Rozenberg formula
    println!("Airmass: {:.2}", moon.air_mass()); // 1.41

    // Pressure (hPa), temperature (°C), relative humidity (0-1), wavelength (µm)
    let sea_level = Refraction::new(1013.25, 15.0, 0.5, 0.574)?;
    let refraction = moon.atmospheric_refraction(&sea_level);
    println!("Refraction: {:.1}\"", refraction.arcseconds()); // 57.0"

    // Treats the position above as geocentric
    if let Some(parallax) = moon.diurnal_parallax()? {
        println!("Parallax: {:.1}'", parallax.arcminutes()); // 40.7'
    }
    Ok(())
}
```

`atmospheric_refraction` treats `self` as the observed place. To move between the true and observed places, use `with_refraction` (true to observed) and `without_refraction` (observed to true).

`Refraction::new` computes the refraction constants A and B (for A tan z + B tan³ z) from a closed-form model. `Refraction::from_weather` takes a `refraction::weather::Weather` and computes them with a numerical ray trace through a model atmosphere, using the Ciddor refractivity by default. `Weather::with_location` adds the site height and latitude the ray trace uses. `Refraction::from_model` takes any `RefractionModel`, such as `refraction::ray_trace::RayTrace` or `refraction::closed_form::ClosedForm`.

## Proper motion

`proper_motion::CatalogStar` holds a catalog entry with proper motion, parallax and radial velocity, and `propagate(&from, &to)` moves it from one epoch to another:

```rust
use celestial_coords::proper_motion::CatalogStar;
use celestial_core::angle::Angle;

let barnard = CatalogStar {
    ra: Angle::from_degrees(269.452),
    dec: Angle::from_degrees(4.693),
    pm_ra_cos_dec_mas_per_year: -801.551,
    pm_dec_mas_per_year: 10362.394,
    parallax_mas: 548.31,
    radial_velocity_km_per_s: -110.6,
};
let later = barnard.propagate(&from_epoch, &to_epoch)?;
```

## Solar and lunar coordinates

```rust
use celestial_coords::lunar::compute_optical_libration;
use celestial_coords::solar::{carrington_rotation_number, compute_solar_orientation};
use celestial_time::scales::tt::TT;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let epoch = TT::j2000();

    let solar = compute_solar_orientation(&epoch)?;
    println!("B0 = {:.2}°", solar.b0.degrees()); // -3.01°
    println!("L0 = {:.2}°", solar.l0.degrees()); // 1.46°
    println!("Carrington rotation: {:.4}", carrington_rotation_number(&epoch)?); // 1957.9959

    let (lon, lat) = compute_optical_libration(&epoch)?;
    println!("Libration: lon = {:.2}°, lat = {:.2}°", lon.degrees(), lat.degrees()); // 5.03°, -6.70°
    Ok(())
}
```

`SolarOrientation` also has the position angle `p`. For physical libration and the Moon's position angle, use `lunar::compute_lunar_orientation`.

## Modules

| Module          | Contents                                                             |
|-----------------|----------------------------------------------------------------------|
| `frames`        | The frame types in the table above                                   |
| `transforms`    | The `CoordinateFrame` trait and Cartesian helpers                    |
| `astrom`        | `Astrom`, the per-epoch context for ICRS, GCRS and CIRS conversions  |
| `eop`           | `EopProvider` and the bundled IERS tables                            |
| `aberration`    | Aberration and gravitational light deflection                        |
| `distance`      | `Distance`, with parsec, light-year, AU, km and parallax conversions |
| `proper_motion` | `CatalogStar` and epoch propagation                                  |
| `solar`         | Solar B0, L0 and P angles and the Carrington rotation number         |
| `lunar`         | Lunar libration and orientation                                      |

## Features

- **`serde`**: serialization for coordinate types and EOP records.

## License

Licensed under either of:

- Apache License, Version 2.0
- MIT License

## Contributing

See the [repository](https://github.com/gaker/celestial) for contribution guidelines.
