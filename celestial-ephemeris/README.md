# celestial-ephemeris

Planetary and lunar positions in pure Rust, plus a reader for JPL SPK kernels.

[![Crates.io](https://img.shields.io/crates/v/celestial-ephemeris)](https://crates.io/crates/celestial-ephemeris)
[![Documentation](https://docs.rs/celestial-ephemeris/badge.svg)](https://docs.rs/celestial-ephemeris)
[![License: MIT OR Apache-2.0](https://img.shields.io/crates/l/celestial-ephemeris)](https://github.com/gaker/celestial)

Precise planet positions usually come from a JPL kernel, a data file you have
to download and ship. DE432s, one of the smaller ones, is 11 MB. This crate
builds the VSOP2013 planetary theory and the ELP/MPP02 lunar theory in as
truncated series. You get positions for the Sun, Moon and planets with no data files
and no FFI. When you need more accuracy, the same crate reads JPL kernels.

```toml
[dependencies]
celestial-ephemeris = "0.1"
```

## Example

```rust
use celestial_ephemeris::earth::Vsop2013Earth;
use celestial_ephemeris::moon::ElpMpp02Moon;
use celestial_ephemeris::planets::Vsop2013Mars;
use celestial_ephemeris::sun::Vsop2013Sun;
use celestial_time::scales::tdb::tdb_from_calendar;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let tdb = tdb_from_calendar(2026, 10, 5, 0, 0, 0.0)?;

    // One Earth state serves every geocentric call.
    let earth = Vsop2013Earth::new().heliocentric_state(&tdb)?;
    let (mars, mars_velocity) = Vsop2013Mars.geocentric_state(&tdb, &earth)?;
    let sun = Vsop2013Sun.geocentric_position(&tdb, &earth.0)?;
    let moon = ElpMpp02Moon::new().geocentric_position(&tdb)?;

    println!("Mars: {:.6} AU, {:.6} AU/day", mars.magnitude(), mars_velocity.magnitude());
    println!("Sun:  {:.6} AU", sun.magnitude());
    println!("Moon: {:.8} AU", moon.magnitude());
    Ok(())
}
```

The geocentric planet methods take the Earth's state as an argument, so you
compute the Earth once per epoch and reuse it for every body.

## What you get

- **No data files.** The crate keeps 83,780 of VSOP2013's 2.6 million terms
  and 10,754 of ELP/MPP02's 35,901, compiled in.
- **Known accuracy.** Against DE432s over 1950 to 2050, directions seen from
  the Earth's center are within 7 to 30 mas for Mercury through Saturn, 2.3 mas
  for the Sun and 38 mas for the Moon. Neptune is within 0.2″, Uranus 0.8″ and
  Pluto 3″.
- **One set of units.** The theories take a `&TDB` and return ICRS positions
  in AU and velocities in AU/day.
- **Checked dates.** Each theory accepts only its published range. VSOP2013
  covers −4000 to +8000, with Pluto limited to 0 to +4000. ELP/MPP02, and so
  the Earth, covers −3000 to +3000. Epochs outside the range, and NaN or
  infinite epochs, return an error.
- **Two Moon fits.** `ElpMpp02Moon::new()` uses the constants fitted to lunar
  laser ranging, and `Vsop2013Earth` uses it too. `with_de405_fit()` uses the
  constants fitted to DE405.

## Modules

| Module    | Purpose                                                             |
|-----------|---------------------------------------------------------------------|
| `planets` | VSOP2013 Mercury to Pluto and the Earth-Moon barycenter             |
| `earth`   | Heliocentric Earth: the Earth-Moon barycenter less the Moon's share |
| `sun`     | Geocentric Sun, given the Earth                                     |
| `moon`    | ELP/MPP02 geocentric Moon                                           |
| `jpl`     | JPL SPK kernel reader for DE440, DE432s and the other DE kernels    |

## Limits

- **Geometric positions.** No light time, aberration or light deflection is
  applied.
- **Heliocentric only.** "Heliocentric" means relative to the Sun's center.
  The Sun moves about the solar system barycenter at up to 16 m/s, so
  aberration computed from heliocentric velocities is off by up to 11 mas. Use
  a kernel for the Earth's barycentric velocity.
- **Measured over 1950 to 2050 only.** The accuracy figures above come from
  DE432s, which covers only that span. Expect the error to grow further from
  J2000.

## JPL SPK kernels

For barycentric positions, or accuracy beyond the built-in series, read a DE
kernel:

```rust
use celestial_ephemeris::jpl::bodies;
use celestial_ephemeris::jpl::spk::SpkFile;
use celestial_time::scales::tdb::tdb_from_calendar;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let spk = SpkFile::open("de440.bsp")?;
    let tdb = tdb_from_calendar(2026, 10, 5, 0, 0, 0.0)?;

    // Kilometers and km/s. Pairs the kernel doesn't store directly are chained.
    let (earth, earth_velocity) =
        spk.compute_state(bodies::EARTH, bodies::SOLAR_SYSTEM_BARYCENTER, &tdb)?;
    let moon = spk.compute_position(bodies::MOON, bodies::EARTH, &tdb)?;

    println!("Earth: {:.3} km, {:.6} km/s", earth.magnitude(), earth_velocity.magnitude());
    println!("Moon:  {:.3} km", moon.magnitude());
    Ok(())
}
```

`open` reads the whole kernel into memory and validates it. Only type 2
segments in the J2000 frame can be evaluated, which covers the DE kernels.
Kernels return km and km/s, where the built-in theories return AU and AU/day.

## Features

- **`serde`**: enables `serde` in celestial-core and celestial-time, whose
  types this crate takes and returns.
- **`cli`**: builds `vsop2013-gen` and `elpmpp02-gen`, which download the
  theories' data files and regenerate the built-in tables.

## Where to start

The [Ephemeris chapter](https://github.com/gaker/celestial/tree/main/book/src/ephemeris)
of the book covers:

- the planets, Sun and Moon, including light time and date ranges;
- JPL kernels and how lookups chain between bodies;
- per-body accuracy against DE432s;
- regenerating the tables at other thresholds.

## License

Licensed under either of:

- Apache License, Version 2.0
- MIT License

## Contributing

See the [repository](https://github.com/gaker/celestial) for contribution guidelines.
