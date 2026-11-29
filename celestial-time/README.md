# celestial-time

Astronomical time scales and sidereal time, in pure Rust.

[![Crates.io](https://img.shields.io/crates/v/celestial-time)](https://crates.io/crates/celestial-time)
[![Documentation](https://docs.rs/celestial-time/badge.svg)](https://docs.rs/celestial-time)
[![License: MIT OR Apache-2.0](https://img.shields.io/crates/l/celestial-time)](https://github.com/gaker/celestial)

A timestamp from your camera or mount is UTC, but almost nothing in astronomy runs on
UTC. Precession and nutation want TT. Earth's rotation, and so sidereal time, wants
UT1. Planetary ephemerides want TDB. Getting from one to another means leap seconds,
fixed offsets, IERS Earth-orientation data and relativistic rate terms.

This crate gives each time scale its own type, so the compiler stops you from passing
a UTC value where TT belongs. It converts between all eight scales: UTC, TAI, TT, UT1,
GPS, TDB, TCB and TCG. Here's a UTC timestamp turned into Greenwich mean sidereal time:

```rust
use celestial_time::scales::conversions::utc_ut1::ToUT1WithDUT1;
use celestial_time::scales::conversions::{ToTAI, ToTT};
use celestial_time::scales::utc::UTC;
use celestial_time::sidereal::gmst::GMST;
use celestial_time::TimeError;

fn main() -> Result<(), TimeError> {
    let utc: UTC = "2024-06-15T12:00:00Z".parse()?;

    // TT for the precession part of GMST
    let tt = utc.to_tai()?.to_tt()?;

    // UT1 for Earth's rotation. DUT1 = UT1 - UTC in seconds, from IERS Bulletin A.
    let dut1 = 0.0;
    let ut1 = utc.to_ut1_with_dut1(dut1)?;

    let gmst = GMST::from_ut1_and_tt(&ut1, &tt)?;
    println!("GMST = {:.6} h", gmst.hours()); // GMST = 5.617527 h
    Ok(())
}
```

UT1 follows Earth's actual rotation, which nobody can predict exactly. That's why the
UTC to UT1 step takes DUT1 as an argument instead of computing it.

## Installation

```toml
[dependencies]
celestial-time = "0.1"
```

## What you get

- **Two-part Julian Dates.** Every time scale stores its instant as a `JulianDate`
  holding two `f64` values, `jd1` and `jd2`. A single `f64` near JD 2.45 million
  resolves only about 40 microseconds. Keeping the large and small parts apart keeps
  far finer resolution in the second part.
- **Leap seconds built in.** UTC conversions use a TAI-UTC table that runs from 1960
  through the leap second of 2017 January 1. It includes the pre-1972 rate offsets.
  A seconds value of 60 is accepted only in the last minute of a day that ends with a
  leap second.
- **Outside data as arguments.** The crate ships no Earth-orientation data. Conversions
  that need it take it as an argument, such as DUT1 for UTC to UT1 or Delta T for TT to
  UT1. TT to TDB takes an observer location, or uses Greenwich.
- **IAU 2006 sidereal time.** GMST, GAST, LMST and LAST, plus the Earth rotation angle.

## Conversions

Each row names traits in `celestial_time::scales::conversions`. A prefix such as
`utc_ut1::` is the submodule that defines the traits in that row.

| From → To     | Trait                                         | Extra input                               |
| ------------- | --------------------------------------------- | ----------------------------------------- |
| UTC ↔ TAI     | `ToTAI`, `ToUTC`                              | none                                      |
| TAI ↔ TT      | `ToTT`, `ToTAI`                               | none                                      |
| TAI, TT ↔ TCG | `ToTCG`, `ToTAI`, `ToTT`                      | none                                      |
| TAI ↔ GPS     | `ToGPS`, `ToTAI`                              | none                                      |
| UTC ↔ UT1     | `utc_ut1::ToUT1WithDUT1`, `ToUTCWithDUT1`     | DUT1 in seconds                           |
| TAI ↔ UT1     | `ut1_tai::ToUT1WithOffset`, `ToTAIWithOffset` | UT1 - TAI in seconds                      |
| TT ↔ UT1      | `ut1_tai::ToUT1WithDeltaT`, `ToTTWithDeltaT`  | Delta T in seconds                        |
| TT ↔ TDB      | `tt_tdb::ToTDB`, `ToTTFromTDB`                | observer location, Greenwich, or TDB - TT |
| TDB ↔ TCB     | `tcb_tdb::TdbToTcb`, `TcbToTdb`               | none                                      |

## Modules

| Module       | Contents                                                               |
| ------------ | ---------------------------------------------------------------------- |
| `julian`     | `JulianDate`, the two-part Julian Date                                 |
| `scales`     | One type per time scale, calendar constructors, conversion traits      |
| `sidereal`   | GMST, GAST, LMST, LAST                                                 |
| `transforms` | Earth rotation angle, and nutation and precession computed from a `TT` |
| `constants`  | `UNIX_EPOCH_JD`                                                        |

Import from the module that defines an item. The crate root re-exports nothing, and
defines only `TimeError` and `TimeResult`.

## Features

- **`serde`**: `Serialize` and `Deserialize` for `JulianDate`, the time scale types and
  the sidereal time types.

## License

Licensed under either of:

- Apache License, Version 2.0
- MIT License

## Contributing

See the [repository](https://github.com/gaker/celestial) for contribution guidelines.
