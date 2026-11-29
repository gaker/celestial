# celestial-pointing

`celestial-pointing` fits pointing models for equatorial telescope mounts and applies them.

**This crate is experimental.** Its API and the `pointing` shell's command set may change between releases, and it supports equatorial mounts only for now.

## Background and credits

The term names and sign conventions, the INDAT and OUTMOD formats and the shell's command names follow Patrick Wallace's TPOINT.

``celestial-pointing`` is an independent implementation. It isn't affiliated with or endorsed by Tpoint Software. TPOINT is a trademark of Tpoint Software.

## Overview

No mount points exactly where it's told. The polar axis is a little off the pole, the axes aren't quite perpendicular, the tube flexes, and the encoders have zero-point errors. A pointing model describes those errors as a short list of terms, such as `IH` (hour-angle index error) and `ME` (polar axis elevation error). You measure the terms by pointing at stars, comparing where the mount thinks it is with where the star really is, and fitting the differences.

The crate reads observations from INDAT files, fits the terms, and reads and writes the fitted model as OUTMOD files. It also ships `pointing`, a command shell that runs the same commands interactively or from a script.

## Fit a model

```rust
use std::path::Path;

use celestial_pointing::astrometry::{RefractionModelKind, RunRefraction};
use celestial_pointing::error::Error;
use celestial_pointing::fit::{fit, FitOptions};
use celestial_pointing::model::{model_from_names, Model};
use celestial_pointing::observation::ObservationSet;

fn main() -> Result<(), Error> {
    let observations = ObservationSet::read_indat(
        Path::new("warp-astron.dat"),
        RunRefraction::FromWeather(RefractionModelKind::Ciddor),
    )?;
    let reduced = observations.reduce()?;
    let start = Model::new(model_from_names(&["IH", "ID", "NP", "CH", "ME", "MA"]))?;
    let outcome = fit(&reduced, &start, &FitOptions::default())?;

    for term in outcome.model.terms() {
        match term.sigma {
            Some(sigma) => println!("{:6} {:+9.2} +- {sigma:.2}", term.name, term.value),
            None => println!("{:6} {:+9.2} fixed", term.name, term.value),
        }
    }
    println!("Sky RMS {:.2} arcsec", outcome.rms);
    Ok(())
}
```

Run against `tests/data/warp-astron.dat`, it prints:

```text
IH      +8512.56 +- 14.88
ID      +7206.96 +- 18.31
NP        -22.68 +- 30.82
CH      -1234.76 +- 16.71
ME       -133.52 +- 14.30
MA        +64.38 +- 25.28
Sky RMS 109.11 arcsec
```

`read_indat` computes the refraction constants from the weather in the file's run record. `reduce` turns each star's apparent place into an observed hour angle and declination, and `fit` fits the floating terms by least squares. Every value and sigma is in arcseconds.

## Fit the same model in the shell

```sh
cargo install --path celestial-pointing --features cli
```

```text
$ pointing --plain
*INDAT warp-astron.dat
*USE IH ID NP CH ME MA
*FIT
*OUTMOD model.dat
```

The shell prints the same coefficients, plus the least typical observation. [The Command Shell](../book/src/pointing/shell.md) covers every command, the full-screen UI, procedures and the graphs.

## What else is in the crate

| Module | Use it to |
| --- | --- |
| `automodel` | search for the terms a data set supports, adding harmonics and masking outliers (the shell's `FAUTO`) |
| `vetting` | rank the floating terms and remove weak ones (`MVET`) |
| `listing` | list each observation's residuals (`SLIST`) |
| `outmod` | read and write OUTMOD files |
| `pointing_run` | run a live pointing run that refits the model after each star |
| `pointer` | find the mount reading for an ICRS target, and the ICRS direction for a mount reading |
| `polar_alignment` | turn the fitted `ME` and `MA` terms into polar axis adjustments |
| `commands` | run the shell's commands on a `session::Session` from your own code |

## Limitations

- Currently supports Equatorial mounts only. The crate has no alt-azimuth mount model, so it rejects INDAT files marked `:ALTAZ` or `:GIMBAL`.
- Harmonic terms with result codes S, A and E (moves in azimuth, elevation and across the vertical circle) are rejected as unsupported terms.
