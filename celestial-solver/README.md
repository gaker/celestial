# celestial-solver

A plate solver: it finds where an astronomical image points by matching its
stars against a Gaia/Hipparcos catalog, and returns the image's WCS, the
mapping from pixel coordinates to sky coordinates.

[![Crates.io](https://img.shields.io/crates/v/celestial-solver)](https://crates.io/crates/celestial-solver)
[![Documentation](https://docs.rs/celestial-solver/badge.svg)](https://docs.rs/celestial-solver)
[![License: MIT OR Apache-2.0](https://img.shields.io/crates/l/celestial-solver)](https://github.com/gaker/celestial)

You need a WCS to measure star positions, annotate a frame, stitch a mosaic
or check where a mount pointed. Most capture programs (NINA, SharpCap, Ekos,
SGP and others) already write a rough position, the time and the optics
into the FITS header. The solver reads those, so a solve takes one call:

```rust,ignore
use celestial_catalog::query::catalog::Catalog;
use celestial_images::formats::image::Image;
use celestial_solver::solve::solve;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let img = Image::open("lights/m31_001.fits")?;
    let catalog = Catalog::open("catalog.bin")?;

    let result = solve(&img, &catalog).run()?;

    println!("{} stars matched", result.wcs.n_stars);
    println!("Linear RMS: {:.3} px", result.wcs.rms_px);
    if let Some(sip) = &result.sip {
        println!("SIP RMS: {:.3} px", sip.rms_px);
    }
    println!("Projection origin: {:.4}°, {:.4}°", result.wcs.crval1, result.wcs.crval2);
    Ok(())
}
```

The catalog file comes from [celestial-catalog](../celestial-catalog), which
has a download link and the steps to build one.

## Installation

```toml
[dependencies]
celestial-solver = "0.5"
celestial-images = "0.5"   # opens FITS, XISF, PNG and TIFF
celestial-catalog = "0.5"  # opens the star catalog
```

## What the solver reads from the header

| Needed        | Header keywords, in the order tried                                                   |
|---------------|---------------------------------------------------------------------------------------|
| Position hint | The celestial WCS at the image center, `CRVAL1/2`, `RA`/`DEC`, `OBJCTRA`/`OBJCTDEC`   |
| Epoch         | `MJD-OBS`, then `DATE-OBS` (with `TIME-OBS` when the date has no time)                |
| Plate scale   | `FOCALLEN` (mm) and `XPIXSZ` (microns)                                                |

The epoch moves catalog stars by their proper motion to the date of the
image. The hint and the scale bound the search. By default the solver
rejects a match whose plate scale is off from the hint by more than a factor
of 2, or whose center is more than one field diagonal from the hint.

## Write the solution back

```rust,ignore
// A new file with the WCS, and SIP if one was fitted, in the header.
// The extension picks the format: .fits, .fit, .fts or .xisf.
result.save_with(&img, "m31_001.solved.fits")?;

// Or add the keywords to an Image you already hold.
let mut annotated = img.clone();
result.write_into(&mut annotated);
```

`save_with` leaves `img` unchanged and creates missing parent directories.

## Override a header value

Each piece of metadata has a setter on the builder. Anything you don't set
still comes from the header.

```rust,ignore
// The header's FOCALLEN is the bare telescope, but a focal reducer was in place.
let result = solve(&img, &catalog)
    .focal_length_mm(500)
    .run()?;
```

The setters are `hint`, `epoch`, `focal_length_mm`, `pixel_size_um` and
`plate_scale_arcsec`. A plate scale you set takes priority over the focal
length and pixel size.

## Images without headers

PNG and TIFF files, or FITS files from software that writes no metadata,
need everything passed in. `with_metadata` skips the header entirely:

```rust,ignore
use celestial_coords::frames::icrs::ICRSPosition;
use celestial_solver::metadata::image_metadata::ImageMetadata;
use celestial_solver::solve::solve;
use celestial_time::scales::utc::utc_from_calendar;

let meta = ImageMetadata {
    hint: ICRSPosition::from_degrees(83.633, 22.014)?, // M1 (Crab)
    scale_arcsec: 1.5,
    epoch: utc_from_calendar(2026, 4, 21, 20, 0, 0.0)?.to_julian_date(),
    focal_mm: None,
    pixel_um: None,
};

let result = solve(&img, &catalog)
    .with_metadata(meta)
    .run()?;
```

## Pixel types

The solver takes a single-channel `Image` as it was read. It handles
8-bit frames from a planetary camera, 16-bit raw frames and stacked
32-bit float masters without conversion.

Detection estimates the saturation level from the data. When two or more
pixels share the image maximum and it is above the background, the limit is
90% of that maximum. To set the limit yourself, use
`DetectionParams::saturation_adu` (in `celestial_solver::detect`) through
`SolveParams` and the builder's `params` method. NaN pixels count as blank
and are skipped.

To [detect stars without solving](../book/src/images/detect.md), use
`celestial_images::detect::find_bright_stars_in_image`. The existing
`celestial_solver::detect` paths still work with the same types and
`SolveError` variants. Detector log targets now start with
`celestial_images::detect`.

## How a solve works

1. **Detection.** A multi-scale wavelet filter builds a structure map. Its
   connected regions become stars. Each is centered by a barycenter under a
   Gaussian window as wide as the star.
2. **Quad matching.** Hashes of four-star groups from the image are matched
   against hashes built from the catalog stars around the hint.
3. **Initial fit.** A weighted least-squares fit of a TAN WCS to the
   matched pairs.
4. **Refinement.** Every detected star is matched again against the
   initial WCS, and the WCS is refitted with outlier rejection.
5. **Distortion.** A SIP polynomial is fitted over the refined pairs. The
   fit tries each order up to 4 by default and keeps the one with the
   smallest leave-one-out residual, or no SIP at all.
6. **Verification.** The solution is scored by its log-odds of being a real
   match rather than chance. Every returned solution exceeds ln(10^9).

`SolveParams` holds the tuning for each stage. Its defaults are the shipped
configuration. `sip_order: None` turns distortion fitting off.

## Command-line solver

The `image-solver` binary needs the `cli` feature:

```sh
cargo install celestial-solver --features cli
```

```sh
image-solver --image m106.fit --catalog catalog.bin --output m106_solved.fits
```

It prints the solution report to stdout, and timings and log messages to
stderr. An excerpt of the report:

```text
Projection ............... Gnomonic (TAN-SIP)
Projection origin ........ [1164.500000 880.500000] px -> [RA: 12 18 54.266  Dec: +47 18 38.81]
Resolution ............... 0.575 arcsec/px (linear approximation)
Rotation ................. -85.785 deg (linear approximation)
Focal distance ........... 2725.60 mm
Pixel size ............... 7.60 um
Control points ........... 24
SIP RMS .................. 0.2055 px
```

| Flag                   | Meaning                                                                 |
|------------------------|-------------------------------------------------------------------------|
| `-i`, `--image`        | Input image (FITS or XISF)                                              |
| `-c`, `--catalog`      | Catalog file                                                            |
| `-o`, `--output PATH`  | Write the solved image to PATH. The extension picks FITS or XISF        |
| `--focal-length MM`    | Override the `FOCALLEN` header                                          |
| `--pixel-size UM`      | Override the `XPIXSZ` header                                            |
| `--max-stars N`        | Most image stars used to build quads (default 100). The catalog side takes stars at the same density over the whole search cone |
| `--debug DIR`          | Write detection and solve-overlay PNGs to DIR                           |
| `--verbose`            | Log debug-level messages from the pipeline                              |

Without `--output`, the solver prints the solution and writes no file.

## License

Licensed under either of Apache 2.0 or MIT.
