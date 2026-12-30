# Find Stars and Measure the Background

To measure star positions without a catalog or a plate solve, open a
single-channel image and pass it to `find_bright_stars_in_image`. This
uses the same detector as the [plate solver](../solver/how-it-works.md).
The `detect` module needs the `parallel` feature, enabled by default.

```rust,ignore
{{#include ../../../celestial-images/examples/detect.rs}}
```

Run the example from the workspace root on the Cygnus Wall cutout.

```sh
cargo run -p celestial-images --example detect -- celestial-images/test_data/cygnus.fit
```

The detector finds 66 stars in this cutout. The first is at (322.12, 176.43).
Positions refer to the pixels as stored in the image. The first pixel
center is (0, 0), x increases along a row and y increases down the rows.
Add 1 to each coordinate for FITS pixel centers.

Each `DetectedStar` gives the centroid, flux above the local background,
peak signal-to-noise ratio, saturation flag and count, and the background
measured around that star. Stars come in descending order of flux.
The detector starts at a brightness-weighted center and refines it with a
Gaussian window that adapts to the star's width. It keeps the starting
position if the window reaches an edge or a blank pixel, or fails to settle.

## Start with camera pixels

For a row-major slice, pass its width and height directly. This works
with signed and unsigned integers of 8, 16, 32 or 64 bits and with
`f32` and `f64`. Both entry points work in the original sample units.

```rust,ignore
use celestial_images::detect::{find_bright_stars, DetectionParams};

let params = DetectionParams {
    min_snr: 8.0,
    min_spacing: 15.0,
    ..DetectionParams::default()
};
let stars = find_bright_stars(&pixels, width, height, &params)?;
```

The defaults require a peak at least 5 times the noise above the local
background and drop a fainter detection within 20 pixels of a brighter
one. The example raises the threshold and lets closer pairs through.

## Use the same background twice

To inspect a gradient or try different detection settings, estimate the
background once. Each mesh cell is 64 pixels on a side by default. The
model interpolates the cell medians and measures noise from the
sigma-clipped residuals across the frame. This noise sets a floor for
the noise measured around each star.

```rust,ignore
use celestial_images::detect::background::estimate_background;
use celestial_images::detect::{find_bright_stars_with_background, DetectionParams};

let mut params = DetectionParams::default();
let bg = estimate_background(&pixels, width, height, params.mesh_size)?;
println!("{} x {} pixels, noise {}", bg.width(), bg.height(), bg.noise());

let y = height / 2;
let mut row = vec![0.0; width];
bg.fill_row(y, &mut row)?;
println!("Sky at the center pixel is {}", row[width / 2]);

let samples = &pixels[y * width..(y + 1) * width];
bg.subtract_row(y, samples, &mut row)?;
println!("Signal above sky is {}", row[width / 2]);

for threshold in [5.0, 8.0] {
    params.min_snr = threshold;
    let stars = find_bright_stars_with_background(&pixels, width, height, &params, &bg)?;
    println!("{} stars at SNR {threshold} or higher", stars.len());
}
```

Both row methods take a zero-based row number and require exactly
`bg.width()` samples in each buffer. The output is `f64`. Subtraction
keeps negative residuals and leaves non-finite samples blank.

**Pass the original, unchanged frame to detection.** Detection subtracts
the model internally. It checks the dimensions, buffer length and exact
requested `mesh_size`, even when two mesh sizes would both give one cell.
It cannot tell whether the pixels changed. Estimate a new model after
editing the frame or changing the mesh size.

## Empty results and errors

A flat image or a frame with no qualifying stars gives an empty vector.
A plate solve needs stars and reports `SolveError::NoStars` in that case.
The detector skips non-finite pixels and returns
`DetectionError::NoFinitePixels` when all pixels are blank. It expects
exactly `width * height` samples, so an RGB buffer gives
`DetectionError::BufferLength`. Select a single plane before detection.

The module `celestial_solver::detect` still exports `DetectionParams`,
`DetectedStar` and `pixel::Pixel`. They are the same types and trait as
in `celestial_images::detect`. The solver's `find_bright_stars` continues
to return `SolveError` on failure. Pass a star list from either crate to
[`solve_stars`](../solver/hints.md#solving-from-a-list-of-stars) to skip
detection during a solve.
