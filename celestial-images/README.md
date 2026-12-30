# celestial-images

Read and write the image formats astronomers use (FITS, XISF and SER) in
pure Rust, with no C libraries to build or link.

[![Crates.io](https://img.shields.io/crates/v/celestial-images)](https://crates.io/crates/celestial-images)
[![Documentation](https://docs.rs/celestial-images/badge.svg)](https://docs.rs/celestial-images)
[![License: MIT OR Apache-2.0](https://img.shields.io/crates/l/celestial-images)](https://github.com/gaker/celestial)

A camera frame from one capture program is a 16-bit FITS file. A stacked
master from another is a 32-bit float XISF file. You want both as pixels and
header keywords without caring which format each one came in. `Image::open`
reads either one into the same type:

```rust,ignore
use celestial_images::formats::image::Image;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let img = Image::open("m31.fits")?;

    let object = img.get("OBJECT").as_str();
    let exposure = img.get("EXPTIME").as_f64();
    println!("{object:?}: {exposure:?} s exposure");
    println!("{}x{}, {} channel(s)", img.width(), img.height(), img.channels());
    Ok(())
}
```

`Image::open` picks the format from the file extension. When the extension
is unknown, it reads the file's first bytes instead.

## Installation

```toml
[dependencies]
celestial-images = "0.5"
```

## What you get

- **FITS reading for every HDU type.** `FitsFile` reads headers, image
  arrays, ASCII and binary tables and random groups, and checks
  CHECKSUM/DATASUM.
- **Tile compression in both formats.** FITS images read and write
  `RICE_1`, `GZIP_1` and `GZIP_2` tiles. XISF images read and write LZ4,
  LZ4HC and zlib blocks.
- **XISF images, keywords and properties.** `XisfFile` reads them, and
  `XisfWriter` writes one or more images with SHA-1 checksums.
- **SER video.** `SerReader` and `SerWriter` handle planetary captures with
  per-frame timestamps.
- **Processing helpers.** Bilinear Bayer demosaicing for RGGB, GRBG, GBRG
  and BGGR sensors, and an auto-stretch for display (`Stretch::stf`) that
  sets the black point and midtones from each channel's median and MAD.

## Find stars

Open a single-channel image and run the plate solver's detector without
loading a catalog. The result lists the brightest stars first.

```rust,ignore
use celestial_images::detect::{find_bright_stars_in_image, DetectionParams};
use celestial_images::formats::image::Image;

let image = Image::open("m31.fits")?;
let stars = find_bright_stars_in_image(&image, &DetectionParams::default())?;
```

For a camera buffer, use `detect::find_bright_stars` on the pixel slice.
See [Find Stars and Measure the Background](../book/src/images/detect.md)
for the [runnable example](examples/detect.rs), row subtraction and reuse
of a background model across detection settings.

## Write an image

`AstroImage` builds a file from a pixel slice and header metadata, then
writes FITS or XISF based on the extension:

```rust,ignore
use celestial_images::formats::astro_image::AstroImage;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let pixels: Vec<f32> = vec![0.0; 1024 * 1024];
    AstroImage::new(&pixels, [1024, 1024])
        .object("M31")
        .telescope("CDK14")
        .filter("Ha")
        .exposure(300.0)
        .temperature(-10.0)
        .gain(1.0)
        .binning(1, 1)
        .date_obs("2026-04-21T20:00:00")
        .write_to("m31_ha.fits")?;
    Ok(())
}
```

For a tile-compressed FITS file, add
`.compressed(CompressionAlgorithm::Rice)` before writing.
`CompressionAlgorithm` is in `celestial_images::fits::compression`. Rice
compresses 8, 16 and 32-bit integer pixels only. Float pixels need
`Gzip` or `Gzip2`.

An `Image` you opened, or changed with `set_keyword`, saves with
`Image::save`, which also picks the format from the extension.

## Modules

| Module      | Contents                                                              |
|-------------|-----------------------------------------------------------------------|
| `formats`   | `Image` (open, save, keywords, debayer) and the `AstroImage` writer   |
| `fits`      | `FitsFile` reader, HDU types, header keywords, tile compression       |
| `xisf`      | `XisfFile` reader and `XisfWriter`                                    |
| `ser`       | `SerReader`, `SerWriter` and `SerTimestamp`                           |
| `debayer`   | `BayerPattern` and bilinear demosaicing of `u8` and `u16` data        |
| `detect`    | Star detection, centroiding and spatial background estimation        |
| `stretch`   | The `Stretch` trait: auto-stretch and conversion to 8-bit for display |
| `core`      | `BitPix`, `ByteOrder` and the `ImageError` type                       |

Import each type from the module that defines it, for example
`celestial_images::fits::io::reader::FitsFile` or
`celestial_images::xisf::reader::XisfFile`. The crate root re-exports
nothing.

## Limits

- FITS `HCOMPRESS_1` and `PLIO_1` tiles are not supported for reading or
  writing. Neither is XISF zstd compression.
- `AstroImage::write_to` writes FITS and XISF only. PNG and TIFF go through
  `Image::save` with the `standard-formats` feature.

## Features

- **`parallel`** (default) enables star detection, background estimation,
  shift-and-stack search and parallel demosaicing with Rayon.
- **`standard-formats`**: opens and saves PNG and TIFF through `Image`.

## Where to go next

- The [SER chapter of the book](../book/src/images/ser.md) covers reading
  and writing captures, and what happens when the file changes while open.
- [celestial-solver](../celestial-solver) plate-solves an `Image`.

## License

Licensed under either of:

- Apache License, Version 2.0
- MIT License

## Contributing

See the [repository](https://github.com/gaker/celestial) for contribution guidelines.
