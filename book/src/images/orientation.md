# Image Orientation

Two files of the same field can hold their rows in opposite orders. FITS
puts the first row at the bottom of the picture, so a viewer draws row 1 last,
but many capture programs write the top row first and say so with
`ROWORDER = 'TOP-DOWN'`. XISF and TIFF files can go further and ask the viewer
to rotate or mirror the image. If you draw the pixels in the order they come
back, some of your frames show up upside down.

`Image::open` always returns pixels in the order the file stores them, and
`orientation()` tells you how a viewer would turn them into the picture. When
you want the picture itself, `apply_orientation` moves the pixels and rewrites
the cards that point at them:

```rust,ignore
use celestial_images::fits::header::keywords::Keyword;
use celestial_images::formats::astro_image::AstroImage;
use celestial_images::formats::image::Image;
use celestial_wcs::builder::WcsBuilder;
use celestial_wcs::spherical::Projection;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // A capture program's raw frame: no ROWORDER card, so row 1 is the bottom row
    let raw = vec![1000u16; 4144 * 2822];
    let wcs = WcsBuilder::new()
        .crpix(2072.5, 1000.0)
        .crval(314.75, 44.5)
        .cd_matrix([[-2.2e-4, 0.0], [0.0, 2.2e-4]])
        .projection(Projection::tan())
        .build()?;
    AstroImage::new(&raw, [4144, 2822])
        .keyword(Keyword::string("BAYERPAT", "RGGB"))
        .wcs(&wcs)
        .write_fits("light_0001.fits")?;

    let mut light = Image::open("light_0001.fits")?;
    println!("orientation: {:?}", light.orientation());
    println!(
        "before: BAYERPAT = {:?}, CRPIX2 = {:?}, CD2_2 = {:?}",
        light.get("BAYERPAT").as_str(),
        light.get("CRPIX2").as_f64(),
        light.get("CD2_2").as_f64()
    );

    light.apply_orientation()?;
    println!("orientation: {:?}", light.orientation());
    println!(
        "after:  BAYERPAT = {:?}, CRPIX2 = {:?}, CD2_2 = {:?}",
        light.get("BAYERPAT").as_str(),
        light.get("CRPIX2").as_f64(),
        light.get("CD2_2").as_f64()
    );
    Ok(())
}
```

```text
orientation: FlipVertical
before: BAYERPAT = Some("RGGB"), CRPIX2 = Some(1000.0), CD2_2 = Some(0.00022)
orientation: Identity
after:  BAYERPAT = Some("RGGB"), CRPIX2 = Some(1823.0), CD2_2 = Some(-0.00022)
```

After the flip, row 0 in memory is the top of the picture, and the WCS still
puts every star at the same sky position. `BAYERPAT` doesn't change, because
it already named the pattern of the picture rather than of the stored rows.
`Identity` means the stored order is already the display order.

## When to apply it, and when not to

Calibration needs the stored order. A master dark or flat lines up with a
light frame pixel for pixel only as both were read off the sensor, so subtract
and divide before you reorient anything. The XISF specification asks the same
of its readers: orientation is for showing an image, not for processing that
depends on where each pixel sits.

Apply it when you want the picture: to display a frame, to export it, or to
hand a stack to a program that ignores row order. Frames from the same camera
and capture program share one orientation, so you can register and stack them
in stored order and orient the result once.

## Where each format records it

| Format | Where                                   | Without it         |
|--------|-----------------------------------------|--------------------|
| FITS   | `ROWORDER = 'TOP-DOWN'` or `'BOTTOM-UP'` | `FlipVertical`     |
| XISF   | the Image element's `orientation`        | `Identity`         |
| TIFF   | the Orientation tag, values 1 to 8       | `Identity`         |
| PNG    | nowhere                                  | `Identity`         |

A FITS file without `ROWORDER` follows the FITS convention, row 1 at the
bottom, which is why the frame above opened as `FlipVertical`. `ROWORDER`
values are matched without regard to case or trailing spaces, and any other
value makes `Image::open` return an error, since guessing would flip the
colours of a Bayer frame without warning.

XISF and TIFF can also record rotations and mirror images, so `Orientation`
has eight variants: `Identity`, `FlipHorizontal`, `FlipVertical`, `Rotate180`,
`Rotate90Ccw`, `Rotate90Cw`, `Transpose` and `Transverse`. The quarter turns
swap width and height when you apply them.

## Save keeps the orientation

`save` records the orientation the same way the format reads it, so a file
you open and save comes back the way it went in:

- FITS writes `ROWORDER = 'TOP-DOWN'` for an `Identity` image. A bottom-up
  image keeps its `ROWORDER` card if it had one, and gets none if it didn't.
  FITS has no card for a rotation or a mirror image, so saving one as FITS is
  an error until you call `apply_orientation`.
- XISF writes the `orientation` attribute, and TIFF writes the Orientation
  tag.
- PNG can't record an orientation, so `save` writes the pixels in display
  order.

`Image::new` starts as `Identity`, the order camera drivers deliver. If your
buffer has the bottom row first, call `set_orientation(Orientation::FlipVertical)`
before you save. `AstroImage` doesn't track an orientation: it writes the
keywords you give it, so add `ROWORDER` yourself.

## What `apply_orientation` rewrites

These cards follow the pixels:

- the WCS: `CRPIXj`, the `CD` and `PC` matrices, `CDELTi` with `CROTA2`, and
  the SIP polynomials `A`, `B`, `AP` and `BP`. A header with `CDELTi` alone
  keeps that form, and a quarter turn adds `CROTA2`;
- after a quarter turn, `XBINNING` and `YBINNING`, and `XPIXSZ` and `YPIXSZ`,
  trade values;
- `ROWORDER`, if present, becomes `'TOP-DOWN'`.

`BAYERPAT`, `XBAYROFF` and `YBAYROFF` stay as they are. Capture programs
write the pattern the way the sensor maker names it, for the top-left corner
of the picture, and Siril reads it the same way. Once the pixels are in
display order, the pattern describes them directly.

Some cards hold pixel coordinates that `apply_orientation` has no rule for.
Rather than leave them describing pixels that moved, it returns an error and
leaves the image as it was. Remove them first if you don't need them:

- an alternate WCS, such as `CRPIX1A`;
- IRAF's `LTV` and `LTM` cards and the CCD sections `DATASEC`, `TRIMSEC`,
  `BIASSEC`, `CCDSEC` and `DETSEC`;
- WCS Paper IV distortions (`CPDIS`, `D2IMDIS`, `DP`, `DQ`) and the Digitized
  Sky Survey's `CNPIX`;
- a non-zero `XORGSUBF` or `YORGSUBF`;
- `CROTA2` beside a `PC` matrix, which the WCS standard doesn't allow;
- XISF astrometric solution properties that didn't become WCS cards, such as
  a spline solution.

## Where next

- [Debayering](./debayer.md): turn a mosaic into RGB once the frame is
  oriented.
- [FITS Files](./fits.md): the other cards a FITS save writes.
- [Pixels and Sky Coordinates](../wcs/pixels-and-sky.md): use the rewritten
  WCS.
