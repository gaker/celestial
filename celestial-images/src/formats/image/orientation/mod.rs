mod cards;
mod sip;
mod wcs;

use super::Image;
use crate::core::errors::{ImageError, Result};
use crate::core::orientation::{Axes, Orientation};
use crate::core::shape::plane_shape;
use crate::fits::header::keywords::{find_last_keyword, Keyword};
use crate::formats::pixel_data::{map_samples, PixelData};
use std::borrow::Cow;

impl Image {
    // How a viewer turns the stored pixels into the displayed image. The
    // pixels stay in stored order until `apply_orientation`.
    pub fn orientation(&self) -> Orientation {
        self.orientation
    }

    // Records how the pixels are stored, for an image built in memory. It
    // moves no pixels.
    pub fn set_orientation(&mut self, orientation: Orientation) {
        self.orientation = orientation;
    }

    // Moves the pixels into display order and sets the orientation to
    // `Identity`. Cards that hold pixel coordinates follow the pixels: the
    // WCS (CRPIX, CD, PC, CDELT with CROTA2, SIP) and the X and Y pairs of
    // binning and pixel size. BAYERPAT already names the pattern of the
    // displayed image, so it then matches the pixels as stored. A ROWORDER card becomes
    // 'TOP-DOWN'. Cards it cannot rewrite, such as an alternate WCS, return
    // an error, and the image is left unchanged.
    pub fn apply_orientation(&mut self) -> Result<()> {
        if self.orientation == Orientation::Identity {
            return Ok(());
        }
        let shape = self.pixel_layout()?;
        let axes = self.orientation.axes();
        let keywords = cards::reoriented(&self.keywords, &self.xisf_properties, axes, shape)?;
        self.pixels = reoriented_pixels(&self.pixels, axes, shape);
        let (width, height) = self.orientation.display_size(shape.width, shape.height);
        self.dimensions[0] = width;
        self.dimensions[1] = height;
        self.keywords = keywords;
        self.orientation = Orientation::Identity;
        Ok(())
    }

    // The pixels and dimensions in display order, for formats that cannot
    // record an orientation.
    #[cfg(feature = "standard-formats")]
    pub(super) fn display_pixels(&self) -> Result<(Cow<'_, PixelData>, Cow<'_, [usize]>)> {
        if self.orientation == Orientation::Identity {
            return Ok((Cow::Borrowed(&self.pixels), Cow::Borrowed(&self.dimensions)));
        }
        let shape = self.pixel_layout()?;
        let pixels = reoriented_pixels(&self.pixels, self.orientation.axes(), shape);
        let (width, height) = self.orientation.display_size(shape.width, shape.height);
        let mut dimensions = self.dimensions.clone();
        dimensions[0] = width;
        dimensions[1] = height;
        Ok((Cow::Owned(pixels), Cow::Owned(dimensions)))
    }

    fn pixel_layout(&self) -> Result<Layout> {
        let (width, height, _) = plane_shape(&self.dimensions);
        let samples = if self.has_rgb_planes() { 3 } else { 1 };
        let plane = width
            .checked_mul(height)
            .and_then(|n| n.checked_mul(samples));
        match (self.dimensions.len(), plane) {
            (0 | 1, _) => Err(ImageError::InvalidDimensions(format!(
                "an orientation applies to an image of at least two axes, got dimensions {:?}",
                self.dimensions
            ))),
            (_, Some(plane)) if plane > 0 && self.pixels.len().is_multiple_of(plane) => {
                Ok(Layout {
                    width,
                    height,
                    samples,
                })
            }
            _ => Err(ImageError::InvalidDimensions(format!(
                "{} samples do not fill planes of dimensions {:?}",
                self.pixels.len(),
                self.dimensions
            ))),
        }
    }
}

// The stored width and height, and the samples of one pixel: 3 for
// interleaved RGB, 1 for every plane of any other image.
#[derive(Debug, Clone, Copy)]
pub(super) struct Layout {
    pub(super) width: usize,
    pub(super) height: usize,
    samples: usize,
}

fn reoriented_pixels(pixels: &PixelData, axes: Axes, layout: Layout) -> PixelData {
    map_samples!(pixels, data => reoriented_samples(data, axes, layout))
}

// `pixel_layout` checked that the samples fill whole planes, so every index
// is in bounds.
fn reoriented_samples<T: Copy>(data: &[T], axes: Axes, layout: Layout) -> Vec<T> {
    let Layout {
        width,
        height,
        samples,
    } = layout;
    let (display_width, display_height) = if axes.swap {
        (height, width)
    } else {
        (width, height)
    };
    let mut out = Vec::with_capacity(data.len());
    for plane in data.chunks_exact(width * height * samples) {
        for y in 0..display_height {
            for x in 0..display_width {
                let (sx, sy) = axes.stored_pixel((x, y), width, height);
                let start = (sy * width + sx) * samples;
                out.extend_from_slice(&plane[start..start + samples]);
            }
        }
    }
    out
}

// FITS keeps the row order in ROWORDER. Without the card, row 1 is the
// bottom row, the FITS display convention. Case and trailing spaces in the
// value are ignored.
pub(super) fn fits_orientation(keywords: &[Keyword]) -> Result<Orientation> {
    let Some(index) = find_last_keyword(keywords, "ROWORDER") else {
        return Ok(Orientation::FlipVertical);
    };
    let value = keywords[index].value.as_ref();
    match value.and_then(|v| v.as_string()).map(str::trim_end) {
        Some(text) if text.eq_ignore_ascii_case("BOTTOM-UP") => Ok(Orientation::FlipVertical),
        Some(text) if text.eq_ignore_ascii_case("TOP-DOWN") => Ok(Orientation::Identity),
        _ => Err(ImageError::InvalidInput(format!(
            "ROWORDER = {} is neither 'TOP-DOWN' nor 'BOTTOM-UP'",
            value.map_or_else(|| "(no value)".to_string(), |v| v.to_string())
        ))),
    }
}

// The keywords a FITS save writes: ROWORDER states the orientation. A
// bottom-up image without the card keeps it absent, since that is what
// absence means. FITS has no card for the other orientations.
pub(super) fn with_row_order(
    keywords: &[Keyword],
    orientation: Orientation,
) -> Result<Cow<'_, [Keyword]>> {
    let stated = fits_orientation(keywords).ok();
    let row_order = match orientation {
        Orientation::Identity => "TOP-DOWN",
        Orientation::FlipVertical => "BOTTOM-UP",
        other => {
            return Err(ImageError::InvalidInput(format!(
                "FITS records only row order, so an image with orientation {other:?} \
                 cannot be saved as FITS; call apply_orientation first"
            )))
        }
    };
    if stated == Some(orientation) {
        return Ok(Cow::Borrowed(keywords));
    }
    let mut out = keywords.to_vec();
    cards::put(&mut out, "ROWORDER", row_order.to_string().into());
    Ok(Cow::Owned(out))
}

#[cfg(test)]
mod tests;
