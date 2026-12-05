use super::cards::{cell, has, number, put};
use crate::core::errors::{ImageError, Result};
use crate::core::orientation::Axes;
use crate::fits::header::keywords::{Keyword, KeywordValue};
use std::collections::BTreeSet;

// The 1-based FITS pixel p of the stored image shown at display pixel p':
// p = A p' + b. A is a signed permutation, so its inverse is its transpose.
pub(super) struct PixelMap {
    pub(super) a: [[f64; 2]; 2],
    b: [f64; 2],
    pub(super) swap: bool,
    // The sign of stored x along its display axis, and of stored y.
    pub(super) sign: [f64; 2],
}

impl PixelMap {
    pub(super) fn new(axes: Axes, width: usize, height: usize) -> Self {
        let mirror = |m: bool, size: usize| {
            if m {
                (-1.0, size as f64 + 1.0)
            } else {
                (1.0, 0.0)
            }
        };
        let (sx, bx) = mirror(axes.mirror_x, width);
        let (sy, by) = mirror(axes.mirror_y, height);
        let a = if axes.swap {
            [[0.0, sx], [sy, 0.0]]
        } else {
            [[sx, 0.0], [0.0, sy]]
        };
        Self {
            a,
            b: [bx, by],
            swap: axes.swap,
            sign: [sx, sy],
        }
    }
}

// Every keyword of the primary WCS that names a pixel axis. CRPIX follows
// the reference pixel. A linear transform of the pixel offsets from it,
// M (p - r), becomes M A (p' - r'), so the columns of CD and PC are
// multiplied by A. CDELT with CROTA2 (Paper II eq. 189) keeps its form.
pub(super) fn rewrite(keywords: &mut Vec<Keyword>, map: &PixelMap) -> Result<()> {
    if !has_wcs(keywords) {
        return Ok(());
    }
    rewrite_crpix(keywords, map)?;
    let cd = rewrite_matrix(keywords, "CD", 0.0, map)?;
    let pc = rewrite_matrix(keywords, "PC", 1.0, map)?;
    let crota = rewrite_crota(keywords, map, pc)?;
    if !cd && !pc && !crota {
        force_pc(keywords, map);
    }
    Ok(())
}

fn has_wcs(keywords: &[Keyword]) -> bool {
    const AXIS_CARDS: [&str; 9] = [
        "CRPIX1", "CRPIX2", "CRVAL1", "CRVAL2", "CTYPE1", "CTYPE2", "CDELT1", "CDELT2", "CROTA2",
    ];
    AXIS_CARDS.iter().any(|name| has(keywords, name))
        || keywords
            .iter()
            .any(|k| cell(&k.name, "CD").is_some() || cell(&k.name, "PC").is_some())
}

// Paper I §2.4: an absent CRPIXj is 0.
fn rewrite_crpix(keywords: &mut Vec<Keyword>, map: &PixelMap) -> Result<()> {
    let r = [
        number(keywords, "CRPIX1")?.unwrap_or(0.0),
        number(keywords, "CRPIX2")?.unwrap_or(0.0),
    ];
    let d = [r[0] - map.b[0], r[1] - map.b[1]];
    for (j, name) in ["CRPIX1", "CRPIX2"].into_iter().enumerate() {
        let value = map.a[0][j] * d[0] + map.a[1][j] * d[1] + 0.0;
        put(keywords, name, value.into());
    }
    Ok(())
}

// Rewrites columns 1 and 2 of the CD or PC matrix. An absent element is 0,
// or 1 on the diagonal of PC. Returns whether the header has the matrix.
fn rewrite_matrix(
    keywords: &mut Vec<Keyword>,
    prefix: &str,
    diagonal: f64,
    map: &PixelMap,
) -> Result<bool> {
    let cells: Vec<(usize, usize)> = keywords
        .iter()
        .filter_map(|k| cell(&k.name, prefix))
        .collect();
    if cells.is_empty() {
        return Ok(false);
    }
    let mut rows: BTreeSet<usize> = cells
        .iter()
        .filter(|(_, j)| matches!(j, 1 | 2))
        .map(|(i, _)| *i)
        .collect();
    if diagonal != 0.0 {
        rows.extend([1, 2]);
    }
    for i in rows {
        write_row(keywords, prefix, i, diagonal, map)?;
    }
    Ok(true)
}

fn write_row(
    keywords: &mut Vec<Keyword>,
    prefix: &str,
    i: usize,
    diagonal: f64,
    map: &PixelMap,
) -> Result<()> {
    let name = |j: usize| format!("{prefix}{i}_{j}");
    let default = |j: usize| if i == j { diagonal } else { 0.0 };
    let old = [
        number(keywords, &name(1))?.unwrap_or(default(1)),
        number(keywords, &name(2))?.unwrap_or(default(2)),
    ];
    for j in [1, 2] {
        let value = old[0] * map.a[0][j - 1] + old[1] * map.a[1][j - 1] + 0.0;
        if has(keywords, &name(j)) || value != default(j) {
            put(keywords, &name(j), value.into());
        }
    }
    Ok(())
}

// Mirroring pixel axis j negates CDELTj. A quarter turn, which also swaps
// the axes, adds 90 degrees to CROTA2:
//   CDELT1' = sy CDELT2,  CDELT2' = -sx CDELT1,  CROTA2' = CROTA2 + 90.
// Paper II §6.2 bars CROTA2 beside PC, and the PC rewrite keeps CDELT, so
// that header is refused.
fn rewrite_crota(keywords: &mut Vec<Keyword>, map: &PixelMap, pc: bool) -> Result<bool> {
    let Some(rho) = number(keywords, "CROTA2")? else {
        return Ok(false);
    };
    if pc {
        return Err(ImageError::InvalidInput(
            "the header has CROTA2 beside PC, which Paper II §6.2 bars".to_string(),
        ));
    }
    let cdelt = [
        number(keywords, "CDELT1")?.unwrap_or(1.0),
        number(keywords, "CDELT2")?.unwrap_or(1.0),
    ];
    let [sx, sy] = map.sign;
    let new_cdelt = if map.swap {
        [sy * cdelt[1] + 0.0, -sx * cdelt[0] + 0.0]
    } else {
        [sx * cdelt[0] + 0.0, sy * cdelt[1] + 0.0]
    };
    put(keywords, "CDELT1", new_cdelt[0].into());
    put(keywords, "CDELT2", new_cdelt[1].into());
    if map.swap {
        put(keywords, "CROTA2", quarter_turn(rho).into());
        if let Some(rho1) = number(keywords, "CROTA1")? {
            put(keywords, "CROTA1", quarter_turn(rho1).into());
        }
    }
    Ok(true)
}

// rho + 90 degrees, in (-180, 180].
fn quarter_turn(rho: f64) -> f64 {
    let turned = rho + 90.0;
    if turned > 180.0 {
        turned - 360.0
    } else {
        turned
    }
}

// A header with only CDELT has PC = I, which becomes A.
fn force_pc(keywords: &mut Vec<Keyword>, map: &PixelMap) {
    for i in [1, 2] {
        for j in [1, 2] {
            let value = map.a[i - 1][j - 1];
            if value != if i == j { 1.0 } else { 0.0 } {
                put(keywords, &format!("PC{i}_{j}"), KeywordValue::Real(value));
            }
        }
    }
}
