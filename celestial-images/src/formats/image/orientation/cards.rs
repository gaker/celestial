use super::wcs::{self, PixelMap};
use super::{sip, Layout};
use crate::core::errors::{ImageError, Result};
use crate::core::orientation::Axes;
use crate::fits::header::keywords::{
    find_keyword, find_last_keyword, set_keyword, Keyword, KeywordValue,
};
use crate::xisf::header::property::XisfProperty;

// `keywords` with every card that holds pixel coordinates rewritten for the
// pixels in display order. BAYERPAT, XBAYROFF and YBAYROFF describe the
// displayed image, as the sensor maker names the pattern, so they stay.
pub(super) fn reoriented(
    keywords: &[Keyword],
    properties: &[XisfProperty],
    axes: Axes,
    layout: Layout,
) -> Result<Vec<Keyword>> {
    refuse_unknown_coordinates(keywords, properties)?;
    let map = PixelMap::new(axes, layout.width, layout.height);
    let mut out = keywords.to_vec();
    wcs::rewrite(&mut out, &map)?;
    sip::rewrite(&mut out, &map)?;
    if axes.swap {
        for (x, y) in [("XBINNING", "YBINNING"), ("XPIXSZ", "YPIXSZ")] {
            swap_values(&mut out, x, y);
        }
    }
    if find_keyword(&out, "ROWORDER").is_some() {
        put(&mut out, "ROWORDER", "TOP-DOWN".to_string().into());
    }
    Ok(out)
}

// Replaces the value of the card `name`, keeping its comment, or appends
// the card.
pub(super) fn put(keywords: &mut Vec<Keyword>, name: &str, value: KeywordValue) {
    let comment = find_keyword(keywords, name).and_then(|i| keywords[i].comment.clone());
    let mut keyword = Keyword::new(name.to_string()).with_value(value);
    keyword.comment = comment;
    set_keyword(keywords, keyword);
}

// The value of the last card `name`, which readers apply. A card that holds
// something other than a number is an error.
pub(super) fn number(keywords: &[Keyword], name: &str) -> Result<Option<f64>> {
    let Some(index) = find_last_keyword(keywords, name) else {
        return Ok(None);
    };
    match keywords[index]
        .value
        .as_ref()
        .and_then(KeywordValue::as_real)
    {
        Some(value) => Ok(Some(value)),
        None => Err(ImageError::InvalidInput(format!("{name} holds no number"))),
    }
}

pub(super) fn has(keywords: &[Keyword], name: &str) -> bool {
    find_keyword(keywords, name).is_some()
}

// The (i, j) of a card named `prefix`i_j, such as CD2_1.
pub(super) fn cell(name: &str, prefix: &str) -> Option<(usize, usize)> {
    let (i, j) = name.strip_prefix(prefix)?.split_once('_')?;
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    if !digits(i) || !digits(j) {
        return None;
    }
    Some((i.parse().ok()?, j.parse().ok()?))
}

// Cards with pixel coordinates that `reoriented` has no rule for. Each one
// would describe the stored pixels after they moved.
fn refuse_unknown_coordinates(keywords: &[Keyword], properties: &[XisfProperty]) -> Result<()> {
    let mut found: Vec<String> = keywords
        .iter()
        .filter(|k| unknown_coordinate_card(k))
        .map(|k| k.name.clone())
        .collect();
    found.extend(
        properties
            .iter()
            .filter(|p| {
                p.id.starts_with("PCL:AstrometricSolution:")
                    || p.id.starts_with("Observation:Center:")
            })
            .map(|p| p.id.clone()),
    );
    if found.is_empty() {
        return Ok(());
    }
    found.dedup();
    Err(ImageError::InvalidInput(format!(
        "apply_orientation cannot rewrite the pixel coordinates in {}; remove them first",
        found.join(", ")
    )))
}

const UNKNOWN_COORDINATE_CARDS: [&str; 17] = [
    // IRAF physical coordinates and CCD sections
    "LTV1", "LTV2", "DATASEC", "TRIMSEC", "BIASSEC", "CCDSEC", "DETSEC",
    // WCS Paper IV distortion lookup tables and polynomials
    "CPDIS1", "CPDIS2", "D2IMDIS1", "D2IMDIS2", "DP1", "DP2", "DQ1", "DQ2",
    // Digitized Sky Survey plate solution
    "CNPIX1", "CNPIX2",
];

fn unknown_coordinate_card(keyword: &Keyword) -> bool {
    let name = keyword.name.as_str();
    let subframe_offset = matches!(name, "XORGSUBF" | "YORGSUBF")
        && keyword.value.as_ref().and_then(KeywordValue::as_real) != Some(0.0);
    UNKNOWN_COORDINATE_CARDS.contains(&name)
        || cell(name, "LTM").is_some()
        || subframe_offset
        || alternate_wcs(name)
}

// An alternate WCS (Paper I §2.3) names its pixel cards with a final letter,
// such as CRPIX1A or CD1_2B.
fn alternate_wcs(name: &str) -> bool {
    let Some(stem) = name.strip_suffix(|c: char| c.is_ascii_uppercase()) else {
        return false;
    };
    let axis = stem
        .strip_prefix("CRPIX")
        .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()));
    axis || cell(stem, "CD").is_some() || cell(stem, "PC").is_some()
}

// After a quarter turn the X card describes the old Y axis. A card whose
// partner is absent takes the partner's name.
fn swap_values(keywords: &mut Vec<Keyword>, x: &str, y: &str) {
    let take = |keywords: &[Keyword], name: &str| {
        find_keyword(keywords, name).map(|i| keywords[i].clone())
    };
    let (old_x, old_y) = (take(keywords, x), take(keywords, y));
    for (name, card) in [(x, &old_y), (y, &old_x)] {
        match card {
            Some(card) => {
                let mut renamed = card.clone();
                renamed.name = name.to_string();
                set_keyword(keywords, renamed);
            }
            None => keywords.retain(|k| k.name != name),
        }
    }
}
