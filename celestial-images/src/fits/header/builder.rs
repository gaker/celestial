use super::keywords::Keyword;
use crate::core::types::BitPix;

// The reference to the FITS paper that follows the mandatory cards.
const STANDARD_COMMENTS: [&str; 2] = [
    "FITS (Flexible Image Transport System) format is defined in 'Astronomy",
    "and Astrophysics', volume 376, page 359; bibcode: 2001A&A...376..359H",
];

// FITS 4.0 §4.4.1.1: SIMPLE, BITPIX, NAXIS and NAXISn open a primary
// header. EXTEND = T (§4.4.2.1) allows extensions to follow. Callers check
// that every axis length fits an i64.
pub(crate) fn primary_cards(bitpix: BitPix, dimensions: &[usize]) -> Vec<Keyword> {
    let mut cards =
        vec![Keyword::logical("SIMPLE", true).with_comment("file does conform to FITS standard")];
    cards.extend(array_cards(bitpix, dimensions));
    cards
        .push(Keyword::logical("EXTEND", true).with_comment("FITS dataset may contain extensions"));
    cards
}

// FITS 4.0 §7.1.1: an IMAGE extension header opens with XTENSION, BITPIX,
// NAXIS and NAXISn, then PCOUNT = 0 and GCOUNT = 1. Callers check that every
// axis length fits an i64.
pub(crate) fn image_extension_cards(bitpix: BitPix, dimensions: &[usize]) -> Vec<Keyword> {
    let mut cards = vec![image_extension_type_card()];
    cards.extend(array_cards(bitpix, dimensions));
    cards.extend(group_cards());
    cards
}

pub(crate) fn image_extension_type_card() -> Keyword {
    Keyword::string("XTENSION", "IMAGE").with_comment("image extension")
}

// The PCOUNT and GCOUNT cards that follow NAXISn in an IMAGE extension.
pub(crate) fn group_cards() -> [Keyword; 2] {
    [
        Keyword::integer("PCOUNT", 0).with_comment("number of random group parameters"),
        Keyword::integer("GCOUNT", 1).with_comment("number of random groups"),
    ]
}

fn array_cards(bitpix: BitPix, dimensions: &[usize]) -> Vec<Keyword> {
    let mut cards = vec![
        Keyword::integer("BITPIX", i64::from(bitpix.value()))
            .with_comment("number of bits per data pixel"),
        Keyword::integer("NAXIS", dimensions.len() as i64).with_comment("number of data axes"),
    ];
    cards.extend(dimensions.iter().enumerate().map(|(i, &dim)| {
        Keyword::integer(format!("NAXIS{}", i + 1), dim as i64)
            .with_comment(format!("length of data axis {}", i + 1))
    }));
    cards
}

// `primary_cards` and the standard comments. A header read from a file this
// crate or cfitsio wrote already holds the comments, so they are added only
// when `keywords` lacks them, and repeated saves do not repeat them. cfitsio
// starts the text in column 11, so the match ignores surrounding spaces.
pub(crate) fn primary_header_cards(
    bitpix: BitPix,
    dimensions: &[usize],
    keywords: &[Keyword],
) -> Vec<Keyword> {
    let mut cards = primary_cards(bitpix, dimensions);
    for text in STANDARD_COMMENTS {
        let present = keywords
            .iter()
            .any(|k| k.name == "COMMENT" && k.comment.as_deref().map(str::trim) == Some(text));
        if !present {
            cards.push(Keyword::comment(text));
        }
    }
    cards
}

#[cfg(test)]
mod tests {
    use super::*;

    // cfitsio writes the standard comments from column 11, so the stored text
    // starts with two spaces.
    #[test]
    fn standard_comments_written_by_cfitsio_are_not_repeated() {
        let keywords: Vec<Keyword> = STANDARD_COMMENTS
            .iter()
            .map(|text| Keyword::commentary("COMMENT".to_string(), format!("  {text}")))
            .collect();
        let cards = primary_header_cards(BitPix::U8, &[2, 2], &keywords);
        assert_eq!(cards, primary_cards(BitPix::U8, &[2, 2]));
    }
}
