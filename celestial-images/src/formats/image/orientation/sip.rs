use super::cards::{has, number, put};
use super::wcs::PixelMap;
use crate::core::errors::Result;
use crate::fits::header::keywords::{find_keyword, Keyword, KeywordValue};

// SIP (Shupe et al. 2005) adds polynomials in the pixel offsets (u, v) from
// CRPIX: f = sum A_p_q u^p v^q to u, and g = sum B_p_q u^p v^q to v.
// With (u, v) = A (u', v'), the display polynomials are A^-1 (f, g)
// evaluated at A (u', v'). Without a swap, (u, v) = (sx u', sy v'):
//   A'_p_q = sx sx^p sy^q A_p_q,   B'_p_q = sy sx^p sy^q B_p_q.
// With a swap, (u, v) = (sx v', sy u'), so u'^q v'^p takes the term:
//   A'_q_p = sy sx^p sy^q B_p_q,   B'_q_p = sx sx^p sy^q A_p_q.
// The inverse polynomials AP and BP follow the same rule.
pub(super) fn rewrite(keywords: &mut Vec<Keyword>, map: &PixelMap) -> Result<()> {
    for (f, g) in [("A", "B"), ("AP", "BP")] {
        rewrite_pair(keywords, map, f, g)?;
    }
    Ok(())
}

fn rewrite_pair(keywords: &mut Vec<Keyword>, map: &PixelMap, f: &str, g: &str) -> Result<()> {
    let old_f = terms(keywords, f)?;
    let old_g = terms(keywords, g)?;
    if old_f.is_empty() && old_g.is_empty() {
        if map.swap {
            swap_orders(keywords, f, g)?;
        }
        return Ok(());
    }
    let [sx, sy] = map.sign;
    let term_sign = |p: usize, q: usize| power(sx, p) * power(sy, q);
    let (new_f, new_g): (Vec<Term>, Vec<Term>) = if map.swap {
        (
            old_g
                .iter()
                .map(|&(p, q, c)| (q, p, sy * term_sign(p, q) * c + 0.0))
                .collect(),
            old_f
                .iter()
                .map(|&(p, q, c)| (q, p, sx * term_sign(p, q) * c + 0.0))
                .collect(),
        )
    } else {
        (
            old_f
                .iter()
                .map(|&(p, q, c)| (p, q, sx * term_sign(p, q) * c + 0.0))
                .collect(),
            old_g
                .iter()
                .map(|&(p, q, c)| (p, q, sy * term_sign(p, q) * c + 0.0))
                .collect(),
        )
    };
    let at = keywords
        .iter()
        .position(|k| term_of(&k.name, f).is_some() || term_of(&k.name, g).is_some())
        .unwrap_or(keywords.len());
    keywords.retain(|k| term_of(&k.name, f).is_none() && term_of(&k.name, g).is_none());
    let cards = new_f
        .iter()
        .map(|&(p, q, c)| Keyword::real(format!("{f}_{p}_{q}"), c))
        .chain(
            new_g
                .iter()
                .map(|&(p, q, c)| Keyword::real(format!("{g}_{p}_{q}"), c)),
        );
    let at = at.min(keywords.len());
    keywords.splice(at..at, cards);
    if map.swap {
        swap_orders(keywords, f, g)?;
    }
    Ok(())
}

type Term = (usize, usize, f64);

// The coefficients of polynomial `prefix`, in card order. The last of a
// repeated card is the one readers apply.
fn terms(keywords: &[Keyword], prefix: &str) -> Result<Vec<Term>> {
    let mut seen = Vec::new();
    for keyword in keywords {
        if let Some((p, q)) = term_of(&keyword.name, prefix) {
            if !seen.iter().any(|&(sp, sq, _)| (sp, sq) == (p, q)) {
                let c = number(keywords, &keyword.name)?.unwrap_or(0.0);
                seen.push((p, q, c));
            }
        }
    }
    Ok(seen)
}

// The (p, q) of a card named `prefix`_p_q, such as A_0_2.
fn term_of(name: &str, prefix: &str) -> Option<(usize, usize)> {
    let rest = name.strip_prefix(prefix)?.strip_prefix('_')?;
    let (p, q) = rest.split_once('_')?;
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    if !digits(p) || !digits(q) {
        return None;
    }
    Some((p.parse().ok()?, q.parse().ok()?))
}

fn power(sign: f64, n: usize) -> f64 {
    if n.is_multiple_of(2) {
        1.0
    } else {
        sign
    }
}

// A_ORDER belongs to the polynomial added to u, which after a swap is the
// old B polynomial.
fn swap_orders(keywords: &mut Vec<Keyword>, f: &str, g: &str) -> Result<()> {
    let (f_order, g_order) = (format!("{f}_ORDER"), format!("{g}_ORDER"));
    let order = |keywords: &[Keyword], name: &str| -> Result<Option<KeywordValue>> {
        Ok(match number(keywords, name)? {
            Some(_) => find_keyword(keywords, name).and_then(|i| keywords[i].value.clone()),
            None => None,
        })
    };
    let (old_f, old_g) = (order(keywords, &f_order)?, order(keywords, &g_order)?);
    for (name, value) in [(&f_order, old_g), (&g_order, old_f)] {
        match value {
            Some(value) => put(keywords, name, value),
            None if has(keywords, name) => keywords.retain(|k| &k.name != name),
            None => {}
        }
    }
    Ok(())
}
