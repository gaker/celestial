// Term names that complete a partly typed name.

use crate::terms::{Harmonic, Term, ANGLE_CODES, FUNCTION_CODES, NAMED_TERMS, RESULT_CODES};

// The term names that start with `partial`, in any case, upper case and
// sorted. Named terms are listed in full. A harmonic name follows the grammar
// H<result>(<function><angle>[multiple])+, so harmonics complete one step at a
// time: `H` gives each H<result>, and H<result> or a whole harmonic gives each
// next <function><angle> factor. A multiple (digits or `%`) is not offered.
pub fn term_completions(partial: &str) -> Vec<String> {
    let partial = partial.to_uppercase();
    let mut names: Vec<String> = NAMED_TERMS
        .iter()
        .map(|(name, _)| name.to_string())
        .filter(|name| name.starts_with(&partial))
        .collect();
    if Harmonic::parse(&partial).is_some() {
        names.push(partial.clone());
    }
    // The last character may begin a step that is not finished yet.
    let shorter = partial
        .char_indices()
        .last()
        .map(|(index, _)| &partial[..index]);
    for stem in std::iter::once(partial.as_str()).chain(shorter) {
        names.extend(
            harmonic_steps(stem)
                .into_iter()
                .filter(|name| name.starts_with(&partial)),
        );
    }
    names.sort();
    names.dedup();
    names
}

// True when `name`, in any case, is a term the model accepts.
pub fn is_term_name(name: &str) -> bool {
    name.parse::<Term>().is_ok()
}

// The names one grammar step past `stem`: each H<result> after an empty
// stem, each next factor after H<result> or a whole harmonic, else none.
fn harmonic_steps(stem: &str) -> Vec<String> {
    if stem.is_empty() {
        return RESULT_CODES
            .iter()
            .map(|(code, _)| format!("H{code}"))
            .collect();
    }
    if !is_result_stem(stem) && Harmonic::parse(stem).is_none() {
        return Vec::new();
    }
    FUNCTION_CODES
        .iter()
        .flat_map(|(function, _)| {
            ANGLE_CODES
                .iter()
                .map(move |(angle, _)| format!("{stem}{function}{angle}"))
        })
        .collect()
}

// H followed by one result code.
fn is_result_stem(stem: &str) -> bool {
    let mut chars = stem.chars();
    chars.next() == Some('H')
        && chars
            .next()
            .is_some_and(|code| RESULT_CODES.iter().any(|(c, _)| *c == code))
        && chars.next().is_none()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn named_terms_complete_in_any_case() {
        assert_eq!(term_completions("t"), ["TF", "TX", "TX10"]);
        assert_eq!(term_completions("dc"), ["DCEC", "DCES"]);
        assert_eq!(term_completions("IH"), ["IH"]);
        assert!(term_completions("W").is_empty());
    }

    // Every named term, then H and each result code.
    #[test]
    fn empty_partial_lists_named_terms_and_harmonic_results() {
        let names = term_completions("");
        assert_eq!(names.len(), NAMED_TERMS.len() + RESULT_CODES.len());
        for name in ["DAF", "FLOP", "HD", "HZ", "IH", "X2HC"] {
            assert!(names.iter().any(|n| n == name), "{name}");
        }
    }

    #[test]
    fn whole_names_are_terms_and_stems_are_not() {
        assert!(is_term_name("tx10"));
        assert!(is_term_name("HDSH2CD%"));
        assert!(!is_term_name("HD"));
        assert!(!is_term_name(""));
    }

    #[test]
    fn h_gives_named_h_terms_and_each_result() {
        assert_eq!(
            term_completions("h"),
            ["HCEC", "HCES", "HD", "HH", "HL", "HP", "HU", "HX", "HZ"]
        );
    }

    #[test]
    fn harmonics_complete_one_factor_at_a_time() {
        let after_result = term_completions("HD");
        assert_eq!(after_result.len(), FUNCTION_CODES.len() * ANGLE_CODES.len());
        assert_eq!(after_result[..3], ["HDCA", "HDCD", "HDCE"]);
        assert_eq!(
            term_completions("hds"),
            ["HDSA", "HDSD", "HDSE", "HDSH", "HDSQ", "HDSZ"]
        );
        let after_factor = term_completions("HDSH2");
        assert_eq!(after_factor[0], "HDSH2");
        assert_eq!(after_factor[1], "HDSH2CA");
        assert_eq!(after_factor.len(), 1 + 12);
        assert_eq!(
            term_completions("HXCH2C"),
            ["HXCH2CA", "HXCH2CD", "HXCH2CE", "HXCH2CH", "HXCH2CQ", "HXCH2CZ"]
        );
        assert!(term_completions("HW").is_empty());
    }
}
