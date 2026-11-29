// The status bar: what is loaded, the model's size and the last fit.

use celestial_pointing::session::Session;

#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Status {
    // The INDAT caption, or the file name when the caption is blank.
    pub(crate) source: Option<String>,
    pub(crate) observations: usize,
    pub(crate) masked: usize,
    pub(crate) floating: usize,
    pub(crate) fixed: usize,
    // The Sky RMS and the PSD of the last fit, when there is one.
    pub(crate) fit: Option<(f64, f64)>,
}

impl Status {
    // `indat_file` is the path of the last INDAT line run.
    pub(crate) fn of(session: &Session, indat_file: Option<&str>) -> Self {
        let source = session.caption().map(|caption| {
            let caption = caption.trim();
            match (caption.is_empty(), indat_file) {
                (true, Some(path)) => file_name(path).to_string(),
                _ => caption.to_string(),
            }
        });
        let fixed = session.terms().iter().filter(|t| t.fixed).count();
        Self {
            source,
            observations: session.observations().map_or(0, <[_]>::len),
            masked: session.mask().len(),
            floating: session.terms().len() - fixed,
            fixed,
            fit: session.last_fit().map(|fit| (fit.rms, fit.psd)),
        }
    }

    // The status text in `width` columns: the source is shortened, with an
    // ellipsis, to leave room for the counts.
    pub(crate) fn text(&self, width: usize) -> String {
        let source = self.source.as_deref().unwrap_or("no observations");
        let rest = self.counts().join(" · ");
        let room = width.saturating_sub(rest.chars().count() + 4);
        let source = if source.chars().count() > room {
            let kept: String = source.chars().take(room.saturating_sub(1)).collect();
            format!("{kept}…")
        } else {
            source.to_string()
        };
        format!(" {source} · {rest}")
    }

    fn counts(&self) -> Vec<String> {
        let mut parts = vec![
            format!("{} obs", self.observations),
            format!("{} masked", self.masked),
            format!("{} terms, {} fixed", self.floating + self.fixed, self.fixed),
        ];
        match self.fit {
            Some((rms, psd)) => {
                parts.push(format!("Sky {rms:.2}"));
                if psd.is_finite() {
                    parts.push(format!("PSD {psd:.2}"));
                }
            }
            None => parts.push("no fit".to_string()),
        }
        parts.push("F1 help".to_string());
        parts
    }
}

fn file_name(path: &str) -> &str {
    let path = path.trim_matches('"');
    path.rsplit('/').next().unwrap_or(path)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn text_lists_the_counts_and_the_fit() {
        let status = Status {
            source: Some("paramount.dat".into()),
            observations: 218,
            masked: 6,
            floating: 15,
            fixed: 2,
            fit: Some((26.264, 27.31)),
        };
        assert_eq!(
            status.text(100),
            " paramount.dat · 218 obs · 6 masked · 17 terms, 2 fixed · Sky 26.26 · PSD 27.31 · F1 help"
        );
        assert_eq!(
            status.text(80),
            " par… · 218 obs · 6 masked · 17 terms, 2 fixed · Sky 26.26 · PSD 27.31 · F1 help"
        );
        assert_eq!(
            Status::default().text(80),
            " no observations · 0 obs · 0 masked · 0 terms, 0 fixed · no fit · F1 help"
        );
        assert_eq!(file_name("\"runs/april night.dat\""), "april night.dat");
    }
}
