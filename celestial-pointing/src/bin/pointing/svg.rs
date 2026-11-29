// SVG 1.1 files of the graphs, written as text: no external fonts, styles
// or scripts.

mod histograms;
mod plots;

use std::fmt::{self, Write};

use crate::graphics::{Drawn, Pens, Plot};

// The whole file for `drawn`.
pub(crate) fn document(drawn: &Drawn, pens: Pens) -> Result<String, fmt::Error> {
    match &drawn.plot {
        Plot::Residuals(graph) => plots::residual_graph(graph, &drawn.title, pens),
        Plot::Scatter(graph) => plots::scatter_graph(graph, &drawn.title, pens),
        Plot::Distributions(graph) => histograms::distributions(graph, &drawn.title, pens),
    }
}

// The colors of text and frames, of markers and bars, and of guide lines
// such as zero lines and circles.
#[derive(Debug, Clone, Copy)]
struct Palette {
    ink: &'static str,
    marker: &'static str,
    guide: &'static str,
}

impl Palette {
    fn of(pens: Pens) -> Self {
        match pens {
            Pens::Color => Self {
                ink: "#000000",
                marker: "#1f5fbf",
                guide: "#8c8c8c",
            },
            Pens::Black => Self {
                ink: "#000000",
                marker: "#000000",
                guide: "#000000",
            },
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Anchor {
    Start,
    Middle,
    End,
}

impl Anchor {
    fn keyword(self) -> &'static str {
        match self {
            Self::Start => "start",
            Self::Middle => "middle",
            Self::End => "end",
        }
    }
}

// An SVG document being written. Coordinates are in viewBox units, with y
// increasing downwards.
struct Svg {
    text: String,
    palette: Palette,
}

impl Svg {
    fn new(width: f64, height: f64, pens: Pens) -> Result<Self, fmt::Error> {
        let mut text = String::new();
        write!(
            text,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" version=\"1.1\" \
             width=\"{width}\" height=\"{height}\" viewBox=\"0 0 {width} {height}\" \
             font-family=\"sans-serif\">\n\
             <rect x=\"0\" y=\"0\" width=\"{width}\" height=\"{height}\" fill=\"#ffffff\"/>\n"
        )?;
        Ok(Self {
            text,
            palette: Palette::of(pens),
        })
    }

    fn line(&mut self, from: (f64, f64), to: (f64, f64), guide: bool) -> fmt::Result {
        let (color, dash) = self.guide_style(guide);
        writeln!(
            self.text,
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{color}\" \
             stroke-width=\"1\"{dash}/>",
            from.0, from.1, to.0, to.1
        )
    }

    fn frame(&mut self, x: f64, y: f64, width: f64, height: f64) -> fmt::Result {
        writeln!(
            self.text,
            "<rect x=\"{x:.1}\" y=\"{y:.1}\" width=\"{width:.1}\" height=\"{height:.1}\" \
             fill=\"none\" stroke=\"{}\" stroke-width=\"1\"/>",
            self.palette.ink
        )
    }

    fn circle(&mut self, center: (f64, f64), radius: f64) -> fmt::Result {
        let (color, dash) = self.guide_style(true);
        writeln!(
            self.text,
            "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"{radius:.1}\" fill=\"none\" \
             stroke=\"{color}\" stroke-width=\"1\"{dash}/>",
            center.0, center.1
        )
    }

    // An observation's marker, open when `open`, with its number as the
    // tooltip.
    fn marker(&mut self, at: (f64, f64), number: usize, open: bool) -> fmt::Result {
        let color = self.palette.marker;
        let fill = if open { "none" } else { color };
        writeln!(
            self.text,
            "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"3\" fill=\"{fill}\" stroke=\"{color}\" \
             stroke-width=\"1\"><title>#{number}</title></circle>",
            at.0, at.1
        )
    }

    fn bar(&mut self, x: f64, y: f64, width: f64, height: f64) -> fmt::Result {
        writeln!(
            self.text,
            "<rect x=\"{x:.1}\" y=\"{y:.1}\" width=\"{width:.1}\" height=\"{height:.1}\" \
             fill=\"{}\"/>",
            self.palette.marker
        )
    }

    fn text(&mut self, at: (f64, f64), anchor: Anchor, size: u32, content: &str) -> fmt::Result {
        writeln!(
            self.text,
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"{}\" font-size=\"{size}\" \
             fill=\"{}\">{}</text>",
            at.0,
            at.1,
            anchor.keyword(),
            self.palette.ink,
            escape(content)
        )
    }

    // Text read bottom to top, centered on `at`.
    fn vertical_text(&mut self, at: (f64, f64), size: u32, content: &str) -> fmt::Result {
        writeln!(
            self.text,
            "<text x=\"{x:.1}\" y=\"{y:.1}\" text-anchor=\"middle\" font-size=\"{size}\" \
             fill=\"{}\" transform=\"rotate(-90 {x:.1} {y:.1})\">{}</text>",
            self.palette.ink,
            escape(content),
            x = at.0,
            y = at.1,
        )
    }

    // Guide lines are dashed with black pens, where gray is not available.
    fn guide_style(&self, guide: bool) -> (&'static str, &'static str) {
        match (guide, self.palette.guide == self.palette.ink) {
            (false, _) => (self.palette.ink, ""),
            (true, false) => (self.palette.guide, ""),
            (true, true) => (self.palette.guide, " stroke-dasharray=\"4 3\""),
        }
    }

    fn finish(mut self) -> Result<String, fmt::Error> {
        writeln!(self.text, "</svg>")?;
        Ok(self.text)
    }
}

fn escape(text: &str) -> String {
    let mut escaped = String::with_capacity(text.len());
    for c in text.chars() {
        match c {
            '&' => escaped.push_str("&amp;"),
            '<' => escaped.push_str("&lt;"),
            '>' => escaped.push_str("&gt;"),
            '"' => escaped.push_str("&quot;"),
            '\'' => escaped.push_str("&apos;"),
            c => escaped.push(c),
        }
    }
    escaped
}

// The position of `value` on an axis that maps `low..=high` to
// `from..=to`.
fn scale(value: f64, (low, high): (f64, f64), (from, to): (f64, f64)) -> f64 {
    from + (value - low) / (high - low) * (to - from)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn text_is_escaped() {
        assert_eq!(
            escape("G D H <a & 'b'> \"c\""),
            "G D H &lt;a &amp; &apos;b&apos;&gt; &quot;c&quot;"
        );
    }

    #[test]
    fn black_pens_dash_the_guides() {
        let mut svg = Svg::new(10.0, 20.0, Pens::Black).unwrap();
        svg.line((0.0, 1.0), (2.0, 3.0), true).unwrap();
        svg.text((1.0, 2.0), Anchor::End, 12, "a<b").unwrap();
        assert_eq!(
            svg.finish().unwrap(),
            "<svg xmlns=\"http://www.w3.org/2000/svg\" version=\"1.1\" width=\"10\" height=\"20\" viewBox=\"0 0 10 20\" font-family=\"sans-serif\">
<rect x=\"0\" y=\"0\" width=\"10\" height=\"20\" fill=\"#ffffff\"/>
<line x1=\"0.0\" y1=\"1.0\" x2=\"2.0\" y2=\"3.0\" stroke=\"#000000\" stroke-width=\"1\" stroke-dasharray=\"4 3\"/>
<text x=\"1.0\" y=\"2.0\" text-anchor=\"end\" font-size=\"12\" fill=\"#000000\">a&lt;b</text>
</svg>
"
        );
    }
}
