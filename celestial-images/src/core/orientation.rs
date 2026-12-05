// How a viewer turns the stored pixels into the displayed image. Row 0 of
// the displayed image is its top row and column 0 its left column. Each
// format records the transform its own way: the XISF Image `orientation`
// attribute (XISF 1.0 section 11.5.2), the TIFF Orientation tag (TIFF 6.0,
// tag 274), and for FITS the ROWORDER card.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Orientation {
    // Stored order is display order.
    #[default]
    Identity,
    // Stored column 0 is the right column.
    FlipHorizontal,
    // Stored row 0 is the bottom row, as in FITS without ROWORDER or with
    // ROWORDER = 'BOTTOM-UP'.
    FlipVertical,
    Rotate180,
    // Rotate the stored image 90 degrees counter-clockwise for display.
    Rotate90Ccw,
    // Rotate the stored image 90 degrees clockwise for display.
    Rotate90Cw,
    // Stored rows are display columns, top to bottom from left to right.
    Transpose,
    // Stored rows are display columns, bottom to top from right to left.
    Transverse,
}

// XISF 1.0 section 11.5.2: a rotation, then a horizontal flip.
const XISF_VALUES: [(Orientation, &str); 8] = [
    (Orientation::Identity, "0"),
    (Orientation::FlipHorizontal, "flip"),
    (Orientation::Rotate90Ccw, "90"),
    (Orientation::Transverse, "90;flip"),
    (Orientation::Rotate90Cw, "-90"),
    (Orientation::Transpose, "-90;flip"),
    (Orientation::Rotate180, "180"),
    (Orientation::FlipVertical, "180;flip"),
];

// TIFF 6.0 tag 274, values 1 to 8, which name where stored row 0 and
// stored column 0 are displayed.
const TIFF_VALUES: [(Orientation, u16); 8] = [
    (Orientation::Identity, 1),
    (Orientation::FlipHorizontal, 2),
    (Orientation::Rotate180, 3),
    (Orientation::FlipVertical, 4),
    (Orientation::Transpose, 5),
    (Orientation::Rotate90Cw, 6),
    (Orientation::Transverse, 7),
    (Orientation::Rotate90Ccw, 8),
];

impl Orientation {
    pub fn from_xisf(value: &str) -> Option<Self> {
        XISF_VALUES
            .iter()
            .find(|(_, text)| *text == value)
            .map(|(orientation, _)| *orientation)
    }

    pub fn xisf_value(self) -> &'static str {
        XISF_VALUES
            .iter()
            .find(|(orientation, _)| *orientation == self)
            .map_or("0", |(_, text)| text)
    }

    pub fn from_tiff(value: u16) -> Option<Self> {
        TIFF_VALUES
            .iter()
            .find(|(_, tag)| *tag == value)
            .map(|(orientation, _)| *orientation)
    }

    pub fn tiff_value(self) -> u16 {
        TIFF_VALUES
            .iter()
            .find(|(orientation, _)| *orientation == self)
            .map_or(1, |(_, tag)| *tag)
    }

    // True when display rows are stored columns, so width and height trade
    // places.
    pub fn swaps_axes(self) -> bool {
        self.axes().swap
    }

    // The width and height of the displayed image.
    pub fn display_size(self, width: usize, height: usize) -> (usize, usize) {
        if self.swaps_axes() {
            (height, width)
        } else {
            (width, height)
        }
    }

    pub(crate) fn axes(self) -> Axes {
        let (swap, mirror_x, mirror_y) = match self {
            Self::Identity => (false, false, false),
            Self::FlipHorizontal => (false, true, false),
            Self::FlipVertical => (false, false, true),
            Self::Rotate180 => (false, true, true),
            Self::Rotate90Ccw => (true, true, false),
            Self::Rotate90Cw => (true, false, true),
            Self::Transpose => (true, false, false),
            Self::Transverse => (true, true, true),
        };
        Axes {
            swap,
            mirror_x,
            mirror_y,
        }
    }
}

// The stored pixel shown at display pixel (x', y') is (x, y) with
//   x = a(y') if swap else a(x'),  a(t) = width - 1 - t if mirror_x else t
//   y = b(x') if swap else b(y'),  b(t) = height - 1 - t if mirror_y else t
// where width and height are the stored ones.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Axes {
    pub(crate) swap: bool,
    pub(crate) mirror_x: bool,
    pub(crate) mirror_y: bool,
}

impl Axes {
    // The stored pixel shown at `display`, for a stored image of
    // `width` x `height`. 0-based.
    pub(crate) fn stored_pixel(
        self,
        display: (usize, usize),
        width: usize,
        height: usize,
    ) -> (usize, usize) {
        let (along_x, along_y) = if self.swap {
            (display.1, display.0)
        } else {
            display
        };
        let x = if self.mirror_x {
            width - 1 - along_x
        } else {
            along_x
        };
        let y = if self.mirror_y {
            height - 1 - along_y
        } else {
            along_y
        };
        (x, y)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ALL: [Orientation; 8] = [
        Orientation::Identity,
        Orientation::FlipHorizontal,
        Orientation::FlipVertical,
        Orientation::Rotate180,
        Orientation::Rotate90Ccw,
        Orientation::Rotate90Cw,
        Orientation::Transpose,
        Orientation::Transverse,
    ];

    // A 3x2 image with samples a b c / d e f, displayed under each
    // orientation, read row by row.
    fn displayed(orientation: Orientation) -> String {
        let stored = ["abc", "def"];
        let (width, height) = orientation.display_size(3, 2);
        let axes = orientation.axes();
        (0..height)
            .map(|y| {
                (0..width)
                    .map(|x| {
                        let (sx, sy) = axes.stored_pixel((x, y), 3, 2);
                        stored[sy].as_bytes()[sx] as char
                    })
                    .collect::<String>()
            })
            .collect::<Vec<_>>()
            .join("/")
    }

    #[test]
    fn each_orientation_moves_pixels_as_its_name_says() {
        let expected = [
            (Orientation::Identity, "abc/def"),
            (Orientation::FlipHorizontal, "cba/fed"),
            (Orientation::FlipVertical, "def/abc"),
            (Orientation::Rotate180, "fed/cba"),
            (Orientation::Rotate90Ccw, "cf/be/ad"),
            (Orientation::Rotate90Cw, "da/eb/fc"),
            (Orientation::Transpose, "ad/be/cf"),
            (Orientation::Transverse, "fc/eb/da"),
        ];
        for (orientation, text) in expected {
            assert_eq!(displayed(orientation), text, "{orientation:?}");
        }
    }

    // XISF 1.0 section 11.5.2 applies the rotation first, then the flip.
    #[test]
    fn xisf_compound_values_rotate_then_flip() {
        let flip = |text: &str| -> String {
            text.split('/')
                .map(|row| row.chars().rev().collect::<String>())
                .collect::<Vec<_>>()
                .join("/")
        };
        for (rotation, compound) in [
            ("0", "flip"),
            ("90", "90;flip"),
            ("-90", "-90;flip"),
            ("180", "180;flip"),
        ] {
            let rotated = displayed(Orientation::from_xisf(rotation).unwrap());
            let flipped = displayed(Orientation::from_xisf(compound).unwrap());
            assert_eq!(flipped, flip(&rotated), "{compound}");
        }
    }

    // TIFF 6.0 names where stored row 0 and column 0 land: for value 6, row
    // 0 is the right-hand side and column 0 the top.
    #[test]
    fn tiff_values_place_row_0_and_column_0() {
        let row_0_and_column_0 = [
            (1, "abc/def"),
            (2, "cba/fed"),
            (3, "fed/cba"),
            (4, "def/abc"),
            (5, "ad/be/cf"),
            (6, "da/eb/fc"),
            (7, "fc/eb/da"),
            (8, "cf/be/ad"),
        ];
        for (tag, text) in row_0_and_column_0 {
            assert_eq!(
                displayed(Orientation::from_tiff(tag).unwrap()),
                text,
                "{tag}"
            );
        }
    }

    #[test]
    fn values_round_trip_and_unknown_ones_are_none() {
        for orientation in ALL {
            assert_eq!(
                Orientation::from_xisf(orientation.xisf_value()),
                Some(orientation)
            );
            assert_eq!(
                Orientation::from_tiff(orientation.tiff_value()),
                Some(orientation)
            );
        }
        for text in ["", "270", "flip;90", "FLIP", " 90"] {
            assert_eq!(Orientation::from_xisf(text), None, "{text:?}");
        }
        for tag in [0, 9, 274] {
            assert_eq!(Orientation::from_tiff(tag), None, "{tag}");
        }
    }
}
