use crate::xisf::errors::{Result, XisfError};

#[derive(Debug, Clone, PartialEq)]
pub enum XisfPropertyValue {
    String(String),
    Boolean(bool),
    Float64(f64),
    Int32(i32),
    F64Vector(Vec<f64>),
    F64Matrix {
        rows: usize,
        cols: usize,
        data: Vec<f64>,
    },
    // A scalar, complex or TimePoint property of a type this crate does not
    // decode, such as Float32 or UInt16. `value` is the text of its value
    // attribute, unchanged.
    Other {
        type_name: String,
        value: String,
    },
    // A vector or matrix property of a type this crate does not decode, such
    // as I32Vector or F32Matrix. `dimensions` is [length] for a vector and
    // [rows, columns] for a matrix. `data` holds the elements little-endian.
    OtherArray {
        type_name: String,
        dimensions: Vec<usize>,
        data: Vec<u8>,
    },
}

impl XisfPropertyValue {
    pub(crate) fn type_name(&self) -> &str {
        match self {
            Self::String(_) => "String",
            Self::Boolean(_) => "Boolean",
            Self::Float64(_) => "Float64",
            Self::Int32(_) => "Int32",
            Self::F64Vector(_) => "F64Vector",
            Self::F64Matrix { .. } => "F64Matrix",
            Self::Other { type_name, .. } | Self::OtherArray { type_name, .. } => type_name,
        }
    }

    pub(crate) fn format_value(&self) -> String {
        match self {
            Self::String(s) => s.clone(),
            // XISF 1.0 section 8.3.4: encoders write true and false.
            Self::Boolean(b) => if *b { "true" } else { "false" }.to_string(),
            Self::Float64(v) => float_text(*v),
            Self::Int32(v) => format!("{}", v),
            Self::F64Vector(data) | Self::F64Matrix { data, .. } => data
                .iter()
                .map(|x| float_text(*x))
                .collect::<Vec<_>>()
                .join(" "),
            Self::Other { value, .. } => value.clone(),
            Self::OtherArray { data, .. } => data.iter().map(|b| format!("{b:02x}")).collect(),
        }
    }

    // The writer refuses a value XISF 1.0 cannot express: a type name the
    // spec does not define, or array data that does not match its
    // dimensions.
    pub(crate) fn check_writable(&self) -> Result<()> {
        let problem = match self {
            Self::Other { type_name, .. } if !TEXT_TYPES.contains(&type_name.as_str()) => {
                format!("{type_name} is not an XISF 1.0 scalar, complex or TimePoint type")
            }
            Self::OtherArray {
                type_name,
                dimensions,
                data,
            } => match ElementLayout::of(type_name) {
                None => format!("{type_name} is not an XISF 1.0 vector or matrix type"),
                Some(layout) => {
                    let axes = if layout.matrix { 2 } else { 1 };
                    if dimensions.len() != axes {
                        format!("{type_name} takes {axes} dimensions, got {dimensions:?}")
                    } else if layout.byte_len(dimensions) != Some(data.len()) {
                        format!(
                            "{type_name} of dimensions {dimensions:?} takes {} bytes per element, got {} bytes",
                            layout.size,
                            data.len()
                        )
                    } else {
                        return Ok(());
                    }
                }
            },
            Self::F64Matrix { rows, cols, data } if rows.checked_mul(*cols) != Some(data.len()) => {
                format!(
                    "an F64Matrix of {rows} x {cols} holds {} values",
                    data.len()
                )
            }
            _ => return Ok(()),
        };
        Err(XisfError::InvalidFormat(problem))
    }

    pub(crate) fn needs_data_block(&self) -> bool {
        matches!(
            self,
            Self::F64Vector(_) | Self::F64Matrix { .. } | Self::OtherArray { .. }
        )
    }

    pub(crate) fn to_le_bytes(&self) -> Option<Vec<u8>> {
        match self {
            Self::F64Vector(v) => {
                let mut bytes = Vec::with_capacity(v.len() * 8);
                for &val in v {
                    bytes.extend_from_slice(&val.to_le_bytes());
                }
                Some(bytes)
            }
            Self::F64Matrix { data, .. } => {
                let mut bytes = Vec::with_capacity(data.len() * 8);
                for &val in data {
                    bytes.extend_from_slice(&val.to_le_bytes());
                }
                Some(bytes)
            }
            Self::OtherArray { data, .. } => Some(data.clone()),
            _ => None,
        }
    }
}

// Scalar, complex and time types that `Other` holds as the text of their
// value attribute (XISF 1.0 tables 3, 4 and 5). Boolean, Int32 and Float64
// have their own variants.
pub(crate) const TEXT_TYPES: [&str; 15] = [
    "Int8",
    "UInt8",
    "Int16",
    "UInt16",
    "UInt32",
    "Int64",
    "UInt64",
    "Int128",
    "UInt128",
    "Float32",
    "Float128",
    "Complex32",
    "Complex64",
    "Complex128",
    "TimePoint",
];

// The elements of a vector or matrix type (XISF 1.0 tables 7 and 8).
// `size` is the bytes per element and `word` the bytes each byte-order swap
// covers: a complex element swaps its two parts separately.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ElementLayout {
    pub(crate) size: usize,
    pub(crate) word: usize,
    pub(crate) matrix: bool,
}

impl ElementLayout {
    pub(crate) fn of(type_name: &str) -> Option<Self> {
        let (element, matrix) = match type_name.strip_suffix("Vector") {
            Some(element) => (element, false),
            None => (type_name.strip_suffix("Matrix")?, true),
        };
        let (size, word) = match element {
            "I8" | "UI8" => (1, 1),
            "I16" | "UI16" => (2, 2),
            "I32" | "UI32" | "F32" => (4, 4),
            "I64" | "UI64" | "F64" => (8, 8),
            "I128" | "UI128" | "F128" => (16, 16),
            "C32" => (8, 4),
            "C64" => (16, 8),
            "C128" => (32, 16),
            _ => return None,
        };
        Some(Self { size, word, matrix })
    }

    // None when the product overflows.
    pub(crate) fn byte_len(&self, dimensions: &[usize]) -> Option<usize> {
        dimensions
            .iter()
            .try_fold(self.size, |acc, &n| acc.checked_mul(n))
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct XisfProperty {
    pub id: String,
    pub value: XisfPropertyValue,
}

impl XisfProperty {
    pub fn new(id: impl Into<String>, value: XisfPropertyValue) -> Self {
        Self {
            id: id.into(),
            value,
        }
    }

    pub fn string(id: impl Into<String>, value: impl Into<String>) -> Self {
        Self::new(id, XisfPropertyValue::String(value.into()))
    }

    pub fn boolean(id: impl Into<String>, value: bool) -> Self {
        Self::new(id, XisfPropertyValue::Boolean(value))
    }

    pub fn float64(id: impl Into<String>, value: f64) -> Self {
        Self::new(id, XisfPropertyValue::Float64(value))
    }

    pub fn int32(id: impl Into<String>, value: i32) -> Self {
        Self::new(id, XisfPropertyValue::Int32(value))
    }

    pub fn f64_vector(id: impl Into<String>, values: Vec<f64>) -> Self {
        Self::new(id, XisfPropertyValue::F64Vector(values))
    }

    pub fn f64_matrix(id: impl Into<String>, rows: usize, cols: usize, data: Vec<f64>) -> Self {
        Self::new(id, XisfPropertyValue::F64Matrix { rows, cols, data })
    }
}

// XISF 1.0 section 8.3.3 has encoders write infinities as +Inf and -Inf,
// and NaN as NaN. For finite values, `{:?}` gives the shortest text that
// parses back to the same bits, with an exponent for large and small
// magnitudes, as that section allows.
fn float_text(value: f64) -> String {
    match value {
        f64::INFINITY => "+Inf".to_string(),
        f64::NEG_INFINITY => "-Inf".to_string(),
        _ if value.is_nan() => "NaN".to_string(),
        _ => format!("{:?}", value),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use celestial_core::constants::PI;

    #[test]
    fn type_name_covers_all_variants() {
        assert_eq!(XisfPropertyValue::String("x".into()).type_name(), "String");
        assert_eq!(XisfPropertyValue::Boolean(true).type_name(), "Boolean");
        assert_eq!(XisfPropertyValue::Float64(0.0).type_name(), "Float64");
        assert_eq!(XisfPropertyValue::Int32(0).type_name(), "Int32");
        assert_eq!(
            XisfPropertyValue::F64Vector(vec![]).type_name(),
            "F64Vector"
        );
        assert_eq!(
            XisfPropertyValue::F64Matrix {
                rows: 0,
                cols: 0,
                data: vec![]
            }
            .type_name(),
            "F64Matrix"
        );
    }

    #[test]
    fn format_value_string_passthrough() {
        assert_eq!(
            XisfPropertyValue::String("hello".into()).format_value(),
            "hello"
        );
        assert_eq!(XisfPropertyValue::String(String::new()).format_value(), "");
    }

    #[test]
    fn format_value_boolean_is_true_or_false() {
        assert_eq!(XisfPropertyValue::Boolean(true).format_value(), "true");
        assert_eq!(XisfPropertyValue::Boolean(false).format_value(), "false");
    }

    #[test]
    fn format_value_int32_uses_display() {
        assert_eq!(XisfPropertyValue::Int32(42).format_value(), "42");
        assert_eq!(XisfPropertyValue::Int32(-1).format_value(), "-1");
        assert_eq!(
            XisfPropertyValue::Int32(i32::MAX).format_value(),
            "2147483647"
        );
        assert_eq!(
            XisfPropertyValue::Int32(i32::MIN).format_value(),
            "-2147483648"
        );
    }

    #[test]
    fn format_value_float_preserves_integer_decimals() {
        assert_eq!(XisfPropertyValue::Float64(1.0).format_value(), "1.0");
        assert_eq!(XisfPropertyValue::Float64(0.0).format_value(), "0.0");
        assert_eq!(XisfPropertyValue::Float64(-3.0).format_value(), "-3.0");
    }

    #[test]
    fn format_value_float_roundtrips_through_parse() {
        for value in [1.234567890123456e-9, -9.87654321e10, PI] {
            let formatted = XisfPropertyValue::Float64(value).format_value();
            let parsed: f64 = formatted.parse().expect("formatted value parses");
            assert_eq!(parsed, value);
        }
    }

    #[test]
    fn format_value_float_handles_special_values() {
        assert_eq!(
            XisfPropertyValue::Float64(f64::INFINITY).format_value(),
            "+Inf"
        );
        assert_eq!(
            XisfPropertyValue::Float64(f64::NEG_INFINITY).format_value(),
            "-Inf"
        );
        assert_eq!(XisfPropertyValue::Float64(f64::NAN).format_value(), "NaN");
    }

    #[test]
    fn vector_text_writes_special_values_in_section_8_3_3_form() {
        let v = XisfPropertyValue::F64Vector(vec![f64::INFINITY, f64::NEG_INFINITY, -f64::NAN]);
        assert_eq!(v.format_value(), "+Inf -Inf NaN");
    }

    #[test]
    fn format_value_vector_space_separated() {
        assert_eq!(
            XisfPropertyValue::F64Vector(vec![1.5, 2.5, 3.5]).format_value(),
            "1.5 2.5 3.5"
        );
        assert_eq!(XisfPropertyValue::F64Vector(vec![]).format_value(), "");
        assert_eq!(
            XisfPropertyValue::F64Vector(vec![42.0]).format_value(),
            "42.0"
        );
    }

    #[test]
    fn format_value_matrix_ignores_shape_in_text() {
        let m = XisfPropertyValue::F64Matrix {
            rows: 2,
            cols: 2,
            data: vec![1.0, 0.0, 0.0, 1.0],
        };
        assert_eq!(m.format_value(), "1.0 0.0 0.0 1.0");
    }

    #[test]
    fn needs_data_block_true_only_for_bulk_types() {
        assert!(XisfPropertyValue::F64Vector(vec![]).needs_data_block());
        assert!(XisfPropertyValue::F64Matrix {
            rows: 0,
            cols: 0,
            data: vec![]
        }
        .needs_data_block());
        assert!(!XisfPropertyValue::String("x".into()).needs_data_block());
        assert!(!XisfPropertyValue::Float64(0.0).needs_data_block());
        assert!(!XisfPropertyValue::Int32(0).needs_data_block());
        assert!(!XisfPropertyValue::Boolean(false).needs_data_block());
    }

    #[test]
    fn to_le_bytes_vector_encodes_in_little_endian() {
        let v = XisfPropertyValue::F64Vector(vec![1.0, 2.0]);
        let bytes = v.to_le_bytes().expect("vector produces bytes");
        assert_eq!(bytes.len(), 16);
        assert_eq!(&bytes[0..8], &1.0f64.to_le_bytes());
        assert_eq!(&bytes[8..16], &2.0f64.to_le_bytes());
    }

    #[test]
    fn to_le_bytes_matrix_encodes_row_major() {
        let m = XisfPropertyValue::F64Matrix {
            rows: 2,
            cols: 2,
            data: vec![1.0, 2.0, 3.0, 4.0],
        };
        let bytes = m.to_le_bytes().expect("matrix produces bytes");
        assert_eq!(bytes.len(), 32);
        for (i, expected) in [1.0f64, 2.0, 3.0, 4.0].iter().enumerate() {
            let slice = &bytes[i * 8..(i + 1) * 8];
            assert_eq!(slice, &expected.to_le_bytes());
        }
    }

    #[test]
    fn to_le_bytes_none_for_scalar_types() {
        assert!(XisfPropertyValue::String("x".into())
            .to_le_bytes()
            .is_none());
        assert!(XisfPropertyValue::Boolean(true).to_le_bytes().is_none());
        assert!(XisfPropertyValue::Float64(1.0).to_le_bytes().is_none());
        assert!(XisfPropertyValue::Int32(1).to_le_bytes().is_none());
    }

    #[test]
    fn to_le_bytes_empty_vector_returns_empty_buffer() {
        let bytes = XisfPropertyValue::F64Vector(vec![]).to_le_bytes().unwrap();
        assert!(bytes.is_empty());
    }

    #[test]
    fn property_new_stores_id_and_value() {
        let prop = XisfProperty::new("Test:Id", XisfPropertyValue::Int32(7));
        assert_eq!(prop.id, "Test:Id");
        assert_eq!(prop.value, XisfPropertyValue::Int32(7));
    }

    #[test]
    fn property_string_constructor() {
        let prop = XisfProperty::string("Id", "hello");
        assert_eq!(prop.id, "Id");
        assert_eq!(prop.value, XisfPropertyValue::String("hello".into()));
    }

    #[test]
    fn property_boolean_constructor() {
        let prop = XisfProperty::boolean("Id", true);
        assert_eq!(prop.value, XisfPropertyValue::Boolean(true));
    }

    #[test]
    fn property_float64_constructor() {
        let prop = XisfProperty::float64("Id", PI);
        assert_eq!(prop.value, XisfPropertyValue::Float64(PI));
    }

    #[test]
    fn property_int32_constructor() {
        let prop = XisfProperty::int32("Id", -42);
        assert_eq!(prop.value, XisfPropertyValue::Int32(-42));
    }

    #[test]
    fn property_f64_vector_constructor() {
        let prop = XisfProperty::f64_vector("Id", vec![1.0, 2.0]);
        assert_eq!(prop.value, XisfPropertyValue::F64Vector(vec![1.0, 2.0]));
    }

    #[test]
    fn property_f64_matrix_constructor_preserves_shape() {
        let prop = XisfProperty::f64_matrix("Id", 2, 3, vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        match prop.value {
            XisfPropertyValue::F64Matrix { rows, cols, data } => {
                assert_eq!(rows, 2);
                assert_eq!(cols, 3);
                assert_eq!(data, vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
            }
            _ => panic!("expected F64Matrix"),
        }
    }

    #[test]
    fn property_constructors_accept_string_and_str_ids() {
        let from_str = XisfProperty::string("Id", "v");
        let from_string = XisfProperty::string(String::from("Id"), "v");
        assert_eq!(from_str.id, from_string.id);
    }
}
