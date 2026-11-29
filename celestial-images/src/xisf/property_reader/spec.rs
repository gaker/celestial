use super::scalar::scalar_value;
use crate::xisf::header::block_attrs::BlockAttrs;
use crate::xisf::header::checksum::Checksum;
use crate::xisf::header::compression::{parse_subblocks, CompressionAttr, XisfCompression};
use crate::xisf::header::location::{DataLocation, LocationAttr};
use crate::xisf::header::property::{ElementLayout, XisfPropertyValue, TEXT_TYPES};
use crate::xisf::header::text_encoding::TextEncoding;
use crate::xisf::reader::attribute_text;
use quick_xml::events::BytesStart;

// A Property child of an Image element. Values in an attached data block
// stay there until the caller reads them.
#[derive(Debug, Clone)]
pub(in crate::xisf) struct PropertySpec {
    pub(super) id: String,
    pub(super) value: SpecValue,
}

#[derive(Debug, Clone)]
pub(super) enum SpecValue {
    Ready(XisfPropertyValue),
    Block {
        shape: Shape,
        location: DataLocation,
        big_endian: bool,
        checksum: Option<Checksum>,
        compression: Option<CompressionAttr>,
        subblocks: Vec<(u64, u64)>,
    },
}

#[derive(Debug, Clone)]
pub(super) enum Shape {
    Array(ArrayType, Vec<usize>),
    Utf8,
}

#[derive(Debug, Clone)]
pub(super) struct ArrayType {
    pub(super) name: String,
    pub(super) layout: ElementLayout,
}

impl ArrayType {
    pub(super) fn is_f64(&self) -> bool {
        matches!(self.name.as_str(), "F64Vector" | "F64Matrix")
    }
}

// What the content of a Property element holds (XISF 1.0 sections 10.3 and
// 11.1.6).
pub(super) enum Content {
    Text,
    Inline(TextEncoding),
    Embedded,
    Nothing,
}

#[derive(Default)]
pub(super) struct PropertyAttrs {
    id: Option<String>,
    type_name: Option<String>,
    value: Option<String>,
    length: Option<String>,
    rows: Option<String>,
    columns: Option<String>,
    location: Option<String>,
    compression: Option<CompressionAttr>,
    subblocks: Vec<(u64, u64)>,
    byte_order: Option<String>,
    checksum: Option<String>,
    // An attribute of the block failed to parse, or names a codec this
    // reader does not have.
    unusable: bool,
    // The decoded block of an inline or embedded location.
    pub(super) header_block: Option<DataLocation>,
}

impl PropertyAttrs {
    // A String without a location holds its value as text. A malformed
    // location leaves the content unused, and the property unavailable.
    pub(super) fn content(&self) -> Content {
        let Some(location) = self.location.as_deref() else {
            let is_string = self.type_name.as_deref() == Some("String");
            return if is_string {
                Content::Text
            } else {
                Content::Nothing
            };
        };
        match LocationAttr::parse(location) {
            Ok(LocationAttr::Inline(encoding)) => Content::Inline(encoding),
            Ok(LocationAttr::Embedded) => Content::Embedded,
            _ => Content::Nothing,
        }
    }

    // An embedded block has its compression and subblocks on the Data
    // element (XISF 1.0 section 10.6).
    pub(super) fn set_data_block(&mut self, block: &BlockAttrs) {
        self.compression = block.compression();
        self.subblocks = block.subblocks().to_vec();
        self.unusable |= block.has_defect();
    }
}

// Attributes that do not parse leave the property unavailable.
pub(super) fn property_attrs(element: &BytesStart) -> Option<PropertyAttrs> {
    let mut attrs = PropertyAttrs::default();
    for attr in element.attributes() {
        let attr = attr.ok()?;
        let text = Some(attribute_text(&attr).ok()?);
        match attr.key.as_ref() {
            "id" => attrs.id = text,
            "type" => attrs.type_name = text,
            "value" => attrs.value = text,
            "length" => attrs.length = text,
            "rows" => attrs.rows = text,
            "columns" => attrs.columns = text,
            "location" => attrs.location = text,
            "compression" => match CompressionAttr::parse(text.as_deref().unwrap_or("")) {
                Ok(compression) => attrs.compression = Some(compression),
                Err(_) => attrs.unusable = true,
            },
            "subblocks" => match parse_subblocks(text.as_deref().unwrap_or("")) {
                Ok(subblocks) => attrs.subblocks = subblocks,
                Err(_) => attrs.unusable = true,
            },
            "byteOrder" => attrs.byte_order = text,
            "checksum" => attrs.checksum = text,
            _ => {}
        }
    }
    Some(attrs)
}

// Returns None for a property this reader skips: a malformed one, a type
// XISF 1.0 does not define, a data block in another file or with a codec or
// checksum this reader does not have. Section 7 makes such a property
// unavailable while the rest of the unit stays readable. `text` is None when
// a String property's content is not plain text.
pub(super) fn property_spec(attrs: &PropertyAttrs, text: Option<String>) -> Option<PropertySpec> {
    let id = attrs.id.clone()?;
    let type_name = attrs.type_name.as_deref()?;
    let value = if let Some(layout) = ElementLayout::of(type_name) {
        let dimensions = match layout.matrix {
            true => vec![count(&attrs.rows)?, count(&attrs.columns)?],
            false => vec![count(&attrs.length)?],
        };
        let array = ArrayType {
            name: type_name.to_string(),
            layout,
        };
        block_spec(attrs, Shape::Array(array, dimensions))?
    } else if type_name == "String" && attrs.location.is_some() {
        block_spec(attrs, Shape::Utf8)?
    } else if TEXT_TYPES.contains(&type_name) {
        SpecValue::Ready(XisfPropertyValue::Other {
            type_name: type_name.to_string(),
            value: attrs.value.clone()?,
        })
    } else {
        let value = attrs.value.as_deref().unwrap_or("");
        SpecValue::Ready(scalar_value(type_name, value, text)?)
    };
    Some(PropertySpec { id, value })
}

// Dimensions are plain decimal digits. Rust's integer parser would also
// take a leading '+', which the data block sizes refuse too.
fn count(text: &Option<String>) -> Option<usize> {
    let digits = text.as_deref()?.trim();
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    digits.parse().ok()
}

fn block_spec(attrs: &PropertyAttrs, shape: Shape) -> Option<SpecValue> {
    let zstd = attrs
        .compression
        .is_some_and(|c| c.codec == XisfCompression::Zstd);
    let stray_subblocks = !attrs.subblocks.is_empty() && attrs.compression.is_none();
    if attrs.unusable || zstd || stray_subblocks {
        return None;
    }
    let location = match LocationAttr::parse(attrs.location.as_deref()?).ok()? {
        LocationAttr::Attachment(location) => location,
        _ => attrs.header_block.clone()?,
    };
    let big_endian = match attrs.byte_order.as_deref() {
        None | Some("little") => false,
        Some("big") => true,
        Some(_) => return None,
    };
    let checksum = match attrs.checksum.as_deref() {
        Some(value) => Some(Checksum::parse(value).ok()?),
        None => None,
    };
    let size = attrs
        .compression
        .map_or(location.size, |c| c.uncompressed_size);
    shape.fits(size).then_some(SpecValue::Block {
        shape,
        location,
        big_endian,
        checksum,
        compression: attrs.compression,
        subblocks: attrs.subblocks.clone(),
    })
}

impl Shape {
    // A string fits a block of any length.
    fn fits(&self, size: u64) -> bool {
        let Self::Array(array, dimensions) = self else {
            return true;
        };
        let bytes = array.layout.byte_len(dimensions);
        bytes.and_then(|b| u64::try_from(b).ok()) == Some(size)
    }
}
