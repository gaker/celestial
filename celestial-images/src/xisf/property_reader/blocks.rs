use super::spec::{PropertySpec, Shape, SpecValue};
use crate::xisf::data_block::{decode_property_block, past_end_of_file, read_stored};
use crate::xisf::errors::Result;
use crate::xisf::header::location::DataLocation;
use crate::xisf::header::property::{XisfProperty, XisfPropertyValue};
use std::collections::hash_map::Entry;
use std::collections::HashMap;
use std::io::{Read, Seek};

// A data block that is outside the file, fails its checksum or does not
// decompress is an error: the header says the data exists, so the file is
// damaged. Each distinct attached block is read once, but every property
// decodes its own copy, so one block shared by many properties could decode
// to many times the file length. The decoded copies are limited to
// `stream_len` bytes in all, and a property past that budget is unavailable.
// Uncompressed inline and embedded blocks are not counted: each one is
// decoded from its own header text, so their total is bounded by the header.
pub(in crate::xisf) fn read_properties<R: Read + Seek>(
    reader: &mut R,
    stream_len: u64,
    specs: &[PropertySpec],
) -> Result<Vec<XisfProperty>> {
    let mut blocks: Blocks = HashMap::new();
    let mut budget = stream_len;
    let mut properties = Vec::new();
    for spec in specs {
        let value = match &spec.value {
            SpecValue::Ready(value) => Some(value.clone()),
            SpecValue::Block {
                shape,
                location,
                big_endian,
                checksum,
                compression,
                subblocks,
            } => {
                let cost = match (location.header_bytes(), compression) {
                    (Some(_), None) => 0,
                    _ => compression.map_or(location.size, |c| c.uncompressed_size),
                };
                if location.header_bytes().is_none() && !location.ends_within(stream_len) {
                    return Err(past_end_of_file("A property data block", stream_len));
                }
                let Some(remaining) = budget.checked_sub(cost) else {
                    continue;
                };
                let stored = stored_bytes(&mut blocks, reader, stream_len, location)?;
                if let Some(checksum) = checksum {
                    checksum.verify(stored)?;
                }
                let bytes = decode_property_block(stored, *compression, subblocks)?;
                budget = remaining;
                block_value(bytes, shape, *big_endian)
            }
        };
        if let Some(value) = value {
            properties.push(XisfProperty::new(spec.id.clone(), value));
        }
    }
    Ok(properties)
}

// Attached blocks read so far, by offset and size.
type Blocks = HashMap<(u64, u64), Vec<u8>>;

// The bytes of an inline or embedded block are already in the location.
fn stored_bytes<'a, R: Read + Seek>(
    blocks: &'a mut Blocks,
    reader: &mut R,
    stream_len: u64,
    location: &'a DataLocation,
) -> Result<&'a [u8]> {
    if let Some(bytes) = location.header_bytes() {
        return Ok(bytes);
    }
    let bytes = match blocks.entry((location.offset, location.size)) {
        Entry::Occupied(entry) => entry.into_mut(),
        Entry::Vacant(entry) => entry.insert(read_stored(reader, stream_len, location)?),
    };
    Ok(bytes)
}

// A value that does not decode, such as a string that is not UTF-8, leaves
// the property unavailable.
fn block_value(mut bytes: Vec<u8>, shape: &Shape, big_endian: bool) -> Option<XisfPropertyValue> {
    let Shape::Array(array, dimensions) = shape else {
        return utf8_value(&bytes);
    };
    if big_endian {
        for word in bytes.chunks_exact_mut(array.layout.word) {
            word.reverse();
        }
    }
    if !array.is_f64() {
        return Some(XisfPropertyValue::OtherArray {
            type_name: array.name.clone(),
            dimensions: dimensions.clone(),
            data: bytes,
        });
    }
    let values = f64_values(&bytes);
    Some(match dimensions.as_slice() {
        &[rows, cols] => XisfPropertyValue::F64Matrix {
            rows,
            cols,
            data: values,
        },
        _ => XisfPropertyValue::F64Vector(values),
    })
}

fn f64_values(bytes: &[u8]) -> Vec<f64> {
    bytes
        .as_chunks::<8>()
        .0
        .iter()
        .map(|&b| f64::from_le_bytes(b))
        .collect()
}

// A string is UTF-8 without U+0000 (XISF 1.0 section 8.4.4.3).
fn utf8_value(bytes: &[u8]) -> Option<XisfPropertyValue> {
    let text = String::from_utf8(bytes.to_vec()).ok()?;
    (!text.contains('\0')).then_some(XisfPropertyValue::String(text))
}
