use super::{data_size, FitsFile};
use crate::core::types::{BitPix, ByteOrder};
use crate::fits::block::{align_to_block, pad_to_block};
use crate::fits::compression::decode::decode_image;
use crate::fits::compression::spec::{has_pixels, image_shape};
use crate::fits::data::array::DataArray;
use crate::fits::errors::{FitsError, Result};
use crate::fits::hdu::primary::PrimaryHdu;
use crate::fits::hdu::{read_array, Hdu, HduTrait};
use crate::fits::header::parser::Header;
use std::io::{Read, Seek, SeekFrom};

impl<R: Read + Seek> FitsFile<R> {
    pub fn get_image_info(&mut self, index: usize) -> Result<(Vec<usize>, BitPix)> {
        let hdu = self.read_hdu(index)?;
        let (dimensions, bitpix) = match hdu {
            Hdu::Primary(primary) => (primary.data_dimensions()?, primary.bitpix()),
            Hdu::Image(image) => (image.data_dimensions()?, image.bitpix()),
            Hdu::BinaryTable(table) if table.is_compressed_image() => {
                return image_shape(table.header());
            }
            _ => {
                return Err(FitsError::InvalidFormat(
                    "HDU type does not support image data".to_string(),
                ))
            }
        };

        let bitpix = bitpix.ok_or_else(|| FitsError::KeywordNotFound {
            keyword: "BITPIX".to_string(),
        })?;

        Ok((dimensions, bitpix))
    }

    pub fn primary_hdu_with_data<T>(&mut self) -> Result<(PrimaryHdu, Vec<T>)>
    where
        T: DataArray,
    {
        let primary = self.primary_hdu()?;
        match primary {
            Hdu::Primary(hdu) => {
                let data = hdu.read_data(&mut self.reader)?;
                Ok((hdu, data))
            }
            _ => Err(FitsError::InvalidFormat(
                "the primary HDU holds random groups, not an image".to_string(),
            )),
        }
    }

    // The data unit without its block padding. The scan has checked that the
    // file holds this many bytes after the header.
    pub(crate) fn read_data_unit(&mut self, index: usize) -> Result<Vec<u8>> {
        let header = self.get_header(index)?;
        let start = self
            .hdus
            .get(index)
            .ok_or(FitsError::HduNotFound(index))?
            .data_start;
        let len = data_size::data_unit_len(&header)?;
        let mut data = Vec::new();
        data.try_reserve_exact(len)
            .map_err(|_| FitsError::InvalidFormat(format!("cannot allocate {len} data bytes")))?;
        data.resize(len, 0);
        self.reader.seek(SeekFrom::Start(start))?;
        self.reader.read_exact(&mut data)?;
        Ok(data)
    }

    // HDU `index` as stored, header and data, in whole blocks. The padding
    // the file holds is kept. A data unit that ends the file early is padded
    // with zeros, or with spaces for an ASCII table (FITS 4.0 §7.2.3).
    pub(crate) fn read_hdu_bytes(&mut self, index: usize) -> Result<Vec<u8>> {
        let info = self
            .hdus
            .get(index)
            .ok_or(FitsError::HduNotFound(index))?
            .clone();
        let file_len = self.reader.seek(SeekFrom::End(0))?;
        let end = align_to_block(info.data_start + info.data_size as u64).min(file_len);
        let len = usize::try_from(end - info.header_start)
            .map_err(|_| FitsError::InvalidFormat(format!("HDU {index} does not fit in memory")))?;
        let mut bytes = Vec::new();
        bytes
            .try_reserve_exact(len)
            .map_err(|_| FitsError::InvalidFormat(format!("cannot allocate {len} HDU bytes")))?;
        bytes.resize(len, 0);
        self.reader.seek(SeekFrom::Start(info.header_start))?;
        self.reader.read_exact(&mut bytes)?;
        let ascii_table = self.get_header(index)?.get("XTENSION").as_str() == Some("TABLE");
        pad_to_block(&mut bytes, if ascii_table { b' ' } else { 0 });
        Ok(bytes)
    }

    // The image array of a primary or IMAGE HDU, as stored.
    pub(crate) fn read_image_array(&mut self, index: usize) -> Result<Vec<u8>> {
        match self.read_hdu(index)? {
            Hdu::Primary(hdu) => read_array(&hdu, &mut self.reader),
            Hdu::Image(hdu) => read_array(hdu.as_ref(), &mut self.reader),
            _ => Err(FitsError::InvalidFormat(
                "HDU type does not support image data reading".to_string(),
            )),
        }
    }

    // The decompressed pixels of a compressed-image table, as an
    // uncompressed IMAGE HDU would store them. Quantized floats come back as
    // the decoder restores them.
    fn read_compressed_image<T: DataArray>(
        &mut self,
        index: usize,
        header: &Header,
    ) -> Result<Vec<T>> {
        let (_, bitpix) = image_shape(header)?;
        if bitpix != T::BITPIX {
            return Err(FitsError::TypeMismatch {
                expected: T::BITPIX,
                actual: bitpix,
            });
        }
        if !has_pixels(header) {
            return Ok(Vec::new());
        }
        let image = decode_image(header, &self.read_data_unit(index)?)?;
        T::from_bytes(&image.data, ByteOrder::BigEndian)
    }

    // Returns the values as stored, with no BZERO or BSCALE applied. A
    // tile-compressed image (a BINTABLE with ZIMAGE = T) is decompressed.
    // `T` must match BITPIX, or ZBITPIX for a compressed image.
    pub fn read_hdu_with_data<T>(&mut self, index: usize) -> Result<(Hdu, Vec<T>)>
    where
        T: DataArray,
    {
        let hdu = self.read_hdu(index)?;
        let data = match &hdu {
            Hdu::Primary(primary) => primary.read_data(&mut self.reader)?,
            Hdu::Image(image) => image.read_data(&mut self.reader)?,
            Hdu::BinaryTable(table) if table.is_compressed_image() => {
                self.read_compressed_image(index, table.header())?
            }
            _ => {
                return Err(FitsError::InvalidFormat(
                    "HDU type does not support image data reading".to_string(),
                ))
            }
        };
        Ok((hdu, data))
    }
}
