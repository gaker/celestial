// A Parquet page reader asks for many small reads. Fetch the compressed column
// chunks first so decoding a page never causes a separate network request.
use super::{GaiaReader, COLUMNS};
use crate::gaia_listing::RemoteFile;
use crate::http::Downloader;
use crate::parquet_columns;
use anyhow::{ensure, Context};
use bytes::Bytes;
use parquet::errors::{ParquetError, Result as ParquetResult};
use parquet::file::metadata::{FooterTail, ParquetMetaDataReader};
use parquet::file::reader::{ChunkReader, Length};
use parquet::file::serialized_reader::SerializedFileReader;
use std::collections::BTreeMap;
use std::io::Cursor;
use std::ops::Range;

impl GaiaReader {
    pub(crate) fn open_remote(
        http: &Downloader,
        url: &str,
        source: &RemoteFile,
        mag_limit: f32,
    ) -> anyhow::Result<Self> {
        let chunks = fetch_columns(source.size, |range| {
            http.get_range(url, source.size, &source.etag, range)
        })?;
        Self::from_file(SerializedFileReader::new(chunks)?, mag_limit)
    }
}

fn fetch_columns(
    size: u64,
    mut fetch: impl FnMut(Range<u64>) -> anyhow::Result<Bytes>,
) -> anyhow::Result<Chunks> {
    let tail = size
        .checked_sub(8)
        .context("File too short for Parquet footer")?;
    let trailer = fetch(tail..size)?;
    let len = FooterTail::try_from(trailer.as_ref())?.metadata_length() as u64;
    let start = tail
        .checked_sub(len)
        .context("Parquet footer exceeds file size")?;
    ensure!(start >= 4 && len > 0, "Invalid Parquet footer length {len}");
    let mut chunks = Chunks {
        size,
        data: BTreeMap::from([(tail, trailer), (start, fetch(start..tail)?)]),
    };
    let metadata = ParquetMetaDataReader::new().parse_and_finish(&chunks)?;
    let indices = parquet_columns::find_columns(&metadata, &COLUMNS)?;
    let mut ranges = Vec::new();
    for group in metadata.row_groups() {
        for index in indices {
            let column = group.column(index);
            let offset = column
                .dictionary_page_offset()
                .unwrap_or(column.data_page_offset());
            let first = u64::try_from(offset)?;
            let length = u64::try_from(column.compressed_size())?;
            ensure!(
                column.file_path().is_none()
                    && first >= 4
                    && length > 0
                    && first.checked_add(length).is_some_and(|end| end <= start),
                "Invalid range for column {}",
                column.column_path().string()
            );
            ranges.push(first..first + length);
        }
    }
    ranges.sort_unstable_by_key(|range| range.start);
    let mut ranges = ranges.into_iter().peekable();
    while let Some(mut range) = ranges.next() {
        while let Some(next) = ranges.next_if(|next| next.start == range.end) {
            range.end = next.end;
        }
        ensure!(
            ranges.peek().is_none_or(|next| range.end <= next.start),
            "Overlapping Parquet columns"
        );
        chunks.data.insert(range.start, fetch(range)?);
    }
    Ok(chunks)
}

// Keep original file offsets. An unexpected read into a gap must fail.
struct Chunks {
    size: u64,
    data: BTreeMap<u64, Bytes>,
}

impl Length for Chunks {
    fn len(&self) -> u64 {
        self.size
    }
}

impl Chunks {
    fn bytes_at(&self, offset: u64) -> ParquetResult<Bytes> {
        if let Some((&base, data)) = self.data.range(..=offset).next_back() {
            let skip = offset - base;
            if skip < data.len() as u64 {
                return Ok(data.slice(skip as usize..));
            }
        }
        Err(ParquetError::EOF(format!("No data at byte {offset}")))
    }
}

impl ChunkReader for Chunks {
    type T = Cursor<Bytes>;

    fn get_read(&self, start: u64) -> ParquetResult<Self::T> {
        Ok(Cursor::new(self.bytes_at(start)?))
    }

    fn get_bytes(&self, start: u64, length: usize) -> ParquetResult<Bytes> {
        let data = self.bytes_at(start)?;
        if length > data.len() {
            return Err(ParquetError::EOF(format!(
                "Missing {length} bytes at {start}"
            )));
        }
        Ok(data.slice(..length))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gaia::tests::{position_only, row, write_parquet_groups};
    use crate::gaia_parts::write_part;
    use parquet::file::reader::FileReader;
    use std::fs;

    #[test]
    fn selective_reads_skip_unused_columns_and_write_identical_parts() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("test.parquet");
        let group1 = [row(1, 20.0, -10.0, 17.0), row(2, 20.1, -11.0, 19.0)];
        let group2 = [position_only(3, 20.2, 10.0, 9.0)];
        write_parquet_groups(&path, &[&group1, &group2]);
        let data = Bytes::from(fs::read(&path).unwrap());
        let file = parquet_columns::open(&path).unwrap();
        let mut requests = Vec::new();
        let chunks = fetch_columns(data.len() as u64, |range| {
            requests.push(range.clone());
            Ok(data.slice(range.start as usize..range.end as usize))
        })
        .unwrap();
        for group in file.metadata().row_groups() {
            for column in group.columns() {
                let (start, len) = column.byte_range();
                let end = start + len;
                if column.column_path().string() == "astrometric_params" {
                    assert!(requests.iter().all(|r| r.end <= start || r.start >= end));
                    assert!(chunks.get_read(start).is_err());
                } else {
                    assert_eq!(
                        requests
                            .iter()
                            .filter(|r| r.start <= start && r.end >= end)
                            .count(),
                        1
                    );
                }
            }
        }
        // Two footer requests, then the selected columns in adjacent runs.
        assert!(requests.len() <= 6);
        let local = GaiaReader::open(&path, 18.5).unwrap();
        let remote =
            GaiaReader::from_file(SerializedFileReader::new(chunks).unwrap(), 18.5).unwrap();
        let a = dir.path().join("local.bin");
        let b = dir.path().join("remote.bin");
        let counts = write_part(local, &a, 18.5).unwrap();
        assert_eq!((counts.read, counts.kept), (3, 2));
        assert_eq!(write_part(remote, &b, 18.5).unwrap(), counts);
        assert_eq!(fs::read(a).unwrap(), fs::read(b).unwrap());
    }

    #[test]
    fn invalid_footer_stops_before_fetching_columns() {
        let mut calls = 0;
        for tail in [b"12345678", b"\xff\xff\xff\xffPAR1"] {
            assert!(fetch_columns(100, |range| {
                assert_eq!(range, 92..100);
                calls += 1;
                Ok(Bytes::from_static(tail))
            })
            .is_err());
        }
        assert_eq!(calls, 2);
    }
}
