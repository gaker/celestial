// A Parquet page reader asks for many small reads. Fetch the compressed column
// chunks first so decoding a page never causes a separate network request.
use super::{GaiaReader, Release, COLUMNS};
use crate::gaia_listing::RemoteFile;
use crate::http::Downloader;
use crate::parquet_columns;
use anyhow::{ensure, Context};
use bytes::Bytes;
use parquet::column::writer::ColumnCloseResult;
use parquet::errors::{ParquetError, Result as ParquetResult};
use parquet::file::metadata::KeyValue;
use parquet::file::metadata::{FooterTail, ParquetMetaDataReader};
use parquet::file::properties::WriterProperties;
use parquet::file::reader::{ChunkReader, Length};
use parquet::file::serialized_reader::SerializedFileReader;
use parquet::file::writer::SerializedFileWriter;
use parquet::schema::types::Type;
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use std::collections::BTreeMap;
use std::io::Cursor;
use std::ops::Range;
use std::path::Path;

impl GaiaReader {
    pub(crate) fn open_remote(
        http: &Downloader,
        url: &str,
        source: &RemoteFile,
        mag_limit: f32,
        catalog: Release,
    ) -> anyhow::Result<Self> {
        let chunks = read_source(http, url, source)?;
        Self::from_file(SerializedFileReader::new(chunks)?, mag_limit, catalog)
    }
}

// Copy encoded pages without rounding values, filtering rows, or recompressing.
// Parquet's writer relocates page offsets and builds a fresh, nine-column footer.
pub(crate) fn download_reduced(
    http: &Downloader,
    url: &str,
    source: &RemoteFile,
    dest: &Path,
) -> anyhow::Result<u64> {
    let chunks = read_source(http, url, source)?;
    write_projection(&chunks, dest, url, &source.etag)?;
    Ok(chunks.transferred)
}

const SOURCE: &str = "celestial.forge.source";

pub(crate) fn is_reduced(path: &Path) -> bool {
    use parquet::file::reader::FileReader;
    parquet_columns::open(path).is_ok_and(|file| {
        file.metadata()
            .file_metadata()
            .key_value_metadata()
            .is_some_and(|entries| entries.iter().any(|pair| pair.key == SOURCE))
    })
}

fn write_projection(chunks: &Chunks, dest: &Path, url: &str, etag: &str) -> anyhow::Result<()> {
    let meta = ParquetMetaDataReader::new().parse_and_finish(chunks)?;
    let mut indices = parquet_columns::find_columns(&meta, &COLUMNS)?;
    indices.sort_unstable();
    let source = meta.file_metadata().schema_descr();
    let fields = indices
        .iter()
        .map(|&i| source.column(i).self_type_ptr())
        .collect();
    let schema = Type::group_type_builder(source.name())
        .with_fields(fields)
        .build()?;
    let props = WriterProperties::builder()
        .set_key_value_metadata(Some(vec![
            KeyValue::new(SOURCE.into(), url.to_owned()),
            KeyValue::new("celestial.forge.etag".into(), etag.to_owned()),
        ]))
        .build();
    crate::intermediate::write_via_temp(dest, |out| {
        let mut writer = SerializedFileWriter::new(out, schema.into(), props.into())?;
        for group in meta.row_groups() {
            let mut output = writer.next_row_group()?;
            for i in indices {
                let column = group.column(i);
                output.append_column(
                    chunks,
                    ColumnCloseResult {
                        bytes_written: column.compressed_size().try_into()?,
                        rows_written: group.num_rows().try_into()?,
                        metadata: column.clone(),
                        bloom_filter: None,
                        column_index: None,
                        offset_index: None,
                    },
                )?;
            }
            output.close()?;
        }
        writer.close()?;
        Ok(())
    })
}

const FOOTER_READ: u64 = 512 * 1024;
// On DR3, crossing 300 KiB gaps cost about 36% more bandwidth with
// little improvement in elapsed time. Combine only small gaps.
const MAX_GAP: u64 = 64 * 1024;

fn read_source(http: &Downloader, url: &str, source: &RemoteFile) -> anyhow::Result<Chunks> {
    let reader = http.ranges(url, source.size, &source.etag);
    fetch_columns(source.size, |range| reader.read(range))
}

fn fetch_columns(
    size: u64,
    fetch: impl Fn(Range<u64>) -> anyhow::Result<Bytes> + Sync,
) -> anyhow::Result<Chunks> {
    let tail = size
        .checked_sub(8)
        .context("File too short for Parquet footer")?;
    // A single suffix usually holds both the trailer and the metadata.
    // On small inputs read the trailer alone to avoid fetching the whole file.
    let probe = size
        .checked_sub(FOOTER_READ)
        .filter(|&pos| pos >= 4)
        .unwrap_or(tail);
    let suffix = fetch(probe..size)?;
    let trailer = suffix
        .get((tail - probe) as usize..)
        .context("Short footer read")?;
    let len = FooterTail::try_from(trailer)?.metadata_length() as u64;
    let start = tail
        .checked_sub(len)
        .context("Parquet footer exceeds file size")?;
    ensure!(start >= 4 && len > 0, "Invalid Parquet footer length {len}");
    let footer = if start < probe {
        let prefix = fetch(start..probe)?;
        Bytes::from([prefix.as_ref(), suffix.as_ref()].concat())
    } else {
        suffix.slice((start - probe) as usize..)
    };
    let mut chunks = Chunks {
        size,
        transferred: size - probe.min(start),
        data: BTreeMap::from([(start, footer)]),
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
    let ranges = combine(ranges, if size > FOOTER_READ { MAX_GAP } else { 0 })?;
    // Both callers run inside their command's worker pool. Idle file workers
    // can fetch independent ranges without multiplying the concurrency limit.
    let data = ranges
        .into_par_iter()
        .map(|range| {
            let start = range.start;
            fetch(range).map(|bytes| (start, bytes))
        })
        .collect::<anyhow::Result<Vec<_>>>()?;
    for (offset, bytes) in data {
        chunks.transferred += bytes.len() as u64;
        chunks.data.insert(offset, bytes);
    }
    Ok(chunks)
}

// Bound the extra transfer to 10% of the selected data, even for a file with
// many tiny columns. Adjacent columns always share a request.
fn combine(mut ranges: Vec<Range<u64>>, max_gap: u64) -> anyhow::Result<Vec<Range<u64>>> {
    ranges.sort_unstable_by_key(|range| range.start);
    let mut budget = ranges
        .iter()
        .try_fold(0u64, |total, r| total.checked_add(r.end - r.start))
        .context("Parquet column lengths overflow")?
        / 10;
    let mut merged: Vec<Range<u64>> = Vec::new();
    for range in ranges {
        if let Some(last) = merged.last_mut() {
            let gap = range
                .start
                .checked_sub(last.end)
                .context("Overlapping Parquet columns")?;
            if gap <= max_gap && gap <= budget {
                budget -= gap;
                last.end = range.end;
                continue;
            }
        }
        merged.push(range);
    }
    Ok(merged)
}

// Keep original file offsets. An unexpected read into a gap must fail.
struct Chunks {
    size: u64,
    transferred: u64,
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
    fn combine_limits_gap_size_and_total_extra_bytes() {
        // 400 bytes selected, so only the first two 20-byte gaps fit.
        assert_eq!(
            combine(vec![120..220, 0..100, 240..340, 360..460], 20).unwrap(),
            [0..340, 360..460]
        );
        assert_eq!(
            combine(vec![0..1000, 1000..2000, 2021..3021], 20).unwrap(),
            [0..2000, 2021..3021]
        );
        assert!(combine(vec![0..10, 9..20], 10).is_err());
    }

    #[test]
    fn one_footer_read_and_parallel_ranges_share_the_worker_pool() {
        use std::sync::{Condvar, Mutex};
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("test.parquet");
        let rows = [row(1, 20.0, -10.0, 17.0)];
        write_parquet_groups(&path, &[&rows, &rows, &rows]);
        let mut data = fs::read(&path).unwrap();
        // Pad before the metadata without changing the column offsets.
        let tail = data.len() - 8;
        let len = FooterTail::try_from(&data[tail..])
            .unwrap()
            .metadata_length();
        let footer = data.split_off(tail - len);
        data.resize(data.len() + FOOTER_READ as usize, 0);
        data.extend(footer);
        let data = Bytes::from(data);
        let size = data.len() as u64;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let calls = Mutex::new(Vec::new());
        let second_read = Condvar::new();
        let chunks = pool
            .install(|| {
                fetch_columns(size, |range| {
                    assert_eq!(rayon::current_num_threads(), 2);
                    let mut calls = calls.lock().unwrap();
                    calls.push(range.clone());
                    // Hold the first data request until the second starts.
                    // A sequential reader must fail the test instead of hanging.
                    if calls.len() == 2 {
                        let (seen, _) = second_read
                            .wait_timeout_while(calls, std::time::Duration::from_secs(5), |v| {
                                v.len() < 3
                            })
                            .unwrap();
                        assert!(seen.len() >= 3);
                    } else if calls.len() == 3 {
                        second_read.notify_one();
                    }
                    Ok(data.slice(range.start as usize..range.end as usize))
                })
            })
            .unwrap();
        let calls = calls.into_inner().unwrap();
        assert_eq!(calls[0], size - FOOTER_READ..size);
        assert!(calls[1..].iter().all(|r| r.end <= calls[0].start));
        assert_eq!(
            chunks.transferred,
            calls.iter().map(|r| r.end - r.start).sum::<u64>()
        );
        assert_eq!(
            SerializedFileReader::new(chunks).unwrap().num_row_groups(),
            3
        );
    }

    #[test]
    fn selective_reads_skip_unused_columns_and_write_identical_parts() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("test.parquet");
        let group1 = [row(1, 20.0, -10.0, 17.0), row(2, 20.1, -11.0, 19.0)];
        let group2 = [position_only(3, 20.2, 10.0, 9.0)];
        write_parquet_groups(&path, &[&group1, &group2]);
        let data = Bytes::from(fs::read(&path).unwrap());
        let file = parquet_columns::open(&path).unwrap();
        let requests = std::sync::Mutex::new(Vec::new());
        let chunks = fetch_columns(data.len() as u64, |range| {
            requests.lock().unwrap().push(range.clone());
            Ok(data.slice(range.start as usize..range.end as usize))
        })
        .unwrap();
        let requests = requests.into_inner().unwrap();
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
        let projected = dir.path().join("reduced.parquet");
        write_projection(&chunks, &projected, "test", "v1").unwrap();
        assert!(is_reduced(&projected));
        assert!(!is_reduced(&path));
        let reduced = parquet_columns::open(&projected).unwrap();
        assert_eq!(
            reduced
                .metadata()
                .file_metadata()
                .schema_descr()
                .num_columns(),
            9
        );
        assert_eq!(reduced.metadata().file_metadata().num_rows(), 3);
        assert_eq!(reduced.num_row_groups(), 2);
        let local = GaiaReader::open(&path, 18.5, Release::Dr4).unwrap();
        let remote = GaiaReader::from_file(
            SerializedFileReader::new(chunks).unwrap(),
            18.5,
            Release::Dr4,
        )
        .unwrap();
        let a = dir.path().join("local.bin");
        let b = dir.path().join("remote.bin");
        let counts = write_part(local, &a, 18.5).unwrap();
        assert_eq!((counts.read, counts.kept), (3, 2));
        assert_eq!(write_part(remote, &b, 18.5).unwrap(), counts);
        assert_eq!(fs::read(&a).unwrap(), fs::read(&b).unwrap());
        let reduced = GaiaReader::open(&projected, 18.5, Release::Dr4).unwrap();
        assert_eq!(write_part(reduced, &b, 18.5).unwrap(), counts);
        assert_eq!(fs::read(a).unwrap(), fs::read(b).unwrap());
    }

    #[test]
    fn invalid_footer_stops_before_fetching_columns() {
        let calls = std::sync::atomic::AtomicUsize::new(0);
        for tail in [b"12345678", b"\xff\xff\xff\xffPAR1"] {
            assert!(fetch_columns(100, |range| {
                assert_eq!(range, 92..100);
                calls.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                Ok(Bytes::from_static(tail))
            })
            .is_err());
        }
        assert_eq!(calls.into_inner(), 2);
    }
}
