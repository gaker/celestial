//! Gaia DR4 GaiaSource reader
//!
//! Reads the columns forge needs from one GaiaSource parquet file, a row group at a time.

use crate::intermediate;
use anyhow::Context;
use celestial_catalog::query::catalog::{
    StarRecord, FLAG_5_OR_6_PARAM, FLAG_HAS_PARALLAX, FLAG_HAS_PROPER_MOTION, FLAG_RUWE_SUSPECT,
};
use parquet::basic::Type as PhysicalType;
use parquet::data_type::{DataType, DoubleType, FloatType, Int64Type};
use parquet::file::reader::{FileReader, RowGroupReader};
use parquet::file::serialized_reader::SerializedFileReader;
use std::fs::File;
use std::path::Path;

// Gaia DR4 positions are given at epoch J2017.5.
pub(crate) const GAIA_DR4_EPOCH: f64 = 2017.5;

// No star is brighter than Sirius, V = -1.46, so a smaller magnitude is a corrupt value.
const MIN_MAG: f32 = -2.0;

const RUWE_LIMIT: f64 = 1.4;

const COLUMNS: [(&str, PhysicalType); 8] = [
    ("source_id", PhysicalType::INT64),
    ("ra", PhysicalType::DOUBLE),
    ("dec", PhysicalType::DOUBLE),
    ("pmra", PhysicalType::DOUBLE),
    ("pmdec", PhysicalType::DOUBLE),
    ("parallax", PhysicalType::DOUBLE),
    ("phot_g_mean_mag", PhysicalType::FLOAT),
    ("ruwe", PhysicalType::FLOAT),
];

// Positions of the COLUMNS columns in the file's schema, in COLUMNS order.
struct ColumnIndices([usize; COLUMNS.len()]);

#[derive(Clone, Copy)]
enum Col {
    SourceId,
    Ra,
    Dec,
    Pmra,
    Pmdec,
    Parallax,
    GMag,
    Ruwe,
}

// Data rows read so far, by outcome. Rows fainter than the limit are the remainder.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RowCounts {
    pub(crate) read: u64,
    pub(crate) kept: u64,
    // phot_g_mean_mag null, not finite or below MIN_MAG.
    pub(crate) bad_magnitude: u64,
    // source_id, ra or dec null, or a place outside RA [0, 360) or Dec [-90, 90].
    pub(crate) bad_position: u64,
}

impl RowCounts {
    pub(crate) fn add(&mut self, other: RowCounts) {
        self.read += other.read;
        self.kept += other.kept;
        self.bad_magnitude += other.bad_magnitude;
        self.bad_position += other.bad_position;
    }
}

enum Row {
    Kept(StarRecord),
    Fainter,
    BadMagnitude,
    BadPosition,
}

// One row group's values. A null value is None.
struct RowGroup {
    source_id: Vec<Option<i64>>,
    ra: Vec<Option<f64>>,
    dec: Vec<Option<f64>>,
    pmra: Vec<Option<f64>>,
    pmdec: Vec<Option<f64>>,
    parallax: Vec<Option<f64>>,
    mag: Vec<Option<f32>>,
    ruwe: Vec<Option<f32>>,
}

pub(crate) struct GaiaReader {
    file: SerializedFileReader<File>,
    indices: ColumnIndices,
    mag_limit: f32,
    next_group: usize,
    group: Option<RowGroup>,
    next_row: usize,
    counts: RowCounts,
}

impl GaiaReader {
    pub(crate) fn open(path: &Path, mag_limit: f32) -> anyhow::Result<Self> {
        let file = File::open(path).with_context(|| format!("Failed to open {path:?}"))?;
        let file = SerializedFileReader::new(file)
            .with_context(|| format!("{path:?} is not a readable parquet file"))?;
        let indices = find_columns(&file)?;
        Ok(Self {
            file,
            indices,
            mag_limit,
            next_group: 0,
            group: None,
            next_row: 0,
            counts: RowCounts::default(),
        })
    }

    pub(crate) fn counts(&self) -> RowCounts {
        self.counts
    }

    // Loads the next row group. Returns false when every row group has been read.
    fn load_next_group(&mut self) -> anyhow::Result<bool> {
        if self.next_group == self.file.num_row_groups() {
            return Ok(false);
        }
        let group = self.file.get_row_group(self.next_group)?;
        let loaded = read_row_group(group.as_ref(), &self.indices)
            .with_context(|| format!("Row group {}", self.next_group))?;
        self.next_group += 1;
        self.group = Some(loaded);
        self.next_row = 0;
        Ok(true)
    }

    fn count(&mut self, row: Row) -> Option<StarRecord> {
        match row {
            Row::Kept(star) => {
                self.counts.kept += 1;
                return Some(star);
            }
            Row::Fainter => {}
            Row::BadMagnitude => self.counts.bad_magnitude += 1,
            Row::BadPosition => self.counts.bad_position += 1,
        }
        None
    }
}

impl Iterator for GaiaReader {
    type Item = anyhow::Result<StarRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            let row = match &self.group {
                Some(group) if self.next_row < group.source_id.len() => {
                    group.parse(self.next_row, self.mag_limit)
                }
                _ => match self.load_next_group() {
                    Ok(true) => continue,
                    Ok(false) => return None,
                    Err(e) => {
                        // A failed row group ends the file, so no later row group is read.
                        self.next_group = self.file.num_row_groups();
                        self.group = None;
                        return Some(Err(e));
                    }
                },
            };
            self.next_row += 1;
            self.counts.read += 1;
            if let Some(star) = self.count(row) {
                return Some(Ok(star));
            }
        }
    }
}

fn find_columns(file: &SerializedFileReader<File>) -> anyhow::Result<ColumnIndices> {
    let schema = file.metadata().file_metadata().schema_descr();
    let mut indices = [0; COLUMNS.len()];
    for (slot, (name, physical)) in indices.iter_mut().zip(COLUMNS) {
        let index = schema
            .columns()
            .iter()
            .position(|c| c.path().parts() == [name])
            .ok_or_else(|| anyhow::anyhow!("Missing column: {name}"))?;
        let column = schema.column(index);
        if column.physical_type() != physical || column.max_rep_level() != 0 {
            anyhow::bail!(
                "Column {name} is {} with repetition level {}, expected {physical} with no \
                 repetition",
                column.physical_type(),
                column.max_rep_level()
            );
        }
        *slot = index;
    }
    Ok(ColumnIndices(indices))
}

fn read_row_group(group: &dyn RowGroupReader, indices: &ColumnIndices) -> anyhow::Result<RowGroup> {
    let rows = usize::try_from(group.metadata().num_rows())
        .context("The row group claims a negative number of rows")?;
    let index = |col: Col| indices.0[col as usize];
    Ok(RowGroup {
        source_id: read_column::<Int64Type>(group, index(Col::SourceId), rows)?,
        ra: read_column::<DoubleType>(group, index(Col::Ra), rows)?,
        dec: read_column::<DoubleType>(group, index(Col::Dec), rows)?,
        pmra: read_column::<DoubleType>(group, index(Col::Pmra), rows)?,
        pmdec: read_column::<DoubleType>(group, index(Col::Pmdec), rows)?,
        parallax: read_column::<DoubleType>(group, index(Col::Parallax), rows)?,
        mag: read_column::<FloatType>(group, index(Col::GMag), rows)?,
        ruwe: read_column::<FloatType>(group, index(Col::Ruwe), rows)?,
    })
}

// The column's `rows` values, with None for a null. find_columns checked the physical type,
// so the typed reader always exists.
fn read_column<T: DataType>(
    group: &dyn RowGroupReader,
    index: usize,
    rows: usize,
) -> anyhow::Result<Vec<Option<T::T>>> {
    let name = group.metadata().column(index).column_path().string();
    let max_def = group
        .metadata()
        .column(index)
        .column_descr()
        .max_def_level();
    let mut reader = T::get_column_reader(group.get_column_reader(index)?)
        .with_context(|| format!("Column {name} does not hold {}", T::get_physical_type()))?;
    let mut defs = Vec::with_capacity(rows);
    let mut values = Vec::with_capacity(rows);
    let (read, _, _) = reader
        .read_records(rows, Some(&mut defs), None, &mut values)
        .with_context(|| format!("Failed to read column {name}"))?;
    if read != rows {
        anyhow::bail!("Column {name} holds {read} values, but the row group has {rows} rows");
    }
    if max_def == 0 {
        return Ok(values.into_iter().map(Some).collect());
    }
    let mut values = values.into_iter();
    Ok(defs
        .iter()
        .map(|&def| if def == max_def { values.next() } else { None })
        .collect())
}

impl RowGroup {
    fn parse(&self, i: usize, mag_limit: f32) -> Row {
        let mag = self.mag[i].filter(|m| m.is_finite() && *m >= MIN_MAG);
        let Some(mag) = mag else {
            return Row::BadMagnitude;
        };
        if mag > mag_limit {
            return Row::Fainter;
        }
        match self.record(i, mag) {
            Some(star) => Row::Kept(star),
            None => Row::BadPosition,
        }
    }

    fn record(&self, i: usize, mag: f32) -> Option<StarRecord> {
        let ra = finite(self.ra[i]).filter(|ra| (0.0..360.0).contains(ra))?;
        let dec = finite(self.dec[i]).filter(|d| (-90.0..=90.0).contains(d))?;
        let pm = finite(self.pmra[i]).zip(finite(self.pmdec[i]));
        let parallax = finite(self.parallax[i]);
        let mut star = intermediate::zeroed_record();
        star.source_id = self.source_id[i]?;
        (star.ra, star.dec, star.mag) = (ra, dec, mag);
        (star.pmra, star.pmdec) = pm.unwrap_or((0.0, 0.0));
        star.parallax = parallax.unwrap_or(0.0);
        star.flags = astrometry_flags(pm.is_some(), parallax.is_some());
        if self.ruwe[i].is_some_and(|ruwe| f64::from(ruwe) > RUWE_LIMIT) {
            star.flags |= FLAG_RUWE_SUSPECT;
        }
        Some(star)
    }
}

// DR4 sets the astrometric_params bits of an acceleration solution but leaves its proper
// motion null, so the flags come from the values.
fn astrometry_flags(has_pm: bool, has_parallax: bool) -> u16 {
    let mut flags = 0;
    if has_pm {
        flags |= FLAG_HAS_PROPER_MOTION;
    }
    if has_parallax {
        flags |= FLAG_HAS_PARALLAX;
    }
    if has_pm && has_parallax {
        flags |= FLAG_5_OR_6_PARAM;
    }
    flags
}

fn finite(value: Option<f64>) -> Option<f64> {
    value.filter(|v| v.is_finite())
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use parquet::basic::Compression;
    use parquet::data_type::Int32Type;
    use parquet::file::properties::WriterProperties;
    use parquet::file::writer::SerializedFileWriter;
    use parquet::schema::parser::parse_message_type;
    use std::sync::Arc;

    // The DR4 columns forge reads, in another order than COLUMNS, with astrometric_params
    // between them as a column forge skips.
    const SCHEMA: &str = "message gaia_source {
        OPTIONAL INT64 source_id;
        OPTIONAL DOUBLE ra;
        OPTIONAL DOUBLE dec;
        OPTIONAL DOUBLE parallax;
        OPTIONAL DOUBLE pmra;
        OPTIONAL DOUBLE pmdec;
        OPTIONAL INT32 astrometric_params;
        OPTIONAL FLOAT ruwe;
        OPTIONAL FLOAT phot_g_mean_mag;
    }";

    #[derive(Debug, Clone, Copy)]
    pub(crate) struct TestRow {
        pub(crate) source_id: Option<i64>,
        pub(crate) ra: Option<f64>,
        pub(crate) dec: Option<f64>,
        pub(crate) parallax: Option<f64>,
        pub(crate) pmra: Option<f64>,
        pub(crate) pmdec: Option<f64>,
        pub(crate) ruwe: Option<f32>,
        pub(crate) g: Option<f32>,
    }

    // A row with a full astrometric solution and RUWE 1.0.
    pub(crate) fn row(id: i64, ra: f64, dec: f64, g: f32) -> TestRow {
        TestRow {
            source_id: Some(id),
            ra: Some(ra),
            dec: Some(dec),
            parallax: Some(3.0),
            pmra: Some(1.5),
            pmdec: Some(-2.5),
            ruwe: Some(1.0),
            g: Some(g),
        }
    }

    // A row with position-only astrometry, as DR4 gives astrometric_params 3.
    pub(crate) fn position_only(id: i64, ra: f64, dec: f64, g: f32) -> TestRow {
        TestRow {
            parallax: None,
            pmra: None,
            pmdec: None,
            ruwe: None,
            ..row(id, ra, dec, g)
        }
    }

    // Writes each slice of `groups` as one ZSTD-compressed row group, as ESA's files are.
    pub(crate) fn write_parquet_groups(path: &Path, groups: &[&[TestRow]]) {
        let schema = Arc::new(parse_message_type(SCHEMA).unwrap());
        let props = WriterProperties::builder()
            .set_compression(Compression::ZSTD(Default::default()))
            .build();
        let file = File::create(path).unwrap();
        let mut writer = SerializedFileWriter::new(file, schema, Arc::new(props)).unwrap();
        for rows in groups {
            let mut group = writer.next_row_group().unwrap();
            write_column::<Int64Type>(&mut group, rows.iter().map(|r| r.source_id));
            write_column::<DoubleType>(&mut group, rows.iter().map(|r| r.ra));
            write_column::<DoubleType>(&mut group, rows.iter().map(|r| r.dec));
            write_column::<DoubleType>(&mut group, rows.iter().map(|r| r.parallax));
            write_column::<DoubleType>(&mut group, rows.iter().map(|r| r.pmra));
            write_column::<DoubleType>(&mut group, rows.iter().map(|r| r.pmdec));
            write_column::<Int32Type>(&mut group, rows.iter().map(|_| Some(95)));
            write_column::<FloatType>(&mut group, rows.iter().map(|r| r.ruwe));
            write_column::<FloatType>(&mut group, rows.iter().map(|r| r.g));
            group.close().unwrap();
        }
        writer.close().unwrap();
    }

    pub(crate) fn write_parquet(path: &Path, rows: &[TestRow]) {
        write_parquet_groups(path, &[rows]);
    }

    fn write_column<T: DataType>(
        group: &mut parquet::file::writer::SerializedRowGroupWriter<'_, File>,
        values: impl Iterator<Item = Option<T::T>>,
    ) {
        let values: Vec<Option<T::T>> = values.collect();
        let defs: Vec<i16> = values.iter().map(|v| i16::from(v.is_some())).collect();
        let present: Vec<T::T> = values.into_iter().flatten().collect();
        let mut column = group.next_column().unwrap().unwrap();
        column
            .typed::<T>()
            .write_batch(&present, Some(&defs), None)
            .unwrap();
        column.close().unwrap();
    }

    fn read(groups: &[&[TestRow]]) -> (Vec<StarRecord>, RowCounts) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("GaiaSource_000_001_001.parquet");
        write_parquet_groups(&path, groups);
        let mut reader = GaiaReader::open(&path, 18.5).unwrap();
        let stars = reader.by_ref().map(|s| s.unwrap()).collect();
        (stars, reader.counts())
    }

    #[test]
    fn test_rows_without_valid_id_place_or_magnitude_are_skipped_and_counted() {
        let base = || row(1, 10.0, 20.0, 12.0);
        let rows = [
            TestRow {
                source_id: None,
                ..base()
            },
            TestRow { ra: None, ..base() },
            TestRow {
                dec: Some(f64::NAN),
                ..base()
            },
            TestRow {
                ra: Some(360.0),
                ..base()
            },
            TestRow {
                dec: Some(-90.5),
                ..base()
            },
            TestRow { g: None, ..base() },
            TestRow {
                g: Some(f32::NEG_INFINITY),
                ..base()
            },
            TestRow {
                g: Some(f32::NAN),
                ..base()
            },
            TestRow {
                g: Some(-3.0),
                ..base()
            },
            row(10, 10.0, 20.0, 19.0),
            row(11, 359.5, -90.0, 18.5),
        ];
        let (stars, counts) = read(&[&rows]);
        let kept: Vec<(i64, f64, f64)> = stars.iter().map(|s| (s.source_id, s.ra, s.dec)).collect();
        assert_eq!(kept, [(11, 359.5, -90.0)]);
        let expected = RowCounts {
            read: 11,
            kept: 1,
            bad_magnitude: 4,
            bad_position: 5,
        };
        assert_eq!(counts, expected);
    }

    #[test]
    fn test_values_are_read_by_column_name() {
        let (stars, _) = read(&[&[row(7, 10.25, -20.5, 12.75)]]);
        let s = stars[0];
        assert_eq!(
            (s.source_id, s.ra, s.dec, s.pmra, s.pmdec, s.parallax, s.mag),
            (7, 10.25, -20.5, 1.5, -2.5, 3.0, 12.75)
        );
    }

    #[test]
    fn test_astrometry_flags_follow_the_values() {
        let rows = [
            row(1, 10.0, 20.0, 12.0),
            position_only(2, 10.0, 20.0, 12.0),
            TestRow {
                pmra: None,
                pmdec: None,
                ..row(3, 10.0, 20.0, 12.0)
            },
            TestRow {
                pmra: Some(f64::NAN),
                ..row(4, 10.0, 20.0, 12.0)
            },
        ];
        let (stars, _) = read(&[&rows]);
        let flags: Vec<u16> = stars.iter().map(|s| s.flags).collect();
        let full = FLAG_HAS_PROPER_MOTION | FLAG_HAS_PARALLAX | FLAG_5_OR_6_PARAM;
        assert_eq!(flags, [full, 0, FLAG_HAS_PARALLAX, FLAG_HAS_PARALLAX]);
        assert_eq!((stars[3].pmra, stars[3].pmdec), (0.0, 0.0));
    }

    #[test]
    fn test_ruwe_above_1_4_is_flagged() {
        let with_ruwe = |id, ruwe| TestRow {
            ruwe,
            ..row(id, 10.0, 20.0, 12.0)
        };
        let rows = [
            with_ruwe(1, Some(1.4)),
            with_ruwe(2, Some(1.41)),
            with_ruwe(3, None),
            with_ruwe(4, Some(f32::NAN)),
        ];
        let (stars, _) = read(&[&rows]);
        let flagged: Vec<bool> = stars
            .iter()
            .map(|s| s.flags & FLAG_RUWE_SUSPECT != 0)
            .collect();
        assert_eq!(flagged, [false, true, false, false]);
    }

    #[test]
    fn test_every_row_group_is_read() {
        let first = [row(1, 10.0, 20.0, 12.0), row(2, 10.0, 20.0, 19.0)];
        let second = [row(3, 10.0, 20.0, 12.0)];
        let (stars, counts) = read(&[&first, &[], &second]);
        let ids: Vec<i64> = stars.iter().map(|s| s.source_id).collect();
        assert_eq!(ids, [1, 3]);
        assert_eq!((counts.read, counts.kept), (3, 2));
    }

    #[test]
    fn test_file_without_a_needed_column_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("no_ruwe.parquet");
        let schema =
            Arc::new(parse_message_type(&SCHEMA.replace("OPTIONAL FLOAT ruwe;", "")).unwrap());
        let writer = SerializedFileWriter::new(
            File::create(&path).unwrap(),
            schema,
            Arc::new(WriterProperties::builder().build()),
        )
        .unwrap();
        writer.close().unwrap();
        let err = format!("{:#}", GaiaReader::open(&path, 18.5).err().unwrap());
        assert_eq!(err, "Missing column: ruwe");
    }

    #[test]
    fn test_column_of_another_type_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("float_ra.parquet");
        let schema = Arc::new(
            parse_message_type(&SCHEMA.replace("OPTIONAL DOUBLE ra;", "OPTIONAL FLOAT ra;"))
                .unwrap(),
        );
        let writer = SerializedFileWriter::new(
            File::create(&path).unwrap(),
            schema,
            Arc::new(WriterProperties::builder().build()),
        )
        .unwrap();
        writer.close().unwrap();
        let err = format!("{:#}", GaiaReader::open(&path, 18.5).err().unwrap());
        assert_eq!(
            err,
            "Column ra is FLOAT with repetition level 0, expected DOUBLE with no repetition"
        );
    }

    #[test]
    fn test_file_that_is_not_parquet_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("GaiaSource_000_001_001.parquet");
        std::fs::write(&path, b"not parquet").unwrap();
        let err = format!("{:#}", GaiaReader::open(&path, 18.5).err().unwrap());
        assert!(err.contains("is not a readable parquet file"), "{err}");
    }
}
