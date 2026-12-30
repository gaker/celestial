// Column access for ESA's parquet tables: open a file, find columns by name and physical
// type, and read one row group's values of a column.

use anyhow::Context;
use parquet::basic::Type as PhysicalType;
use parquet::data_type::DataType;
use parquet::file::metadata::ParquetMetaData;
use parquet::file::reader::RowGroupReader;
use parquet::file::serialized_reader::SerializedFileReader;
use std::fs::File;
use std::path::Path;

pub(crate) fn open(path: &Path) -> anyhow::Result<SerializedFileReader<File>> {
    let file = File::open(path).with_context(|| format!("Failed to open {path:?}"))?;
    SerializedFileReader::new(file)
        .with_context(|| format!("{path:?} is not a readable parquet file"))
}

// The schema positions of `columns`, in order. Each must be a top-level column of the given
// physical type.
pub(crate) fn find_columns<const N: usize>(
    metadata: &ParquetMetaData,
    columns: &[(&str, PhysicalType); N],
) -> anyhow::Result<[usize; N]> {
    let schema = metadata.file_metadata().schema_descr();
    let mut indices = [0; N];
    for (slot, &(name, physical)) in indices.iter_mut().zip(columns) {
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
    Ok(indices)
}

pub(crate) fn row_count(group: &dyn RowGroupReader) -> anyhow::Result<usize> {
    usize::try_from(group.metadata().num_rows())
        .context("The row group claims a negative number of rows")
}

// The column's `rows` values, with None for a null. find_columns checked the physical type,
// so the typed reader always exists.
pub(crate) fn read_column<T: DataType>(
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

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use parquet::basic::Compression;
    use parquet::file::properties::WriterProperties;
    use parquet::file::writer::{SerializedFileWriter, SerializedRowGroupWriter};
    use parquet::schema::parser::parse_message_type;
    use std::sync::Arc;

    // A writer of ZSTD-compressed row groups, as ESA's files are, with the schema given in
    // parquet's message syntax.
    pub(crate) fn create_writer(path: &Path, schema: &str) -> SerializedFileWriter<File> {
        let schema = Arc::new(parse_message_type(schema).unwrap());
        let props = WriterProperties::builder()
            .set_compression(Compression::ZSTD(Default::default()))
            .build();
        SerializedFileWriter::new(File::create(path).unwrap(), schema, Arc::new(props)).unwrap()
    }

    // Writes the next column of `group`, with a null for each None.
    pub(crate) fn write_column<T: DataType>(
        group: &mut SerializedRowGroupWriter<'_, File>,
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
}
