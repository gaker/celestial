//! The manifest of downloaded Gaia files, `gaia_manifest.json` in the output directory.

use crate::gaia_listing::RemoteFile;
use anyhow::Context;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::Mutex;

pub(crate) const MANIFEST_FILENAME: &str = "gaia_manifest.json";

#[derive(Debug, Default, Serialize, Deserialize)]
pub(crate) struct Manifest {
    pub(crate) files: HashMap<String, FileEntry>,
}

#[derive(Debug, Serialize, Deserialize)]
pub(crate) struct FileEntry {
    pub(crate) etag: String,
    pub(crate) size: u64,
    pub(crate) downloaded: bool,
    // Absent on original files, including manifests from earlier forge versions.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub(crate) reduced: Option<Reduced>,
}

#[derive(Debug, Serialize, Deserialize)]
pub(crate) struct Reduced {
    pub(crate) size: u64,
    pub(crate) sha256: String,
}

// The manifest shared by the threads that download or verify files.
pub(crate) struct ManifestStore {
    manifest: Mutex<Manifest>,
    path: PathBuf,
}

impl ManifestStore {
    pub(crate) fn new(manifest: Manifest, path: PathBuf) -> Self {
        ManifestStore {
            manifest: Mutex::new(manifest),
            path,
        }
    }

    // Records `file` as downloaded with the listing's ETag and saves the manifest.
    pub(crate) fn record(&self, file: &RemoteFile) -> anyhow::Result<()> {
        self.save(file, None)
    }

    pub(crate) fn record_reduced(&self, file: &RemoteFile, path: &Path) -> anyhow::Result<()> {
        let reduced = Reduced {
            size: fs::metadata(path)?.len(),
            sha256: crate::gaia_checksums::sha256(path)?,
        };
        self.save(file, Some(reduced))
    }

    fn save(&self, file: &RemoteFile, reduced: Option<Reduced>) -> anyhow::Result<()> {
        let mut manifest = self
            .manifest
            .lock()
            .map_err(|_| anyhow::anyhow!("Another thread panicked while saving the manifest"))?;
        let entry = FileEntry {
            etag: file.etag.clone(),
            size: file.size,
            downloaded: true,
            reduced,
        };
        manifest.files.insert(file.path.clone(), entry);
        save_manifest(&manifest, &self.path)
    }
}

// A missing manifest means nothing has been downloaded yet.
pub(crate) fn load_manifest(path: &Path) -> anyhow::Result<Manifest> {
    let data = match fs::read_to_string(path) {
        Ok(data) => data,
        Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(Manifest::default()),
        Err(e) => return Err(e).with_context(|| format!("Failed to read {:?}", path)),
    };
    serde_json::from_str(&data).with_context(|| {
        format!(
            "{:?} is corrupt. Delete it and re-run; every file is then downloaded again",
            path
        )
    })
}

// The manifest is written to a temporary file and renamed, so an interrupted save leaves the
// previous manifest in place.
pub(crate) fn save_manifest(manifest: &Manifest, path: &Path) -> anyhow::Result<()> {
    let json = serde_json::to_string_pretty(manifest)?;
    // Synced before the rename: a manifest cut short by a power loss reads as corrupt, and
    // the only way out of that is downloading every file again.
    crate::intermediate::write_via_temp(path, |writer| {
        io::Write::write_all(writer, json.as_bytes())?;
        Ok(())
    })
    .with_context(|| format!("Failed to save {:?}", path))
}

pub(crate) fn plan_downloads<'a>(
    remote: &'a [RemoteFile],
    manifest: &Manifest,
    output_dir: &Path,
    complete: bool,
) -> Vec<&'a RemoteFile> {
    remote
        .iter()
        .filter(|f| !is_already_good(f, manifest, output_dir, complete))
        .collect()
}

fn is_already_good(
    file: &RemoteFile,
    manifest: &Manifest,
    output_dir: &Path,
    complete: bool,
) -> bool {
    let path = output_dir.join(&file.path);
    let Some(entry) = manifest.files.get(&file.path) else {
        return false;
    };
    if !entry.downloaded || entry.etag != file.etag || entry.size != file.size {
        return false;
    }
    match &entry.reduced {
        None => has_size(&path, file.size),
        Some(reduced) => {
            !complete
                && has_size(&path, reduced.size)
                && crate::gaia_checksums::sha256(&path).is_ok_and(|hash| hash == reduced.sha256)
        }
    }
}

pub(crate) fn has_size(path: &Path, size: u64) -> bool {
    fs::metadata(path).is_ok_and(|m| m.len() == size)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_missing_manifest_is_empty() {
        let dir = tempfile::tempdir().unwrap();
        let manifest = load_manifest(&dir.path().join(MANIFEST_FILENAME)).unwrap();
        assert!(manifest.files.is_empty());
    }

    #[test]
    fn test_corrupt_manifest_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join(MANIFEST_FILENAME);
        fs::write(&path, "{\"files\": {").unwrap();
        let err = load_manifest(&path).unwrap_err();
        assert!(
            format!("{:#}", err).contains("is corrupt. Delete it"),
            "{err:#}"
        );
    }

    #[test]
    fn test_saved_manifest_loads() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join(MANIFEST_FILENAME);
        let mut manifest = Manifest::default();
        let entry = FileEntry {
            etag: "e".to_string(),
            size: 3,
            downloaded: true,
            reduced: None,
        };
        manifest.files.insert("a.parquet".to_string(), entry);
        save_manifest(&manifest, &path).unwrap();
        let loaded = load_manifest(&path).unwrap();
        let entry = &loaded.files["a.parquet"];
        assert_eq!(
            (entry.etag.as_str(), entry.size, entry.downloaded),
            ("e", 3, true)
        );
        let names: Vec<_> = fs::read_dir(dir.path()).unwrap().collect();
        assert_eq!(names.len(), 1);
    }
}
