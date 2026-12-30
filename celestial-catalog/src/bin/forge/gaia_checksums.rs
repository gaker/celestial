//! Checks DR4 files against ESA's MD5 list and computes SHA-256 for DR3 and reduced files.
//!
//! The bucket's ETags are multipart upload hashes such as `"05b7...f845-5"`, not MD5s of the
//! files, so they can't confirm that a local file is a complete copy. ESA's list can.

use crate::gaia_listing::RemoteFile;
use crate::gaia_tables::GaiaTable;
use crate::http::Downloader;
use anyhow::Context;
use md5::{Digest, Md5};
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read};
use std::path::Path;

// The MD5 of each file, as 32 lowercase hex digits, by its path in ESA's layout. The list
// writes each path with a leading `./`, which is dropped here.
pub(crate) struct Md5List {
    sums: HashMap<String, String>,
}

pub(crate) fn fetch(
    http: &Downloader,
    base_url: &str,
    table: GaiaTable,
) -> anyhow::Result<Md5List> {
    let url = format!("{base_url}{}", table.md5_list_key());
    let text = http.get_text(&url)?;
    parse(&text).with_context(|| format!("Failed to read {url}"))
}

// The list uses md5sum's format: the digest, a space, then a space or `*`, then the name.
fn parse(text: &str) -> anyhow::Result<Md5List> {
    let mut sums = HashMap::new();
    for (index, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let (digest, name) = parse_line(line)
            .with_context(|| format!("Line {} is not `<md5>  <file name>`: {line:?}", index + 1))?;
        let name = name.strip_prefix("./").unwrap_or(name);
        if sums.insert(name.to_string(), digest).is_some() {
            anyhow::bail!("{name} is listed twice");
        }
    }
    Ok(Md5List { sums })
}

fn parse_line(line: &str) -> Option<(String, &str)> {
    let (digest, rest) = line.split_once(' ')?;
    let name = rest.strip_prefix([' ', '*'])?;
    let is_md5 = digest.len() == 32 && digest.bytes().all(|b| b.is_ascii_hexdigit());
    if !is_md5 || name.is_empty() {
        return None;
    }
    Some((digest.to_ascii_lowercase(), name))
}

pub(crate) enum Check {
    Matches,
    Differs,
    NotListed,
}

impl Md5List {
    pub(crate) fn check(&self, file: &RemoteFile, path: &Path) -> io::Result<Check> {
        let Some(expected) = self.sums.get(&file.path) else {
            return Ok(Check::NotListed);
        };
        if file_md5(path)? == *expected {
            Ok(Check::Matches)
        } else {
            Ok(Check::Differs)
        }
    }
}

pub(crate) fn sha256(path: &Path) -> io::Result<String> {
    digest_file(path, sha2::Sha256::new())
}

fn file_md5(path: &Path) -> io::Result<String> {
    digest_file(path, Md5::new())
}

fn digest_file(path: &Path, mut hasher: impl Digest) -> io::Result<String> {
    let mut file = File::open(path)?;
    let mut buffer = vec![0u8; 1 << 20];
    loop {
        let read = file.read(&mut buffer)?;
        if read == 0 {
            break;
        }
        hasher.update(&buffer[..read]);
    }
    Ok(hex(&hasher.finalize()))
}

fn hex(digest: &[u8]) -> String {
    digest.iter().map(|byte| format!("{byte:02x}")).collect()
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub(crate) fn md5_list(files: &[RemoteFile], contents: &[u8]) -> Md5List {
        let text = files
            .iter()
            .map(|f| md5_line(&f.path, contents))
            .collect::<String>();
        parse(&text).unwrap()
    }

    // md5sum line for `contents` stored as `name`.
    pub(crate) fn md5_line(name: &str, contents: &[u8]) -> String {
        format!("{}  {name}\n", hex(&Md5::digest(contents)))
    }

    fn remote(name: &str) -> RemoteFile {
        RemoteFile {
            sha256: None,
            key: format!("Gaia/{name}"),
            path: name.to_string(),
            size: 3,
            etag: "e".to_string(),
        }
    }

    #[test]
    fn test_file_md5_matches_rfc_1321() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("f");
        std::fs::write(&path, b"abc").unwrap();
        assert_eq!(file_md5(&path).unwrap(), "900150983cd24fb0d6963f7d28e17f72");
        std::fs::write(&path, b"").unwrap();
        assert_eq!(file_md5(&path).unwrap(), "d41d8cd98f00b204e9800998ecf8427e");
    }

    #[test]
    fn test_parse_reads_text_and_binary_mode_lines() {
        let text = "900150983CD24FB0D6963F7D28E17F72  ./data/a.parquet\n\
                    d41d8cd98f00b204e9800998ecf8427e *b.parquet\n\n";
        let list = parse(text).unwrap();
        assert_eq!(
            list.sums["data/a.parquet"],
            "900150983cd24fb0d6963f7d28e17f72"
        );
        assert_eq!(list.sums["b.parquet"], "d41d8cd98f00b204e9800998ecf8427e");
    }

    #[test]
    fn test_parse_rejects_malformed_lines() {
        for text in [
            "900150983cd24fb0d6963f7d28e17f72 a.parquet",
            "900150983cd24fb0d6963f7d28e17f7  a.parquet",
            "900150983cd24fb0d6963f7d28e17f7z  a.parquet",
            "900150983cd24fb0d6963f7d28e17f72  ",
        ] {
            let err = format!("{:#}", parse(text).err().unwrap());
            assert!(err.contains("Line 1 is not"), "{text:?}: {err}");
        }
    }

    #[test]
    fn test_parse_rejects_a_name_listed_twice() {
        let text = md5_line("./a.parquet", b"abc") + &md5_line("a.parquet", b"abd");
        let err = format!("{:#}", parse(&text).err().unwrap());
        assert!(err.contains("a.parquet is listed twice"), "{err}");
    }

    #[test]
    fn test_check_compares_the_local_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.parquet");
        std::fs::write(&path, b"abc").unwrap();
        let list = parse(&md5_line("a.parquet", b"abc")).unwrap();
        assert!(matches!(
            list.check(&remote("a.parquet"), &path),
            Ok(Check::Matches)
        ));
        std::fs::write(&path, b"abd").unwrap();
        assert!(matches!(
            list.check(&remote("a.parquet"), &path),
            Ok(Check::Differs)
        ));
        assert!(matches!(
            list.check(&remote("b.parquet"), &path),
            Ok(Check::NotListed)
        ));
    }
}
