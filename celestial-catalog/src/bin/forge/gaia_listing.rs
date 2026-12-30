//! Lists the data files of a Gaia DR4 table in the S3-compatible bucket that mirrors the ESA
//! CDN.
//!
//! The bucket answers with S3 ListObjects (version 1) pages. A page with
//! `<IsTruncated>true</IsTruncated>` continues at its `NextMarker`, or at its last key when it
//! has no `NextMarker`.

use crate::gaia_coverage::is_layout_path;
use crate::gaia_tables::GaiaTable;
use crate::http::Downloader;
use anyhow::Context;
use quick_xml::events::{BytesRef, Event};
use quick_xml::Reader;

pub(crate) struct RemoteFile {
    pub(crate) key: String,
    // Relative to the output directory. DR3 uses just the file name, while DR4
    // keeps ESA's data/region=<region>/sector_<sector>/<file name> layout.
    pub(crate) path: String,
    pub(crate) size: u64,
    pub(crate) etag: String,
    pub(crate) sha256: Option<String>,
}

struct ListingPage {
    files: Vec<RemoteFile>,
    // None when this page ends the listing.
    next_marker: Option<String>,
}

pub(crate) fn list_remote_files(
    http: &Downloader,
    table: GaiaTable,
    verbose: bool,
) -> anyhow::Result<Vec<RemoteFile>> {
    let mut files = Vec::new();
    let mut marker: Option<String> = None;
    loop {
        let url = listing_url(table, marker.as_deref())?;
        if verbose {
            eprintln!("Listing: {}", url);
        }
        let page = parse_listing(&http.get_text(&url)?, table)?;
        files.extend(page.files);
        if verbose {
            eprintln!("  Total keys so far: {}", files.len());
        }
        match page.next_marker {
            Some(next) if marker.as_ref() == Some(&next) => {
                anyhow::bail!("The bucket listing repeated marker {:?}", next)
            }
            Some(next) => marker = Some(next),
            None => return Ok(files),
        }
    }
}

fn listing_url(table: GaiaTable, marker: Option<&str>) -> anyhow::Result<String> {
    let mut url = reqwest::Url::parse(&table.listing_url()).context("Invalid listing URL")?;
    if let Some(marker) = marker {
        url.query_pairs_mut().append_pair("marker", marker);
    }
    Ok(url.into())
}

struct ListingParser {
    table: GaiaTable,
    // Names of the open elements, outermost first.
    open: Vec<String>,
    // Text of the innermost open element.
    text: String,
    key: Option<String>,
    size: Option<u64>,
    etag: String,
    last_key: Option<String>,
    files: Vec<RemoteFile>,
    next_marker: Option<String>,
    is_truncated: Option<bool>,
    complete: bool,
}

fn parse_listing(xml: &str, table: GaiaTable) -> anyhow::Result<ListingPage> {
    let mut reader = Reader::from_str(xml);
    let mut parser = ListingParser::new(table);
    loop {
        match reader
            .read_event()
            .context("The bucket listing is not valid XML")?
        {
            Event::Start(e) => parser.open_element(e.name().as_ref().to_string()),
            Event::End(_) => parser.close_element()?,
            Event::Text(e) => parser.text.push_str(&e),
            Event::GeneralRef(e) => parser.text.push(resolve_reference(&e)?),
            Event::CData(_) => parser.reject_cdata()?,
            Event::Eof => return parser.finish(),
            _ => {}
        }
    }
}

// S3 escapes the quotes around an ETag as `&quot;`.
fn resolve_reference(reference: &BytesRef) -> anyhow::Result<char> {
    if let Some(c) = reference.resolve_char_ref()? {
        return Ok(c);
    }
    let name: &str = reference;
    quick_xml::escape::resolve_predefined_entity(name)
        .and_then(|s| s.chars().next())
        .with_context(|| format!("Unknown entity &{};", name))
}

impl ListingParser {
    fn new(table: GaiaTable) -> Self {
        Self {
            table,
            open: Vec::new(),
            text: String::new(),
            key: None,
            size: None,
            etag: String::new(),
            last_key: None,
            files: Vec::new(),
            next_marker: None,
            is_truncated: None,
            complete: false,
        }
    }

    // Text before a child element belongs to no field, so each element starts with none.
    fn open_element(&mut self, name: String) {
        self.text.clear();
        self.open.push(name);
    }

    // The parser reads no CDATA, so CDATA in an element it reads would leave that field empty.
    fn reject_cdata(&self) -> anyhow::Result<()> {
        match self.open.last().map(String::as_str) {
            Some(name @ ("Key" | "Size" | "ETag" | "NextMarker" | "IsTruncated")) => {
                anyhow::bail!("The bucket listing has CDATA in {}", name)
            }
            _ => Ok(()),
        }
    }

    fn close_element(&mut self) -> anyhow::Result<()> {
        let name = self.open.pop().context("Unbalanced end tag")?;
        let parent = self.open.last().map(String::as_str);
        let text = std::mem::take(&mut self.text);
        match (parent, name.as_str()) {
            (Some("Contents"), "Key") => self.key = Some(text),
            (Some("Contents"), "Size") => self.size = Some(parse_size(&text)?),
            (Some("Contents"), "ETag") => self.etag = text.trim().trim_matches('"').to_string(),
            (Some(_), "Contents") => self.close_contents()?,
            (Some(_), "NextMarker") => self.next_marker = Some(text.trim().to_string()),
            (Some(_), "IsTruncated") => self.is_truncated = Some(parse_bool(&text)?),
            (None, "ListBucketResult") => self.complete = true,
            _ => {}
        }
        Ok(())
    }

    fn close_contents(&mut self) -> anyhow::Result<()> {
        let key = self.key.take().context("A Contents element has no Key")?;
        let size = self
            .size
            .take()
            .with_context(|| format!("{} has no Size", key))?;
        let etag = std::mem::take(&mut self.etag);
        if key.ends_with(".parquet") {
            // The path is joined to the output directory, so a key outside the layout, such
            // as one with `..`, is refused.
            let (prefix, naming) = (self.table.key_prefix(), self.table.naming());
            let path = key
                .strip_prefix(prefix)
                .filter(|path| is_layout_path(path, naming))
                .with_context(|| {
                    format!(
                        "{key} is not {prefix}data/region=<region>/sector_<sector>/\
                         {}<region>_<sector>_<n>.parquet",
                        naming.prefix
                    )
                })?
                .to_string();
            let file = RemoteFile {
                key: key.clone(),
                path,
                size,
                etag,
                sha256: None,
            };
            self.files.push(file);
        }
        self.last_key = Some(key);
        Ok(())
    }

    fn finish(self) -> anyhow::Result<ListingPage> {
        if !self.complete {
            anyhow::bail!("The bucket listing ends before </ListBucketResult>");
        }
        let next_marker =
            match self.is_truncated {
                None => anyhow::bail!("The bucket listing has no IsTruncated element"),
                Some(false) => None,
                Some(true) => Some(self.next_marker.or(self.last_key).context(
                    "The bucket listing is truncated but gives no NextMarker and no keys",
                )?),
            };
        Ok(ListingPage {
            files: self.files,
            next_marker,
        })
    }
}

fn parse_size(text: &str) -> anyhow::Result<u64> {
    text.trim()
        .parse()
        .with_context(|| format!("Invalid object size {:?} in the bucket listing", text))
}

fn parse_bool(text: &str) -> anyhow::Result<bool> {
    match text.trim() {
        "true" => Ok(true),
        "false" => Ok(false),
        other => anyhow::bail!("Invalid IsTruncated value {:?}", other),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PREFIX: &str = "Gaia/gdr4/GaiaSource/";
    const TABLE: GaiaTable = GaiaTable::GaiaSource;
    const FILE: &str = "data/region=0013/sector_001/GaiaSource_0013_001_002.parquet";

    fn contents(name: &str, size: &str) -> String {
        format!(
            "<Contents>\n  <Key>{PREFIX}{name}</Key>\n  <Size>{size}</Size>\n  \
             <ETag>&quot;abc{name}&quot;</ETag>\n</Contents>\n"
        )
    }

    fn listing(body: &str) -> String {
        format!(
            "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n\
             <ListBucketResult xmlns=\"http://s3.amazonaws.com/doc/2006-03-01/\">\n\
             <Name>gaia</Name>\n{body}</ListBucketResult>\n"
        )
    }

    fn parse_err(xml: &str) -> String {
        match parse_listing(xml, TABLE) {
            Ok(page) => panic!("parsed {} files", page.files.len()),
            Err(e) => format!("{:#}", e),
        }
    }

    #[test]
    fn test_listing_page_is_parsed() {
        let body = contents(FILE, "12") + &contents("_MD5SUM.txt", "5");
        let xml = listing(&(body + "<IsTruncated>false</IsTruncated>\n"));
        let page = parse_listing(&xml, TABLE).unwrap();
        assert_eq!(page.files.len(), 1);
        let file = &page.files[0];
        assert_eq!(file.key, format!("{PREFIX}{FILE}"));
        assert_eq!(file.path, FILE);
        assert_eq!(file.size, 12);
        assert_eq!(file.etag, format!("abc{FILE}"));
        assert_eq!(page.next_marker, None);
    }

    #[test]
    fn test_parquet_key_outside_the_layout_is_an_error() {
        for path in [
            "data/region=0013/sector_001/../../../GaiaSource_0013_001_002.parquet",
            "data/region=0012/sector_001/GaiaSource_0013_001_002.parquet",
            "data/x.parquet",
        ] {
            let xml = listing(&(contents(path, "1") + "<IsTruncated>false</IsTruncated>"));
            let err = parse_err(&xml);
            assert!(err.contains(&format!("{PREFIX}{path} is not")), "{err}");
        }
    }

    #[test]
    fn test_dr3_neighbourhood_keys_use_their_own_prefix_and_names() {
        let table = GaiaTable::Dr3Neighbourhood;
        let path = "data/region=0013/sector_001/Dr3Neighbourhood_0013_001_002.parquet";
        let key = format!("Gaia/gdr4/Cross_match/Dr3Neighbourhood/{path}");
        let contents = format!("<Contents><Key>{key}</Key><Size>1</Size><ETag>e</ETag></Contents>");
        let xml = listing(&(contents + "<IsTruncated>false</IsTruncated>"));
        let page = parse_listing(&xml, table).unwrap();
        assert_eq!(page.files[0].path, path);
        let err = match parse_listing(
            &xml.replace("Dr3Neighbourhood_0013", "GaiaSource_0013"),
            table,
        ) {
            Ok(_) => panic!("a GaiaSource name under Dr3Neighbourhood parsed"),
            Err(e) => format!("{e:#}"),
        };
        assert!(
            err.contains("Dr3Neighbourhood_<region>_<sector>_<n>.parquet"),
            "{err}"
        );
    }

    #[test]
    fn test_unparseable_size_is_an_error() {
        let xml = listing(&(contents(FILE, "12x") + "<IsTruncated>false</IsTruncated>"));
        assert!(parse_err(&xml).contains("Invalid object size \"12x\""));
    }

    #[test]
    fn test_truncated_page_continues_at_next_marker() {
        let tail = "<IsTruncated>true</IsTruncated><NextMarker>m/x</NextMarker>";
        let page = parse_listing(&listing(&(contents(FILE, "1") + tail)), TABLE).unwrap();
        assert_eq!(page.next_marker.as_deref(), Some("m/x"));
        assert_eq!(page.files.len(), 1);
    }

    #[test]
    fn test_truncated_page_without_next_marker_continues_at_last_key() {
        let body = contents(FILE, "1") + &contents("b.txt", "1");
        let page =
            parse_listing(&listing(&(body + "<IsTruncated>true</IsTruncated>")), TABLE).unwrap();
        assert_eq!(page.next_marker, Some(format!("{PREFIX}b.txt")));
    }

    #[test]
    fn test_truncated_page_with_no_keys_is_an_error() {
        let xml = listing("<IsTruncated>true</IsTruncated>");
        assert!(parse_err(&xml).contains("no NextMarker and no keys"));
    }

    #[test]
    fn test_page_without_is_truncated_is_an_error() {
        let xml = listing(&contents(FILE, "1"));
        assert!(parse_err(&xml).contains("no IsTruncated"));
    }

    #[test]
    fn test_cut_off_page_is_an_error() {
        let xml = listing(&(contents(FILE, "1") + "<IsTruncated>false</IsTruncated>"));
        let cut = &xml[..xml.find("</ListBucketResult>").unwrap()];
        assert!(parse_err(cut).contains("ends before </ListBucketResult>"));
    }

    #[test]
    fn test_unknown_entity_is_an_error() {
        let body = contents(&format!("{FILE}&bogus;"), "1") + "<IsTruncated>false</IsTruncated>";
        assert!(parse_err(&listing(&body)).contains("&bogus;"));
    }

    #[test]
    fn test_marker_is_url_encoded() {
        let base = "https://gaia-dr4.eu-1.cdn77-storage.com/?prefix=Gaia/gdr4/GaiaSource/data/";
        let url = listing_url(TABLE, Some("Gaia/gdr4/a b&c=d.parquet")).unwrap();
        assert_eq!(
            url,
            format!("{base}&marker=Gaia%2Fgdr4%2Fa+b%26c%3Dd.parquet")
        );
        assert_eq!(listing_url(TABLE, None).unwrap(), base);
    }

    #[test]
    fn test_cdata_key_is_an_error() {
        let body = format!(
            "<Contents><Key><![CDATA[{PREFIX}{FILE}]]></Key><Size>1</Size><ETag>e</ETag>\
             </Contents><IsTruncated>false</IsTruncated>"
        );
        assert!(parse_err(&listing(&body)).contains("CDATA in Key"));
    }

    #[test]
    fn test_cdata_size_is_an_error() {
        let body = format!(
            "<Contents><Key>{PREFIX}{FILE}</Key><Size><![CDATA[1]]></Size><ETag>e</ETag>\
             </Contents><IsTruncated>false</IsTruncated>"
        );
        assert!(parse_err(&listing(&body)).contains("CDATA in Size"));
    }
}
