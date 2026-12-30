//! HTTP downloads shared by the download and ingest commands.

mod rate_limit;

use anyhow::Context;
use reqwest::blocking::{Client, ClientBuilder, RequestBuilder, Response};
use reqwest::StatusCode;
use std::fs::{self, File};
use std::io::{self, BufWriter, Read};
use std::path::{Path, PathBuf};
use std::thread;
use std::time::{Duration, SystemTime};

const CONNECT_TIMEOUT: Duration = Duration::from_secs(30);
// A Gaia file is about 200 MB, so a limit on the whole transfer would fail slow links. A
// request instead fails when one read waits this long for data.
const READ_TIMEOUT: Duration = Duration::from_secs(120);
const FIRST_RETRY_DELAY: Duration = Duration::from_secs(2);
const MAX_RETRY_DELAY: Duration = Duration::from_secs(60);

#[derive(Clone, Copy)]
struct Timeouts {
    connect: Duration,
    read: Duration,
}

#[derive(Clone, Copy)]
struct RetryPolicy {
    retries: u32,
    first_delay: Duration,
    max_delay: Duration,
}

pub(crate) struct Downloader {
    client: Client,
    retry: RetryPolicy,
    cooldown: rate_limit::Cooldown,
}

impl Downloader {
    pub(crate) fn new(retries: u32) -> anyhow::Result<Self> {
        let timeouts = Timeouts {
            connect: CONNECT_TIMEOUT,
            read: READ_TIMEOUT,
        };
        let retry = RetryPolicy {
            retries,
            first_delay: FIRST_RETRY_DELAY,
            max_delay: MAX_RETRY_DELAY,
        };
        Self::with_config(timeouts, retry)
    }

    fn with_config(timeouts: Timeouts, retry: RetryPolicy) -> anyhow::Result<Self> {
        // The blocking client applies `timeout` to the wait for the response headers and to
        // each Read::read of the body, so download() streams the body through Read. A body
        // read with Response::bytes waits at most `timeout` in total. The async builder's
        // read_timeout cannot be used: reading such a body through blocking Read panics
        // outside a Tokio runtime in reqwest 0.13.3.
        let client = ClientBuilder::new()
            .connect_timeout(timeouts.connect)
            .timeout(timeouts.read)
            .build()
            .context("Failed to build the HTTP client")?;
        Ok(Downloader {
            client,
            retry,
            cooldown: rate_limit::Cooldown::new(),
        })
    }

    // Returns the body of `url`, which must be UTF-8. The whole body must arrive within the
    // read timeout, which suits listing pages and not data files.
    pub(crate) fn get_text(&self, url: &str) -> anyhow::Result<String> {
        self.with_retries(url, || {
            let body = checked_get(&self.client, url)?
                .bytes()
                .context("Failed to read the response body")?;
            String::from_utf8(body.to_vec()).context("The response body is not UTF-8")
        })
    }

    pub(crate) fn listing_page(&self, url: &str) -> anyhow::Result<(bytes::Bytes, Option<String>)> {
        self.with_retries(url, || {
            let response = checked_get(&self.client, url)?;
            let next = response
                .headers()
                .get(reqwest::header::LINK)
                .map(|value| value.to_str().map(str::to_owned))
                .transpose()?;
            Ok((response.bytes()?, next))
        })
    }

    // Writes the body of `url` to `dest` and returns its size. The body goes to a `.part` file
    // first, which becomes `dest` only when its size equals `expected_size`, or the
    // Content-Length header when `expected_size` is None.
    #[cfg(test)]
    pub(crate) fn download(
        &self,
        url: &str,
        dest: &Path,
        expected_size: Option<u64>,
    ) -> anyhow::Result<u64> {
        self.download_and_check(url, dest, expected_size, |_| Ok(()))
    }

    // Check the size and run `check` on the temporary file before renaming it.
    // A rejected file counts as a failed attempt.
    pub(crate) fn download_and_check(
        &self,
        url: &str,
        dest: &Path,
        expected_size: Option<u64>,
        check: impl Fn(&Path) -> anyhow::Result<()>,
    ) -> anyhow::Result<u64> {
        let part = part_path(dest)?;
        self.with_retries(url, || {
            let result = download_once(&self.client, url, &part, expected_size);
            let result = result.and_then(|size| {
                check(&part)?;
                fs::rename(&part, dest)
                    .with_context(|| format!("Failed to rename {:?} to {:?}", part, dest))?;
                Ok(size)
            });
            if result.is_err() {
                remove_part(&part);
            }
            result
        })
    }

    pub(crate) fn ranges<'a>(&'a self, url: &'a str, size: u64, etag: &'a str) -> RangeReader<'a> {
        RangeReader {
            http: self,
            url,
            size,
            etag,
            endpoint: std::sync::Mutex::new(None),
        }
    }

    fn with_retries<T>(
        &self,
        url: &str,
        mut attempt_once: impl FnMut() -> anyhow::Result<T>,
    ) -> anyhow::Result<T> {
        let mut retries = 0u32;
        loop {
            self.cooldown.wait();
            let error = match attempt_once() {
                Ok(value) => return Ok(value),
                Err(e) if is_permanent(&e) => return Err(e),
                Err(e) => e,
            };
            let backoff = backoff_delay(&self.retry, retries.saturating_add(1));
            let limited = error
                .downcast_ref::<StatusError>()
                .filter(|e| e.status == StatusCode::TOO_MANY_REQUESTS);
            // Publish even the last 429. Other workers may still have files to start.
            if let Some(status) = limited {
                let delay = self.cooldown.extend(status.retry_after, backoff);
                eprintln!("  {error:#}. Pausing new requests for {delay:?}");
            }
            if retries == self.retry.retries {
                let tries = u64::from(retries) + 1;
                return Err(error.context(format!("{url} failed after {tries} tries")));
            }
            retries += 1;
            if limited.is_none() {
                eprintln!(
                    "  {url}: {error:#}. Retry {retries}/{} in {backoff:?}",
                    self.retry.retries
                );
                thread::sleep(backoff);
            }
        }
    }
}

// Each file has its own redirect target. Signed URLs live only for this read.
// Keep the stable source URL in errors, manifests and Parquet metadata.
pub(crate) struct RangeReader<'a> {
    http: &'a Downloader,
    url: &'a str,
    size: u64,
    etag: &'a str,
    endpoint: std::sync::Mutex<Option<reqwest::Url>>,
}

impl RangeReader<'_> {
    fn send(&self, request: RequestBuilder, span: &str, tag: &str) -> anyhow::Result<Response> {
        use reqwest::header::{ACCEPT_ENCODING, IF_MATCH, RANGE};
        Ok(request
            .header(RANGE, format!("bytes={span}"))
            .header(ACCEPT_ENCODING, "identity")
            .header(IF_MATCH, tag)
            .send()
            .map_err(reqwest::Error::without_url)?)
    }

    fn response(&self, span: &str, tag: &str) -> anyhow::Result<Response> {
        let mut refreshed = false;
        loop {
            let mut endpoint = self.endpoint.lock().unwrap_or_else(|e| e.into_inner());
            let Some(target) = endpoint.clone() else {
                // Serialize only the initial lookup or a refresh. Other ranges
                // can use the target as soon as the response headers arrive.
                let response = self.send(get(&self.http.client, self.url), span, tag)?;
                if response.status() == StatusCode::PARTIAL_CONTENT {
                    *endpoint = Some(response.url().clone());
                }
                return Ok(response);
            };
            drop(endpoint);
            if target.as_str() == self.url {
                return self.send(get(&self.http.client, self.url), span, tag);
            }

            // Never attach the Hub token to a redirected request.
            let response = self.send(self.http.client.get(target.clone()), span, tag)?;
            if refreshed
                || !matches!(
                    response.status(),
                    StatusCode::UNAUTHORIZED | StatusCode::FORBIDDEN
                )
            {
                return Ok(response);
            }
            drop(response);
            // Another worker may have refreshed the URL while we were reading.
            let mut endpoint = self.endpoint.lock().unwrap_or_else(|e| e.into_inner());
            if endpoint.as_ref() == Some(&target) {
                *endpoint = None;
            }
            drop(endpoint);
            refreshed = true;
            self.http.cooldown.wait();
        }
    }

    pub(crate) fn read(&self, range: std::ops::Range<u64>) -> anyhow::Result<bytes::Bytes> {
        use reqwest::header::{CONTENT_RANGE, ETAG};
        let (url, size, etag) = (self.url, self.size, self.etag);
        anyhow::ensure!(
            !range.is_empty() && range.end <= size,
            "Invalid byte range {range:?} for {size} bytes"
        );
        anyhow::ensure!(!etag.is_empty(), "Missing ETag for {url}");
        let span = format!("{}-{}", range.start, range.end - 1);
        let expected = format!("bytes {span}/{size}");
        let tag = format!(r#""{etag}""#);
        let length = range.end - range.start;
        self.http
            .with_retries(url, || {
                let response = self.response(&span, &tag)?;
                if response.status() != StatusCode::PARTIAL_CONTENT {
                    return Err(anyhow::Error::new(StatusError::new(&response, url))
                        .context("Expected HTTP 206 Partial Content for a range request"));
                }
                let headers = response.headers();
                anyhow::ensure!(
                    headers
                        .get(CONTENT_RANGE)
                        .is_some_and(|v| v == expected.as_str()),
                    "Expected Content-Range {expected}, got {:?}",
                    headers.get(CONTENT_RANGE)
                );
                anyhow::ensure!(
                    headers.get(ETAG).is_some_and(|v| v == tag.as_str()),
                    "ETag differs from the listing for {url}"
                );
                let mut data = Vec::new();
                response
                    .take(length.saturating_add(1))
                    .read_to_end(&mut data)?;
                anyhow::ensure!(
                    data.len() as u64 == length,
                    "Expected {length} bytes for range {span}, got {}",
                    data.len()
                );
                Ok(data.into())
            })
            .with_context(|| format!("Failed to read {expected} from {url}"))
    }
}

fn get(client: &Client, url: &str) -> RequestBuilder {
    request(client, url, || std::env::var("HF_TOKEN").ok())
}

// Both prefixes include the HTTPS origin and the dataset path. Avoid setting
// client-wide defaults: this client also serves ESA and CDS. Reqwest strips
// Authorization when a Hub download redirects to a different origin.
fn request(client: &Client, url: &str, token: impl FnOnce() -> Option<String>) -> RequestBuilder {
    let request = client.get(url);
    if url.starts_with(crate::dr3::TREE) || url.starts_with(crate::dr3::BASE) {
        if let Some(token) = token() {
            let token = token.trim();
            if !token.is_empty() {
                return request.bearer_auth(token);
            }
        }
    }
    request
}

fn checked_get(client: &Client, url: &str) -> anyhow::Result<Response> {
    let response = get(client, url)
        .send()
        .with_context(|| format!("Failed to request {}", url))?;
    if !response.status().is_success() {
        return Err(StatusError::new(&response, url).into());
    }
    Ok(response)
}

#[derive(Debug, thiserror::Error)]
#[error("HTTP {status} for {url}")]
struct StatusError {
    status: StatusCode,
    url: String,
    retry_after: Option<Duration>,
}

impl StatusError {
    fn new(response: &Response, url: &str) -> Self {
        let status = response.status();
        let retry_after = if status == StatusCode::TOO_MANY_REQUESTS {
            rate_limit::retry_after(response.headers(), SystemTime::now())
        } else {
            None
        };
        Self {
            status,
            url: url.to_string(),
            retry_after,
        }
    }
}

// Retrying cannot fix a server ignoring Range, or a client error other than 408 or 429.
fn is_permanent(error: &anyhow::Error) -> bool {
    error.downcast_ref::<StatusError>().is_some_and(|e| {
        e.status.is_success()
            || (e.status.is_client_error()
                && e.status != StatusCode::REQUEST_TIMEOUT
                && e.status != StatusCode::TOO_MANY_REQUESTS)
    })
}

fn download_once(
    client: &Client,
    url: &str,
    part: &Path,
    expected_size: Option<u64>,
) -> anyhow::Result<u64> {
    let mut response = checked_get(client, url)?;
    let expected = expected_size.or(response.content_length());
    let file = File::create(part).with_context(|| format!("Failed to create {:?}", part))?;
    let mut writer = BufWriter::new(file);
    let written = io::copy(&mut response, &mut writer)
        .with_context(|| format!("Failed to download {}", url))?;
    let file = writer.into_inner().map_err(|e| e.into_error())?;
    file.sync_all()?;
    if let Some(expected) = expected.filter(|&n| n != written) {
        anyhow::bail!(
            "Size mismatch for {}: expected {} bytes, got {}",
            url,
            expected,
            written
        );
    }
    Ok(written)
}

fn part_path(dest: &Path) -> anyhow::Result<PathBuf> {
    let name = dest
        .file_name()
        .with_context(|| format!("{:?} has no file name", dest))?;
    let mut part = name.to_os_string();
    part.push(".part");
    Ok(dest.with_file_name(part))
}

fn remove_part(part: &Path) {
    if let Err(e) = fs::remove_file(part) {
        if e.kind() != io::ErrorKind::NotFound {
            eprintln!("Warning: could not remove {:?}: {}", part, e);
        }
    }
}

// The delay before retry number `retry` (1-based): the first delay, doubled for each earlier
// retry, at most the maximum.
fn backoff_delay(policy: &RetryPolicy, retry: u32) -> Duration {
    let factor = retry
        .checked_sub(1)
        .and_then(|n| 1u32.checked_shl(n))
        .unwrap_or(u32::MAX);
    policy
        .first_delay
        .saturating_mul(factor)
        .min(policy.max_delay)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::test_server::{Reply, Server};

    #[test]
    fn hub_token_is_optional_and_scoped_to_dr3() {
        use reqwest::header::AUTHORIZATION;
        let client = Client::new();
        for url in [crate::dr3::BASE, crate::dr3::TREE] {
            for token in [None, Some("  ".to_string())] {
                let req = request(&client, url, || token).build().unwrap();
                assert!(!req.headers().contains_key(AUTHORIZATION));
            }
            let req = request(&client, url, || Some(" hf_example\n".into()))
                .build()
                .unwrap();
            assert_eq!(req.headers()[AUTHORIZATION], "Bearer hf_example");
            assert!(req.headers()[AUTHORIZATION].is_sensitive());
            assert!(!format!("{req:?}").contains("hf_example"));
        }
        for url in [
            crate::gaia_tables::CDN_BASE,
            "https://cdsarc.cds.unistra.fr/",
            "https://huggingface.co.example.org/",
            "https://huggingface.co/other",
            "http://huggingface.co/",
        ] {
            let req = request(&client, url, || panic!("unexpected token lookup for {url}"))
                .build()
                .unwrap();
            assert!(!req.headers().contains_key(AUTHORIZATION));
        }
    }

    pub(crate) fn downloader(read_ms: u64, retries: u32) -> Downloader {
        let timeouts = Timeouts {
            connect: Duration::from_secs(5),
            read: Duration::from_millis(read_ms),
        };
        let retry = RetryPolicy {
            retries,
            first_delay: Duration::from_millis(10),
            max_delay: Duration::from_millis(40),
        };
        Downloader::with_config(timeouts, retry).unwrap()
    }

    #[test]
    fn ranges_reuse_the_redirect_and_refresh_an_expired_link() {
        let first = Server::start(vec![
            Reply::partial(b"012", "bytes 0-2/9", "abc"),
            Reply::status("403 Forbidden"),
        ]);
        let next = Server::start(vec![
            Reply::partial(b"345", "bytes 3-5/9", "abc"),
            Reply::partial(b"678", "bytes 6-8/9", "abc"),
        ]);
        let resolver = Server::start(vec![
            Reply::redirect(&first.url),
            Reply::redirect(&next.url),
        ]);
        let http = downloader(2000, 0);
        let reader = http.ranges(&resolver.url, 9, "abc");
        assert_eq!(&reader.read(0..3).unwrap()[..], b"012");
        assert_eq!(&reader.read(3..6).unwrap()[..], b"345");
        assert_eq!(&reader.read(6..9).unwrap()[..], b"678");
        assert_eq!(resolver.finish(), 2);
        assert_eq!(first.finish(), 2);
        assert_eq!(next.finish(), 2);
    }

    #[test]
    fn cached_ranges_still_check_the_etag_and_hide_the_signed_url() {
        let cdn = Server::start(vec![
            Reply::partial(b"012", "bytes 0-2/6", "abc"),
            Reply::partial(b"345", "bytes 3-5/6", "changed"),
        ]);
        let resolver = Server::start(vec![Reply::redirect(&format!("{}?sig=secret", cdn.url))]);
        let http = downloader(2000, 0);
        let reader = http.ranges(&resolver.url, 6, "abc");
        reader.read(0..3).unwrap();
        let error = format!("{:#}", reader.read(3..6).unwrap_err());
        assert!(error.contains("ETag differs"));
        assert!(!error.contains("secret"));
        assert_eq!(resolver.finish(), 1);
        assert_eq!(cdn.finish(), 2);
    }

    #[test]
    fn range_checks_status_body_extent_and_version() {
        let span = "bytes 2-4/9";
        let client = downloader(2000, 0);
        for bad in [
            Reply::ok(b"012345678"),
            Reply::status("416 Range Not Satisfiable"),
            Reply::partial(b"234", "bytes 1-3/9", "abc"),
            Reply::partial(b"234", "bytes 2-4/8", "abc"),
            Reply::partial(b"234", span, "changed"),
            Reply::partial(b"23", span, "abc"),
            Reply::partial(b"2345", span, "abc"),
        ] {
            let server = Server::start(vec![bad]);
            assert!(client.ranges(&server.url, 9, "abc").read(2..5).is_err());
            assert_eq!(server.finish(), 1);
        }
    }

    #[test]
    fn range_retries_transient_failures() {
        let server = Server::start(vec![
            Reply::status("503 Service Unavailable"),
            Reply::partial(b"234", "bytes 2-4/9", "abc"),
        ]);
        let bytes = downloader(2000, 1)
            .ranges(&server.url, 9, "abc")
            .read(2..5)
            .unwrap();
        assert_eq!(bytes.as_ref(), b"234");
        assert_eq!(server.finish(), 2);
    }

    fn file_names(dir: &Path) -> Vec<String> {
        let mut names: Vec<String> = fs::read_dir(dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        names.sort();
        names
    }

    // The body takes 1.2 s, twice the read timeout, so only a timeout on each read, with none
    // on the whole transfer, lets it complete.
    #[test]
    fn test_body_slower_than_read_timeout_downloads() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("a.csv.gz");
        let body = vec![b'g'; 40];
        let server = Server::start(vec![Reply::slow(&body, 4, Duration::from_millis(300))]);
        let size = downloader(600, 0).download(&server.url, &dest, Some(40));
        server.join();
        assert_eq!(size.unwrap(), 40);
        assert_eq!(fs::read(&dest).unwrap(), body);
        assert_eq!(file_names(dir.path()), ["a.csv.gz"]);
    }

    #[test]
    fn test_stalled_body_times_out_and_leaves_no_file() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("a.csv.gz");
        let server = Server::start(vec![Reply::stalled(20, 10, Duration::from_secs(1))]);
        let result = downloader(200, 0).download(&server.url, &dest, Some(20));
        server.join();
        assert!(result.is_err());
        assert!(file_names(dir.path()).is_empty());
    }

    #[test]
    fn test_size_mismatch_fails_and_leaves_no_file() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("a.csv.gz");
        let server = Server::start(vec![Reply::ok(b"0123456789")]);
        let err = downloader(1000, 0)
            .download(&server.url, &dest, Some(12))
            .unwrap_err();
        server.join();
        assert!(
            format!("{:#}", err).contains("expected 12 bytes, got 10"),
            "{err:#}"
        );
        assert!(file_names(dir.path()).is_empty());
    }

    #[test]
    fn test_size_defaults_to_content_length() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("hip2.dat.gz");
        let server = Server::start(vec![Reply::ok(b"0123456789")]);
        let size = downloader(1000, 0).download(&server.url, &dest, None);
        server.join();
        assert_eq!(size.unwrap(), 10);
        assert_eq!(fs::read(&dest).unwrap(), b"0123456789");
    }

    #[test]
    fn test_retries_after_failure() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("a.csv.gz");
        let replies = vec![
            Reply::status("500 Internal Server Error"),
            Reply::ok(b"abc"),
        ];
        let server = Server::start(replies);
        let size = downloader(1000, 1).download(&server.url, &dest, Some(3));
        assert_eq!(server.join(), 2);
        assert_eq!(size.unwrap(), 3);
        assert_eq!(file_names(dir.path()), ["a.csv.gz"]);
    }

    #[test]
    fn test_gives_up_after_the_last_retry() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("a.csv.gz");
        let replies = vec![Reply::status("503 Service Unavailable"); 3];
        let server = Server::start(replies);
        let err = downloader(1000, 2)
            .download(&server.url, &dest, Some(3))
            .unwrap_err();
        assert_eq!(server.join(), 3);
        let message = format!("{:#}", err);
        assert!(message.contains("failed after 3 tries"), "{message}");
        assert!(message.contains("HTTP 503"), "{message}");
        assert!(file_names(dir.path()).is_empty());
    }

    #[test]
    fn test_get_text_rejects_invalid_utf8() {
        let server = Server::start(vec![Reply::ok(b"<Key>a\xff</Key>")]);
        let err = downloader(1000, 0).get_text(&server.url).unwrap_err();
        server.join();
        assert!(format!("{:#}", err).contains("not UTF-8"), "{err:#}");
    }

    #[test]
    fn test_backoff_doubles_up_to_the_maximum() {
        let policy = RetryPolicy {
            retries: 8,
            first_delay: Duration::from_secs(2),
            max_delay: Duration::from_secs(60),
        };
        let delays: Vec<u64> = (1..=7)
            .map(|r| backoff_delay(&policy, r).as_secs())
            .collect();
        assert_eq!(delays, [2, 4, 8, 16, 32, 60, 60]);
        assert_eq!(backoff_delay(&policy, 40), Duration::from_secs(60));
    }

    #[test]
    fn test_not_found_is_not_retried() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("a.csv.gz");
        let server = Server::start(vec![Reply::status("404 Not Found"), Reply::ok(b"abc")]);
        let err = downloader(1000, 1)
            .download(&server.url, &dest, Some(3))
            .unwrap_err();
        assert_eq!(server.finish(), 1);
        assert!(
            format!("{:#}", err).contains("HTTP 404 Not Found"),
            "{err:#}"
        );
        assert!(file_names(dir.path()).is_empty());
    }

    #[test]
    fn test_too_many_requests_is_retried() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("a.csv.gz");
        let replies = vec![Reply::rate_limited("Retry-After: 1"), Reply::ok(b"abc")];
        let server = Server::start(replies);
        let start = std::time::Instant::now();
        let size = downloader(1000, 1).download(&server.url, &dest, Some(3));
        assert_eq!(server.join(), 2);
        assert_eq!(size.unwrap(), 3);
        assert!(start.elapsed() >= Duration::from_secs(1));
    }

    #[test]
    fn range_429_pauses_other_workers_even_when_out_of_retries() {
        let server = Server::start(vec![
            Reply::rate_limited("RateLimit: \"resolvers\";r=0;t=1"),
            Reply::ok(b"ok"),
            Reply::ok(b"ok"),
        ]);
        let http = downloader(2000, 0);
        let start = std::time::Instant::now();
        let error = http.ranges(&server.url, 9, "abc").read(2..5).unwrap_err();
        assert!(format!("{error:#}").contains("HTTP 429"));
        assert_eq!(server.requests(), 1);
        thread::scope(|s| {
            s.spawn(|| {
                assert_eq!(http.get_text(&server.url).unwrap(), "ok");
                assert!(start.elapsed() >= Duration::from_secs(1));
            });
            s.spawn(|| {
                let (body, _) = http.listing_page(&server.url).unwrap();
                assert_eq!(&body[..], b"ok");
                assert!(start.elapsed() >= Duration::from_secs(1));
            });
        });
        assert_eq!(server.join(), 3);
    }
}
