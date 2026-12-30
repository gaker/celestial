use reqwest::header::{HeaderMap, RETRY_AFTER};
use std::sync::{Mutex, MutexGuard};
use std::thread;
use std::time::{Duration, Instant, SystemTime};

// One downloader serves all the workers in a command. In-flight requests can
// return 429s out of order, so a later response can only extend the pause.
pub(super) struct Cooldown(Mutex<Instant>);

impl Cooldown {
    pub(super) fn new() -> Self {
        Self(Mutex::new(Instant::now()))
    }

    fn deadline(&self) -> MutexGuard<'_, Instant> {
        self.0.lock().unwrap_or_else(|e| e.into_inner())
    }

    pub(super) fn extend(&self, hint: Option<Duration>, backoff: Duration) -> Duration {
        let now = Instant::now();
        let resume = hint
            .and_then(|d| now.checked_add(d))
            .unwrap_or(now + backoff);
        let mut deadline = self.deadline();
        *deadline = (*deadline).max(resume);
        deadline.duration_since(now)
    }

    pub(super) fn wait(&self) {
        loop {
            let deadline = *self.deadline();
            let Some(remaining) = deadline.checked_duration_since(Instant::now()) else {
                return;
            };
            // Stagger workers after the reset. Recheck in case a different
            // request extended the deadline while this worker slept.
            let jitter = Duration::from_millis(fastrand::u64(1..=1000));
            thread::sleep(remaining + jitter);
        }
    }
}

// Only read these on a 429. Successful Hugging Face responses also advertise
// the time left in the window, even when requests are still available.
pub(super) fn retry_after(headers: &HeaderMap, now: SystemTime) -> Option<Duration> {
    let retry = headers
        .get(RETRY_AFTER)
        .and_then(|v| v.to_str().ok())
        .and_then(|value| {
            seconds(value.trim()).or_else(|| {
                httpdate::parse_http_date(value)
                    .ok()?
                    .duration_since(now)
                    .ok()
            })
        });
    // Hugging Face uses RateLimit: "resolvers";r=0;t=123.
    let reset = headers
        .get_all("ratelimit")
        .iter()
        .filter_map(|value| value.to_str().ok())
        .flat_map(|value| value.split(','))
        .flat_map(|policy| policy.split(';').skip(1))
        .filter_map(|field| field.trim().strip_prefix("t=").and_then(seconds))
        .max();
    retry.max(reset).filter(|delay| !delay.is_zero())
}

fn seconds(value: &str) -> Option<Duration> {
    if !value.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    value
        .parse::<u32>()
        .ok()
        .map(|n| Duration::from_secs(n.into()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn retry_after_accepts_seconds_and_http_dates() {
        let now = httpdate::parse_http_date("Sun, 06 Nov 1994 08:49:37 GMT").unwrap();
        let mut headers = HeaderMap::new();
        headers.insert(RETRY_AFTER, "120".parse().unwrap());
        assert_eq!(retry_after(&headers, now), Some(Duration::from_secs(120)));
        headers.insert(
            RETRY_AFTER,
            "Sun, 06 Nov 1994 08:51:37 GMT".parse().unwrap(),
        );
        assert_eq!(retry_after(&headers, now), Some(Duration::from_secs(120)));
        assert_eq!(retry_after(&headers, now + Duration::from_secs(121)), None);
    }

    #[test]
    fn use_the_longer_of_the_hub_reset_and_retry_after() {
        let now = SystemTime::now();
        let mut headers = HeaderMap::new();
        headers.insert("RateLimit", r#""resolvers";r=0;t=278"#.parse().unwrap());
        for value in ["invalid", "2", "0"] {
            headers.insert(RETRY_AFTER, value.parse().unwrap());
            assert_eq!(retry_after(&headers, now), Some(Duration::from_secs(278)));
        }
        headers.insert(RETRY_AFTER, "300".parse().unwrap());
        assert_eq!(retry_after(&headers, now), Some(Duration::from_secs(300)));
    }

    #[test]
    fn missing_or_malformed_reset_uses_backoff() {
        let mut headers = HeaderMap::new();
        headers.insert(
            "RateLimit-Policy",
            r#""fixed window";q=100;w=300"#.parse().unwrap(),
        );
        assert_eq!(retry_after(&headers, SystemTime::now()), None);
        for value in ["0", "-1", "+1", "bogus", "18446744073709551615"] {
            headers.insert(RETRY_AFTER, value.parse().unwrap());
            headers.insert("RateLimit", format!("api;r=0;t={value}").parse().unwrap());
            assert_eq!(retry_after(&headers, SystemTime::now()), None);
        }
    }

    #[test]
    fn later_responses_can_only_extend_a_pause() {
        let cooldown = Cooldown::new();
        let fallback = Duration::from_secs(1);
        assert_eq!(cooldown.extend(None, fallback), fallback);
        cooldown.extend(Some(Duration::from_secs(60)), fallback);
        let first = *cooldown.deadline();
        cooldown.extend(None, fallback);
        assert_eq!(*cooldown.deadline(), first);
        cooldown.extend(Some(Duration::from_secs(120)), fallback);
        assert!(*cooldown.deadline() > first);
    }
}
