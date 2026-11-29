// Independent jobs run on threads, with results returned in item order so
// that callers use them exactly as a sequential loop would.

use std::num::NonZeroUsize;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::OnceLock;
use std::thread;

// Set to a positive integer, this is the thread count, overriding the
// default.
const THREADS_VARIABLE: &str = "CELESTIAL_POINTING_THREADS";
// The default leaves one core for the caller's other work. More threads than
// this gain little: each automodel round has only about a dozen refits.
const MAX_DEFAULT_THREADS: usize = 8;

// The number of threads jobs run on: THREADS_VARIABLE when it is a positive
// integer, else `default_threads` of the available parallelism.
pub(crate) fn thread_count() -> usize {
    static COUNT: OnceLock<usize> = OnceLock::new();
    *COUNT.get_or_init(|| {
        std::env::var(THREADS_VARIABLE)
            .ok()
            .and_then(|value| value.trim().parse::<usize>().ok())
            .filter(|&count| count > 0)
            .unwrap_or_else(|| {
                default_threads(thread::available_parallelism().map_or(1, NonZeroUsize::get))
            })
    })
}

// One fewer than `available`, at least one and at most MAX_DEFAULT_THREADS.
fn default_threads(available: usize) -> usize {
    available.saturating_sub(1).clamp(1, MAX_DEFAULT_THREADS)
}

// `job` applied to every item, in item order. Up to `thread_count()` threads
// take items one at a time; with one thread or one item the jobs run on the
// calling thread. A panic in a job is resumed on the calling thread.
pub(crate) fn map_in_order<T, R, F>(items: &[T], job: F) -> Vec<R>
where
    T: Sync,
    R: Send,
    F: Fn(&T) -> R + Sync,
{
    let threads = thread_count().min(items.len());
    if threads <= 1 {
        return items.iter().map(job).collect();
    }
    let next = AtomicUsize::new(0);
    let worker = || {
        let mut done = Vec::new();
        loop {
            let index = next.fetch_add(1, Ordering::Relaxed);
            let Some(item) = items.get(index) else {
                return done;
            };
            done.push((index, job(item)));
        }
    };
    let mut slots: Vec<Option<R>> = (0..items.len()).map(|_| None).collect();
    thread::scope(|scope| {
        let handles: Vec<_> = (0..threads).map(|_| scope.spawn(worker)).collect();
        for handle in handles {
            match handle.join() {
                Ok(done) => {
                    for (index, result) in done {
                        slots[index] = Some(result);
                    }
                }
                Err(panic) => std::panic::resume_unwind(panic),
            }
        }
    });
    slots.into_iter().flatten().collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_leaves_one_core_within_one_to_eight() {
        let threads: Vec<usize> = [0, 1, 2, 4, 9, 16].map(default_threads).to_vec();
        assert_eq!(threads, [1, 1, 1, 3, 8, 8]);
    }

    #[test]
    fn results_follow_item_order() {
        let items: Vec<u64> = (0..200).collect();
        let squares = map_in_order(&items, |&x| x * x);
        assert_eq!(squares, items.iter().map(|x| x * x).collect::<Vec<_>>());
        assert!(map_in_order(&[] as &[u64], |&x| x).is_empty());
        assert_eq!(map_in_order(&[7_u64], |&x| x + 1), [8]);
    }
}
