use super::Pixel;
use std::cmp::Ordering;
use std::ops::{Add, Mul};

// Median of `buf`, which is reordered. `None` when `buf` is empty. Callers pass finite
// values only, for which `partial_cmp` is a total order, so the `Equal` fallback is never
// taken. For an even count the median is the mean of the two middle values.
pub(crate) fn median_in_place<T>(buf: &mut [T]) -> Option<T>
where
    T: Copy + PartialOrd + Add<Output = T> + Mul<Output = T> + From<f32>,
{
    let n = buf.len();
    if n == 0 {
        return None;
    }
    let mid = n / 2;
    let (lower, &mut hi, _) =
        buf.select_nth_unstable_by(mid, |a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
    if n % 2 == 1 {
        return Some(hi);
    }
    let lo = lower
        .iter()
        .copied()
        .reduce(|a, b| if b > a { b } else { a })?;
    Some((lo + hi) * T::from(0.5))
}

// Median of finite pixels, as `median_in_place` gives for their values in f64. It orders
// the pixels in their own type, which is smaller, and reorders `buf`.
pub(super) fn pixel_median<T: Pixel>(buf: &mut [T]) -> Option<f64> {
    let n = buf.len();
    if n == 0 {
        return None;
    }
    // The ranks of the two middle pixels, which are one pixel for an odd count.
    let (first, last) = ((n - 1) / 2, n / 2);
    if let Some(Bracket { lo, hi, below }) = bracket(buf, first) {
        if last < below + count(buf, |v| v == lo) {
            return Some(middle(lo, lo, first == last));
        }
        // The pixel of rank `last` is the next one, so it is at most `hi`.
        let near = move_to_front(buf, |v| (v >= lo) & (v <= hi));
        return Some(mean_of_ranks(near, first - below, last - below));
    }
    Some(mean_of_ranks(buf, first, last))
}

// The pixel of some rank is at least `lo` and below `hi`. Both are pixels, and `below`
// pixels are below `lo`.
struct Bracket<T> {
    lo: T,
    hi: T,
    below: usize,
}

// Finds two pixels close to each other in value that have the pixel of this rank between
// them. Vector instructions count pixels much faster than they can be put in order, so it
// counts the pixels below some of them. Nothing for few pixels, and for a rank outside of
// the ones it looks at.
fn bracket<T: Pixel>(buf: &[T], rank: usize) -> Option<Bracket<T>> {
    const SAMPLE: usize = 127;
    if buf.len() < 8 * SAMPLE {
        return None;
    }
    let step = buf.len() / SAMPLE;
    let mut sample: [T; SAMPLE] = std::array::from_fn(|i| buf[i * step]);
    sample.sort_unstable_by(order);
    let mut below = 0;
    let at = sample.partition_point(|&v| {
        let count = count(buf, |other| other < v);
        if count <= rank {
            below = count;
        }
        count <= rank
    });
    Some(Bracket {
        lo: *sample.get(at.checked_sub(1)?)?,
        hi: *sample.get(at)?,
        below,
    })
}

fn count<T: Pixel>(pixels: &[T], is_counted: impl Fn(T) -> bool) -> usize {
    // Counts of 32 bits fit more pixels in a vector instruction.
    pixels
        .chunks(1 << 30)
        .map(|part| part.iter().map(|&v| u32::from(is_counted(v))).sum::<u32>() as usize)
        .sum()
}

// Moves the pixels that `is_wanted` to the front, and returns them. It swaps every pixel,
// because a branch that is hard to predict costs more than a swap.
fn move_to_front<T: Pixel>(buf: &mut [T], is_wanted: impl Fn(T) -> bool) -> &mut [T] {
    let mut wanted = 0;
    for i in 0..buf.len() {
        buf.swap(i, wanted);
        wanted += usize::from(is_wanted(buf[wanted]));
    }
    &mut buf[..wanted]
}

// The mean of the pixels that would be at `first` and `last` if `buf` were sorted. `first`
// is `last` or the rank before it.
fn mean_of_ranks<T: Pixel>(buf: &mut [T], first: usize, last: usize) -> f64 {
    let (lower, &mut hi, _) = buf.select_nth_unstable_by(last, order);
    let lo = if first == last {
        hi
    } else {
        lower
            .iter()
            .copied()
            .fold(lower[0], |a, b| if b > a { b } else { a })
    };
    middle(lo, hi, first == last)
}

// The median from the two middle pixels, which are one pixel when `is_odd`.
fn middle<T: Pixel>(lo: T, hi: T, is_odd: bool) -> f64 {
    if is_odd {
        hi.to_f64()
    } else {
        (lo.to_f64() + hi.to_f64()) * 0.5
    }
}

fn order<T: PartialOrd>(a: &T, b: &T) -> Ordering {
    a.partial_cmp(b).unwrap_or(Ordering::Equal)
}

// Median absolute deviation of `data` about `median`. 0 for empty `data`.
pub(super) fn mad(data: &[f64], median: f64) -> f64 {
    let mut deviations: Vec<f64> = data.iter().map(|&v| libm::fabs(v - median)).collect();
    median_in_place(&mut deviations).unwrap_or(0.0)
}

// Sample standard deviation (n - 1 denominator). 0 for fewer than 2 values.
pub(super) fn stddev(data: &[f64]) -> f64 {
    let n = data.len() as f64;
    if n < 2.0 {
        return 0.0;
    }
    let mean = data.iter().sum::<f64>() / n;
    let var = data.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.0);
    libm::sqrt(var)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn median_of_odd_count() {
        assert_eq!(median_in_place(&mut [5.0_f64, 1.0, 3.0]), Some(3.0));
    }

    #[test]
    fn median_of_even_count() {
        assert_eq!(median_in_place(&mut [4.0_f64, 1.0, 3.0, 2.0]), Some(2.5));
        assert_eq!(median_in_place(&mut [4.0_f32, 1.0, 3.0, 2.0]), Some(2.5));
    }

    #[test]
    fn mad_and_stddev() {
        assert_eq!(mad(&[1.0, 2.0, 4.0], 2.0), 1.0);
        assert_eq!(mad(&[], 2.0), 0.0);
        assert_eq!(stddev(&[1.0, 3.0]), libm::sqrt(2.0));
        assert_eq!(stddev(&[1.0]), 0.0);
    }

    #[test]
    fn median_of_empty_is_none() {
        assert_eq!(median_in_place::<f64>(&mut []), None);
    }

    // The sum of two such pixels is infinite.
    #[test]
    fn pixel_median_of_one_huge_pixel_is_that_pixel() {
        assert_eq!(pixel_median(&mut [1.2e308_f64]), Some(1.2e308));
    }

    #[test]
    fn pixel_median_matches_median_in_place() {
        // Sorted, many equal, scattered, and lopsided values. The counts are on both sides of
        // the one from which it counts pixels first.
        let kinds: [fn(usize) -> f32; 4] = [
            |i| i as f32,
            |i| (i % 3) as f32,
            |i| (i * 40_503 % 65_521) as f32,
            |i| {
                if i % 129 < 70 {
                    9.0
                } else {
                    (i * 7 % 5) as f32
                }
            },
        ];
        for kind in kinds {
            for count in [0, 1, 2, 15, 1015, 1016, 1017, 4096, 5001] {
                let mut pixels: Vec<f32> = (0..count).map(kind).collect();
                let mut values: Vec<f64> = pixels.iter().map(|&v| v as f64).collect();
                assert_eq!(pixel_median(&mut pixels), median_in_place(&mut values));
            }
        }
    }
}
