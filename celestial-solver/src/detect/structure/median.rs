// 3x3 median filter, with the neighbourhood clipped to the image at its edges.

// Writes the median of the neighbourhood of each pixel of `here` to `out`. `above` and
// `below` are the rows next to it, where the image has them. `sorted` has three rows to
// work in.
pub(super) fn median_row(
    above: Option<&[f32]>,
    here: &[f32],
    below: Option<&[f32]>,
    sorted: &mut [Vec<f32>; 3],
    out: &mut [f32],
) {
    let w = here.len();
    let (Some(a), Some(c), true) = (above, below, w >= 3) else {
        for (x, cell) in out.iter_mut().enumerate() {
            *cell = edge_median([above, Some(here), below], x);
        }
        return;
    };
    out[0] = edge_median([above, Some(here), below], 0);
    out[w - 1] = edge_median([above, Some(here), below], w - 1);
    // Each column of three belongs to the neighbourhoods of three pixels, so sort it once.
    let [low, mid, high] = sorted;
    for ((((lo, mi), hi), (&a, &c)), &b) in low
        .iter_mut()
        .zip(mid.iter_mut())
        .zip(high.iter_mut())
        .zip(a.iter().zip(c))
        .zip(here)
    {
        (*lo, *mi, *hi) = sort3(a, b, c);
    }
    // Slices of one length let the compiler drop the bounds checks and compute several
    // pixels at once.
    let n = w - 2;
    let out = &mut out[1..][..n];
    let (l0, l1, l2) = (&low[..n], &low[1..][..n], &low[2..][..n]);
    let (m0, m1, m2) = (&mid[..n], &mid[1..][..n], &mid[2..][..n]);
    let (h0, h1, h2) = (&high[..n], &high[1..][..n], &high[2..][..n]);
    for x in 0..n {
        out[x] = median_of_sorted(
            [l0[x], l1[x], l2[x]],
            [m0[x], m1[x], m2[x]],
            [h0[x], h1[x], h2[x]],
        );
    }
}

// The median of nine finite values in three sorted columns, from the smallest, the middle,
// and the largest value of each column. It is the median of the largest of the smallest
// values, the median of the middle ones, and the smallest of the largest. It has no
// branches, so a loop over it can use vector instructions.
#[inline(always)]
fn median_of_sorted(low: [f32; 3], mid: [f32; 3], high: [f32; 3]) -> f32 {
    median3(
        larger(larger(low[0], low[1]), low[2]),
        median3(mid[0], mid[1], mid[2]),
        smaller(smaller(high[0], high[1]), high[2]),
    )
}

#[inline(always)]
fn sort3(a: f32, b: f32, c: f32) -> (f32, f32, f32) {
    let (lo, hi) = (smaller(a, b), larger(a, b));
    let (mid, max) = (smaller(hi, c), larger(hi, c));
    (smaller(lo, mid), larger(lo, mid), max)
}

#[inline(always)]
fn median3(a: f32, b: f32, c: f32) -> f32 {
    larger(smaller(a, b), smaller(larger(a, b), c))
}

// Unlike `f32::min` and `f32::max`, these don't handle NaN, so each is one instruction.
#[inline(always)]
fn smaller(a: f32, b: f32) -> f32 {
    if a < b {
        a
    } else {
        b
    }
}

#[inline(always)]
fn larger(a: f32, b: f32) -> f32 {
    if a > b {
        a
    } else {
        b
    }
}

fn edge_median(rows: [Option<&[f32]>; 3], x: usize) -> f32 {
    let mut buf = [0.0_f32; 9];
    let mut n = 0;
    for row in rows.into_iter().flatten() {
        for &v in &row[x.saturating_sub(1)..(x + 2).min(row.len())] {
            buf[n] = v;
            n += 1;
        }
    }
    buf[..n].sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    buf[n / 2]
}

#[cfg(test)]
mod tests {
    use super::*;

    fn median9_network(p: [f32; 9]) -> f32 {
        let [a, b, c] = [0, 3, 6].map(|i| sort3(p[i], p[i + 1], p[i + 2]));
        median_of_sorted([a.0, b.0, c.0], [a.1, b.1, c.1], [a.2, b.2, c.2])
    }

    #[test]
    fn median9_network_matches_sort_on_all_permutations() {
        fn permute(v: &mut [f32], k: usize, out: &mut Vec<[f32; 9]>) {
            if k == v.len() {
                let mut arr = [0.0_f32; 9];
                arr.copy_from_slice(v);
                out.push(arr);
                return;
            }
            for i in k..v.len() {
                v.swap(k, i);
                permute(v, k + 1, out);
                v.swap(k, i);
            }
        }
        let mut v = [1.0_f32, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0];
        let mut perms = Vec::new();
        permute(&mut v, 0, &mut perms);
        assert_eq!(perms.len(), 362880);
        for p in perms {
            let got = median9_network(p);
            assert_eq!(got, 5.0, "permutation {p:?} produced {got}");
        }
    }

    #[test]
    fn median9_network_matches_sort_on_duplicates() {
        let cases: &[([f32; 9], f32)] = &[
            ([1.0; 9], 1.0),
            ([1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0], 2.0),
            ([0.0, 0.0, 0.0, 0.0, 5.0, 9.0, 9.0, 9.0, 9.0], 5.0),
            ([-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0], 1.0),
        ];
        for &(p, want) in cases {
            let got = median9_network(p);
            assert_eq!(got, want, "input {p:?} expected {want}, got {got}");
        }
    }

    #[test]
    fn median_row_matches_sort() {
        let w = 17;
        let row =
            |k: usize| -> Vec<f32> { (0..w).map(|i| ((i + k * w) * 37 % 101) as f32).collect() };
        let rows = [row(0), row(1), row(2)];
        let [above, here, below] = [0, 1, 2].map(|k| Some(rows[k].as_slice()));
        for (above, below) in [(above, below), (None, below), (above, None), (None, None)] {
            let mut out = vec![0.0; w];
            let mut sorted = std::array::from_fn(|_| vec![0.0; w]);
            median_row(above, &rows[1], below, &mut sorted, &mut out);
            let naive: Vec<f32> = (0..w)
                .map(|x| edge_median([above, here, below], x))
                .collect();
            assert_eq!(out, naive);
        }
    }
}
