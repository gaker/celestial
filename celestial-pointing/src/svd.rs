use crate::error::{Error, Result};

// A one-sided (Hestenes) Jacobi rotation is applied to a column pair when
// their dot product exceeds this fraction of the product of their norms.
const ORTHOGONALITY: f64 = f64::EPSILON;
// Rounding in a dot product of m terms grows like sqrt(m) epsilon, so the
// sweeps can cycle on cosines just above ORTHOGONALITY. After MAX_SWEEPS, a
// sweep whose largest rotated cosine is within sqrt(m) ORTHOGONALITY counts
// as converged.
const MAX_SWEEPS: usize = 60;

// Thin singular value decomposition A = U diag(s) V^T of an m x n matrix with
// m >= n. `u` holds n columns of length m, `v` holds n columns of length n,
// and `s` is in descending order. A column of `u` whose singular value is zero
// is all zeros.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Svd {
    pub(crate) u: Vec<Vec<f64>>,
    pub(crate) s: Vec<f64>,
    pub(crate) v: Vec<Vec<f64>>,
}

// `columns` is the matrix stored column by column.
pub(crate) fn svd(columns: &[Vec<f64>]) -> Result<Svd> {
    let rows = columns.first().map_or(0, Vec::len);
    check_shape(columns, rows)?;
    let n = columns.len();
    let mut u = columns.to_vec();
    let mut v: Vec<Vec<f64>> = (0..n)
        .map(|j| (0..n).map(|i| if i == j { 1.0 } else { 0.0 }).collect())
        .collect();
    let rounding = ORTHOGONALITY * libm::sqrt(rows as f64);
    let mut norms: Vec<f64> = u.iter().map(|column| dot(column, column)).collect();
    let mut sweeps = 0;
    loop {
        let largest = sweep(&mut u, &mut v, &mut norms);
        if largest == 0.0 {
            break;
        }
        sweeps += 1;
        if sweeps == MAX_SWEEPS {
            if largest <= rounding {
                break;
            }
            return Err(Error::SvdNoConvergence { sweeps });
        }
    }
    Ok(sorted(u, v, &norms))
}

fn check_shape(columns: &[Vec<f64>], rows: usize) -> Result<()> {
    if columns.iter().any(|c| c.len() != rows) {
        return Err(Error::SvdShape("columns differ in length".into()));
    }
    if rows < columns.len() {
        return Err(Error::SvdShape(format!(
            "{rows} rows is fewer than {} columns",
            columns.len()
        )));
    }
    if columns.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::NotFinite {
            quantity: "SVD input".into(),
        });
    }
    Ok(())
}

// One pass over every column pair. Returns the largest cosine between a
// rotated pair, or zero when no pair was rotated. `norms` holds each
// column's dot product with itself, and is updated when a pair is rotated.
fn sweep(u: &mut [Vec<f64>], v: &mut [Vec<f64>], norms: &mut [f64]) -> f64 {
    let mut largest: f64 = 0.0;
    for p in 0..u.len() {
        let mut known = Known::default();
        for q in p + 1..u.len() {
            let gamma = match known.at(q) {
                Some(gamma) => gamma,
                None => {
                    known = Known::ahead(u, p, q);
                    known.values[0]
                }
            };
            let (alpha, beta) = (norms[p], norms[q]);
            if gamma == 0.0
                || libm::fabs(gamma) <= ORTHOGONALITY * libm::sqrt(alpha * beta)
                || negligible(alpha, beta)
            {
                continue;
            }
            largest = largest.max(libm::fabs(gamma) / libm::sqrt(alpha * beta));
            let zeta = (beta - alpha) / (2.0 * gamma);
            let t = libm::copysign(1.0, zeta) / (libm::fabs(zeta) + libm::sqrt(1.0 + zeta * zeta));
            let c = 1.0 / libm::sqrt(1.0 + t * t);
            let s = c * t;
            let rotated = rotate_measured(u, p, q, c, s);
            rotate(v, p, q, c, s);
            (norms[p], norms[q]) = (rotated.p, rotated.q);
            known = Known {
                first: q + 1,
                len: rotated.next.map_or(0, |_| 1),
                values: [rotated.next.unwrap_or(0.0); AHEAD],
            };
        }
    }
    largest
}

// How many dot products with column `p` one pass computes. Each is its own
// sequential sum, so the passes are no longer bound by one chain of adds.
const AHEAD: usize = 4;

// The dot products of column `p` with columns `first..first + len`, which
// stay valid until column `p` is rotated.
#[derive(Default)]
struct Known {
    first: usize,
    len: usize,
    values: [f64; AHEAD],
}

impl Known {
    // The dot products of column `p` with column `q` and up to AHEAD - 1
    // columns after it, each summed in the order `dot` sums.
    fn ahead(u: &[Vec<f64>], p: usize, q: usize) -> Self {
        let last = u.len() - 1;
        let others: [&[f64]; AHEAD] = std::array::from_fn(|k| u[(q + k).min(last)].as_slice());
        let mut values = [-0.0; AHEAD];
        for (i, x) in u[p].iter().enumerate() {
            for (sum, other) in values.iter_mut().zip(others) {
                *sum += x * other[i];
            }
        }
        Self {
            first: q,
            len: AHEAD.min(u.len() - q),
            values,
        }
    }

    fn at(&self, q: usize) -> Option<f64> {
        let offset = q.checked_sub(self.first)?;
        (offset < self.len).then(|| self.values[offset])
    }
}

// The squared norms of columns `p` and `q` after a rotation, and the dot
// product of the rotated column `p` with column `q + 1` when there is one.
struct Rotated {
    p: f64,
    q: f64,
    next: Option<f64>,
}

// Rotates columns `p` and `q` of `u` as `rotate` does, and sums the squares
// and the dot product of `Rotated` in the order `dot` sums them.
fn rotate_measured(u: &mut [Vec<f64>], p: usize, q: usize, c: f64, s: f64) -> Rotated {
    let (head, tail) = u.split_at_mut(q + 1);
    let (left, right) = head.split_at_mut(q);
    let (up, uq) = (&mut left[p], &mut right[0]);
    let mut sums = Rotated {
        p: -0.0,
        q: -0.0,
        next: None,
    };
    match tail.first() {
        Some(next) => {
            let mut dot = -0.0;
            for ((x, y), z) in up.iter_mut().zip(uq.iter_mut()).zip(next) {
                let (xp, yq) = (*x, *y);
                (*x, *y) = (c * xp - s * yq, s * xp + c * yq);
                (sums.p, sums.q, dot) = (sums.p + *x * *x, sums.q + *y * *y, dot + *x * z);
            }
            sums.next = Some(dot);
        }
        None => {
            for (x, y) in up.iter_mut().zip(uq.iter_mut()) {
                let (xp, yq) = (*x, *y);
                (*x, *y) = (c * xp - s * yq, s * xp + c * yq);
                (sums.p, sums.q) = (sums.p + *x * *x, sums.q + *y * *y);
            }
        }
    }
    sums
}

// True when the shorter of two columns is at most ORTHOGONALITY times the
// longer. A rotation would leave the longer column unchanged to rounding, and
// the shorter column holds a singular value below every truncation tolerance
// this crate uses (FITTOL is 1e-3, the automodel cutoffs at least 1e-15). On a
// rank-deficient matrix such a column is rounding noise whose cosine with the
// others stays near 1, so rotating it never brings the sweeps to convergence.
fn negligible(alpha: f64, beta: f64) -> bool {
    alpha.min(beta) <= ORTHOGONALITY * ORTHOGONALITY * alpha.max(beta)
}

fn rotate(columns: &mut [Vec<f64>], p: usize, q: usize, c: f64, s: f64) {
    let (left, right) = columns.split_at_mut(q);
    for (x, y) in left[p].iter_mut().zip(right[0].iter_mut()) {
        let (xp, yq) = (*x, *y);
        *x = c * xp - s * yq;
        *y = s * xp + c * yq;
    }
}

// Normalizes the rotated columns into U and orders everything by descending
// singular value. `norms` holds each column's dot product with itself.
fn sorted(u: Vec<Vec<f64>>, v: Vec<Vec<f64>>, norms: &[f64]) -> Svd {
    let mut parts: Vec<(f64, Vec<f64>, Vec<f64>)> = u
        .into_iter()
        .zip(v)
        .zip(norms)
        .map(|((column, v_column), &square)| {
            let norm = libm::sqrt(square);
            let unit = if norm == 0.0 {
                column
            } else {
                column.iter().map(|x| x / norm).collect()
            };
            (norm, unit, v_column)
        })
        .collect();
    parts.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut result = Svd {
        u: Vec::new(),
        s: Vec::new(),
        v: Vec::new(),
    };
    for (s, u, v) in parts {
        result.s.push(s);
        result.u.push(u);
        result.v.push(v);
    }
    result
}

// A sequential sum from -0.0, the order the SVD's fused loops also sum in.
pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).fold(-0.0, |sum, (x, y)| sum + x * y)
}

// Solves the 2x2 system m (x, y) = (a, b) by Cramer's rule. None when the
// determinant is zero or not finite.
pub(crate) fn cramer_2x2(m: [[f64; 2]; 2], (a, b): (f64, f64)) -> Option<(f64, f64)> {
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    if det == 0.0 || !det.is_finite() {
        return None;
    }
    Some((
        (m[1][1] * a - m[0][1] * b) / det,
        (m[0][0] * b - m[1][0] * a) / det,
    ))
}

impl Svd {
    // Reciprocals of the singular values above `fittol` times the largest,
    // zero for the rest.
    pub(crate) fn truncated_inverse(&self, fittol: f64) -> Vec<f64> {
        let largest = self.s.first().copied().unwrap_or(0.0);
        self.s
            .iter()
            .map(|&s| if s > fittol * largest { 1.0 / s } else { 0.0 })
            .collect()
    }

    // The minimum-norm least-squares solution of A x = r over the kept
    // singular values.
    pub(crate) fn solve(&self, r: &[f64], inverse: &[f64]) -> Vec<f64> {
        let n = self.v.len();
        let weights: Vec<f64> = self
            .u
            .iter()
            .zip(inverse)
            .map(|(u, inv)| inv * dot(u, r))
            .collect();
        (0..n)
            .map(|i| self.v.iter().zip(&weights).map(|(v, w)| v[i] * w).sum())
            .collect()
    }

    // Diagonal of V diag(inverse^2) V^T.
    pub(crate) fn covariance_diagonal(&self, inverse: &[f64]) -> Vec<f64> {
        let n = self.v.len();
        (0..n)
            .map(|i| {
                self.v
                    .iter()
                    .zip(inverse)
                    .map(|(v, inv)| v[i] * (inv * inv) * v[i])
                    .sum()
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reconstruct(d: &Svd) -> Vec<Vec<f64>> {
        let n = d.v.len();
        let m = d.u.first().map_or(0, Vec::len);
        (0..n)
            .map(|j| {
                (0..m)
                    .map(|i| (0..n).map(|k| d.u[k][i] * d.s[k] * d.v[k][j]).sum())
                    .collect()
            })
            .collect()
    }

    #[test]
    fn orthogonal_columns_need_no_rotation() {
        let a = vec![vec![3.0, 0.0, 0.0], vec![0.0, 4.0, 0.0]];
        let d = svd(&a).unwrap();
        assert_eq!(d.s, [4.0, 3.0]);
        assert_eq!(d.u, [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0]]);
        assert_eq!(d.v, [[0.0, 1.0], [1.0, 0.0]]);
        assert_eq!(reconstruct(&d), a);
    }

    #[test]
    fn equal_singular_values_keep_their_columns() {
        let a = vec![vec![4.0, 0.0, 3.0], vec![0.0, 5.0, 0.0]];
        let d = svd(&a).unwrap();
        assert_eq!(d.s, [5.0, 5.0]);
        assert_eq!(d.u, [[0.8, 0.0, 0.6], [0.0, 1.0, 0.0]]);
        assert_eq!(d.v, [[1.0, 0.0], [0.0, 1.0]]);
        assert_eq!(reconstruct(&d), a);
    }

    // The second column is twice the first, so one rotation zeroes it.
    #[test]
    fn rank_deficient_matrix_has_an_exact_zero_singular_value() {
        let a = vec![vec![1.0, 2.0, 3.0], vec![2.0, 4.0, 6.0]];
        let d = svd(&a).unwrap();
        assert_eq!(d.s, [libm::sqrt(70.0), 0.0]);
        let root14 = libm::sqrt(14.0);
        assert_eq!(
            d.u,
            [[1.0 / root14, 2.0 / root14, 3.0 / root14], [0.0, 0.0, 0.0]]
        );
        let root5 = libm::sqrt(5.0);
        assert_eq!(
            d.v,
            [[1.0 / root5, 2.0 / root5], [2.0 / root5, -1.0 / root5]]
        );
        assert_eq!(reconstruct(&d), a);
        assert_eq!(d.truncated_inverse(1e-3), [1.0 / libm::sqrt(70.0), 0.0]);
    }

    #[test]
    fn truncated_solve_and_covariance() {
        let a = vec![vec![3.0, 0.0, 0.0], vec![0.0, 4.0, 0.0]];
        let d = svd(&a).unwrap();
        let inverse = d.truncated_inverse(1e-3);
        assert_eq!(inverse, [0.25, 1.0 / 3.0]);
        assert_eq!(d.solve(&[6.0, 8.0, 5.0], &inverse), [2.0, 2.0]);
        assert_eq!(d.covariance_diagonal(&inverse), [1.0 / 9.0, 0.0625]);
        assert_eq!(d.truncated_inverse(0.8), [0.25, 0.0]);
        assert_eq!(d.solve(&[6.0, 8.0, 5.0], &[0.25, 0.0]), [0.0, 2.0]);
    }

    // Rounding in the dot products keeps this pair's cosine near 3e-16, so
    // the sweeps never bring it below one machine epsilon.
    #[test]
    fn converges_when_rounding_keeps_the_cosine_above_epsilon() {
        let a = vec![vec![0.298, -0.124, -0.384], vec![0.062, 0.032, 0.183]];
        let d = svd(&a).unwrap();
        assert_eq!(d.s.len(), 2);
        assert!(d.s[0] > d.s[1] && d.s[1] > 0.0);
        let cosine = dot(&d.u[0], &d.u[1]);
        assert!(
            libm::fabs(cosine) <= ORTHOGONALITY * libm::sqrt(3.0),
            "{cosine}"
        );
    }

    // The Jacobian of IH, ID, NP and CH for two stars. IH, NP and CH have
    // no declaration rows, so their three columns span two dimensions and
    // the matrix has rank 3.
    #[test]
    fn converges_on_a_rank_deficient_jacobian() {
        let column = |bits: [u64; 4]| bits.map(f64::from_bits).to_vec();
        let a = vec![
            column([0xbfd43a1dc1a3beb3, 0xbfcd3b8f67e1311d, 0, 0]),
            column([
                0xbf9dd56662ecce54,
                0xbfa51528fb0d3855,
                0x3ff000000000586e,
                0x3ff000000000586e,
            ]),
            column([0x3fecd2aed9b2fb90, 0x3fed2f82f1735dca, 0, 0]),
            column([0x3fee8bbb01333e45, 0x3fee16305ab312f6, 0, 0]),
        ];
        let d = svd(&a).unwrap();
        assert_eq!(d.s.len(), 4);
        assert!(d.s[3] <= ORTHOGONALITY * d.s[0], "{:?}", d.s);
        assert_eq!(d.truncated_inverse(1e-10)[3], 0.0);
    }

    // The fused sums match `rotate` followed by `dot` bit for bit, for the
    // last column pair and one with a column after it. The columns hold
    // signed zeros and values of mixed scale.
    #[test]
    fn fused_sums_match_rotate_then_dot() {
        let columns: Vec<Vec<f64>> = (0..6)
            .map(|j| {
                (0..37)
                    .map(|i| match (i * 7 + j * 3) % 11 {
                        0 => -0.0,
                        k => libm::sin((i * 13 + j * 5) as f64) * libm::pow(10.0, (k as f64) - 5.0),
                    })
                    .collect()
            })
            .collect();
        let (c, s) = (0.8, 0.6);
        for (p, q) in [(1, 3), (2, 5)] {
            let mut fused = columns.clone();
            let rotated = rotate_measured(&mut fused, p, q, c, s);
            let mut plain = columns.clone();
            rotate(&mut plain, p, q, c, s);
            assert_eq!(fused, plain);
            assert_eq!(rotated.p.to_bits(), dot(&plain[p], &plain[p]).to_bits());
            assert_eq!(rotated.q.to_bits(), dot(&plain[q], &plain[q]).to_bits());
            let next = plain.get(q + 1).map(|next| dot(&plain[p], next).to_bits());
            assert_eq!(rotated.next.map(f64::to_bits), next);
        }
        for q in 1..6 {
            let known = Known::ahead(&columns, 0, q);
            assert_eq!(known.len, AHEAD.min(6 - q));
            for k in q..q + known.len {
                let expected = dot(&columns[0], &columns[k]).to_bits();
                assert_eq!(known.at(k).map(f64::to_bits), Some(expected));
            }
            assert_eq!(known.at(q + known.len), None);
            assert_eq!(known.at(q - 1), None);
        }
    }

    #[test]
    fn empty_matrix_has_no_singular_values() {
        let d = svd(&[]).unwrap();
        assert!(d.s.is_empty());
        assert!(d.truncated_inverse(1e-3).is_empty());
    }

    #[test]
    fn rejects_bad_shapes_and_non_finite_input() {
        assert!(matches!(
            svd(&[vec![1.0], vec![2.0]]),
            Err(Error::SvdShape(_))
        ));
        assert!(matches!(
            svd(&[vec![1.0, 2.0], vec![3.0]]),
            Err(Error::SvdShape(_))
        ));
        assert!(matches!(
            svd(&[vec![1.0, f64::NAN]]),
            Err(Error::NotFinite { .. })
        ));
    }
}
