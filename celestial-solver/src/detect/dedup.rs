use super::DetectedStar;
use std::collections::HashMap;

/// Drops detections that are within `min_spacing` pixels of a brighter detection.
///
/// Assumes the input is sorted by descending flux (as produced by
/// [`crate::detect::find_bright_stars`]). The brighter of two close detections is
/// kept; the fainter is discarded. Runs in place.
pub(super) fn deduplicate(stars: &mut Vec<DetectedStar>, min_spacing: f64) {
    let min_sq = min_spacing * min_spacing;
    // The kept stars by the square cell they are in. A cell is at least `min_spacing`
    // wide, so a star that is too close is in the same cell or one next to it.
    let cell_size = min_spacing.max(1.0);
    let mut kept: HashMap<(i64, i64), Vec<(f64, f64)>> = HashMap::new();

    stars.retain(|star| {
        let column = libm::floor(star.x / cell_size) as i64;
        let row = libm::floor(star.y / cell_size) as i64;
        let crowded = (row - 1..=row + 1)
            .flat_map(|r| (column - 1..=column + 1).map(move |c| (c, r)))
            .filter_map(|cell| kept.get(&cell))
            .flatten()
            .any(|&(x, y)| {
                let dx = star.x - x;
                let dy = star.y - y;
                dx * dx + dy * dy < min_sq
            });
        if !crowded {
            kept.entry((column, row))
                .or_default()
                .push((star.x, star.y));
        }
        !crowded
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn star(x: f64, y: f64, flux: f64) -> DetectedStar {
        DetectedStar {
            x,
            y,
            flux,
            snr: 100.0,
            saturated: false,
            saturated_count: 0,
            background: 0.0,
        }
    }

    #[test]
    fn keeps_isolated_stars() {
        let mut stars = vec![
            star(10.0, 10.0, 1000.0),
            star(50.0, 50.0, 800.0),
            star(90.0, 90.0, 600.0),
        ];
        deduplicate(&mut stars, 20.0);
        assert_eq!(stars.len(), 3);
    }

    #[test]
    fn removes_dimmer_duplicate() {
        let mut stars = vec![star(10.0, 10.0, 1000.0), star(15.0, 10.0, 500.0)];
        deduplicate(&mut stars, 20.0);
        assert_eq!(stars.len(), 1);
        assert_eq!(stars[0].flux, 1000.0);
    }

    #[test]
    fn keeps_brighter_of_pair() {
        let mut stars = vec![star(50.0, 50.0, 2000.0), star(55.0, 50.0, 3000.0)];
        stars.sort_by(|a, b| b.flux.partial_cmp(&a.flux).unwrap());
        deduplicate(&mut stars, 20.0);
        assert_eq!(stars.len(), 1);
        assert_eq!(stars[0].flux, 3000.0);
    }

    #[test]
    fn cluster_keeps_brightest() {
        let mut stars = vec![
            star(50.0, 50.0, 5000.0),
            star(52.0, 51.0, 4000.0),
            star(48.0, 49.0, 3000.0),
            star(51.0, 53.0, 2000.0),
        ];
        stars.sort_by(|a, b| b.flux.partial_cmp(&a.flux).unwrap());
        deduplicate(&mut stars, 20.0);
        assert_eq!(stars.len(), 1);
        assert_eq!(stars[0].flux, 5000.0);
    }

    #[test]
    fn respects_spacing_boundary() {
        let mut stars = vec![star(0.0, 0.0, 1000.0), star(20.0, 0.0, 800.0)];
        deduplicate(&mut stars, 20.0);
        assert_eq!(
            stars.len(),
            2,
            "stars exactly at min_spacing should both survive"
        );
    }

    #[test]
    fn keeps_the_stars_that_are_far_from_every_brighter_kept_star() {
        // Positions on both sides of 0, and spacings below and above a pixel.
        let field: Vec<DetectedStar> = (0..600_u32)
            .map(|i| {
                let x = (i * 7919 % 1009) as f64 / 10.0 - 20.0;
                let y = (i * 104_729 % 997) as f64 / 10.0 - 20.0;
                star(x, y, 1000.0 - i as f64)
            })
            .collect();
        for spacing in [0.0, 0.4, 3.0, 7.5, 40.0] {
            let mut expected: Vec<(f64, f64)> = Vec::new();
            for s in &field {
                let is_far = |&(x, y): &(f64, f64)| {
                    (s.x - x) * (s.x - x) + (s.y - y) * (s.y - y) >= spacing * spacing
                };
                if expected.iter().all(is_far) {
                    expected.push((s.x, s.y));
                }
            }
            let mut stars = field.clone();
            deduplicate(&mut stars, spacing);
            let kept: Vec<(f64, f64)> = stars.iter().map(|s| (s.x, s.y)).collect();
            assert_eq!(kept, expected, "spacing {spacing}");
        }
    }

    #[test]
    fn empty_input() {
        let mut stars: Vec<DetectedStar> = vec![];
        deduplicate(&mut stars, 20.0);
        assert!(stars.is_empty());
    }
}
