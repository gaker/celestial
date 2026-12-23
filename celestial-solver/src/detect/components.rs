//! Connected-components labeling for the structure map.

/// A contiguous set of mask pixels, representing a candidate star region.
///
/// Produced by [`find_connected_components`]. The bounding box is inclusive; `pixels`
/// lists every `(x, y)` coordinate inside the component.
pub(super) struct StarRegion {
    /// Minimum x coordinate in the region.
    pub(super) x_min: usize,
    /// Minimum y coordinate in the region.
    pub(super) y_min: usize,
    /// Maximum x coordinate (inclusive).
    pub(super) x_max: usize,
    /// Maximum y coordinate (inclusive).
    pub(super) y_max: usize,
    /// All `(x, y)` pixels in the region.
    pub(super) pixels: Vec<(usize, usize)>,
}

/// Labels connected components in a binary mask and filters by size / coverage.
///
/// Uses 4-connectivity with union-find. Returns only regions whose pixel count falls
/// in `[min_size, max_size]`, whose pixel count ÷ bounding-box area ≥ `min_coverage`,
/// and whose bounding box has at least `border_margin` pixels between it and every image
/// edge. A margin of 0 keeps regions that touch an edge.
pub(super) fn find_connected_components(
    mask: &[u8],
    width: usize,
    height: usize,
    min_size: usize,
    max_size: usize,
    min_coverage: f64,
    border_margin: usize,
) -> Vec<StarRegion> {
    let labelled = label_pixels(mask, width, height);
    let limits = RegionLimits {
        min_size,
        max_size,
        min_coverage,
        border_margin,
    };
    collect_regions(&labelled, width, height, &limits)
}

// The set pixels of a mask in row-major order, each with its root label.
struct Labelled {
    pixels: Vec<(u32, u32, u32)>,
    // One more than the largest label.
    labels: usize,
}

fn label_pixels(mask: &[u8], width: usize, height: usize) -> Labelled {
    let mut above = vec![0_u32; width];
    let mut here = vec![0_u32; width];
    let mut forest = Forest::new();
    let mut pixels = Vec::new();
    for (y, row) in mask.chunks(width).take(height).enumerate() {
        for x in set_pixels(row) {
            let label = label_pixel(&above, &here, &mut forest, x);
            here[x] = label;
            pixels.push((x as u32, y as u32, label));
        }
        std::mem::swap(&mut above, &mut here);
        here.fill(0);
    }
    for (_, _, label) in pixels.iter_mut() {
        *label = forest.find(*label);
    }
    Labelled {
        pixels,
        labels: forest.parent.len(),
    }
}

// The indices of the set pixels of a row. Most of a mask is 0, so it skips whole blocks.
fn set_pixels(row: &[u8]) -> impl Iterator<Item = usize> + '_ {
    const BLOCK: usize = 32;
    row.chunks(BLOCK)
        .enumerate()
        .filter(|(_, block)| block.iter().fold(0, |any, &v| any | v) != 0)
        .flat_map(|(i, block)| {
            (0..block.len())
                .filter(|&x| block[x] != 0)
                .map(move |x| i * BLOCK + x)
        })
}

// The label for the set pixel `x` of a row from its labelled neighbours in that row and
// the one above: a new label when it has none, else the root of the first. Neighbours
// with different roots are joined.
fn label_pixel(above: &[u32], here: &[u32], forest: &mut Forest, x: usize) -> u32 {
    let label = |row: &[u32], x: Option<usize>| x.and_then(|x| row.get(x)).map_or(0, |&l| l);
    let west = label(here, x.checked_sub(1));
    let north = above[x];
    let north_west = label(above, x.checked_sub(1));
    let north_east = label(above, Some(x + 1));
    let Some(first) = [west, north, north_west, north_east]
        .into_iter()
        .find(|&l| l > 0)
    else {
        return forest.add();
    };
    let root = forest.find(first);
    // Neighbours that touch each other are joined already. Only the north-east one can
    // touch none of the others, when the north one is not set.
    if north == 0 && north_east > 0 {
        forest.union(first, north_east);
    }
    root
}

// Union-find over labels by rank. Label 0 is the background.
struct Forest {
    parent: Vec<u32>,
    rank: Vec<u8>,
}

impl Forest {
    fn new() -> Self {
        Self {
            parent: vec![0],
            rank: vec![0],
        }
    }

    // A new label that is its own root.
    fn add(&mut self) -> u32 {
        let label = self.parent.len() as u32;
        self.parent.push(label);
        self.rank.push(0);
        label
    }

    fn find(&self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            x = self.parent[x as usize];
        }
        x
    }

    fn union(&mut self, a: u32, b: u32) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra == rb {
            return;
        }
        if self.rank[ra as usize] < self.rank[rb as usize] {
            self.parent[ra as usize] = rb;
        } else if self.rank[ra as usize] > self.rank[rb as usize] {
            self.parent[rb as usize] = ra;
        } else {
            self.parent[rb as usize] = ra;
            self.rank[ra as usize] += 1;
        }
    }
}

// The size and the bounding box of a region.
#[derive(Clone, Copy)]
struct Extent {
    count: usize,
    x_min: usize,
    y_min: usize,
    x_max: usize,
    y_max: usize,
}

impl Extent {
    const EMPTY: Self = Self {
        count: 0,
        x_min: usize::MAX,
        y_min: usize::MAX,
        x_max: 0,
        y_max: 0,
    };

    fn include(&mut self, x: usize, y: usize) {
        self.count += 1;
        self.x_min = self.x_min.min(x);
        self.x_max = self.x_max.max(x);
        self.y_min = self.y_min.min(y);
        self.y_max = self.y_max.max(y);
    }

    fn region(&self) -> StarRegion {
        StarRegion {
            x_min: self.x_min,
            y_min: self.y_min,
            x_max: self.x_max,
            y_max: self.y_max,
            pixels: Vec::with_capacity(self.count),
        }
    }
}

struct RegionLimits {
    min_size: usize,
    max_size: usize,
    min_coverage: f64,
    border_margin: usize,
}

// Why `collect_regions` drops a region, in the order it checks.
#[derive(Clone, Copy)]
enum Rejection {
    Size,
    Border,
    Elongated,
    Coverage,
}

// The regions that pass the limits, in label order. That order depends only on the mask,
// so it is the same on every call.
fn collect_regions(
    labelled: &Labelled,
    width: usize,
    height: usize,
    limits: &RegionLimits,
) -> Vec<StarRegion> {
    let mut extents = vec![Extent::EMPTY; labelled.labels];
    for &(x, y, label) in &labelled.pixels {
        extents[label as usize].include(x as usize, y as usize);
    }

    let mut total = 0;
    let mut rejected = [0_usize; 4];
    let mut result = Vec::new();
    // Where the region of each label is in `result`.
    let mut places = vec![None; labelled.labels];
    for (extent, place) in extents.iter().zip(&mut places) {
        if extent.count == 0 {
            continue;
        }
        total += 1;
        match rejection(extent, width, height, limits) {
            None => {
                *place = Some(result.len());
                result.push(extent.region());
            }
            Some(why) => rejected[why as usize] += 1,
        }
    }
    for &(x, y, label) in &labelled.pixels {
        if let Some(place) = places[label as usize] {
            result[place].pixels.push((x as usize, y as usize));
        }
    }

    let [rej_size, rej_border, rej_bbox, rej_coverage] = rejected;
    log::debug!("[components] total={total} rej_size={rej_size} rej_border={rej_border} rej_bbox={rej_bbox} rej_coverage={rej_coverage} passed={}", result.len());
    result
}

fn rejection(r: &Extent, width: usize, height: usize, limits: &RegionLimits) -> Option<Rejection> {
    let count = r.count;
    if count < limits.min_size || count > limits.max_size {
        return Some(Rejection::Size);
    }
    if near_border(r, width, height, limits.border_margin) {
        return Some(Rejection::Border);
    }
    let bbox_w = r.x_max - r.x_min + 1;
    let bbox_h = r.y_max - r.y_min + 1;
    let area = bbox_w * bbox_h;
    if area > 0 {
        let aspect = bbox_w.max(bbox_h) as f64 / bbox_w.min(bbox_h).max(1) as f64;
        if aspect > 4.0 && count > 8 {
            return Some(Rejection::Elongated);
        }
        let cov = count as f64 / area as f64;
        if count > 8 && cov < limits.min_coverage {
            return Some(Rejection::Coverage);
        }
    }
    None
}

// A region within `margin` pixels of an edge has a truncated PSF and a biased centroid.
fn near_border(r: &Extent, width: usize, height: usize, margin: usize) -> bool {
    r.x_min < margin
        || r.y_min < margin
        || r.x_max.saturating_add(margin) >= width
        || r.y_max.saturating_add(margin) >= height
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mask_with_blob(w: usize, h: usize, cx: usize, cy: usize, r: usize) -> Vec<u8> {
        let mut mask = vec![0_u8; w * h];
        let r_sq = (r * r) as i64;
        for y in 0..h {
            for x in 0..w {
                let dx = x as i64 - cx as i64;
                let dy = y as i64 - cy as i64;
                if dx * dx + dy * dy <= r_sq {
                    mask[y * w + x] = 1;
                }
            }
        }
        mask
    }

    #[test]
    fn single_blob_detected() {
        let w = 64;
        let h = 64;
        let mask = mask_with_blob(w, h, 32, 32, 4);
        let regions = find_connected_components(&mask, w, h, 5, 2000, 0.5, 5);

        assert_eq!(regions.len(), 1);
        assert!(regions[0].pixels.len() >= 5);
    }

    #[test]
    fn rejects_border_blob() {
        let w = 64;
        let h = 64;
        let mask = mask_with_blob(w, h, 0, 0, 4);
        let regions = find_connected_components(&mask, w, h, 5, 2000, 0.5, 5);

        assert!(regions.is_empty(), "border blob should be rejected");
    }

    // Blob of radius 2 at x = 7 has x_min = 5: kept with margin 5, dropped with margin 6.
    #[test]
    fn border_margin_is_measured_from_the_bounding_box() {
        let (w, h) = (64, 64);
        let mask = mask_with_blob(w, h, 7, 32, 2);
        assert_eq!(
            find_connected_components(&mask, w, h, 5, 2000, 0.5, 5).len(),
            1
        );
        assert_eq!(
            find_connected_components(&mask, w, h, 5, 2000, 0.5, 6).len(),
            0
        );
        let mask = mask_with_blob(w, h, 56, 32, 2);
        assert_eq!(
            find_connected_components(&mask, w, h, 5, 2000, 0.5, 5).len(),
            1
        );
        assert_eq!(
            find_connected_components(&mask, w, h, 5, 2000, 0.5, 6).len(),
            0
        );
    }

    #[test]
    fn margin_zero_keeps_a_region_touching_an_edge() {
        let (w, h) = (64, 64);
        let mask = mask_with_blob(w, h, 2, 32, 2);
        assert_eq!(
            find_connected_components(&mask, w, h, 5, 2000, 0.5, 0).len(),
            1
        );
        let mask = mask_with_blob(w, h, 3, 32, 2);
        assert_eq!(
            find_connected_components(&mask, w, h, 5, 2000, 0.5, 0).len(),
            1
        );
    }

    #[test]
    fn rejects_tiny_blob() {
        let w = 64;
        let h = 64;
        let mut mask = vec![0_u8; w * h];
        mask[32 * w + 32] = 1;
        mask[32 * w + 33] = 1;
        let regions = find_connected_components(&mask, w, h, 5, 2000, 0.5, 5);

        assert!(regions.is_empty(), "2-pixel blob should be rejected");
    }

    #[test]
    fn rejects_huge_blob() {
        let w = 128;
        let h = 128;
        let mask = mask_with_blob(w, h, 64, 64, 30);
        let count: usize = mask.iter().map(|&v| v as usize).sum();
        let regions = find_connected_components(&mask, w, h, 5, 100, 0.5, 5);

        assert!(
            regions.is_empty(),
            "blob with {count} pixels should exceed max_size=100"
        );
    }

    #[test]
    fn two_separate_blobs() {
        let w = 128;
        let h = 128;
        let mut mask = mask_with_blob(w, h, 30, 30, 4);
        let mask2 = mask_with_blob(w, h, 90, 90, 4);
        for i in 0..mask.len() {
            mask[i] |= mask2[i];
        }
        let regions = find_connected_components(&mask, w, h, 5, 2000, 0.5, 5);

        assert_eq!(regions.len(), 2, "should find 2 separate blobs");
    }

    // Pixels that only touch at a corner, and arms that meet in a later row, are one region.
    #[test]
    fn regions_are_the_pixels_that_touch() {
        let rows = [
            "#...#...........................................#",
            ".#.#....#..#....................................#",
            "..#.....#..#...................................#.",
            "........#..#....................................#",
            "#.......####.....................................",
        ];
        let width = rows[0].len();
        let mask: Vec<u8> = rows.concat().bytes().map(|c| u8::from(c == b'#')).collect();
        let regions = find_connected_components(&mask, width, rows.len(), 1, 100, 0.0, 0);
        let boxes: Vec<_> = regions
            .iter()
            .map(|r| (r.x_min, r.y_min, r.x_max, r.y_max, r.pixels.len()))
            .collect();
        assert_eq!(
            boxes,
            [
                (0, 0, 4, 2, 5),
                (47, 0, 48, 3, 4),
                (8, 1, 11, 4, 10),
                (0, 4, 0, 4, 1)
            ]
        );
    }

    #[test]
    fn empty_mask_gives_no_regions() {
        let w = 64;
        let h = 64;
        let mask = vec![0_u8; w * h];
        let regions = find_connected_components(&mask, w, h, 5, 2000, 0.5, 5);
        assert!(regions.is_empty());
    }

    type RegionKey = (usize, usize, usize, usize, Vec<(usize, usize)>);

    fn region_keys(regions: &[StarRegion]) -> Vec<RegionKey> {
        regions
            .iter()
            .map(|r| (r.x_min, r.y_min, r.x_max, r.y_max, r.pixels.clone()))
            .collect()
    }

    // 36 identical blobs on a 6 x 6 grid.
    fn blob_grid_mask() -> (Vec<u8>, usize, usize) {
        let (w, h) = (192, 192);
        let mut mask = vec![0_u8; w * h];
        for gy in 0..6 {
            for gx in 0..6 {
                let blob = mask_with_blob(w, h, 16 + 32 * gx, 16 + 32 * gy, 4);
                for (m, b) in mask.iter_mut().zip(&blob) {
                    *m |= b;
                }
            }
        }
        (mask, w, h)
    }

    #[test]
    fn region_order_is_identical_across_calls() {
        let (mask, w, h) = blob_grid_mask();
        let first = find_connected_components(&mask, w, h, 5, 2000, 0.5, 5);
        assert_eq!(first.len(), 36);
        for _ in 0..20 {
            let again = find_connected_components(&mask, w, h, 5, 2000, 0.5, 5);
            assert_eq!(region_keys(&again), region_keys(&first));
        }
    }

    #[test]
    fn rejects_elongated_streak() {
        let w = 128;
        let h = 128;
        let mut mask = vec![0_u8; w * h];
        for x in 20..80 {
            mask[64 * w + x] = 1;
        }
        let regions = find_connected_components(&mask, w, h, 5, 2000, 0.785, 5);
        assert!(
            regions.is_empty(),
            "1px-tall streak should fail coverage filter"
        );
    }
}
