use crate::core::errors::{ImageError, Result};
use rayon::prelude::*;
use wide::{f32x8, u32x8};

// Shift-and-add search for sources that move across a cube of registered frames.
//
// The caller supplies whole-pixel offsets, so any motion model works. Tracks
// are summed in two levels. Every group of similar tracks shares one coarse
// sum per time segment, and each track then adds those segment sums at its own
// offsets. The score of a track is signal / sqrt(weight), so it does not depend
// on the units of the images. A track without any weight has score 0.
//
// Pixels outside the frame count as zero signal and zero weight. The whole cube
// is checked before the search, whatever the region and tile size.

const ROW_BLOCK: usize = 4;
const FINE_BLOCK: usize = 16;
const GROUP_BATCH: usize = 16;
const LANES: usize = 32;
const HIST_BINS: usize = 2000;
const HIST_PER_UNIT: f32 = 20.0;
const HIST_TRACK_STEP: usize = 16;
const HIST_PIXEL_STEP: usize = 7;
const MAD_TO_SIGMA: f64 = 1.4826;
const MAX_OFFSET: usize = 1 << 20;
const CHECK_BLOCK: usize = 1 << 16;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Offset {
    pub x: i32,
    pub y: i32,
}

pub struct Cube<'a> {
    pub signal: &'a [f32],
    pub weight: &'a [f32],
    pub frames: usize,
    pub height: usize,
    pub width: usize,
}

// `frame_offsets` has one entry per frame, measured from the segment's own
// `segment_offsets` entry. Both are positions of the source relative to where
// it is at the reference time.
#[derive(Clone, Debug)]
pub struct TrackGroup {
    pub segment_offsets: Vec<Offset>,
    pub frame_offsets: Vec<Offset>,
    pub tracks: Vec<Vec<Offset>>,
}

pub struct TrackPlan {
    // Segment number of each frame.
    pub segments: Vec<usize>,
    pub segment_count: usize,
    pub groups: Vec<TrackGroup>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Region {
    pub x: usize,
    pub y: usize,
    pub width: usize,
    pub height: usize,
}

#[derive(Clone, Debug)]
pub struct TileResult {
    pub x: usize,
    pub y: usize,
    // Tiles at the right and bottom of the region can be smaller.
    pub width: usize,
    pub height: usize,
    // Row by row, the highest score at each start pixel and the track that
    // reached it. Tracks are numbered in plan order, and the first of equal
    // scores wins. A pixel where no score is above zero keeps score 0 and
    // track 0.
    pub score: Vec<f32>,
    pub track: Vec<u32>,
    // Robust standard deviation of the scores, estimated from the median
    // absolute score of every seventh pixel and every sixteenth track, in steps
    // of 0.05. Pixels without weight are left out. None if that leaves no
    // samples, for example when every sampled track misses the frame.
    pub scatter: Option<f64>,
}

pub fn search(
    cube: &Cube,
    plan: &TrackPlan,
    region: Region,
    tile: usize,
) -> Result<Vec<TileResult>> {
    let layout = Layout::new(cube, plan, region, tile)?;
    check_samples(cube)?;
    let mut starts = Vec::new();
    for y in (region.y..region.y + region.height).step_by(tile) {
        for x in (region.x..region.x + region.width).step_by(tile) {
            starts.push((x, y));
        }
    }
    Ok(starts
        .into_par_iter()
        .with_max_len(1)
        .map_init(
            || Workspace::new(&layout),
            |work, (x, y)| run_tile(cube, plan, &layout, work, x, y),
        )
        .collect())
}

struct Layout {
    region: Region,
    tile: usize,
    // Largest distance between a track's segment offset and its group's.
    pad: usize,
    // Largest distance from the start pixel to any pixel a group reads.
    margin: usize,
    window: usize,
    source: usize,
    frames_in: Vec<Vec<usize>>,
}

fn invalid(message: impl Into<String>) -> ImageError {
    ImageError::InvalidDimensions(message.into())
}

#[derive(Clone, Copy)]
struct Extent {
    good: bool,
    signal: f32,
    weight: f32,
    least_weight: f32,
}

impl Extent {
    const EMPTY: Self = Self {
        good: true,
        signal: 0.0,
        weight: 0.0,
        least_weight: f32::INFINITY,
    };

    fn add(self, signal: f32, weight: f32) -> Self {
        let used = weight > 0.0;
        Self {
            good: self.good
                & signal.is_finite()
                & weight.is_finite()
                & (used | ((weight == 0.0) & (signal == 0.0))),
            signal: self.signal.max(signal.abs()),
            weight: self.weight.max(weight),
            least_weight: self
                .least_weight
                .min(if used { weight } else { f32::INFINITY }),
        }
    }

    fn merge(self, other: Self) -> Self {
        Self {
            good: self.good & other.good,
            signal: self.signal.max(other.signal),
            weight: self.weight.max(other.weight),
            least_weight: self.least_weight.min(other.least_weight),
        }
    }
}

// Bounds every sum and score a track could reach, so none can overflow f32.
fn check_samples(cube: &Cube) -> Result<()> {
    let extent = cube
        .signal
        .par_chunks(CHECK_BLOCK)
        .zip(cube.weight.par_chunks(CHECK_BLOCK))
        .map(|(signal, weight)| {
            signal
                .iter()
                .zip(weight)
                .fold(Extent::EMPTY, |e, (&s, &w)| e.add(s, w))
        })
        .reduce(|| Extent::EMPTY, Extent::merge);
    if !extent.good {
        return Err(invalid(
            "signal and weight must be finite, weight must not be negative, and signal must be zero where weight is zero",
        ));
    }
    let limit = f64::from(f32::MAX) / 2.0;
    let signal = f64::from(extent.signal) * cube.frames as f64;
    let weight = f64::from(extent.weight) * cube.frames as f64;
    let score = signal / libm::sqrt(f64::from(extent.least_weight));
    if signal > limit || weight > limit || score > limit {
        return Err(invalid(
            "signal and weight are too large to sum in single precision, so rescale them",
        ));
    }
    Ok(())
}

fn reach(offset: Offset) -> usize {
    offset.x.unsigned_abs().max(offset.y.unsigned_abs()) as usize
}

fn all_offsets(group: &TrackGroup) -> impl Iterator<Item = &Offset> {
    let tracks = group.tracks.iter().flatten();
    group
        .segment_offsets
        .iter()
        .chain(&group.frame_offsets)
        .chain(tracks)
}

fn plus(a: Offset, b: Offset) -> Offset {
    Offset {
        x: a.x + b.x,
        y: a.y + b.y,
    }
}

fn minus(a: Offset, b: Offset) -> Offset {
    Offset {
        x: a.x - b.x,
        y: a.y - b.y,
    }
}

impl Layout {
    fn new(cube: &Cube, plan: &TrackPlan, region: Region, tile: usize) -> Result<Self> {
        let samples = cube
            .frames
            .checked_mul(cube.height)
            .and_then(|v| v.checked_mul(cube.width));
        if cube.frames == 0
            || samples != Some(cube.signal.len())
            || cube.signal.len() != cube.weight.len()
        {
            return Err(invalid("signal and weight must both hold frames x height x width samples, with at least one frame"));
        }
        let fits = |start: usize, length: usize, size: usize| {
            start.checked_add(length).is_some_and(|end| end <= size)
        };
        if tile == 0
            || !fits(region.x, region.width, cube.width)
            || !fits(region.y, region.height, cube.height)
        {
            return Err(invalid(
                "the search region must lie inside the frames and tiles must not be empty",
            ));
        }
        if plan.segments.len() != cube.frames
            || plan.segments.iter().any(|&s| s >= plan.segment_count)
        {
            return Err(invalid(
                "every frame needs a segment number below segment_count",
            ));
        }
        let mut frames_in = vec![Vec::new(); plan.segment_count];
        for (frame, &segment) in plan.segments.iter().enumerate() {
            frames_in[segment].push(frame);
        }
        let (mut pad, mut margin) = (0, 0);
        for group in &plan.groups {
            if group.segment_offsets.len() != plan.segment_count
                || group.frame_offsets.len() != cube.frames
                || group.tracks.iter().any(|t| t.len() != plan.segment_count)
            {
                return Err(invalid(
                    "a track group does not match the plan's frames and segments",
                ));
            }
            if all_offsets(group).any(|&o| reach(o) > MAX_OFFSET) {
                return Err(invalid(format!(
                    "offsets must stay within {MAX_OFFSET} pixels"
                )));
            }
            for (segment, frames) in frames_in.iter().enumerate().filter(|(_, f)| !f.is_empty()) {
                let base = group.segment_offsets[segment];
                for track in &group.tracks {
                    pad = pad.max(reach(minus(track[segment], base)));
                }
                for &frame in frames {
                    margin = margin.max(reach(plus(base, group.frame_offsets[frame])));
                }
                margin = margin.max(reach(base));
            }
        }
        let window = tile + 2 * pad;
        let source = window + 2 * margin;
        Ok(Self {
            region,
            tile,
            pad,
            margin,
            window,
            source,
            frames_in,
        })
    }
}

struct Workspace {
    signal: Vec<f32>,
    weight: Vec<f32>,
    coarse_signal: Vec<f32>,
    coarse_weight: Vec<f32>,
}

impl Workspace {
    fn new(layout: &Layout) -> Self {
        let frames: usize = layout.frames_in.iter().map(Vec::len).sum();
        let source = frames * layout.source * layout.source;
        let coarse = GROUP_BATCH * layout.frames_in.len() * layout.window * layout.window;
        Self {
            signal: vec![0.0; source],
            weight: vec![0.0; source],
            coarse_signal: vec![0.0; coarse],
            coarse_weight: vec![0.0; coarse],
        }
    }
}

fn run_tile(
    cube: &Cube,
    plan: &TrackPlan,
    layout: &Layout,
    work: &mut Workspace,
    x: usize,
    y: usize,
) -> TileResult {
    load(cube, cube.signal, layout, x, y, &mut work.signal);
    load(cube, cube.weight, layout, x, y, &mut work.weight);
    let width = layout.tile.min(layout.region.x + layout.region.width - x);
    let height = layout.tile.min(layout.region.y + layout.region.height - y);
    let mut best = Best::new(width, height);
    let mut first = 0;
    for batch in plan.groups.chunks(GROUP_BATCH) {
        coarse_sums(
            cube.frames,
            layout,
            batch,
            &work.signal,
            &mut work.coarse_signal,
        );
        coarse_sums(
            cube.frames,
            layout,
            batch,
            &work.weight,
            &mut work.coarse_weight,
        );
        for (slot, group) in batch.iter().enumerate() {
            fine_scores(layout, group, slot, first, work, &mut best);
            first += group.tracks.len();
        }
    }
    let scatter = best.scatter();
    TileResult {
        x,
        y,
        width,
        height,
        score: best.score,
        track: best.track,
        scatter,
    }
}

// Copies the pixels one tile can reach, zero outside the frame. Rows of all
// frames are interleaved, because a sum reads the same rows of many frames.
#[inline(always)]
fn load(cube: &Cube, plane: &[f32], layout: &Layout, x: usize, y: usize, out: &mut [f32]) {
    let edge = (layout.pad + layout.margin) as i64;
    let (left, top) = (x as i64 - edge, y as i64 - edge);
    let from = (-left).clamp(0, layout.source as i64) as usize;
    let to = (cube.width as i64 - left).clamp(from as i64, layout.source as i64) as usize;
    for (row, rows) in out
        .chunks_exact_mut(cube.frames * layout.source)
        .enumerate()
    {
        let line = top + row as i64;
        let inside = line >= 0 && line < cube.height as i64;
        for (frame, target) in rows.chunks_exact_mut(layout.source).enumerate() {
            target.fill(0.0);
            if inside && from < to {
                let start = (frame * cube.height + line as usize) * cube.width
                    + (left + from as i64) as usize;
                target[from..to].copy_from_slice(&plane[start..start + to - from]);
            }
        }
    }
}

#[inline(always)]
fn sum_lanes<const N: usize>(rows: &[&[f32]], out: &mut [f32], from: usize) -> usize {
    let mut at = from;
    while at + N <= out.len() {
        let mut sum = [0.0f32; N];
        for row in rows {
            for (s, v) in sum.iter_mut().zip(&row[at..at + N]) {
                *s += *v;
            }
        }
        out[at..at + N].copy_from_slice(&sum);
        at += N;
    }
    at
}

#[inline(always)]
fn sum_rows(rows: &[&[f32]], out: &mut [f32]) {
    let wide = sum_lanes::<LANES>(rows, out, 0);
    let narrow = sum_lanes::<8>(rows, out, wide);
    sum_lanes::<1>(rows, out, narrow);
}

// Segment sums for a batch of groups. The outer loop runs over source rows, so
// groups that read the same pixels do so while those are still in cache.
#[inline(always)]
fn coarse_sums(
    frames: usize,
    layout: &Layout,
    batch: &[TrackGroup],
    source: &[f32],
    out: &mut [f32],
) {
    let (window, margin) = (layout.window, layout.margin as i32);
    let plane = window * window;
    let mut rows: Vec<&[f32]> = Vec::with_capacity(frames);
    for (segment, members) in layout
        .frames_in
        .iter()
        .enumerate()
        .filter(|(_, f)| !f.is_empty())
    {
        let bases = || batch.iter().map(|g| g.segment_offsets[segment].y);
        let (low, high) = (
            bases().min().unwrap_or(0),
            bases().max().unwrap_or(0) + window as i32,
        );
        for block in (low..high).step_by(ROW_BLOCK) {
            for (slot, group) in batch.iter().enumerate() {
                let base = group.segment_offsets[segment];
                let sums = &mut out[(slot * layout.frames_in.len() + segment) * plane..][..plane];
                for line in
                    (block - base.y).max(0)..(block + ROW_BLOCK as i32 - base.y).min(window as i32)
                {
                    rows.clear();
                    for &frame in members {
                        let at = plus(base, group.frame_offsets[frame]);
                        let row = (line + margin + at.y) as usize;
                        let start =
                            (row * frames + frame) * layout.source + (margin + at.x) as usize;
                        rows.push(&source[start..start + window]);
                    }
                    sum_rows(&rows, &mut sums[line as usize * window..][..window]);
                }
            }
        }
    }
}

#[inline(always)]
fn score_of(signal: f32, weight: f32) -> f32 {
    if weight > 0.0 {
        signal / libm::sqrtf(weight)
    } else {
        0.0
    }
}

struct Best {
    width: usize,
    height: usize,
    score: Vec<f32>,
    track: Vec<u32>,
    histogram: Vec<u64>,
}

impl Best {
    fn new(width: usize, height: usize) -> Self {
        let pixels = width * height;
        Self {
            width,
            height,
            score: vec![0.0; pixels],
            track: vec![0; pixels],
            histogram: vec![0; HIST_BINS],
        }
    }

    #[inline(always)]
    fn update(&mut self, row: usize, track: usize, signal: &[f32], weight: &[f32]) {
        let span = row * self.width..(row + 1) * self.width;
        let score = &mut self.score[span.clone()];
        let index = &mut self.track[span];
        let (signal, weight) = (&signal[..score.len()], &weight[..score.len()]);
        let (scores, score_tail) = score.as_chunks_mut::<8>();
        let (ids, id_tail) = index.as_chunks_mut::<8>();
        let (signals, signal_tail) = signal.as_chunks::<8>();
        let (weights, weight_tail) = weight.as_chunks::<8>();
        let candidate = u32x8::splat(track as u32);
        for i in 0..scores.len() {
            let best = f32x8::from(scores[i]);
            let w = f32x8::from(weights[i]);
            // Zero weight implies zero signal. Use a unit divisor to avoid 0/0.
            let divisor = w.simd_gt(f32x8::ZERO).select(w, f32x8::ONE).sqrt();
            let value = f32x8::from(signals[i]) / divisor;
            let better = value.simd_gt(best);
            scores[i] = better.select(value, best).to_array();
            ids[i] = better
                .to_bits()
                .select(candidate, u32x8::from(ids[i]))
                .to_array();
        }
        for i in 0..score_tail.len() {
            let value = score_of(signal_tail[i], weight_tail[i]);
            if value > score_tail[i] {
                score_tail[i] = value;
                id_tail[i] = track as u32;
            }
        }
        if track.is_multiple_of(HIST_TRACK_STEP) {
            let skip = (HIST_PIXEL_STEP - (row * self.width) % HIST_PIXEL_STEP) % HIST_PIXEL_STEP;
            for (s, w) in signal
                .iter()
                .zip(weight)
                .skip(skip)
                .step_by(HIST_PIXEL_STEP)
            {
                if *w > 0.0 {
                    let value = score_of(*s, *w);
                    self.histogram[((value.abs() * HIST_PER_UNIT) as usize).min(HIST_BINS - 1)] +=
                        1;
                }
            }
        }
    }

    fn scatter(&self) -> Option<f64> {
        let total: u64 = self.histogram.iter().sum();
        let mut seen = 0;
        for (bin, count) in self.histogram.iter().enumerate() {
            seen += count;
            if total > 0 && seen * 2 >= total {
                return Some((bin as f64 + 0.5) / f64::from(HIST_PER_UNIT) * MAD_TO_SIGMA);
            }
        }
        None
    }
}

#[inline(always)]
fn fine_scores(
    layout: &Layout,
    group: &TrackGroup,
    slot: usize,
    first: usize,
    work: &Workspace,
    best: &mut Best,
) {
    let (width, height, window) = (best.width, best.height, layout.window);
    let plane = window * window;
    let segments = layout.frames_in.len();
    let (mut signal, mut weight) = (vec![0.0f32; width], vec![0.0f32; width]);
    let mut starts = Vec::with_capacity(segments);
    let mut rows: Vec<&[f32]> = Vec::with_capacity(segments);
    for block in (0..height).step_by(FINE_BLOCK) {
        for (number, track) in group.tracks.iter().enumerate() {
            starts.clear();
            for (segment, _) in layout
                .frames_in
                .iter()
                .enumerate()
                .filter(|(_, f)| !f.is_empty())
            {
                let shift = minus(track[segment], group.segment_offsets[segment]);
                let (dx, dy) = (shift.x + layout.pad as i32, shift.y + layout.pad as i32);
                starts
                    .push((slot * segments + segment) * plane + dy as usize * window + dx as usize);
            }
            for row in block..(block + FINE_BLOCK).min(height) {
                for (sums, out) in [
                    (&work.coarse_signal, &mut signal),
                    (&work.coarse_weight, &mut weight),
                ] {
                    rows.clear();
                    rows.extend(starts.iter().map(|s| &sums[s + row * window..][..width]));
                    sum_rows(&rows, out);
                }
                best.update(row, first + number, &signal, &weight);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Scene {
        signal: Vec<f32>,
        weight: Vec<f32>,
        frames: usize,
        height: usize,
        width: usize,
    }

    impl Scene {
        fn noise(frames: usize, height: usize, width: usize) -> Self {
            let mut state = 0x9e37_79b9_7f4a_7c15u64;
            let mut next = || {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                (state >> 40) as f32 / (1 << 24) as f32
            };
            let count = frames * height * width;
            let mut signal: Vec<f32> = (0..count).map(|_| next() - 0.5).collect();
            let weight: Vec<f32> = (0..count)
                .map(|_| if next() < 0.05 { 0.0 } else { next() + 0.1 })
                .collect();
            for (s, w) in signal.iter_mut().zip(&weight) {
                if *w == 0.0 {
                    *s = 0.0;
                }
            }
            Self {
                signal,
                weight,
                frames,
                height,
                width,
            }
        }

        fn cube(&self) -> Cube<'_> {
            Cube {
                signal: &self.signal,
                weight: &self.weight,
                frames: self.frames,
                height: self.height,
                width: self.width,
            }
        }

        fn whole(&self) -> Region {
            Region {
                x: 0,
                y: 0,
                width: self.width,
                height: self.height,
            }
        }
    }

    fn at(x: i32, y: i32) -> Offset {
        Offset { x, y }
    }

    // Forty groups of three tracks, moving in both directions, so that groups
    // span several batches and paths leave the frame on every side.
    fn plan(frames: usize) -> TrackPlan {
        let segments: Vec<usize> = (0..frames).map(|f| f * 3 / frames).collect();
        let centre = |s: usize| (2 * s as i32 + 1) * frames as i32 / 6 - frames as i32 / 2;
        let groups = (0..40)
            .map(|g| {
                let (vx, vy) = (g % 7 - 3, g / 7 - 2);
                let segment_offsets: Vec<Offset> =
                    (0..3).map(|s| at(vx * centre(s), vy * centre(s))).collect();
                let frame_offsets = (0..frames)
                    .map(|f| {
                        let t = f as i32 - frames as i32 / 2;
                        minus(at(vx * t, vy * t), segment_offsets[segments[f]])
                    })
                    .collect();
                let tracks = (-1..=1)
                    .map(|d| {
                        segment_offsets
                            .iter()
                            .enumerate()
                            .map(|(s, &o)| plus(o, at(d * (s as i32 - 1), d)))
                            .collect()
                    })
                    .collect();
                TrackGroup {
                    segment_offsets,
                    frame_offsets,
                    tracks,
                }
            })
            .collect();
        TrackPlan {
            segments,
            segment_count: 3,
            groups,
        }
    }

    // The same sums written directly, one start pixel and one track at a time.
    fn direct(scene: &Scene, plan: &TrackPlan, x: usize, y: usize) -> (f32, u32) {
        let (mut best, mut winner, mut number) = (0.0f32, 0u32, 0u32);
        for group in &plan.groups {
            for track in &group.tracks {
                let (mut signal, mut weight) = (0.0f32, 0.0f32);
                for (segment, &base) in track.iter().enumerate() {
                    let (mut s, mut w) = (0.0f32, 0.0f32);
                    for frame in (0..scene.frames).filter(|&f| plan.segments[f] == segment) {
                        let o = plus(base, group.frame_offsets[frame]);
                        let (px, py) = (x as i32 + o.x, y as i32 + o.y);
                        if (0..scene.width as i32).contains(&px)
                            && (0..scene.height as i32).contains(&py)
                        {
                            let i =
                                (frame * scene.height + py as usize) * scene.width + px as usize;
                            s += scene.signal[i];
                            w += scene.weight[i];
                        }
                    }
                    signal += s;
                    weight += w;
                }
                let score = score_of(signal, weight);
                if score > best {
                    (best, winner) = (score, number);
                }
                number += 1;
            }
        }
        (best, winner)
    }

    fn assert_matches_direct(scene: &Scene, plan: &TrackPlan, region: Region, tile: usize) {
        let mut pixels = 0;
        for t in search(&scene.cube(), plan, region, tile).unwrap() {
            for row in 0..t.height {
                for column in 0..t.width {
                    let i = row * t.width + column;
                    assert_eq!(
                        (t.score[i], t.track[i]),
                        direct(scene, plan, t.x + column, t.y + row)
                    );
                    pixels += 1;
                }
            }
        }
        assert_eq!(pixels, region.width * region.height);
    }

    #[test]
    fn matches_direct_sums_with_whole_tiles() {
        let scene = Scene::noise(12, 40, 80);
        assert_matches_direct(&scene, &plan(12), scene.whole(), 40);
    }

    #[test]
    fn matches_direct_sums_when_the_region_cuts_tiles() {
        let scene = Scene::noise(12, 40, 80);
        let region = Region {
            x: 7,
            y: 3,
            width: 50,
            height: 29,
        };
        assert_matches_direct(&scene, &plan(12), region, 37);
    }

    #[test]
    fn vector_and_scalar_scores_agree_for_every_tail_length() {
        let signal = [0.0, -2.0, 1.0, 3.0, 5.0, 2.0, 7.0, 1.0].repeat(2);
        let weight = [0.0, 1.0, 1.0, 2.0, 3.0, 4.0, 0.5, 5.0].repeat(2);
        for width in 8..=16 {
            let mut best = Best::new(width, 1);
            best.update(0, 1, &[1.0; 16], &[1.0; 16]);
            best.update(0, 2, &signal, &weight);
            for i in 0..width {
                let value = score_of(signal[i], weight[i]);
                assert_eq!(best.score[i], value.max(1.0));
                assert_eq!(best.track[i], if value > 1.0 { 2 } else { 1 });
            }
        }
    }

    #[test]
    fn finds_a_moving_source() {
        let mut scene = Scene {
            signal: vec![0.0; 12 * 1600],
            weight: vec![1.0; 12 * 1600],
            frames: 12,
            height: 40,
            width: 40,
        };
        let plan = plan(12);
        let group = &plan.groups[18];
        for frame in 0..12 {
            let o = plus(
                group.segment_offsets[plan.segments[frame]],
                group.frame_offsets[frame],
            );
            scene.signal[(frame * 40 + (20 + o.y) as usize) * 40 + (20 + o.x) as usize] = 1.0;
        }
        let found = search(&scene.cube(), &plan, scene.whole(), 40).unwrap();
        let i = 20 * 40 + 20;
        assert_eq!(found[0].track[i], 18 * 3 + 1);
        assert_eq!(found[0].score[i], 12.0 / libm::sqrtf(12.0));
        assert!(found[0].score.iter().all(|&s| s <= found[0].score[i]));
    }

    #[test]
    fn first_of_equal_tracks_wins_across_batches() {
        let scene = Scene {
            signal: vec![1.0; 9],
            weight: vec![1.0; 9],
            frames: 1,
            height: 3,
            width: 3,
        };
        let still = TrackGroup {
            segment_offsets: vec![at(0, 0)],
            frame_offsets: vec![at(0, 0)],
            tracks: vec![vec![at(0, 0)]],
        };
        let plan = TrackPlan {
            segments: vec![0],
            segment_count: 1,
            groups: vec![still; 40],
        };
        let found = search(&scene.cube(), &plan, scene.whole(), 3).unwrap();
        assert_eq!(found[0].track, vec![0; 9]);
    }

    #[test]
    fn refuses_bad_input() {
        let mut scene = Scene::noise(2, 4, 4);
        let whole = scene.whole();
        let tried = |scene: &Scene, plan: &TrackPlan, region, tile| {
            search(&scene.cube(), plan, region, tile).is_err()
        };
        assert!(!tried(&scene, &plan(2), whole, 4));
        assert!(tried(&scene, &plan(2), whole, 0));
        assert!(tried(&scene, &plan(3), whole, 4));
        assert!(tried(&scene, &plan(2), Region { x: 1, ..whole }, 4));
        assert!(tried(
            &scene,
            &plan(2),
            Region {
                x: usize::MAX,
                ..whole
            },
            4
        ));
        let mut far = plan(2);
        far.groups[0].tracks[0][0] = at(i32::MIN, 0);
        assert!(tried(&scene, &far, whole, 4));
        scene.weight[5] = -1.0;
        assert!(tried(&scene, &plan(2), whole, 4));
        scene.weight[5] = 1.0;
        scene.signal[5] = f32::NAN;
        assert!(tried(&scene, &plan(2), whole, 4));
        let empty = Scene {
            signal: vec![],
            weight: vec![],
            frames: 0,
            height: 1,
            width: 1,
        };
        let none = TrackPlan {
            segments: vec![],
            segment_count: 0,
            groups: vec![],
        };
        assert!(tried(&empty, &none, empty.whole(), 1));
    }

    // One frame, one row, and one track per whole-pixel offset along x.
    fn row(signal: &[f32], weight: &[f32], offsets: &[i32]) -> (Scene, TrackPlan) {
        let scene = Scene {
            signal: signal.to_vec(),
            weight: weight.to_vec(),
            frames: 1,
            height: 1,
            width: signal.len(),
        };
        let plan = TrackPlan {
            segments: vec![0],
            segment_count: 1,
            groups: vec![TrackGroup {
                segment_offsets: vec![at(0, 0)],
                frame_offsets: vec![at(0, 0)],
                tracks: offsets.iter().map(|&x| vec![at(x, 0)]).collect(),
            }],
        };
        (scene, plan)
    }

    const FIRST: Region = Region {
        x: 0,
        y: 0,
        width: 1,
        height: 1,
    };

    #[test]
    fn image_units_do_not_change_the_result() {
        // Scaling the images by a power of two is exact in f32.
        let scale = 2.0f32.powi(20);
        let (plain, plan) = row(&[2.0, 10.0], &[1.0, 100.0], &[0, 1]);
        let (scaled, _) = row(
            &[2.0 / scale, 10.0 / scale],
            &[1.0 / (scale * scale), 100.0 / (scale * scale)],
            &[0, 1],
        );
        for scene in [plain, scaled] {
            let found = search(&scene.cube(), &plan, FIRST, 1).unwrap();
            assert_eq!((found[0].score[0], found[0].track[0]), (2.0, 0));
        }
    }

    #[test]
    fn tracks_without_weight_score_zero() {
        let (scene, plan) = row(&[0.0, -3.0], &[0.0, 1.0], &[0, 1, 5]);
        let found = search(&scene.cube(), &plan, FIRST, 1).unwrap();
        assert_eq!((found[0].score[0], found[0].track[0]), (0.0, 0));
    }

    #[test]
    fn scatter_is_missing_when_no_sampled_track_has_weight() {
        let signal: Vec<f32> = (0..64).map(|i| 1.0 - 2.0 * (i % 2) as f32).collect();
        for (offsets, known) in [([64, 0], false), ([0, 64], true)] {
            let (scene, plan) = row(&signal, &[1.0; 64], &offsets);
            let found = search(&scene.cube(), &plan, scene.whole(), 64).unwrap();
            assert_eq!(found[0].scatter.is_some(), known);
        }
    }

    #[test]
    fn checks_every_sample_whatever_the_tile() {
        for (signal, weight) in [
            ([2.0, 0.0], [1.0, -1.0]),
            ([2.0, 1.0], [1.0, 0.0]),
            ([2.0, f32::INFINITY], [1.0, 1.0]),
            ([2.0, 0.0], [1.0, f32::NAN]),
        ] {
            let (scene, plan) = row(&signal, &weight, &[0]);
            for tile in [1, 2] {
                assert!(search(&scene.cube(), &plan, FIRST, tile).is_err());
            }
        }
    }

    #[test]
    fn refuses_sums_that_overflow() {
        for (signal, weight) in [(1e19, 2e38), (f32::MAX, 1.0), (1e30, 1e-30)] {
            let (scene, plan) = row(&[signal], &[weight], &[0]);
            assert!(search(&scene.cube(), &plan, FIRST, 1).is_err());
        }
    }
}
