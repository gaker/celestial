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
const WORKSPACE_BYTES: usize = 1536 * 1024 * 1024;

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
    // Noise scale of individual track scores before selecting the winner.
    // Assumes zero-centered Gaussian noise. Sample every sixteenth track
    // and every seventh tile pixel, starting at zero. None if none of
    // these pairs has positive total weight.
    pub scatter: Option<f64>,
}

pub fn search(
    cube: &Cube,
    plan: &TrackPlan,
    region: Region,
    tile: usize,
) -> Result<Vec<TileResult>> {
    search_with_budget(cube, plan, region, tile, WORKSPACE_BYTES)
}

fn search_with_budget(
    cube: &Cube,
    plan: &TrackPlan,
    region: Region,
    tile: usize,
    budget: usize,
) -> Result<Vec<TileResult>> {
    let layout = Layout::new(cube, plan, region, tile)?;
    check_samples(cube)?;
    if region.width == 0 || region.height == 0 {
        return Ok(Vec::new());
    }
    let tile = layout.tile;
    let count = product(&[region.width.div_ceil(tile), region.height.div_ceil(tile)])?;
    let size = WorkspaceSize::new(&layout)?;
    let workers = size.workers(budget, count, rayon::current_num_threads())?;
    let mut tiles = reserved(count)?;
    for y in (region.y..region.y + region.height).step_by(tile) {
        for x in (region.x..region.x + region.width).step_by(tile) {
            tiles.push(TileResult {
                x,
                y,
                width: tile.min(region.x + region.width - x),
                height: tile.min(region.y + region.height - y),
                score: Vec::new(),
                track: Vec::new(),
                scatter: None,
            });
        }
    }
    // One workspace per chunk bounds the number alive at once, even if Rayon
    // splits the work differently. Results stay in row-major order.
    tiles
        .par_chunks_mut(count.div_ceil(workers))
        .try_for_each(|chunk| {
            let mut work = Workspace::new(&size)?;
            for tile in chunk {
                run_tile(cube, &layout, &mut work, tile)?;
            }
            Ok::<_, ImageError>(())
        })?;
    Ok(tiles)
}

// One rectangle per occupied segment. The origin is the smallest track
// offset on each axis. start indexes both packed buffers within a batch.
struct Window {
    origin: Offset,
    width: usize,
    height: usize,
    start: usize,
}

struct Group<'a> {
    frame_offsets: &'a [Offset],
    tracks: &'a [Vec<Offset>],
    windows: Vec<Window>,
}

struct Layout<'a> {
    tile: usize,
    groups: Vec<Group<'a>>,
    coarse: usize,
    longest_segment: usize,
    // Only segments containing frames need storage. Keep both segment and
    // frame order so the floating-point sums agree with the direct search.
    frames_in: Vec<(usize, Vec<usize>)>,
}

fn invalid(message: impl Into<String>) -> ImageError {
    ImageError::InvalidDimensions(message.into())
}

fn too_large() -> ImageError {
    invalid("shift-and-stack dimensions are too large")
}

fn product(factors: &[usize]) -> Result<usize> {
    factors
        .iter()
        .copied()
        .try_fold(1usize, usize::checked_mul)
        .ok_or_else(too_large)
}

fn reserved<T>(len: usize) -> Result<Vec<T>> {
    let mut values = Vec::new();
    values.try_reserve_exact(len)?;
    Ok(values)
}

fn zeroed<T: Default + Clone>(len: usize) -> Result<Vec<T>> {
    let mut values = reserved(len)?;
    values.resize(len, T::default());
    Ok(values)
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

#[cfg(test)]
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

impl<'a> Layout<'a> {
    fn new(cube: &Cube, plan: &'a TrackPlan, region: Region, tile: usize) -> Result<Self> {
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
        let mut order = reserved(cube.frames)?;
        order.extend(0..cube.frames);
        order.sort_unstable_by_key(|&f| (plan.segments[f], f));
        let mut frames_in = reserved(plan.segment_count.min(cube.frames))?;
        for members in order.chunk_by(|&a, &b| plan.segments[a] == plan.segments[b]) {
            let mut frames = reserved(members.len())?;
            frames.extend_from_slice(members);
            frames_in.push((plan.segments[members[0]], frames));
        }
        let tile = tile.min(region.width.max(region.height));
        let mut layout = Self {
            tile,
            groups: reserved(plan.groups.len())?,
            coarse: 0,
            longest_segment: frames_in.iter().map(|(_, f)| f.len()).max().unwrap_or(0),
            frames_in,
        };
        let mut tracks = 0usize;
        for group in &plan.groups {
            tracks = tracks
                .checked_add(group.tracks.len())
                .ok_or_else(too_large)?;
            if tracks.saturating_sub(1) > u32::MAX as usize {
                return Err(invalid("track numbers must fit in u32"));
            }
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
            if region.width != 0 && region.height != 0 {
                layout.add_group(group)?;
            }
        }
        // Each batch reuses the same buffers. Pack without gaps and reserve
        // only as many samples as the largest batch needs.
        for batch in layout.groups.chunks_mut(GROUP_BATCH) {
            let mut used = 0usize;
            for window in batch.iter_mut().flat_map(|group| &mut group.windows) {
                window.start = used;
                used = used
                    .checked_add(product(&[window.width, window.height])?)
                    .ok_or_else(too_large)?;
            }
            layout.coarse = layout.coarse.max(used);
        }
        Ok(layout)
    }

    // A sample is at track[segment] + frame_offset. The group's reference
    // offset cancels, so the span of the tracks is all the padding we need.
    // Split in plan order before either span exceeds a tile. Each window is
    // then at most twice the tile size in each direction, even for a huge gap.
    fn add_group(&mut self, group: &'a TrackGroup) -> Result<()> {
        let mut remaining = group.tracks.as_slice();
        let mut bounds = reserved(self.frames_in.len())?;
        while let Some(first) = remaining.first() {
            bounds.clear();
            bounds.extend(self.frames_in.iter().map(|&(s, _)| (first[s], first[s])));
            let mut count = 1;
            for track in &remaining[1..] {
                let positions = || self.frames_in.iter().map(|&(s, _)| track[s]);
                if bounds.iter().zip(positions()).any(|(&(lo, hi), p)| {
                    (hi.x.max(p.x) - lo.x.min(p.x)) as usize > self.tile
                        || (hi.y.max(p.y) - lo.y.min(p.y)) as usize > self.tile
                }) {
                    break;
                }
                for ((lo, hi), p) in bounds.iter_mut().zip(positions()) {
                    lo.x = lo.x.min(p.x);
                    lo.y = lo.y.min(p.y);
                    hi.x = hi.x.max(p.x);
                    hi.y = hi.y.max(p.y);
                }
                count += 1;
            }

            let mut windows = reserved(bounds.len())?;
            for &(origin, high) in &bounds {
                let span = minus(high, origin);
                let padded =
                    |extra: i32| self.tile.checked_add(extra as usize).ok_or_else(too_large);
                windows.push(Window {
                    origin,
                    width: padded(span.x)?,
                    height: padded(span.y)?,
                    start: 0,
                });
            }
            self.groups.try_reserve(1)?;
            self.groups.push(Group {
                frame_offsets: &group.frame_offsets,
                tracks: &remaining[..count],
                windows,
            });
            remaining = &remaining[count..];
        }
        Ok(())
    }
}

struct WorkspaceSize {
    coarse: usize,
    bytes: usize,
}

impl WorkspaceSize {
    fn new(layout: &Layout) -> Result<Self> {
        let segments = layout.frames_in.len();
        let coarse = layout.coarse;
        // Both planes, the histogram and the larger of the two row buffers.
        // Score and track vectors live on as part of the result.
        let coarse_rows = product(&[layout.longest_segment, size_of::<&[f32]>()])?;
        let fine_rows = product(&[segments, size_of::<&[f32]>() + size_of::<(usize, usize)>()])?
            .checked_add(product(&[2, layout.tile, size_of::<f32>()])?)
            .ok_or_else(too_large)?;
        let bytes = coarse
            .checked_mul(2 * size_of::<f32>())
            .and_then(|n| n.checked_add(HIST_BINS * size_of::<u64>()))
            .and_then(|n| n.checked_add(coarse_rows.max(fine_rows)))
            .ok_or_else(too_large)?;
        Ok(Self { coarse, bytes })
    }

    fn workers(&self, budget: usize, tiles: usize, threads: usize) -> Result<usize> {
        if self.bytes > budget {
            return Err(invalid(format!(
                "one shift-and-stack tile needs {} workspace bytes, exceeding the {budget}-byte limit",
                self.bytes
            )));
        }
        Ok(tiles.min(threads).min(budget / self.bytes))
    }
}

struct Workspace {
    coarse_signal: Vec<f32>,
    coarse_weight: Vec<f32>,
}

impl Workspace {
    fn new(size: &WorkspaceSize) -> Result<Self> {
        Ok(Self {
            coarse_signal: zeroed(size.coarse)?,
            coarse_weight: zeroed(size.coarse)?,
        })
    }
}

fn run_tile(
    cube: &Cube,
    layout: &Layout,
    work: &mut Workspace,
    tile: &mut TileResult,
) -> Result<()> {
    let mut best = Best::new(tile.width, tile.height)?;
    let mut first = 0;
    for batch in layout.groups.chunks(GROUP_BATCH) {
        coarse_sums(
            cube,
            cube.signal,
            tile,
            layout,
            batch,
            &mut work.coarse_signal,
        )?;
        coarse_sums(
            cube,
            cube.weight,
            tile,
            layout,
            batch,
            &mut work.coarse_weight,
        )?;
        for group in batch {
            fine_scores(layout, group, first, work, &mut best)?;
            first += group.tracks.len();
        }
    }
    tile.scatter = best.scatter();
    tile.score = best.score;
    tile.track = best.track;
    Ok(())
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
    let tail = sum_lanes::<4>(rows, out, narrow);
    sum_lanes::<1>(rows, out, tail);
}

// When a row crosses a frame boundary, only add the overlapping pixels.
// Keep the frame order even when full and partial rows are interleaved.
fn clipped_sum(
    cube: &Cube,
    source: &[f32],
    members: &[usize],
    offsets: &[Offset],
    x: i64,
    y: i64,
    out: &mut [f32],
) {
    out.fill(0.0);
    for &frame in members {
        let left = x + i64::from(offsets[frame].x);
        let row = y + i64::from(offsets[frame].y);
        let start = left.max(0);
        let end = (left + out.len() as i64).min(cube.width as i64);
        if start >= end || row < 0 || row >= cube.height as i64 {
            continue;
        }
        let src = (frame * cube.height + row as usize) * cube.width + start as usize;
        let dst = (start - left) as usize;
        let len = (end - start) as usize;
        for (sum, value) in out[dst..dst + len].iter_mut().zip(&source[src..src + len]) {
            *sum += *value;
        }
    }
}

// Work on a few rows from each group in turn so similar paths can reuse
// cached pixels. Each pixel accumulates its frames in plan order.
fn coarse_sums(
    cube: &Cube,
    source: &[f32],
    tile: &TileResult,
    layout: &Layout,
    batch: &[Group],
    out: &mut [f32],
) -> Result<()> {
    let mut rows = reserved(layout.longest_segment)?;
    for (index, (_, members)) in layout.frames_in.iter().enumerate() {
        // Align overlapping windows by source row. For distant groups
        // start all windows together so we never walk the empty gap.
        let windows = || batch.iter().map(|g| &g.windows[index]);
        let low = windows().map(|w| w.origin.y).min().unwrap_or(0);
        let high = windows().map(|w| w.origin.y).max().unwrap_or(low);
        let align = ((high - low) as usize) < layout.tile;
        let start = |w: &Window| {
            if align {
                (w.origin.y - low) as usize
            } else {
                0
            }
        };
        let end = windows().map(|w| start(w) + w.height).max().unwrap_or(0);
        for block in (0..end).step_by(ROW_BLOCK) {
            for group in batch {
                let window = &group.windows[index];
                let first = start(window);
                let line = block.saturating_sub(first);
                let stop = (block + ROW_BLOCK).saturating_sub(first).min(window.height);
                let x = tile.x as i64 + i64::from(window.origin.x);
                let y = tile.y as i64 + i64::from(window.origin.y);
                'lines: for row_index in line..stop {
                    let at = window.start + row_index * window.width;
                    let sum = &mut out[at..][..window.width];
                    let y = y + row_index as i64;
                    rows.clear();
                    for &frame in members {
                        let offset = group.frame_offsets[frame];
                        let col = x + i64::from(offset.x);
                        let row = y + i64::from(offset.y);
                        if row < 0 || row >= cube.height as i64 {
                            continue;
                        }
                        if col < 0 || col + window.width as i64 > cube.width as i64 {
                            clipped_sum(cube, source, members, group.frame_offsets, x, y, sum);
                            continue 'lines;
                        }
                        let start =
                            (frame * cube.height + row as usize) * cube.width + col as usize;
                        rows.push(&source[start..start + window.width]);
                    }
                    sum_rows(&rows, sum);
                }
            }
        }
    }
    Ok(())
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
    fn new(width: usize, height: usize) -> Result<Self> {
        let pixels = product(&[width, height])?;
        Ok(Self {
            width,
            height,
            score: zeroed(pixels)?,
            track: zeroed(pixels)?,
            histogram: zeroed(HIST_BINS)?,
        })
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
        // Estimate sigma from median(|score|) with a fixed center of zero.
        // Use the midpoint of the lower median bin, including the last bin
        // where all higher scores accumulate.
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
    group: &Group,
    first: usize,
    work: &Workspace,
    best: &mut Best,
) -> Result<()> {
    let (width, height) = (best.width, best.height);
    let segments = layout.frames_in.len();
    let (mut signal, mut weight) = (zeroed(width)?, zeroed(width)?);
    let mut starts = reserved(segments)?;
    let mut rows = reserved(segments)?;
    for block in (0..height).step_by(FINE_BLOCK) {
        for (number, track) in group.tracks.iter().enumerate() {
            starts.clear();
            for (window, &(segment, _)) in group.windows.iter().zip(&layout.frames_in) {
                let shift = minus(track[segment], window.origin);
                let start = window.start + shift.y as usize * window.width + shift.x as usize;
                starts.push((start, window.width));
            }
            for row in block..(block + FINE_BLOCK).min(height) {
                for (sums, out) in [
                    (&work.coarse_signal, &mut signal),
                    (&work.coarse_weight, &mut weight),
                ] {
                    rows.clear();
                    rows.extend(
                        starts
                            .iter()
                            .map(|&(s, stride)| &sums[s + row * stride..][..width]),
                    );
                    sum_rows(&rows, out);
                }
                best.update(row, first + number, &signal, &weight);
            }
        }
    }
    Ok(())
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
            let mut best = Best::new(width, 1).unwrap();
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
    fn sizes_workspace_for_the_region_and_occupied_segments() {
        let (scene, mut plan) = row(&[3.0, 5.0], &[1.0; 2], &[0, 1]);
        plan.segment_count = 3;
        plan.segments[0] = 1;
        let group = &mut plan.groups[0];
        group.segment_offsets = vec![at(0, 0); 3];
        group.tracks = vec![vec![at(0, 0); 3], vec![at(0, 0), at(1, 0), at(0, 0)]];
        let layout = Layout::new(&scene.cube(), &plan, FIRST, usize::MAX).unwrap();
        let size = WorkspaceSize::new(&layout).unwrap();
        assert_eq!((layout.tile, size.coarse), (1, 2));
        assert_matches_direct(&scene, &plan, FIRST, usize::MAX);
        plan.segment_count = usize::MAX;
        assert!(search(&scene.cube(), &plan, FIRST, 1).is_err());
    }

    #[test]
    fn packs_each_group_and_segment_to_its_track_extents() {
        let scene = Scene::noise(4, 11, 17);
        let mut group = TrackGroup {
            segment_offsets: vec![at(0, 0); 2],
            frame_offsets: vec![at(0, 0); 4],
            tracks: vec![vec![at(-3, 1), at(2, 4)], vec![at(1, 1), at(2, -2)]],
        };
        let first = group.clone();
        group.tracks.truncate(1);
        let plan = TrackPlan {
            segments: vec![0, 1, 0, 1],
            segment_count: 2,
            groups: vec![first, group],
        };
        let layout = Layout::new(&scene.cube(), &plan, scene.whole(), 8).unwrap();
        let windows = &layout.groups[0].windows;
        assert_eq!((windows[0].width, windows[0].height), (12, 8));
        assert_eq!((windows[1].width, windows[1].height), (8, 14));
        assert_eq!(layout.coarse, 12 * 8 + 8 * 14 + 2 * 8 * 8);
        assert_matches_direct(&scene, &plan, scene.whole(), 8);
    }

    #[test]
    fn splits_distant_tracks_in_order_across_batches() {
        // The last track ties the first visible one. Both it and track zero
        // are sampled for scatter, but only the last one has weight.
        let far = MAX_OFFSET as i32;
        let mut offsets = [0; GROUP_BATCH + 1];
        for (i, x) in offsets[..GROUP_BATCH].iter_mut().enumerate() {
            if i % 2 == 0 {
                *x = far;
            }
        }
        // Keep the final track in its own window.
        offsets[GROUP_BATCH - 1] = -far;
        let (scene, plan) = row(&[1.0; 5], &[1.0; 5], &offsets);
        let layout = Layout::new(&scene.cube(), &plan, scene.whole(), 4).unwrap();
        assert_eq!(layout.groups.len(), GROUP_BATCH + 1);
        assert_eq!(layout.coarse, GROUP_BATCH * 4 * 4);
        assert_matches_direct(&scene, &plan, scene.whole(), 4);
        let (_, reference) = row(&[1.0; 5], &[1.0; 5], &[0]);
        let run = |p| search(&scene.cube(), p, scene.whole(), 4).unwrap();
        for (tile, expected) in run(&plan).iter().zip(run(&reference)) {
            assert!(tile.track.iter().all(|&id| id == 1));
            assert_eq!(tile.scatter, expected.scatter);
        }
    }

    #[test]
    fn reads_large_offsets_without_expanding_the_workspace() {
        let scene = Scene::noise(4, 5, 9);
        let far = MAX_OFFSET as i32;
        let base = at(far, -far);
        let group = TrackGroup {
            segment_offsets: vec![base],
            frame_offsets: vec![
                base,                 // Entirely outside the frame.
                at(-far, far),        // Exactly cancels the base.
                at(2 - far, far - 1), // Crosses the top and right.
                at(0, 0),             // Entirely outside again.
            ],
            tracks: vec![vec![base], vec![at(far - 1, 1 - far)]],
        };
        let plan = TrackPlan {
            segments: vec![0; scene.frames],
            segment_count: 1,
            groups: vec![group],
        };
        assert_matches_direct(&scene, &plan, scene.whole(), 4);
    }

    #[test]
    fn refuses_oversized_buffers_before_allocating_them() {
        let (scene, plan) = row(&[1.0], &[1.0], &[MAX_OFFSET as i32]);
        assert_matches_direct(&scene, &plan, FIRST, 1);
        let mut layout = Layout::new(&scene.cube(), &plan, FIRST, 1).unwrap();
        layout.coarse = usize::MAX;
        assert!(WorkspaceSize::new(&layout).is_err());
        assert!(matches!(
            reserved::<u32>(usize::MAX),
            Err(ImageError::Allocation(_))
        ));
    }

    #[test]
    fn workspace_budget_fits_tess_searches() {
        // A single row is enough to size a 128-pixel tile. Exercise the
        // planner without allocating the full cubes or any tile buffers.
        let workers = |frames, margin| {
            let scene = Scene::noise(frames, 1, 128);
            let group = TrackGroup {
                segment_offsets: vec![at(margin, 0); 6],
                frame_offsets: vec![at(0, 0); frames],
                tracks: vec![vec![at(margin - 2, 0); 6]],
            };
            let plan = TrackPlan {
                segments: (0..frames).map(|f| f * 6 / frames).collect(),
                segment_count: 6,
                groups: vec![group; GROUP_BATCH],
            };
            let layout = Layout::new(&scene.cube(), &plan, scene.whole(), 128).unwrap();
            let size = WorkspaceSize::new(&layout).unwrap();
            assert!(size.bytes < 15 * 1024 * 1024);
            size.workers(WORKSPACE_BYTES, 256, 8).unwrap()
        };
        assert_eq!(workers(223, 85), 8); // Sector 89
        assert_eq!(workers(446, 167), 8); // Approximate two-sector span
    }

    #[test]
    fn workspace_budget_limits_concurrency_without_changing_results() {
        let scene = Scene::noise(8, 13, 23);
        let plan = plan(8);
        let cube = scene.cube();
        let region = scene.whole();
        let layout = Layout::new(&cube, &plan, region, 8).unwrap();
        let size = WorkspaceSize::new(&layout).unwrap();
        let run = |budget| search_with_budget(&cube, &plan, region, 8, budget);
        assert!(run(size.bytes - 1).is_err());
        assert_eq!(size.workers(size.bytes, 6, 8).unwrap(), 1);
        assert_eq!(size.workers(3 * size.bytes, 6, 8).unwrap(), 3);
        let serial = run(size.bytes).unwrap();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap();
        let parallel = pool.install(|| run(3 * size.bytes)).unwrap();
        assert_eq!(serial.len(), 6);
        assert_eq!(parallel.len(), serial.len());
        for (a, b) in serial.iter().zip(&parallel) {
            assert_eq!((a.x, a.y, a.width, a.height), (b.x, b.y, b.width, b.height));
            assert_eq!(a.score, b.score);
            assert_eq!(a.track, b.track);
            assert_eq!(a.scatter, b.scatter);
        }
    }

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
    fn scatter_uses_signed_trials_before_selecting_the_winner() {
        // The track at pixel zero has negative signal. Swapping the two
        // paths changes which one is sampled, while the winning score stays put.
        for (offsets, bin) in [([0, 1], 40), ([1, 0], 10)] {
            let (scene, plan) = row(&[-2.0, 0.5], &[1.0; 2], &offsets);
            let tiles = search(&scene.cube(), &plan, FIRST, 1).unwrap();
            assert_eq!(tiles[0].score, [0.5]);
            assert_eq!(
                tiles[0].scatter,
                Some((f64::from(bin) + 0.5) / 20.0 * 1.4826)
            );
        }
    }

    #[test]
    fn scatter_skips_masked_samples_and_uses_the_lower_median_bin() {
        let mut signal = [10.0; 15];
        let mut weight = [1.0; 15];
        // Sampled pixels 0, 7 and 14 give no weight, a valid zero and
        // a large score. Both zero and the overflow bin have nonzero midpoints.
        signal[0] = 0.0;
        weight[0] = 0.0;
        signal[7] = 0.0;
        signal[14] = 200.0;
        for (w, bin) in [(1.0, 0), (0.0, 1999)] {
            weight[7] = w;
            let (scene, plan) = row(&signal, &weight, &[0]);
            let tiles = search(&scene.cube(), &plan, scene.whole(), 15).unwrap();
            assert_eq!(
                tiles[0].scatter,
                Some((f64::from(bin) + 0.5) / 20.0 * 1.4826)
            );
        }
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
