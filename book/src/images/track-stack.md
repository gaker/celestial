# Find Moving Sources with Shift-and-Stack

Average fifty registered frames and the stars get cleaner, but an asteroid
disappears. It's on a different pixel in each frame, so averaging spreads its
light into a streak too faint to see. If you knew how it moved, you could shift
each frame to follow it, and its light would pile up on one pixel.

You usually don't know how it moved, so you try many motions and keep the best
one at every pixel. That's shift-and-stack, also called synthetic tracking, and
`track_stack::search` does it. Here a source too faint to see in any one frame
crosses 40 frames of noise:

```rust,ignore
use celestial_images::track_stack::{search, Cube, Offset, Region, TrackGroup, TrackPlan};

const FRAMES: usize = 40;
const SIZE: usize = 64;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // A faint source moving right at 0.5 pixels per frame. It reaches
    // (32, 30) at frame 20.
    let mut signal = noise(FRAMES * SIZE * SIZE);
    for frame in 0..FRAMES {
        let x = 32 + moved(0.5, frame);
        signal[(frame * SIZE + 30) * SIZE + x as usize] += 1.5;
    }
    let weight = vec![1.0; signal.len()];

    // One group per trial speed, from -1 to 1 pixel per frame.
    let speeds: Vec<f64> = (-10..=10).map(|i| f64::from(i) / 10.0).collect();
    let groups = speeds
        .iter()
        .map(|&speed| TrackGroup {
            frame_offsets: (0..FRAMES).map(|f| Offset { x: moved(speed, f), y: 0 }).collect(),
            tracks: vec![vec![Offset { x: 0, y: 0 }]],
        })
        .collect();
    let plan = TrackPlan { segments: vec![0; FRAMES], segment_count: 1, groups };

    let cube = Cube { signal: &signal, weight: &weight, frames: FRAMES, height: SIZE, width: SIZE };
    let region = Region { x: 0, y: 0, width: SIZE, height: SIZE };
    let tiles = search(&cube, &plan, region, SIZE)?;

    let tile = &tiles[0];
    let best = (0..tile.score.len())
        .max_by(|&a, &b| tile.score[a].total_cmp(&tile.score[b]))
        .ok_or("empty tile")?;
    println!("pixel ({}, {})", best % tile.width, best / tile.width);
    println!("speed {:.1} pixels per frame", speeds[tile.track[best] as usize]);
    println!("score {:.1}", tile.score[best]);
    Ok(())
}

// Whole pixels moved between frame 20 and `frame`.
fn moved(speed: f64, frame: usize) -> i32 {
    (speed * (frame as f64 - 20.0)).round() as i32
}

// Noise with standard deviation 1, the same on every run.
fn noise(count: usize) -> Vec<f32> {
    let mut state = 88172645463325252u64;
    let mut uniform = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 40) as f32 / (1u32 << 24) as f32
    };
    (0..count).map(|_| (0..12).map(|_| uniform()).sum::<f32>() - 6.0).collect()
}
```

```text
pixel (32, 30)
speed 0.5 pixels per frame
score 10.6
```

The source is 1.5 times the noise in one frame, which is nothing: hundreds of
pixels in every frame are brighter. Adding 40 frames along its path multiplies
its light by 40 and the noise by only √40, so you'd expect a signal-to-noise
ratio of 1.5 × √40, or 9.5. The noise under this source happened to add a
little more.

The pixel is where the source was at frame 20, because `moved` measures from
there. You choose that reference time.

## Take the stars out first

Real frames have stars in them, thousands of times brighter than what you're
looking for. A trial motion that crosses one in a frame or two beats every
asteroid in the field. So before you search, subtract everything that stays
still, and mask what doesn't subtract cleanly:

```rust,ignore
// `bright` is a height above the sky. Star pixels over it are masked.
fn prepare(frames: &[Vec<f32>], bright: f32) -> (Vec<f32>, Vec<f32>) {
    // Remove each frame's sky level first, because it changes through the night.
    let level: Vec<Vec<f32>> = frames
        .iter()
        .map(|frame| {
            let sky = median(frame.clone());
            frame.iter().map(|v| v - sky).collect()
        })
        .collect();
    let pixels = level.first().map_or(0, Vec::len);
    let still: Vec<f32> = (0..pixels)
        .map(|i| median(level.iter().map(|frame| frame[i]).collect()))
        .collect();

    let (mut signal, mut weight) = (Vec::new(), Vec::new());
    for frame in &level {
        let left: Vec<f32> = frame.iter().zip(&still).map(|(v, s)| v - s).collect();
        let sigma = 1.4826 * median(left.iter().map(|v| v.abs()).collect());
        for (&v, &s) in left.iter().zip(&still) {
            let usable = v.is_finite() && s < bright;
            let w = if usable { 1.0 / (sigma * sigma) } else { 0.0 };
            signal.push(if usable { v * w } else { 0.0 });
            weight.push(w);
        }
    }
    (signal, weight)
}

// Skips NaN pixels, which registration often leaves at the borders.
fn median(mut values: Vec<f32>) -> f32 {
    values.retain(|v| v.is_finite());
    values.sort_by(f32::total_cmp);
    let n = values.len();
    if n == 0 {
        return f32::NAN;
    }
    // Average the two middle values. Always taking the upper one would leave a
    // small bias in every pixel, and a track adds it up.
    (values[(n - 1) / 2] + values[n / 2]) / 2.0
}
```

`frames` holds registered images of the same size, each row by row. If haze or
altitude dims some of them, scale them to the same star brightness first, or the
stars won't cancel.

The median over time at each pixel is the part that stays still. An asteroid
crosses any one pixel too quickly to change it. Bright stars leave noisy remains
even after the subtraction, so pixels above `bright` get zero signal and zero
weight, and tracks pass over them without counting them.

Dividing by the noise variance σ² makes a noisy frame count for less. `search`
adds up `signal` along a track and divides by the square root of the summed
`weight`. With `value / σ²` and `1 / σ²` that's the signal-to-noise ratio,
whatever units your images are in.

One step is left. A source's light covers several pixels, but the search reads
one pixel per frame. Gather the light first: convolve each frame's `signal` with
the point spread function (PSF), and its `weight` with the square of the PSF.
Masked pixels then add nothing to their neighbors, and the PSF's own scale
cancels out.

Here's what each step does to a simulated field with 150 stars and 48 frames.
The asteroid's peak is 0.8 times the noise in one frame:

| After this step | Highest score | What it is |
| --- | --- | --- |
| Sky level removed | 13091.0 | a bright star |
| Median subtracted | 230.4 | remains of the same star |
| Bright pixels masked | 6.7 | remains of another star |
| Convolved with the PSF | 8.1 | the asteroid |

In 20 fields like this one, the asteroid had the highest score in 4 after the
third step, and in all 20 after the last.

## Choose the motions to try

Space the trial velocities so that neighbors end up about a pixel apart at the
ends of the run. In a 4-hour run timed from its middle, a step of 0.5 pixels per
hour does that. Wider steps smear the source. Narrower ones cost time, because
halving the step means four times as many velocities, and they give noise more
chances to look like a source.

`search` takes whole-pixel offsets and doesn't care where they came from. That
keeps the motion model yours: straight lines, the curve Earth's orbit adds, or
an ephemeris all work.

The count grows fast. Covering -11 to 11 pixels per hour on both axes at that
step takes 2025 velocities, and adding up all 48 frames for each one repeats a
lot of work, since similar motions barely differ over half an hour. A
`TrackPlan` lets them share it:

- **Segments** split the frames into a few stretches of time.
- **A group** holds similar tracks. Its frames are summed once per segment,
  along the group's own path.
- **Each track** adds up those segment sums, each shifted to where the track is
  in that segment.

This builds such a plan for straight lines:

```rust,ignore
use celestial_images::track_stack::{Offset, TrackGroup, TrackPlan};

const FRAMES_PER_SEGMENT: usize = 8;

fn main() {
    // 48 frames over 4 hours, timed from the middle of the run.
    let times: Vec<f64> = (0..48).map(|f| 4.0 * (f as f64 / 47.0 - 0.5)).collect();

    // Group centers every 2.5 pixels per hour, from -10 to 10 on both axes.
    let mut centers = Vec::new();
    for y in -4..=4 {
        for x in -4..=4 {
            centers.push((2.5 * f64::from(x), 2.5 * f64::from(y)));
        }
    }
    let (plan, velocities) = straight_lines(&times, &centers);
    println!("{} tracks in {} groups", velocities.len(), plan.groups.len());
    println!("{} segments", plan.segment_count);
}

// Also returns the velocity of each track, indexed by track number.
fn straight_lines(times: &[f64], centers: &[(f64, f64)]) -> (TrackPlan, Vec<(f64, f64)>) {
    let segments: Vec<usize> = (0..times.len()).map(|f| f / FRAMES_PER_SEGMENT).collect();
    let middles: Vec<f64> = times
        .chunks(FRAMES_PER_SEGMENT)
        .map(|t| t.iter().sum::<f64>() / t.len() as f64)
        .collect();
    let mut velocities = Vec::new();
    let mut groups = Vec::new();
    for &center in centers {
        // The group's own path, shared by all of its tracks.
        let frame_offsets = times
            .iter()
            .zip(&segments)
            .map(|(&t, &s)| {
                let (at, from) = (moved(center, t), moved(center, middles[s]));
                Offset { x: at.x - from.x, y: at.y - from.y }
            })
            .collect();
        // 25 tracks, 0.5 pixels per hour apart, around the center.
        let mut tracks = Vec::new();
        for y in -2..=2 {
            for x in -2..=2 {
                let v = (center.0 + 0.5 * f64::from(x), center.1 + 0.5 * f64::from(y));
                tracks.push(middles.iter().map(|&t| moved(v, t)).collect());
                velocities.push(v);
            }
        }
        groups.push(TrackGroup { frame_offsets, tracks });
    }
    let plan = TrackPlan { segments, segment_count: middles.len(), groups };
    (plan, velocities)
}

// Whole pixels moved in `t` hours at a velocity in pixels per hour.
fn moved(velocity: (f64, f64), t: f64) -> Offset {
    Offset { x: (velocity.0 * t).round() as i32, y: (velocity.1 * t).round() as i32 }
}
```

```text
2025 tracks in 81 groups
6 segments
```

On the simulated field, this plan took 44 ms on an M4 Max. One group per
velocity, as in the first example, took 384 ms.

The price is a little accuracy. Inside a segment, a track follows its group's
velocity instead of its own. Here they differ by at most 1 pixel per hour on
each axis, which is 0.3 pixels by the end of a segment, and the asteroid scored
8.1 instead of 8.5. Keep that drift well below the width of your PSF, with
narrower groups or shorter segments.

For frame `f` in segment `s`, the search reads the pixel at
`start + track[s] + frame_offsets[f]`. Here `track[s]` moves from the reference
position to the middle of the segment. All tracks in the group share the
motion from there to frame `f`.

## Read the result

`search` splits the region into square tiles and returns a `TileResult` for
each. `score` and `track` hold the best score and the number of the track that
reached it, for every start pixel in the tile, row by row. Tracks are numbered
in plan order, so `velocities[track]` from the example above is the motion.

One source lights up many entries, because nearby pixels and similar motions
catch part of its light. Keep the highest score and drop its neighbors:

```rust,ignore
use celestial_images::track_stack::TileResult;

// Score, x, y and track number of each detection, best first.
fn peaks(tiles: &[TileResult], threshold: f32) -> Vec<(f32, usize, usize, u32)> {
    let mut found = Vec::new();
    for tile in tiles {
        for (i, (&score, &track)) in tile.score.iter().zip(&tile.track).enumerate() {
            if score >= threshold {
                found.push((score, tile.x + i % tile.width, tile.y + i / tile.width, track));
            }
        }
    }
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut kept: Vec<(f32, usize, usize, u32)> = Vec::new();
    for p in found {
        if kept.iter().all(|k| k.1.abs_diff(p.1) > 5 || k.2.abs_diff(p.2) > 5) {
            kept.push(p);
        }
    }
    kept
}
```

If two tracks tie, the first one wins. A pixel where nothing scores above zero
has score 0 and track 0. The results don't depend on the number of threads.

## Is it real?

Try enough pixels and motions, and noise alone will line up somewhere. The first
example makes 86,016 tries: 4096 pixels times 21 speeds. Run 1000 times without
the source, its highest score reached:

| Score | Runs out of 1000 |
| --- | --- |
| 4.0 | 921 |
| 4.5 | 228 |
| 5.0 | 24 |
| 5.5 | 1 |

A score of 5 sounds safe, and here it's a false alarm in about one field out of
40. A larger search has more chances, so its threshold must be higher. Find
yours the same way: simulate frames without a moving source, search them with
the same plan and tiles, and record the highest score of each run. Real noise
isn't as tidy as this example's, so match your observing times, masks,
correlated noise and star remains as closely as you can.

Three things that aren't noise can also score high:

- **Star remains** win at very low speeds, where a track stays on the star for
  most of the run. Leave out motions that cover less than a few PSF widths.
- **A cosmic ray or satellite** needs only one frame. A single pixel at 50 times
  the noise gives every track through it a score of about 7 over 48 frames. Add
  up the winning track again with each segment left out in turn, and use the
  lowest score. In a test on 24 fields with one such pixel each, that removed
  all 50 false detections above 5. It also lost 11 of 95 real ones.
- **Hot pixels** stay put on the sensor, so in registered frames they drift as
  the mount does, and look like a moving source. Remove them before you
  register.

Searching your own frames in reverse time order is a cheaper check than a
simulation, but only if your trial motions all point roughly one way. A source
moving right looks like one moving left when time runs backwards, so a plan that
covers both finds it again at full strength.

## Compare tiles with `scatter`

Noise isn't the same everywhere, and a score of 6 means less in a tile full of
star remains. `scatter` estimates the noise of single track scores in a tile,
before the best one is picked. It's near 1 if the noise is independent from
frame to frame and your weights describe it correctly. Divide a score by its
tile's `scatter` before you compare it with one from another tile. If you set a
threshold on that ratio, simulate the ratio too.

The estimate is the median absolute score times 1.4826, which equals the
standard deviation for Gaussian noise centered on zero. Star remains aren't
centered on zero, so they raise it. So does a mistake in the preparation. When
`median` above returned the upper of the two middle values instead of their
average, `scatter` went from 1.00 to 1.30 on the simulated field.

To stay fast, it samples every 16th track and every 7th pixel of the tile, both
counted from 0. Check that those steps don't line up with a pattern in your
plan. If you list 32 directions around a circle at each speed, the sample only
contains two of them, in opposite directions. In a tile whose width divides by
7, it reads the same columns in every row. Changing the track order or the tile
size can therefore change `scatter` while the scores stay the same.

`scatter` moves in steps of about 0.074, because the scores are counted in bins
0.05 wide. Scores from 99.95 up share the last bin. If no sampled track has any
weight, `scatter` is `None`.

## Pick a tile size

Tiles are searched in parallel, so use at least as many tiles as you have cores.
The simulated field is 256 pixels square. On 16 cores it took 21 ms with
64-pixel tiles, and 44 ms with 128-pixel tiles, because that makes only four.
Very small tiles waste time on their borders, which each tile sums for itself:
32-pixel tiles took 28 ms.

A tile should also be at least as wide as the spread of a group's tracks in any
segment. If it isn't, the search splits the group. The results are the same, but
less work is shared.

Working memory is capped at 1.5 GiB for each call. A 128-pixel tile with six
segments takes about 13 MB, so you won't notice the cap at that size. As tiles
grow, fewer run at once, and a tile that doesn't fit by itself is an error that
gives the bytes it needs. The cap doesn't cover the input, which is 8 bytes per
pixel per frame, or the result, which is 8 bytes per pixel.

## Limits

- **Slow sources subtract themselves.** If a source stays within its own width
  for half the run, it ends up in the median. Use frames from a longer run.
- **Positions are whole pixels.** Each frame is read up to half a pixel off on
  each axis, which costs the most light when the PSF is narrow.
- **Bad samples are errors.** `search` checks the whole cube first. It rejects
  NaN, infinite values, negative weights, a signal where the weight is zero, and
  values too large to add up in `f32`. Tracks may leave the image, and the
  pixels outside count as masked.
- **Offsets are limited** to 1,048,576 pixels on each axis.
- **The `parallel` feature is required.** It's on by default.

## Where next

- [Open and Save Images](./open-and-save.md): load the frames you want to
  search.
- [Pixels and Sky Coordinates](../wcs/pixels-and-sky.md): turn a detection's
  pixel position into right ascension and declination.
- [Stretching for Display](./stretch.md): look at the stacked frames by eye.
