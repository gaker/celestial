# Stacking on Moving Sources

Average fifty registered frames and the stars get cleaner, but an asteroid
disappears. It sits on a different pixel in each frame, so averaging spreads
its light into a streak too faint to see. If you knew how it moved, you could
shift each frame to follow it, and its light would pile up on one pixel. You
usually don't know, so you try many motions and keep the best one at every
pixel.

`track_stack::search` does that. Here a source too faint to see in any one
frame crosses 40 frames of noise at 0.5 pixels per frame:

```rust,ignore
use celestial_images::track_stack::{search, Cube, Offset, Region, TrackGroup, TrackPlan};

const FRAMES: usize = 40;
const SIZE: usize = 64;

fn shift(speed: f64, frame: usize) -> i32 {
    (speed * (frame as f64 - 20.0)).round() as i32
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Noise with standard deviation 1, from a small generator so that the
    // example always gives the same numbers.
    let mut state = 88172645463325252u64;
    let mut uniform = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 40) as f32 / (1u32 << 24) as f32
    };
    let mut signal: Vec<f32> = (0..FRAMES * SIZE * SIZE)
        .map(|_| (0..12).map(|_| uniform()).sum::<f32>() - 6.0)
        .collect();
    for frame in 0..FRAMES {
        let x = 32 + shift(0.5, frame);
        signal[(frame * SIZE + 30) * SIZE + x as usize] += 1.5;
    }
    let weight = vec![1.0; signal.len()];

    // One group per trial speed, from -1 to 1 pixel per frame.
    let speeds: Vec<f64> = (-10..=10).map(|i| f64::from(i) / 10.0).collect();
    let groups = speeds
        .iter()
        .map(|&v| TrackGroup {
            segment_offsets: vec![Offset { x: 0, y: 0 }],
            frame_offsets: (0..FRAMES).map(|f| Offset { x: shift(v, f), y: 0 }).collect(),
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
    println!("score {:.1}, scatter {:.2}", tile.score[best], tile.scatter.ok_or("no samples")?);
    Ok(())
}
```

```text
pixel (32, 30)
speed 0.5 pixels per frame
score 10.6, scatter 1.00
```

The source is 1.5 times the noise in one frame, which is nothing: hundreds of
pixels in every frame are brighter. Following it for 40 frames multiplies that
by √40.

## What goes in

`signal` and `weight` hold all frames one after another, each row by row. The
score of a track is the sum of `signal` along it, divided by the square root of
the sum of `weight`. For plain frames with noise of standard deviation σ, pass
`value / σ²` and `1 / σ²`, and the score is the signal-to-noise ratio. To search
for point sources, convolve the frames with the point spread function first.

The units of your images don't matter: multiply every frame by a thousand, and
the scores stay the same.

Give bad pixels zero signal and zero weight. Pixels outside the frame count that
way too, so tracks may leave the image. `search` checks all samples first. NaN,
infinite values, negative weights and a signal where the weight is zero are
errors, and so are values too large to add up in `f32`.

`search` only knows about whole-pixel offsets, measured from where the source is
at a reference time you choose. That keeps the motion model yours: straight
lines, the curve Earth's orbit adds, or an ephemeris all work.

## Many tracks at once

A real search tries thousands of motions, and most of them are nearly the same
over a short time. A `TrackPlan` uses that:

- **Segments** split the frames into a few stretches of time.
- **A group** holds similar tracks. Its frames are summed once per segment, along
  the group's own path.
- **Each track** in the group adds up those segment sums, shifted to its own
  positions.

`frame_offsets` are relative to the group's `segment_offsets` entry for that
frame's segment. The offsets in `tracks` are relative to the reference position,
one per segment. A track then differs from its exact path by a pixel or so
inside a segment, so use groups narrow enough that this stays below the width of
your point spread function.

## What comes out

The region is searched in square tiles, in parallel, and each `TileResult` has
the best score and its track number for every start pixel. Tracks are numbered in
plan order. If two tracks tie, the first wins. A pixel where nothing scores above
zero, or where no track has any weight, has score 0 and track 0. The result doesn't depend on the number of threads.

Each call to `search` shares a 1.5 GiB workspace budget across its tiles.
The search processes fewer tiles at once as the space needed per tile grows.
If even one tile exceeds the budget, the error reports the required bytes.
Try a smaller tile if this happens.

Each group needs a separate rectangle for each populated segment. The
search reads directly from the input frames and sizes the rectangle from
the spread of track positions along each axis. For example, if the tracks
span four pixels horizontally and two vertically, a 128 × 128 tile needs a
132 × 130 segment sum, however far the group has moved. If adding a track
would make either span exceed the tile size, the search starts a new group
at that track. This preserves track numbering and the order used for ties.

The budget covers temporary tile buffers. Allow additional memory for the
input cube, plan, bookkeeping and returned tiles. Scores and track numbers
together use eight bytes per pixel in the search region.

## Reading scatter

`scatter` estimates the noise scale of **individual track scores** in a tile.
The search samples scores of both signs before it picks a winner. For
zero-centered Gaussian noise, the median absolute score is about 0.6745
times the standard deviation. Multiplying by 1.4826 gives an estimate of
that standard deviation. Expect a value near 1 if the frames have independent
noise and the weights describe its variance correctly.

The estimate assumes a center of zero. A persistent residual from subtracting
a star can raise it even when the noise in each frame stays the same.
Nearby tracks also share pixels, so they give less independent information
than their count suggests.

The search samples tracks 0, 16, 32, … in plan order at pixels 0, 7, 14, …
in row order within each tile. It skips pairs with zero total weight and
returns `None` if none remain. It groups absolute scores into bins of width
0.05, pooling everything from 99.95 up in the last bin. It uses the midpoint
of the bin containing the lower median, then applies the scale factor. One
bin changes `scatter` by about 0.074.

Check how those strides line up with your data. For instance, if you list
32 directions around a circle at each speed, the sample sees only two
opposite directions. A tile width divisible by seven samples the same
columns in every row. Reordering tracks or changing tile boundaries can
therefore change `scatter` even when the winning scores stay the same.

## Choosing a detection threshold

Dividing a winning score by `scatter` can help compare tiles. A ratio of
five still leaves the question of how often noise alone wins by that much
across all the pixels and motions you tried.

To estimate the false alarm rate for the whole search, run it many times
on simulated frames without moving sources. Match the observing times,
masks, noise correlations and stationary residuals as closely as you can.
Keep the same track order, tiling and candidate cuts. If you rank detections
by score divided by `scatter`, recompute that ratio in each run. Record the
largest value in each run and count how often it reaches your threshold.

Reversing the time order of your own frames is a cheaper check, but only if your
trial motions all point roughly one way. A source moving right looks like one
moving left when time runs backwards, so a set of motions that covers both finds
it again at full strength.

This module needs the `parallel` feature, which is on by default.
