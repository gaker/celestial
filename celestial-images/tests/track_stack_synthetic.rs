// cargo test --frozen --release -p celestial-images --test track_stack_synthetic -- --ignored --nocapture
//
// With parallel (default), each seed supplies three controls and eight
// injections. The 48 frames span 4.42 days with a 0.98 day central gap.
// A valid matched sample with noise sigma has inverse variance weight and
// signal = (noise + source response) * weight. Masks zero both planes.
// The two signs share a noise realization and are paired probes, not independent
// fields. Reversing time is not a null for a bank that searches both directions.
// This is a small matched-map model, not a calibration of survey false alarms.
// No registration errors, crowded fields, source shot noise or PSF variation.
// Only the numerical checks below are assertions. Detection cuts describe the
// experiment and do not set precision tolerances or expected recovery rates.

#![cfg(feature = "parallel")]

use celestial_core::constants::TWOPI;
use celestial_images::track_stack::{search, Cube, Offset, Region, TrackGroup, TrackPlan};

const SEEDS: u64 = 24;
const SIZE: usize = 61;
const AREA: usize = SIZE * SIZE;
const CENTERS: [f64; 6] = [-2.0, -1.35, -0.7, 0.7, 1.35, 2.0];
const SEGMENTS: usize = CENTERS.len();
const PER: usize = 8;
const FRAMES: usize = SEGMENTS * PER;
const DIRECTIONS: usize = 32;
const REGION: Region = Region {
    x: 13,
    y: 13,
    width: 35,
    height: 35,
};

fn day(f: usize) -> f64 {
    CENTERS[f / PER] + (f % PER) as f64 * 0.06 - 0.21
}

#[derive(Clone, Copy)]
struct Motion {
    x: f64,
    y: f64,
    vx: f64,
    vy: f64,
}

impl Motion {
    fn at(self, t: f64) -> (f64, f64) {
        (self.x + t * self.vx, self.y + t * self.vy)
    }

    fn rounded(self, t: f64) -> Offset {
        let (x, y) = self.at(t);
        Offset {
            x: libm::round(x) as i32,
            y: libm::round(y) as i32,
        }
    }
}

// Two rings, equal trial counts. No stationary trial. One group per velocity
// so the effective shifts are exactly the rounded displacements at each epoch.
fn bank() -> (TrackPlan, Vec<Motion>) {
    let mut trials = Vec::new();
    let mut groups = Vec::new();
    for speed in [1.0, 5.0] {
        for i in 0..DIRECTIONS {
            let a = TWOPI * i as f64 / DIRECTIONS as f64;
            let v = Motion {
                x: 0.0,
                y: 0.0,
                vx: speed * libm::cos(a),
                vy: speed * libm::sin(a),
            };
            trials.push(v);
            let bases = CENTERS.map(|t| v.rounded(t));
            let frame_offsets = (0..FRAMES)
                .map(|f| {
                    let b = bases[f / PER];
                    let p = v.rounded(day(f));
                    Offset {
                        x: p.x - b.x,
                        y: p.y - b.y,
                    }
                })
                .collect();
            groups.push(TrackGroup {
                segment_offsets: bases.to_vec(),
                frame_offsets,
                tracks: vec![bases.to_vec()],
            });
        }
    }
    let plan = TrackPlan {
        segments: (0..FRAMES).map(|f| f / PER).collect(),
        segment_count: SEGMENTS,
        groups,
    };
    (plan, trials)
}

struct Random(u64);

impl Random {
    // SplitMix64, open interval, then Box-Muller.
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        (((z ^ (z >> 31)) >> 32) as f64 + 0.5) / 4294967296.0
    }

    fn normal(&mut self) -> f64 {
        libm::sqrt(-2.0 * libm::log(self.uniform())) * libm::cos(TWOPI * self.uniform())
    }
}

#[derive(Clone)]
struct Scene {
    signal: Vec<f32>,
    weight: Vec<f32>,
}

impl Scene {
    // Approximate a unit-sigma Gaussian matched filter with a separable
    // binomial kernel. Each axis has squared norm 70. Mask after filtering.
    fn noise(rng: &mut Random, mask_fraction: f64) -> Self {
        const PAD: usize = SIZE + 4;
        let filter = |p: &[f64], stride: usize| {
            p[0] + 4.0 * p[stride] + 6.0 * p[2 * stride] + 4.0 * p[3 * stride] + p[4 * stride]
        };
        let mut signal = vec![0.0; FRAMES * AREA];
        let mut weight = vec![0.0; FRAMES * AREA];
        for f in 0..FRAMES {
            let sigma = 0.8 + 0.6 * rng.uniform();
            let white: Vec<_> = (0..PAD * PAD).map(|_| rng.normal()).collect();
            let rows: Vec<_> = white
                .as_chunks::<PAD>()
                .0
                .iter()
                .flat_map(|row| row.windows(5).map(|p| filter(p, 1)))
                .collect();
            for j in 0..AREA {
                if rng.uniform() >= mask_fraction {
                    let i = f * AREA + j;
                    weight[i] = (1.0 / (sigma * sigma)) as f32;
                    signal[i] = (filter(&rows[j..], SIZE) / (70.0 * sigma)) as f32;
                }
            }
        }
        Self { signal, weight }
    }

    // Continuous Gaussian autocorrelation response, peak flux in units of
    // the matched noise at sigma=1. No use of trial directions or offsets.
    fn add(&mut self, source: Motion, flux: [f64; FRAMES]) {
        for (f, amplitude) in flux.into_iter().enumerate() {
            let (cx, cy) = source.at(day(f));
            for y in 0..SIZE {
                let dy = y as f64 - cy;
                for x in 0..SIZE {
                    let dx = x as f64 - cx;
                    let i = f * AREA + y * SIZE + x;
                    let response = libm::exp(-0.25 * (dx * dx + dy * dy));
                    self.signal[i] += (amplitude * response) as f32 * self.weight[i];
                }
            }
        }
    }

    fn cube(&self) -> Cube<'_> {
        Cube {
            signal: &self.signal,
            weight: &self.weight,
            frames: FRAMES,
            height: SIZE,
            width: SIZE,
        }
    }
}

#[derive(Clone, Copy, Default)]
struct Sum {
    signal: f32,
    weight: f32,
}

// Independent of tiles, plan decomposition and SIMD. The region has enough
// margin for every velocity. Sum f32 frames first, then f32 segments in order.
fn direct(cube: &Cube, x: usize, y: usize, trial: Motion) -> [Sum; SEGMENTS] {
    let mut sums = [Sum::default(); SEGMENTS];
    for f in 0..FRAMES {
        let p = trial.rounded(day(f));
        let i = f * AREA + (y as i32 + p.y) as usize * SIZE + (x as i32 + p.x) as usize;
        sums[f / PER].signal += cube.signal[i];
        sums[f / PER].weight += cube.weight[i];
    }
    sums
}

fn score(sums: &[Sum; SEGMENTS], omit: Option<usize>) -> f32 {
    let mut total = Sum::default();
    for (s, sum) in sums.iter().enumerate() {
        if Some(s) != omit {
            total.signal += sum.signal;
            total.weight += sum.weight;
        }
    }
    if total.weight > 0.0 {
        total.signal / libm::sqrtf(total.weight)
    } else {
        0.0
    }
}

#[derive(Clone, Copy)]
struct Peak {
    x: usize,
    y: usize,
    track: usize,
    full: f32,
    worst: f32,
    near_star: usize,
}

fn distance2(x: f64, y: f64) -> f64 {
    x * x + y * y
}

impl Peak {
    fn speed(self) -> usize {
        self.track / DIRECTIONS
    }

    fn position(self, trials: &[Motion], f: usize) -> (f64, f64) {
        let p = trials[self.track].rounded(day(f));
        (
            self.x as f64 + f64::from(p.x),
            self.y as f64 + f64::from(p.y),
        )
    }

    // One truth per scene. RMS distance of the sampled path from continuous
    // truth <= 1.5 pixels over all epochs, including masked ones. This tests
    // signed motion as well as position. With symmetric shifts and 3 px
    // suppression, at most one retained peak can match.
    fn matches(self, trials: &[Motion], truth: Motion) -> bool {
        let sum: f64 = (0..FRAMES)
            .map(|f| {
                let (x, y) = self.position(trials, f);
                let (tx, ty) = truth.at(day(f));
                distance2(x - tx, y - ty)
            })
            .sum();
        sum <= 1.5 * 1.5 * FRAMES as f64
    }
}

fn catalog(scene: &Scene, plan: &TrackPlan, trials: &[Motion], star: Option<Motion>) -> Vec<Peak> {
    let cube = scene.cube();
    let run = || search(&cube, plan, REGION, 19).unwrap();
    let tiles = run();
    let mut pixels = Vec::new();
    let repeated = run();
    assert_eq!(tiles.len(), repeated.len());
    for (tile, repeat) in tiles.iter().zip(repeated) {
        assert_eq!(
            (tile.x, tile.y, tile.width, tile.height),
            (repeat.x, repeat.y, repeat.width, repeat.height)
        );
        assert_eq!(tile.score, repeat.score);
        assert_eq!(tile.track, repeat.track);
        assert_eq!(tile.scatter, repeat.scatter);
        for (i, &full) in tile.score.iter().enumerate() {
            let x = tile.x + i % tile.width;
            let y = tile.y + i / tile.width;
            let track = tile.track[i] as usize;
            if i % 97 == 0 || i + 1 == tile.score.len() {
                let mut best = (0.0, 0);
                for (id, &trial) in trials.iter().enumerate() {
                    let value = score(&direct(&cube, x, y, trial), None);
                    if value > best.0 {
                        best = (value, id);
                    }
                }
                assert_eq!((full, track), best, "at ({x}, {y})");
            }
            pixels.push(Peak {
                x,
                y,
                track,
                full,
                worst: 0.0,
                near_star: 0,
            });
        }
    }
    assert_eq!(pixels.len(), REGION.width * REGION.height);
    // Greedy suppression across tiles and speed bins, ties in row-major order.
    // Freeze candidates before any cuts. Never re-optimize a reduced stack.
    pixels.sort_by(|a, b| b.full.total_cmp(&a.full).then((a.y, a.x).cmp(&(b.y, b.x))));
    let mut peaks = Vec::new();
    for mut p in pixels {
        if p.full <= 0.0
            || peaks
                .iter()
                .any(|q: &Peak| distance2(p.x as f64 - q.x as f64, p.y as f64 - q.y as f64) <= 9.0)
        {
            continue;
        }
        let sums = direct(&cube, p.x, p.y, trials[p.track]);
        assert_eq!(p.full, score(&sums, None));
        p.worst = (0..SEGMENTS)
            .map(|s| score(&sums, Some(s)))
            .fold(f32::INFINITY, f32::min);
        if let Some(star) = star {
            p.near_star = (0..FRAMES)
                .filter(|&f| {
                    let (x, y) = p.position(trials, f);
                    distance2(x - star.x, y - star.y) <= 4.0
                })
                .count();
        }
        peaks.push(p);
    }
    peaks
}

// For each field's strongest slow residual-only peak, measure support
// on the actual path. The noise score here uses that path too, not the
// noise field's own winner. Include fields even below the detection cuts.
fn trace_residual(seed: u64, peaks: &[Peak], trials: &[Motion], noise: &Scene, star: Motion) {
    let Some(&p) = peaks.iter().find(|p| p.speed() == 0) else {
        println!("seed {seed:2} no slow peak");
        return;
    };
    let mut near = [0; SEGMENTS];
    for f in 0..FRAMES {
        let (x, y) = p.position(trials, f);
        if distance2(x - star.x, y - star.y) <= 4.0
            && noise.weight[f * AREA + y as usize * SIZE + x as usize] > 0.0
        {
            near[f / PER] += 1;
        }
    }
    let background = direct(&noise.cube(), p.x, p.y, trials[p.track]);
    println!(
        "seed {seed:2} slow star full {:6.3} worst {:6.3} noise {:+6.3} unmasked within 2px {near:?}",
        p.full, p.worst, score(&background, None)
    );
}

struct Pair {
    seed: u64,
    sign: char,
    bin: usize,
    injected: Option<Peak>,
    control: Option<Peak>,
}

#[derive(Clone, Copy, Debug)]
enum Rule {
    Full,
    Worst,
    Veto,
}

impl Rule {
    fn value(self, p: Peak) -> f32 {
        match self {
            Self::Full => p.full,
            Self::Worst => p.worst,
            // Hypothetical caller with a perfect list of residual positions.
            // Veto paths spending at least half the epochs within 2 pixels.
            Self::Veto if p.near_star >= FRAMES / 2 => f32::NEG_INFINITY,
            Self::Veto => p.full,
        }
    }
}

fn report(nulls: &[Vec<Peak>; 3], pairs: &[Pair]) {
    println!("seeds 1..={SEEDS}; null peaks (slow/fast) per {SEEDS} fields each");
    println!(
        "recoveries per {} injections (both signs): new + ambiguous (also matched without mover)",
        2 * SEEDS
    );
    println!("rule   cut    noise   spike   star    clear1  clear5  cross1  cross5");
    let row = |rule: Rule, cut: f32| {
        let pass = |p: Peak| rule.value(p) >= cut;
        print!("{rule:5?} {cut:6.3} ");
        for peaks in nulls {
            let mut counts = [0; 2];
            for &p in peaks {
                if pass(p) {
                    counts[p.speed()] += 1;
                }
            }
            print!(" {:3}/{:<3}", counts[0], counts[1]);
        }
        let mut hits = [[0; 2]; 4];
        for pair in pairs {
            if pair.injected.is_some_and(pass) {
                hits[pair.bin][usize::from(pair.control.is_some_and(pass))] += 1;
            }
        }
        for [new, ambiguous] in hits {
            print!("   {new:3}+{ambiguous}");
        }
        println!();
    };
    let rules = [Rule::Full, Rule::Worst, Rule::Veto];
    for cut in [4.0, 5.0, 6.0, 7.0, 8.0] {
        for rule in rules {
            row(rule, cut);
        }
    }

    // In-sample descriptive operating points. Pool equal numbers of the
    // three control fields. Use the 12th largest score inclusive (print
    // actual counts, including any ties). No fitting to mover outcomes.
    println!("same pooled null budget (12 peaks, inclusive)");
    for rule in rules {
        let mut values: Vec<_> = nulls.iter().flatten().map(|&p| rule.value(p)).collect();
        values.sort_by(|a, b| b.total_cmp(a));
        row(rule, values[11]);
    }

    // Follow individual ordinary recoveries through the two rejection rules.
    // Do not count an ordinary control match as evidence of an injection.
    for rule in [Rule::Worst, Rule::Veto] {
        println!("lost ordinary new matches at cut 5 under {rule:?} (seed and sign)");
        for (bin, name) in ["clear1", "clear5", "cross1", "cross5"].iter().enumerate() {
            let lost: Vec<_> = pairs
                .iter()
                .filter(|pair| {
                    pair.bin == bin
                        && pair
                            .injected
                            .is_some_and(|p| p.full >= 5.0 && rule.value(p) < 5.0)
                        && !pair.control.is_some_and(|p| p.full >= 5.0)
                })
                .map(|pair| format!("{}{}", pair.seed, pair.sign))
                .collect();
            println!("{name} {} [{}]", lost.len(), lost.join(" "));
        }
    }
}

#[test]
#[ignore = "synthetic moving-source experiment; run in release with --nocapture"]
fn stationary_residuals() {
    let (plan, trials) = bank();
    let mut nulls = [Vec::new(), Vec::new(), Vec::new()];
    let mut pairs = Vec::new();
    for seed in 1..=SEEDS {
        let mut rng = Random(seed);
        let star = Motion {
            x: 26.0 + 8.0 * rng.uniform(),
            y: 26.0 + 8.0 * rng.uniform(),
            vx: 0.0,
            vy: 0.0,
        };
        let angle = TWOPI * rng.uniform();
        let noise = Scene::noise(&mut rng, 0.05);
        let mut spike = noise.clone();
        // One 50-sigma outlier in a single unmasked matched-map sample.
        let i = (FRAMES / 2) * AREA + AREA / 2;
        let j = (i..i + AREA / 2).find(|&j| spike.weight[j] > 0.0).unwrap();
        spike.signal[j] += 50.0 * libm::sqrtf(spike.weight[j]);

        // Positive subtraction bias with AR(1) fluctuations, reset at the gap.
        let mut residual = noise.clone();
        let mut state = 0.0;
        residual.add(
            star,
            std::array::from_fn(|f| {
                state = if f % (FRAMES / 2) == 0 {
                    rng.normal()
                } else {
                    0.9 * state + libm::sqrt(0.19) * rng.normal()
                };
                1.8 + 0.4 * state
            }),
        );
        nulls[1].extend(catalog(&spike, &plan, &trials, None));
        for (crossing, scene) in [(false, &noise), (true, &residual)] {
            let known = crossing.then_some(star);
            let control = catalog(scene, &plan, &trials, known);
            if crossing {
                trace_residual(seed, &control, &trials, &noise, star);
            }
            for (speed_bin, speed) in [1.05, 4.95].into_iter().enumerate() {
                for (sign, direction) in [('+', 1.0), ('-', -1.0)] {
                    // Same continuous path in clear and stellar fields. Pass
                    // through the star at an observed epoch before the gap.
                    let vx = direction * speed * libm::cos(angle);
                    let vy = direction * speed * libm::sin(angle);
                    let truth = Motion {
                        x: star.x - day(20) * vx,
                        y: star.y - day(20) * vy,
                        vx,
                        vy,
                    };
                    let mut injected = scene.clone();
                    injected.add(truth, [1.2; FRAMES]);
                    let found = catalog(&injected, &plan, &trials, known);
                    let matched =
                        |peaks: &[Peak]| peaks.iter().copied().find(|p| p.matches(&trials, truth));
                    pairs.push(Pair {
                        seed,
                        sign,
                        bin: usize::from(crossing) * 2 + speed_bin,
                        injected: matched(&found),
                        control: matched(&control),
                    });
                }
            }
            nulls[if crossing { 2 } else { 0 }].extend(control);
        }
    }
    report(&nulls, &pairs);
}

// Independent reference: select the lower median from individual absolute
// scores, then quantize it as the search does. All four sets have weight here.
fn binned_scale(mut values: Vec<f32>) -> f64 {
    let middle = (values.len() - 1) / 2;
    let median = *values.select_nth_unstable_by(middle, f32::total_cmp).1;
    let bin = ((median * 20.0) as usize).min(1999);
    (bin as f64 + 0.5) / 20.0 * 1.4826
}

// The bank has two rings of 32 directions. Stride 16 takes only horizontal
// motion. Rotating by eight places selects vertical motion on the same pixels.
// A 35-pixel row also puts every seventh sample in the same five columns.
fn scatter_reference(scene: &Scene, trials: &[Motion]) -> [f64; 4] {
    let cube = scene.cube();
    let mut all = Vec::new();
    let mut columns = Vec::new();
    let mut horizontal = Vec::new();
    let mut vertical = Vec::new();
    for i in 0..REGION.width * REGION.height {
        let x = REGION.x + i % REGION.width;
        let y = REGION.y + i / REGION.width;
        for (id, &trial) in trials.iter().enumerate() {
            let sums = direct(&cube, x, y, trial);
            if sums.iter().all(|s| s.weight == 0.0) {
                continue;
            }
            let value = score(&sums, None).abs();
            all.push(value);
            if i % 7 == 0 {
                columns.push(value);
                match id % 16 {
                    0 => horizontal.push(value),
                    8 => vertical.push(value),
                    _ => {}
                }
            }
        }
    }
    [all, columns, horizontal, vertical].map(binned_scale)
}

#[test]
#[ignore = "compare scatter sampling with all trials in release with --nocapture"]
fn scatter_sampling() {
    let (mut plan, trials) = bank();
    let mut means = [[0.0; 4]; 3];
    let mut changed = [0; 3];
    for seed in 1..=SEEDS {
        // Draw the same noise in both fields. Only the masks differ.
        let clear = Scene::noise(&mut Random(seed), 0.0);
        let masked = Scene::noise(&mut Random(seed), 0.05);
        let mut residual = masked.clone();
        residual.add(
            Motion {
                x: 30.0,
                y: 30.0,
                vx: 0.0,
                vy: 0.0,
            },
            [1.8; FRAMES],
        );
        for (case, scene) in [&clear, &masked, &residual].into_iter().enumerate() {
            let scales = scatter_reference(scene, &trials);
            let run = |p: &TrackPlan| search(&scene.cube(), p, REGION, REGION.width).unwrap();
            let original = run(&plan);
            plan.groups.rotate_left(8);
            let rotated = run(&plan);
            plan.groups.rotate_right(8);
            assert_eq!(original[0].score, rotated[0].score);
            assert_eq!(original[0].scatter, Some(scales[2]));
            assert_eq!(rotated[0].scatter, Some(scales[3]));
            changed[case] += usize::from(scales[2] != scales[3]);
            for (sum, value) in means[case].iter_mut().zip(scales) {
                *sum += value / SEEDS as f64;
            }
        }
    }
    println!("Mean binned scales over {SEEDS} seeds. Last column counts changes after rotation.");
    println!("scene        all    columns  horizontal vertical changed");
    for (i, name) in ["noise", "masked", "residual"].iter().enumerate() {
        let [a, c, h, v] = means[i];
        println!(
            "{name:10} {a:7.4} {c:8.4} {h:10.4} {v:8.4} {:7}",
            changed[i]
        );
    }
}
