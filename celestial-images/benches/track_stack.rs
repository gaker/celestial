use std::hint::black_box;

use celestial_images::track_stack::{search, Cube, Offset, Region, TrackGroup, TrackPlan};
use criterion::{criterion_group, criterion_main, Criterion};

const FRAMES: usize = 48;
const SEGMENTS: usize = 6;
const FRAMES_PER_SEGMENT: usize = FRAMES / SEGMENTS;

fn plan(tracks: usize) -> TrackPlan {
    let segments: Vec<_> = (0..FRAMES).map(|f| f / FRAMES_PER_SEGMENT).collect();
    let groups = (0..32)
        .map(|g| {
            let position = |frame: usize| {
                let t = frame as i32 - FRAMES as i32 / 2;
                Offset {
                    x: (g % 8 - 4) * t / 5,
                    y: (g / 8 - 2) * t / 5,
                }
            };
            let segment_offsets: Vec<_> = (0..SEGMENTS)
                .map(|s| position(s * FRAMES_PER_SEGMENT + FRAMES_PER_SEGMENT / 2))
                .collect();
            let frame_offsets = segments
                .iter()
                .enumerate()
                .map(|(f, &s)| Offset {
                    x: position(f).x - segment_offsets[s].x,
                    y: position(f).y - segment_offsets[s].y,
                })
                .collect();
            // Neighbouring velocities share the group's path within each segment.
            let tracks = (0..tracks as i32)
                .map(|i| {
                    segment_offsets
                        .iter()
                        .enumerate()
                        .map(|(s, base)| {
                            let t = s as i32 - SEGMENTS as i32 / 2;
                            Offset {
                                x: base.x + (i % 5 - 2) * t / 2,
                                y: base.y + (i / 5 - 2) * t / 2,
                            }
                        })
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
        segment_count: SEGMENTS,
        groups,
    }
}

fn bench_search(c: &mut Criterion) {
    let mut group = c.benchmark_group("track_stack");
    group.sample_size(20);
    // The 253-pixel case also exercises the scalar tail on the right edge.
    for (size, tile, tracks) in [(256, 128, 3), (256, 128, 25), (253, 64, 25)] {
        let signal: Vec<_> = (0..FRAMES * size * size)
            .map(|i| ((i * 137 % 1021) as f32 - 510.0) / 510.0)
            .collect();
        let weight: Vec<_> = signal.iter().map(|s| s.abs() + 0.1).collect();
        let cube = Cube {
            signal: &signal,
            weight: &weight,
            frames: FRAMES,
            width: size,
            height: size,
        };
        let region = Region {
            x: 0,
            y: 0,
            width: size,
            height: size,
        };
        let plan = plan(tracks);
        let name = format!(
            "{size}x{size}_tile{tile}_{}tracks",
            plan.groups.len() * tracks
        );
        group.bench_function(name, |b| {
            b.iter(|| search(black_box(&cube), black_box(&plan), region, tile).unwrap())
        });
    }
    group.finish();
}

criterion_group!(benches, bench_search);
criterion_main!(benches);
