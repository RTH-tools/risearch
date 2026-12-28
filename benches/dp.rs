//! Benchmark Gotoh extension over the DP grid: left, right, repeated extensions
//!
//! Run with: cargo bench --bench dp --features bench

use std::hint::black_box;

use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};
use risearch::bench_only::{GotohModel, ScoringModel};
use risearch::types::{Base, DsmId, Energy};

// Deterministic PRNG (linear congruential), no external dependency.

struct SimpleLcg {
    state: u64,
}

impl SimpleLcg {
    const A: u64 = 6364136223846793005;
    const C: u64 = 1442695040888963407;

    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    /// Generate next pseudo-random u64
    fn next(&mut self) -> u64 {
        self.state = self.state.wrapping_mul(Self::A).wrapping_add(Self::C);
        self.state
    }

    /// Generate a random RNA base (A, G, C, U, or N).
    fn next_base(&mut self) -> Base {
        match (self.next() >> 32) % 5 {
            0 => Base::A,
            1 => Base::G,
            2 => Base::C,
            3 => Base::U,
            _ => Base::N,
        }
    }
}

// Sequence generation

/// Generate a pseudo-random RNA sequence.
///
/// Reversing a left flank is the search engine's job, so benches use bases as
/// they are. Direction reaches the kernel only through the transposed scoring
/// model.
fn generate_bases(len: usize, seed: u64) -> Vec<Base> {
    let mut rng = SimpleLcg::new(seed);
    (0..len).map(|_| rng.next_base()).collect()
}

fn model() -> ScoringModel {
    ScoringModel::load(&DsmId::from("t04"), 37, Energy::from_kcal(0.0)).unwrap()
}

/// The `n` bases ending at `anchor`, as a left extension's window would cover.
/// Clamped at the sequence start so the window shrinks rather than panicking.
fn before(src: &[Base], anchor: usize, n: usize) -> &[Base] {
    &src[(anchor + 1).saturating_sub(n)..=anchor]
}

/// The `n` bases starting at `anchor`, as a right extension's window would cover.
/// Clamped at the sequence end so the window shrinks rather than panicking.
fn from(src: &[Base], anchor: usize, n: usize) -> &[Base] {
    let tail = &src[anchor..];
    &tail[..tail.len().min(n)]
}

// Benchmarks

fn bench_extend_left(c: &mut Criterion) {
    let mut group = c.benchmark_group("extend_left");
    let mut gotoh = GotohModel::new(&model().transpose());

    for len in [10, 20, 30, 50].iter() {
        group.bench_with_input(BenchmarkId::from_parameter(len), len, |b, &len| {
            let query = generate_bases(100, 12345);
            let target = generate_bases(100, 54321);

            b.iter(|| {
                let q = black_box(&query[..len]).iter();
                let t = black_box(&target[..len]).iter();
                let _ = gotoh.extend_bases(q, t);
            });
        });
    }

    group.finish();
}

fn bench_extend_right(c: &mut Criterion) {
    let mut group = c.benchmark_group("extend_right");
    let mut gotoh = GotohModel::new(&model());

    for len in [10, 20, 30, 50].iter() {
        group.bench_with_input(BenchmarkId::from_parameter(len), len, |b, &len| {
            let query = generate_bases(100, 12345);
            let target = generate_bases(100, 54321);
            let q_end = 49;
            let t_end = 49;

            b.iter(|| {
                let q = black_box(from(&query, q_end, len)).iter();
                let t = black_box(from(&target, t_end, len)).iter();
                let _ = gotoh.extend_bases(q, t);
            });
        });
    }

    group.finish();
}

/// 100 left and right extension pairs, as a search does for 100 seeds.
fn bench_many_extensions(c: &mut Criterion) {
    let mut group = c.benchmark_group("many_extensions");
    group.sample_size(10);
    let model = model();
    let mut gotoh_right = GotohModel::new(&model);
    let mut gotoh_left = GotohModel::new(&model.transpose());

    group.bench_function("100_extensions_len30", |b| {
        let queries: Vec<Vec<Base>> = (0..10)
            .map(|i| generate_bases(100, 1000 + i as u64))
            .collect();
        let targets: Vec<Vec<Base>> = (0..10)
            .map(|i| generate_bases(100, 5000 + i as u64))
            .collect();

        b.iter(|| {
            let mut total_score = Energy::default();

            // Simulate 100 search hit extensions (10 query x 10 target combinations)
            for (q_idx, query) in queries.iter().enumerate() {
                for (t_idx, target) in targets.iter().enumerate() {
                    // Anchor positions based on indices for variety
                    let q_start = (50 + q_idx) % query.len();
                    let t_start = (50 + t_idx) % target.len();
                    let q_end = if q_start + 30 < query.len() {
                        q_start + 30
                    } else {
                        query.len() - 1
                    };
                    let t_end = if t_start + 30 < target.len() {
                        t_start + 30
                    } else {
                        target.len() - 1
                    };

                    // Left extension: the window is the 30 symbols before the anchor.
                    let q = black_box(before(query, q_start, 30)).iter();
                    let t = black_box(before(target, t_start, 30)).iter();
                    let (score, ..) = gotoh_left.extend_bases(q, t);
                    total_score = total_score + score;

                    // Right extension: whatever remains after the anchor, up to 30.
                    let q = black_box(from(query, q_end, 30)).iter();
                    let t = black_box(from(target, t_end, 30)).iter();
                    let (score, ..) = gotoh_right.extend_bases(q, t);
                    total_score = total_score + score;
                }
            }

            black_box(total_score);
        });
    });

    group.finish();
}

criterion_group!(
    benches,
    bench_extend_left,
    bench_extend_right,
    bench_many_extensions
);
criterion_main!(benches);
