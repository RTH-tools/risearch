//! Benchmark hit formatting across the output formats
//!
//! Run with: cargo bench --bench format --features bench

use std::hint::black_box;

use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};
use risearch::alignment::AlignColumn;
use risearch::bench_only::format_hit_into;
use risearch::config::OutputFormat;
use risearch::search::SearchHit;
use risearch::types::{Base, Energy, Strand};

fn setup_hit() -> SearchHit {
    let query = [Base::U, Base::G, Base::C, Base::U, Base::G, Base::C];
    let target = [Base::G, Base::U, Base::C, Base::G, Base::U, Base::C];

    let alignment = query
        .iter()
        .copied()
        .zip(target.iter().copied())
        .map(|(q, t)| AlignColumn::Pair(q, t))
        .collect::<Vec<_>>()
        .into_boxed_slice();

    SearchHit {
        query_idx: 0,
        target_idx: 0,
        query_range: 0..6,
        target_range: 0..6,
        strand: Strand::Forward,
        energy: Energy::from_kcal(-10.5),
        alignment: Some(alignment),
    }
}

fn bench_format_hit(c: &mut Criterion) {
    let hit = setup_hit();

    let mut group = c.benchmark_group("hit_formatting");

    for format in [
        OutputFormat::Minimal,
        OutputFormat::Detailed,
        OutputFormat::Cigar,
        OutputFormat::BindingSite,
    ] {
        let mut out = Vec::with_capacity(1024);

        group.bench_with_input(
            BenchmarkId::from_parameter(format!("{:?}", format)),
            &format,
            |b, &fmt| {
                b.iter(|| {
                    out.clear();
                    format_hit_into(
                        &mut out,
                        &hit,
                        "test_query",
                        "test_target",
                        (std::iter::empty(), std::iter::empty()),
                        fmt,
                    );
                    black_box(&out);
                });
            },
        );
    }

    group.finish();
}

criterion_group!(benches, bench_format_hit);
criterion_main!(benches);
