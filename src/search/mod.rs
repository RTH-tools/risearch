//! Search driver for nucleic acid interaction discovery.
//!
//! Queries run in parallel across rayon workers. Each worker seeds one query
//! against the shared [`TargetIndex`], extends each seed with DP, drops hits
//! above `delta_g`, keeps the best hit per bounding box (unless
//! `no_dedup` is set), and passes the query's hits to a [`HitSink`].

pub(crate) mod extension;
#[cfg(test)]
mod metamorphic_tests;
#[cfg(test)]
mod test_support;

use std::collections::{hash_map::Entry, HashMap, HashSet};
use std::ops::Range;
use std::sync::Mutex;

use log::{debug, info};
use rayon::prelude::*;

use self::extension::ExtensionEngine;
pub use self::extension::MAX_EXTENSION;
use crate::config::SearchConfig;
use crate::dsm::ScoringModel;
use crate::error::{Error, Result};
use crate::index::TargetIndex;
use crate::seed::seed_query;
use crate::types::{AlignColumn, Base, Energy, Strand};

/// One accepted interaction between a query span and a target span.
///
/// Ranges are 0-based and half-open (text output prints them 1-based and
/// inclusive). `target_range` addresses the original FASTA target sequence.
///
/// `query_idx` and `target_idx` index into the `queries` slice passed to
/// [`run_search`] and into [`TargetIndex`].
///
/// `alignment` is populated only when
/// [`ExtendConfig::build_alignment`](crate::ExtendConfig) is enabled.
#[derive(Debug, Clone)]
pub struct SearchHit {
    /// Position in the queries passed to [`run_search`].
    pub query_idx: u32,
    /// Position in the [`TargetIndex`].
    pub target_idx: u32,
    /// Paired query span.
    pub query_range: Range<usize>,
    /// Paired target span.
    pub target_range: Range<usize>,
    /// Target strand the duplex lies on.
    pub strand: Strand,
    /// Free energy of the duplex.
    pub energy: Energy,
    // Boxed slice drops Vec's capacity word so SearchHit stays cache-line sized (64 B on 64-bit).
    /// Resolved duplex columns, or `None` if traceback was disabled.
    pub alignment: Option<Box<[AlignColumn]>>,
}

#[cfg(target_pointer_width = "64")]
const _: () = assert!(std::mem::size_of::<SearchHit>() == 64);

/// Destination for hits produced by [`run_search`].
///
/// [`run_search`] calls [`consume`](Self::consume) at most once per
/// `query_idx`, from rayon worker threads in arbitrary order, so
/// implementations use interior mutability through `&self`. Do formatting or
/// conversion before locking, and lock once per call.
pub trait HitSink: Sync {
    /// Receive all surviving hits for one query.
    fn consume(&self, query_idx: usize, hits: Vec<SearchHit>) -> Result<()>;

    /// Finalize the sink after every query succeeds.
    ///
    /// Called even when zero hits were produced, so file-backed sinks can
    /// create or truncate an empty output. Not called if validation or search
    /// fails.
    fn flush(&self) -> Result<()> {
        Ok(())
    }
}

/// Collects all hits into a single `Vec`.
///
/// Memory grows with the total hit count; use a streaming [`HitSink`] for
/// large searches.
#[derive(Default)]
pub struct VecSink(Mutex<Vec<SearchHit>>);

impl VecSink {
    /// Unwrap the collected hits.
    pub fn into_hits(self) -> Vec<SearchHit> {
        self.0.into_inner().unwrap()
    }
}

impl HitSink for VecSink {
    fn consume(&self, _query_idx: usize, hits: Vec<SearchHit>) -> Result<()> {
        self.0.lock().unwrap().extend(hits);
        Ok(())
    }
}

/// Search `queries` against `targets`, streaming each query's hits to `sink`.
///
/// Queries run in parallel on the active rayon thread pool. Each worker reuses
/// its extension buffers and deduplication table across queries, so working
/// memory scales with active workers and whatever `sink` retains.
///
/// Queries reach `sink` in completion order, so output order is not guaranteed
/// across runs. The set of hits is deterministic; callers that need a fixed
/// order must sort.
///
/// `queries` must contain at least one `(id, sequence)` record with unique IDs
/// and non-empty sequences. Validation errors leave `sink` untouched.
/// Once workers start, an error can leave partial results in `sink`.
/// `query_idx` passed to [`HitSink::consume`] and stored in
/// [`SearchHit::query_idx`] is the position in `queries`.
pub fn run_search(
    queries: &[(String, Vec<Base>)],
    targets: &TargetIndex,
    opts: &SearchConfig,
    sink: &dyn HitSink,
) -> Result<()> {
    opts.validate()?;
    validate_queries(queries, opts)?;
    let model = ScoringModel::load(
        opts.score.params,
        opts.score.params_file.as_deref(),
        opts.score.temperature,
    )?;

    info!(
        "Starting search: {} queries x {} targets",
        queries.len(),
        targets.target_count(),
    );
    debug!("Search config: {opts:?}");

    queries.par_iter().enumerate().try_for_each_init(
        || SearchWorker::new(opts, &model),
        |worker, (query_idx, (id, query))| {
            let hits = worker
                .search(query_idx, query, targets)
                .map_err(|err| match err {
                    Error::Index(msg) => Error::Index(format!("query '{id}': {msg}")),
                    other => other,
                })?;
            sink.consume(query_idx, hits)
        },
    )?;
    sink.flush()?;

    info!("Search complete");
    Ok(())
}

/// Validate query count, uniqueness, length limits, and seed intervals up front.
fn validate_queries(queries: &[(String, Vec<Base>)], opts: &SearchConfig) -> Result<()> {
    if queries.is_empty() {
        return Err(Error::Input("No query sequences provided".into()));
    }
    if queries.len() > u32::MAX as usize {
        return Err(Error::Input(format!(
            "{} queries; at most {} are supported",
            queries.len(),
            u32::MAX
        )));
    }

    let mut seen = HashSet::with_capacity(queries.len());
    for (id, seq) in queries {
        if !seen.insert(id.as_str()) {
            return Err(Error::Input(format!(
                "Duplicate query id '{id}' across inputs"
            )));
        }
        if seq.is_empty() {
            return Err(Error::Input(format!("Query '{id}' has an empty sequence")));
        }
        let extension = opts.extend.limit().unwrap_or(seq.len());
        if extension > MAX_EXTENSION {
            return Err(Error::Config(format!(
                "query '{id}' ({} nt) asks for up to {extension} bases on each side, above the \
                 limit of {MAX_EXTENSION}. Set max extension to {MAX_EXTENSION} or less.",
                seq.len()
            )));
        }
        opts.seed
            .resolve(seq.len())
            .map_err(|err| Error::Config(format!("Invalid seed spec for query '{id}': {err}")))?;
    }
    Ok(())
}

/// Per-thread reusable extension and deduplication state.
struct SearchWorker<'a> {
    opts: &'a SearchConfig,
    extension: ExtensionEngine<'a>,
    /// Query and stored target range of each hit; the latter implies its strand.
    dedup: HashMap<(Range<usize>, Range<usize>), usize>,
}

impl<'a> SearchWorker<'a> {
    fn new(opts: &'a SearchConfig, model: &'a ScoringModel) -> Self {
        Self {
            opts,
            extension: ExtensionEngine::new(opts.extend.limit(), model, opts.score.penalty),
            dedup: HashMap::new(),
        }
    }

    /// Seed, extend, filter, and optionally deduplicate hits for one query.
    fn search(
        &mut self,
        query_idx: usize,
        query: &[Base],
        targets: &TargetIndex,
    ) -> Result<Vec<SearchHit>> {
        let opts = self.opts;
        let target = targets.view();
        let mut hits = Vec::new();
        self.dedup.clear();

        seed_query(query, targets, &opts.seed, |seed| {
            let ext = self.extension.extend_seed(query, target, &seed);
            if ext.energy > opts.filter.delta_g {
                return;
            }

            let make_hit = || {
                let alignment = opts
                    .extend
                    .build_alignment
                    .then(|| self.extension.materialize_alignment(query, target, &seed));
                let (target_idx, strand, target_range) = targets.locate(ext.target_range.clone());
                SearchHit {
                    query_idx: query_idx as u32,
                    target_idx: target_idx as u32,
                    query_range: ext.query_range.clone(),
                    target_range,
                    strand,
                    energy: ext.energy,
                    alignment,
                }
            };

            if opts.filter.no_dedup {
                hits.push(make_hit());
                return;
            }

            let key = (ext.query_range.clone(), ext.target_range.clone());
            match self.dedup.entry(key) {
                Entry::Vacant(slot) => {
                    slot.insert(hits.len());
                    hits.push(make_hit());
                }
                Entry::Occupied(slot) => {
                    let existing = &mut hits[*slot.get()];
                    if ext.energy > existing.energy
                        || (ext.energy == existing.energy && !opts.extend.build_alignment)
                    {
                        return;
                    }
                    let hit = make_hit();
                    // The alignment settles exact ties, so seed order never does.
                    if (hit.energy, &hit.alignment) < (existing.energy, &existing.alignment) {
                        *existing = hit;
                    }
                }
            }
        })?;

        Ok(hits)
    }
}

#[cfg(test)]
mod tests {
    use super::test_support::{
        agreement_config, collision_config, config, records, search, QUERIES, TARGETS,
    };
    use super::*;
    use rstest::rstest;

    #[test]
    fn no_hits_below_an_unreachable_cutoff() {
        let config = config(|c| c.filter.delta_g = Energy::from_kcal(-100.0));
        let hits = search(&QUERIES, &TARGETS, &config).unwrap();

        assert!(hits.is_empty(), "no duplex reaches -100 kcal/mol");
    }

    #[rstest]
    #[case::negative_penalty(|c: &mut SearchConfig| c.score.penalty = Energy::from_kcal(-0.1), "penalty")]
    #[case::window_below_unlimited(|c: &mut SearchConfig| c.extend.max_extension = -2, "max extension")]
    #[case::temperature_out_of_range(|c: &mut SearchConfig| c.score.temperature = 51, "temperature")]
    #[case::half_set_seed_interval(|c: &mut SearchConfig| c.seed.seed_start = Some(2), "together")]
    fn run_search_validates_configs_constructed_without_clap(
        #[case] edit: fn(&mut SearchConfig),
        #[case] message: &str,
    ) {
        let err = search(&QUERIES, &TARGETS, &config(edit)).unwrap_err();
        assert!(err.to_string().contains(message), "{err}");
    }

    /// Records what the driver does to its sink.
    #[derive(Default)]
    struct Spy {
        consumed: Mutex<Vec<usize>>,
        flushes: Mutex<usize>,
    }

    impl HitSink for Spy {
        fn consume(&self, query_idx: usize, hits: Vec<SearchHit>) -> Result<()> {
            assert!(hits
                .iter()
                .all(|hit| usize::try_from(hit.query_idx).unwrap() == query_idx));
            self.consumed.lock().unwrap().push(query_idx);
            Ok(())
        }

        fn flush(&self) -> Result<()> {
            *self.flushes.lock().unwrap() += 1;
            Ok(())
        }
    }

    /// The [`HitSink`] contract the in-tree sinks depend on: every query is
    /// consumed exactly once, every hit in a batch carries the `query_idx`
    /// handed alongside it, and the sink is flushed once at the end, hits or not.
    #[rstest]
    #[case::with_hits(collision_config())]
    #[case::without_hits(config(|c| c.filter.delta_g = Energy::from_kcal(-100.0)))]
    fn driver_consumes_each_query_once_then_flushes(#[case] config: SearchConfig) {
        let spy = Spy::default();
        run_search(&QUERIES, &TARGETS, &config, &spy).unwrap();

        let mut consumed = spy.consumed.into_inner().unwrap();
        consumed.sort_unstable();
        assert_eq!(consumed, (0..QUERIES.len()).collect::<Vec<_>>());
        assert_eq!(spy.flushes.into_inner().unwrap(), 1);
    }

    /// The sink is built before the config is validated, so a rejected run
    /// must not reach it.
    #[test]
    fn rejected_run_never_reaches_the_sink() {
        let queries = records(&[("longq", &"A".repeat(257))]);
        let config = config(|c| c.extend.max_extension = -1);
        let spy = Spy::default();

        assert!(run_search(&queries, &TARGETS, &config, &spy).is_err());
        assert!(spy.consumed.into_inner().unwrap().is_empty());
        assert_eq!(spy.flushes.into_inner().unwrap(), 0);
    }

    #[test]
    fn run_search_rejects_empty_queries() {
        let err = search(&[], &TARGETS, &SearchConfig::default()).unwrap_err();
        assert!(matches!(err, Error::Input(_)), "{err}");
    }

    #[test]
    fn run_search_rejects_empty_query_sequence() {
        let queries = records(&[("q1", "")]);
        let err = search(&queries, &TARGETS, &SearchConfig::default()).unwrap_err();
        assert!(matches!(err, Error::Input(_)), "{err}");
    }

    #[test]
    fn run_search_rejects_duplicate_query_ids() {
        let queries = records(&[("q1", "ACGUACGU"), ("q1", "UUUUAAAA")]);
        let err = search(&queries, &TARGETS, &SearchConfig::default()).unwrap_err();
        assert!(matches!(err, Error::Input(_)), "{err}");
        assert!(err.to_string().contains("Duplicate"), "{err}");
    }

    #[test]
    fn run_search_rejects_seed_interval_outside_query() {
        let queries = records(&[("q1", "ACGUA")]);
        let cfg = config(|c| {
            c.seed.seed_start = Some(2);
            c.seed.seed_end = Some(10);
            c.seed.seed_length = Some(2);
        });
        let err = search(&queries, &TARGETS, &cfg).unwrap_err();
        assert!(matches!(err, Error::Config(_)), "{err}");
    }

    /// The fields dedup collapses on, within one query.
    fn hit_box(hit: &SearchHit) -> (u32, u32, Strand, usize, usize, usize, usize) {
        (
            hit.query_idx,
            hit.target_idx,
            hit.strand,
            hit.query_range.start,
            hit.query_range.end,
            hit.target_range.start,
            hit.target_range.end,
        )
    }

    /// Default dedup keeps exactly one hit per bounding box, and that hit carries
    /// the minimum energy among the box's collapsed candidates. `--no-dedup`
    /// reproduces the full per-seed hit set.
    #[rstest]
    fn dedup_keeps_one_min_energy_hit_per_box(
        #[values(SearchConfig::default, agreement_config, collision_config)]
        preset: fn() -> SearchConfig,
    ) {
        let config = preset();
        let mut nodedup = config.clone();
        nodedup.filter.no_dedup = true;

        let raw = search(&QUERIES, &TARGETS, &nodedup).unwrap();
        let dedup = search(&QUERIES, &TARGETS, &config).unwrap();
        assert!(!dedup.is_empty(), "corpus must yield hits");
        assert!(
            dedup.len() < raw.len(),
            "dedup must remove overlapping hits"
        );

        let mut min_energy = HashMap::new();
        for hit in &raw {
            min_energy
                .entry(hit_box(hit))
                .and_modify(|energy| *energy = hit.energy.min(*energy))
                .or_insert(hit.energy);
        }
        let kept: HashMap<_, _> = dedup.iter().map(|hit| (hit_box(hit), hit.energy)).collect();

        assert_eq!(kept.len(), dedup.len(), "duplicate box survived dedup");
        assert_eq!(kept, min_energy, "each box must keep its minimum energy");
    }

    /// Two seeds flanking this 3×4 `GAG/GAAG` internal loop keep both stabilizing `G·G`
    /// closings (`CG/GG` and `GG/GC`) and place the target bulge strictly inside,
    /// yielding two alignments with identical step multisets (closing, extension,
    /// `2 × asymmetry.target`, closing). Dedup must keep the least alignment
    /// (`PPPPUUTUPPPP < PPPPUTUUPPPP`).
    #[test]
    fn an_exact_tie_keeps_the_least_alignment() {
        let dedup_config = config(|c| {
            c.seed.seed_length = Some(4);
            c.filter.delta_g = Energy::from_kcal(0.0);
        });
        let raw_config = config(|c| {
            c.seed.seed_length = Some(4);
            c.filter.delta_g = Energy::from_kcal(0.0);
            c.filter.no_dedup = true;
        });
        let raw = search_pair("CCACGAGGAAC", "GUUCGAAGGUGG", &raw_config).unwrap();
        let best_energy = raw.iter().map(|h| h.energy).min().unwrap();
        let tied: Vec<String> = raw
            .iter()
            .filter(|h| h.energy == best_energy)
            .map(|h| {
                h.alignment
                    .as_ref()
                    .unwrap()
                    .iter()
                    .map(|c| c.code())
                    .collect()
            })
            .collect();
        assert!(
            tied.contains(&"PPPPUUTUPPPP".to_string())
                && tied.contains(&"PPPPUTUUPPPP".to_string()),
            "expected an exact energy tie between both placements, got {tied:?}"
        );

        let hits = search_pair("CCACGAGGAAC", "GUUCGAAGGUGG", &dedup_config).unwrap();
        assert_eq!(hits.len(), 1, "dedup must keep one hit per box");
        let kept = hits[0].alignment.as_ref().unwrap();
        let kept: String = kept.iter().map(|column| column.code()).collect();
        assert_eq!(kept, "PPPPUUTUPPPP");
    }

    /// The deduped set must be stable across runs. Raw-hit comparisons cannot
    /// show this, because they bypass deduplication.
    #[rstest]
    fn dedup_result_is_deterministic(
        #[values(SearchConfig::default, agreement_config, collision_config)]
        preset: fn() -> SearchConfig,
    ) {
        let config = preset();
        let boxes = || {
            let hits = search(&QUERIES, &TARGETS, &config).unwrap();
            let mut boxes: Vec<_> = hits.iter().map(|hit| (hit_box(hit), hit.energy)).collect();
            boxes.sort();
            boxes
        };

        let first = boxes();
        assert!(!first.is_empty(), "corpus must yield hits");
        assert_eq!(
            first,
            boxes(),
            "deduped set must not depend on hash/iteration order"
        );
    }

    /// Reverse complement, so `revcomp(q)` forms a full antiparallel duplex with `q`.
    fn revcomp(seq: &str) -> String {
        seq.bytes()
            .rev()
            .map(|b| {
                let base = Base::from_ascii(b).unwrap();
                char::from(base.complement().to_ascii().to_ascii_uppercase())
            })
            .collect()
    }

    /// Deterministic pseudo-random RNA (LCG), for inputs too long to write by hand.
    fn pseudo_random_rna(len: usize, seed: u64) -> String {
        let mut state = seed;
        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                match (state >> 33) % 4 {
                    0 => 'A',
                    1 => 'C',
                    2 => 'G',
                    _ => 'U',
                }
            })
            .collect()
    }

    /// Unlimited extension bridges a mismatch near the 3' end that seed-only (`-l 0`) stops before.
    #[test]
    fn unlimited_extends_past_the_exact_seed_to_the_query_end() {
        // Perfect 30-nt duplex, then one base near the 3' end mutated to break exact
        // matching there. The seeder stops before the mismatch; only DP extension
        // can bridge it and pair the final bases.
        const N: usize = 30;
        const BREAK: usize = 27; // mismatch position; indices 28,29 stay complementary

        let mut query: Vec<char> = pseudo_random_rna(N, 0x07).chars().collect();
        let target = revcomp(&query.iter().collect::<String>());
        // In an antiparallel duplex query index i pairs target index N-1-i. Setting
        // the query base equal to its opposing target base guarantees a mismatch
        // (identical bases never pair), without touching neighboring positions.
        let opposing = target.as_bytes()[N - 1 - BREAK] as char;
        query[BREAK] = opposing;
        let query: String = query.into_iter().collect();

        // The default penalty of zero keeps added base pairs favorable, so
        // extension actually runs.
        let with_window = |window| {
            let config = config(|c| {
                c.seed.seed_length = Some(7);
                c.extend.max_extension = window;
                c.filter.delta_g = Energy::from_kcal(-8.0);
            });
            search_pair(&query, &target, &config).unwrap()
        };
        let seed_only = with_window(0);
        let unlimited = with_window(-1);

        assert!(!seed_only.is_empty(), "seed-only search must produce a hit");
        assert!(
            seed_only.iter().all(|h| h.query_range.end < N),
            "seed-only (`-l 0`) must stop at the mismatch, not reach the 3' end; got {:#?}",
            seed_only
        );
        assert!(
            unlimited
                .iter()
                .any(|h| h.query_range == (0..N) && h.energy.to_kcal() < 0.0),
            "unlimited extension must cross the mismatch and reach the query 3' end; got {:#?}",
            unlimited
        );
    }

    #[rstest]
    #[case::fixed(20, 256)]
    #[case::whole_query(256, -1)]
    fn the_longest_extension_is_accepted(#[case] query_len: usize, #[case] max_extension: i32) {
        let query = pseudo_random_rna(query_len, 0x5151_2323);
        let config = config(|c| c.extend.max_extension = max_extension);

        search_pair(&query, &revcomp(&query), &config).unwrap();
    }

    #[rstest]
    #[case::fixed(20, 257)]
    #[case::whole_query(257, -1)]
    fn one_base_more_is_rejected(#[case] query_len: usize, #[case] max_extension: i32) {
        let query = pseudo_random_rna(query_len, 0x5151_2323);
        let config = config(|c| c.extend.max_extension = max_extension);

        let err = search_pair(&query, &revcomp(&query), &config).unwrap_err();
        assert!(err.to_string().contains("up to 257 bases"), "{err}");
    }

    /// Search one raw query against one raw target.
    fn search_pair(
        query_text: &str,
        target_text: &str,
        config: &SearchConfig,
    ) -> Result<Vec<SearchHit>> {
        let targets = TargetIndex::build(records(&[("t", target_text)]), None).unwrap();
        search(&records(&[("q", query_text)]), &targets, config)
    }

    fn plant_site(bg: char, total_len: usize, offset: usize, site: &str) -> String {
        let mut target: Vec<char> = std::iter::repeat_n(bg, total_len).collect();
        for (i, c) in site.chars().enumerate() {
            target[offset + i] = c;
        }
        target.into_iter().collect()
    }

    /// A site planted at a known offset comes back at exactly that FASTA span,
    /// on the strand it was planted for.
    #[rstest]
    fn planted_duplex_lands_at_its_fasta_position(
        #[values(Strand::Forward, Strand::Reverse)] strand: Strand,
        #[values((50, 0), (50, 5), (50, 20), (50, 43), (30, 3), (80, 60), (15, 8))] placement: (
            usize,
            usize,
        ),
    ) {
        let query = "UGCAUGU";
        let (target_len, offset) = placement;
        // Forward FASTA is reverse(physical); reverse FASTA is complement(physical).
        let site = match strand {
            Strand::Forward => revcomp(query),
            Strand::Reverse => query.to_string(),
        };
        let target = plant_site('A', target_len, offset, &site);
        let config = config(|c| {
            c.seed.seed_length = Some(query.len() as i64);
            c.seed.no_max_prune = true;
            c.extend.max_extension = 0;
            c.filter.delta_g = Energy::from_kcal(100_000.0);
        });

        let hits = search_pair(query, &target, &config).unwrap();

        let span = (strand, offset..offset + query.len());
        assert!(
            hits.iter()
                .any(|h| (h.strand, h.target_range.clone()) == span),
            "expected {span:?}, got {hits:?}"
        );
    }

    #[cfg(not(miri))]
    mod generated {
        use super::*;
        use crate::dsm::ParamSet;
        use proptest::prelude::*;

        /// Adds up each alignment from the raw model and charges every base once.
        fn assert_energies_add_up(hits: &[SearchHit], config: &SearchConfig) {
            use AlignColumn::{Pair, QueryBulge, TargetBulge};

            let score = &config.score;
            let model = ScoringModel::load(score.params, None, score.temperature).unwrap();
            for hit in hits {
                let alignment = hit.alignment.as_ref().unwrap();
                let Pair(q0, t0) = alignment[0] else {
                    panic!("alignment must start with a pair: {hit:?}");
                };
                let Pair(qn, tn) = *alignment.last().unwrap() else {
                    panic!("alignment must end with a pair: {hit:?}");
                };
                let mut total = model.terminal_pair[q0 as usize][t0 as usize]
                    + model.terminal_pair[qn as usize][tn as usize];
                for step in alignment.windows(2) {
                    total += match (step[0], step[1]) {
                        (Pair(q1, t1), Pair(q2, t2)) => {
                            model.pair_step[q1 as usize][q2 as usize][t1 as usize][t2 as usize]
                        }
                        (Pair(q, t), QueryBulge(_)) | (QueryBulge(_), Pair(q, t)) => {
                            model.bulge_query_edge[q as usize][t as usize]
                        }
                        (Pair(q, t), TargetBulge(_)) | (TargetBulge(_), Pair(q, t)) => {
                            model.bulge_target_edge[q as usize][t as usize]
                        }
                        (QueryBulge(_), QueryBulge(_)) => model.bulge_query_ext,
                        (TargetBulge(_), TargetBulge(_)) => model.bulge_target_ext,
                        other => panic!("unreachable transition {other:?}"),
                    };
                }
                let bases = hit.query_range.len() + hit.target_range.len();
                let expected = model.initiation + Energy(total) + score.penalty * bases;
                assert_eq!(hit.energy, expected, "{hit:?}");
            }
        }

        proptest! {
            #[test]
            fn random_configs_do_not_panic(
                query in prop::collection::vec(0usize..4, 4..17),
                target in prop::collection::vec(0usize..5, 4..25),
                offset in 0usize..32,
                requested_length in 2usize..=12,
                mismatch in 0usize..=2,
                prefix in 0usize..=3,
                suffix in 0usize..=3,
                wobble in any::<bool>(),
                prune in any::<bool>(),
                interval in any::<bool>(),
                reverse in any::<bool>(),
                model in 0usize..4,
                temp in 0usize..9,
                penalty in prop_oneof![Just(0i32), Just(1), Just(500000), 0i32..50000],
                window in prop_oneof![Just(-1i32), Just(0), Just(1), 2i32..20],
                threshold in prop_oneof![Just(i32::MAX), Just(i32::MIN), -100000i32..100000],
            ) {
                let alphabet = b"ACGUN";
                let q: Vec<_> = query.iter().map(|&b| alphabet[b]).collect();
                let length = requested_length.min(q.len()).min(target.len());
                let start = offset % (q.len() - length + 1);
                let mut config = SearchConfig::default();
                config.seed.seed_length = Some(length as i64);
                config.seed.max_mismatches = mismatch;
                config.seed.min_prefix_matches = prefix;
                config.seed.min_suffix_matches = suffix;
                config.seed.seed_wobble = wobble;
                config.seed.no_max_prune = !prune;
                if interval {
                    config.seed.seed_start = Some(start as i64 + 1);
                    config.seed.seed_end = Some((start + length) as i64);
                }
                config.score.params = ParamSet::ALL[model];
                config.score.temperature = [0, 12, 25, 31, 37, 40, 42, 46, 50][temp];
                config.score.penalty = Energy(penalty);
                config.extend.max_extension = window;
                config.filter.delta_g = Energy(threshold);
                let mut planted: Vec<_> = target.iter().map(|&b| alphabet[b]).collect();
                let site = offset % (planted.len() - length + 1);
                let slice = &q[start..start + length];
                // Forward FASTA is revcomp(query); reverse FASTA is query itself.
                let duplex = if reverse {
                    slice.to_vec()
                } else {
                    revcomp(std::str::from_utf8(slice).unwrap()).into_bytes()
                };
                planted[site..site + length].copy_from_slice(&duplex);

                // No-panic: three non-planted variants must survive every config.
                for (qcase, tcase) in [
                    (q.clone(), target.iter().map(|&b| alphabet[b]).collect::<Vec<_>>()),
                    (vec![b'G'; q.len()], vec![b'C'; target.len()]),
                    (vec![b'N'; q.len()], vec![b'N'; target.len()]),
                ] {
                    let hits = search_pair(
                        std::str::from_utf8(&qcase).unwrap(),
                        std::str::from_utf8(&tcase).unwrap(),
                        &config,
                    )
                    .unwrap();
                    assert_energies_add_up(&hits, &config);
                }

                // Planted case: always runs (no-panic), and under permissive
                // configs asserts the planted site produces a covering hit.
                let planted_hits = search_pair(
                    std::str::from_utf8(&q).unwrap(),
                    std::str::from_utf8(&planted).unwrap(),
                    &config,
                )
                .unwrap();
                assert_energies_add_up(&planted_hits, &config);

                let permissive = threshold == i32::MAX
                    && mismatch == 0
                    && prefix <= 1
                    && suffix == 0
                    && !interval
                    && !prune;

                if permissive {
                    let expected_strand = if reverse { Strand::Reverse } else { Strand::Forward };
                    let t_end = site + length;
                    let covers_site = planted_hits.iter().any(|h| {
                        h.strand == expected_strand
                            && h.target_range.start <= site
                            && h.target_range.end >= t_end
                    });
                    prop_assert!(
                        covers_site,
                        "planted site at FASTA {}..{} ({:?}) not covered by {} hits: {:?}",
                        site, t_end, expected_strand,
                        planted_hits.len(),
                        planted_hits.iter()
                            .map(|h| (h.target_range.clone(), char::from(h.strand)))
                            .collect::<Vec<_>>(),
                    );
                }
            }
        }
    }
}
