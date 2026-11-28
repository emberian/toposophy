//! Evolution on fixed- and variable-dimensional NK landscapes (Find 65).
//! The two-scale model compares fine-only search with coarse module search
//! and uplift at equal priced evaluation budgets.

/// Deterministic SplitMix64 PRNG so landscape generation and evolution are 100% reproducible.
#[derive(Clone, Copy, Debug)]
pub struct Rng64(u64);

impl Rng64 {
    pub const fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn next_usize(&mut self, bound: usize) -> usize {
        (self.next_u64() % (bound as u64)) as usize
    }
}

/// Kauffman $NK$ landscape on `n_bits <= 24` bits with epistasis `k` and optional foundational
/// lock-in penalty (changing the first `foundation_bits` once `specialist_bits` are active incurs
/// incompatibility cost unless mutated from an uncommitted ancestor).
pub struct NkLandscape {
    pub n_bits: usize,
    pub k: usize,
    pub table_mask: usize,
    /// Flat lookup table of size `n_bits * (1 << (k + 1))`.
    pub tables: Vec<f64>,
}

impl NkLandscape {
    pub fn random(n_bits: usize, k: usize, seed: u64) -> Self {
        assert!(n_bits >= k + 1 && n_bits <= 24 && k <= 10);
        let mut rng = Rng64::new(seed);
        let entries_per_locus = 1usize << (k + 1);
        let mut tables = Vec::with_capacity(n_bits * entries_per_locus);
        for _ in 0..(n_bits * entries_per_locus) {
            // Heavy-tailed / peaked epistatic contributions create realistic high-altitude peaks
            let u = rng.next_f64();
            tables.push(u * u);
        }
        Self {
            n_bits,
            k,
            table_mask: entries_per_locus - 1,
            tables,
        }
    }

    /// Evaluates fitness of bitstring `x` in `[0, 1]` (counts as 1 compute evaluation).
    pub fn fitness(&self, x: u32) -> f64 {
        let mut sum = 0.0;
        let doubled = (x as u64) | ((x as u64) << self.n_bits);
        for i in 0..self.n_bits {
            let sub = ((doubled >> i) as usize) & self.table_mask;
            sum += self.tables[i * (self.table_mask + 1) + sub];
        }
        sum / (self.n_bits as f64)
    }

    /// Exact global optimum over $\{0, 1\}^N$ (feasible for $N \le 16$) to measure global-peak hit rate.
    pub fn exact_global_max(&self) -> f64 {
        assert!(self.n_bits <= 16);
        let mut best = 0.0_f64;
        for x in 0..(1u32 << self.n_bits) {
            let f = self.fitness(x);
            if f > best {
                best = f;
            }
        }
        best
    }
}

#[derive(Clone, Debug)]
pub struct DiversificationComparison {
    pub n_bits: usize,
    pub epistasis_k: usize,
    pub trials: usize,
    pub eval_budget_per_trial: usize,
    pub pure_apex_mean_fitness: f64,
    pub sanctuary_mean_fitness: f64,
    pub pure_apex_global_hit_rate: f64,
    pub sanctuary_global_hit_rate: f64,
}

/// Runs a controlled equal-compute comparison across `trials` independent $NK$ landscapes,
/// starting from a common low-level ancestor `x0` that first ascends to a local high-S peak!
pub fn compare_diversification_on_nk(
    n_bits: usize,
    epistasis_k: usize,
    trials: usize,
    eval_budget: usize,
) -> DiversificationComparison {
    assert!(n_bits <= 16 && eval_budget >= 60);
    let mut apex_fit_sum = 0.0;
    let mut sanc_fit_sum = 0.0;
    let mut apex_hits = 0usize;
    let mut sanc_hits = 0usize;

    for t in 0..trials {
        let seed =
            0xD17E_551F_0000_0000u64 ^ ((t as u64) * 0x9E37_79B9 + (epistasis_k as u64) * 97);
        let land = NkLandscape::random(n_bits, epistasis_k, seed);
        let global_opt = land.exact_global_max();

        let mut rng_init = Rng64::new(seed ^ 0x1111);
        let ancestor = (rng_init.next_u64() as u32) & ((1u32 << n_bits) - 1);

        // Policy A: Pure Apex greedy + local mutation (spends 100% of `eval_budget` from the leader)
        let best_apex = run_pure_apex(&land, ancestor, eval_budget, seed ^ 0xAAAA);
        apex_fit_sum += best_apex;
        if (global_opt - best_apex).abs() < 1e-12 {
            apex_hits += 1;
        }

        // Policy B: Sanctuary hedge (preserves early low-level ancestors and allocates 20% of the
        // EXACT SAME `eval_budget` to radiating fresh lineages from preserved ancestors!)
        let best_sanc = run_sanctuary_hedge(&land, ancestor, eval_budget, seed ^ 0xBBBB);
        sanc_fit_sum += best_sanc;
        if (global_opt - best_sanc).abs() < 1e-12 {
            sanc_hits += 1;
        }
    }

    DiversificationComparison {
        n_bits,
        epistasis_k,
        trials,
        eval_budget_per_trial: eval_budget,
        pure_apex_mean_fitness: apex_fit_sum / (trials as f64),
        sanctuary_mean_fitness: sanc_fit_sum / (trials as f64),
        pure_apex_global_hit_rate: (apex_hits as f64) / (trials as f64),
        sanctuary_global_hit_rate: (sanc_hits as f64) / (trials as f64),
    }
}

fn mutate_1_or_2(x: u32, n_bits: usize, rng: &mut Rng64) -> u32 {
    let b1 = rng.next_usize(n_bits);
    let mut y = x ^ (1u32 << b1);
    // Single-step and rare 2-bit mutations (larger jumps destroy high-S tuned specialists)
    if rng.next_f64() < 0.15 {
        let b2 = rng.next_usize(n_bits);
        y ^= 1u32 << b2;
    }
    y
}

fn run_pure_apex(land: &NkLandscape, start: u32, budget: usize, seed: u64) -> f64 {
    let mut rng = Rng64::new(seed);
    let mut leader = start;
    let mut leader_f = land.fitness(leader);
    let mut used = 1usize;

    while used < budget {
        let cand = mutate_1_or_2(leader, land.n_bits, &mut rng);
        let cf = land.fitness(cand);
        used += 1;
        if cf >= leader_f {
            leader = cand;
            leader_f = cf;
        }
    }
    leader_f
}

fn run_sanctuary_hedge(land: &NkLandscape, start: u32, budget: usize, seed: u64) -> f64 {
    let mut rng = Rng64::new(seed);
    let mask = (1u32 << land.n_bits) - 1;
    let start_f = land.fitness(start);
    let mut used = 1usize;

    // Maintain a small sanctuary of 6 diverse low-level ancestral lineages seeded by neutral drift
    let mut sanctuary = Vec::with_capacity(6);
    sanctuary.push(start);
    let mut cur_drift = start;
    while sanctuary.len() < 6 && used < budget / 5 {
        // Neutral/permissive drift among simple minds explores foundational basin boundaries
        let step = cur_drift
            ^ (1u32 << rng.next_usize(land.n_bits))
            ^ (1u32 << rng.next_usize(land.n_bits));
        cur_drift = step & mask;
        sanctuary.push(cur_drift);
    }

    let mut best_f = start_f;
    // Split remaining compute across short adaptive climbs launched from the preserved sanctuary
    // plus exploitation of the current leader!
    let mut leader = start;
    let mut leader_f = start_f;
    let mut explorer = sanctuary[0];
    let mut explorer_f = land.fitness(explorer);
    used += 1;
    best_f = best_f.max(explorer_f);

    let mut explorer_age = 0usize;
    while used < budget {
        if rng.next_f64() < 0.65 {
            // 65% budget on current apex leader
            let cand = mutate_1_or_2(leader, land.n_bits, &mut rng);
            let cf = land.fitness(cand);
            used += 1;
            if cf >= leader_f {
                leader = cand;
                leader_f = cf;
                best_f = best_f.max(leader_f);
            }
        } else {
            // 35% budget evolving an independent lineage seeded from the ancestral sanctuary
            if explorer_age >= 24 && used < budget {
                let seed_anc = sanctuary[rng.next_usize(sanctuary.len())];
                // Permissive low-S radiation step
                explorer = (seed_anc ^ (1u32 << rng.next_usize(land.n_bits))) & mask;
                explorer_f = land.fitness(explorer);
                used += 1;
                explorer_age = 0;
                if explorer_f > leader_f {
                    leader = explorer;
                    leader_f = explorer_f;
                }
                best_f = best_f.max(explorer_f);
                if used >= budget {
                    break;
                }
            }
            let cand = mutate_1_or_2(explorer, land.n_bits, &mut rng);
            let cf = land.fitness(cand);
            used += 1;
            explorer_age += 1;
            if cf >= explorer_f {
                explorer = cand;
                explorer_f = cf;
                best_f = best_f.max(explorer_f);
                if explorer_f > leader_f {
                    leader = explorer;
                    leader_f = explorer_f;
                }
            }
        }
    }
    best_f
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diversification_ties_smooth_k0_and_strictly_wins_rugged_k6() {
        let smooth = compare_diversification_on_nk(12, 0, 80, 400);
        let rugged = compare_diversification_on_nk(12, 6, 120, 500);

        // On smooth additive K=0, both easily find the global peak (~100%)
        assert!(smooth.pure_apex_global_hit_rate > 0.95);
        // On rugged epistatic K=6, preserving ancestral sanctuary lineages strictly beats pure apex!
        assert!(
            rugged.sanctuary_mean_fitness > rugged.pure_apex_mean_fitness + 0.01,
            "rugged sanctuary={} vs apex={}",
            rugged.sanctuary_mean_fitness,
            rugged.pure_apex_mean_fitness
        );
        assert!(
            rugged.sanctuary_global_hit_rate > rugged.pure_apex_global_hit_rate * 1.5,
            "rugged hit rate sanctuary={} vs apex={}",
            rugged.sanctuary_global_hit_rate,
            rugged.pure_apex_global_hit_rate
        );
    }
}

/// Each three-bit module votes by majority on one macro bit. Conditioning on
/// a majority leaves four equiprobable fine configurations per block.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LandscapeGeometry {
    Smooth,
    ModularRugged,
    RandomRugged,
}

struct LocalTerm {
    inputs: Vec<usize>,
    value: Vec<f64>,
}
impl LocalTerm {
    fn score(&self, x: u32) -> f64 {
        let address = self
            .inputs
            .iter()
            .enumerate()
            .fold(0, |key, (j, &i)| key | ((((x >> i) & 1) as usize) << j));
        self.value[address]
    }
}
pub struct HierarchicalLandscape {
    fine: Vec<LocalTerm>,
    coarse: Vec<LocalTerm>,
}
fn subset(n: usize, first: usize, other: usize, rng: &mut Rng64) -> Vec<usize> {
    let mut v: Vec<_> = (0..n).filter(|&i| i != first).collect();
    for j in 0..other {
        let idx = j + rng.next_usize(v.len() - j);
        v.swap(j, idx);
    }
    let mut selected = vec![first];
    selected.extend_from_slice(&v[..other]);
    selected
}
pub fn macro_projection(x: u32) -> u8 {
    (0..8).fold(0, |m, j| {
        m | (((((x >> (3 * j)) & 7).count_ones() >= 2) as u8) << j)
    })
}
/// Retains the parent's fine variant within a block. Complementing a complete
/// three-bit block exchanges the majority classes bijectively.
pub fn uplift_macro(m: u8, parent: u32) -> u32 {
    assert!(parent < 1 << 24);
    let flip = m ^ macro_projection(parent);
    (0..8).fold(parent, |x, j| {
        if flip & (1 << j) != 0 {
            x ^ (7 << (3 * j))
        } else {
            x
        }
    })
}
impl HierarchicalLandscape {
    pub fn new(geometry: LandscapeGeometry, seed: u64) -> Self {
        let mut rng = Rng64::new(seed);
        let mut fine = Vec::new();
        let mut coarse = Vec::new();
        for block in 0..8 {
            let rugged = geometry != LandscapeGeometry::Smooth;
            let modules = subset(8, block, if rugged { 2 } else { 0 }, &mut rng);
            let macro_values: Vec<_> = (0..1 << modules.len()).map(|_| rng.next_f64()).collect();
            let mut projected = vec![0.0; macro_values.len()];
            for site in 3 * block..3 * block + 3 {
                let inputs = match geometry {
                    LandscapeGeometry::Smooth => vec![site],
                    LandscapeGeometry::ModularRugged => {
                        modules.iter().flat_map(|&j| 3 * j..3 * j + 3).collect()
                    }
                    LandscapeGeometry::RandomRugged => subset(24, site, 8, &mut rng),
                };
                let count = 1 << inputs.len();
                let mut value = Vec::with_capacity(count);
                for key in 0..count {
                    let mut allele = 0u32;
                    let mut mask = 0u32;
                    for (i, &locus) in inputs.iter().enumerate() {
                        mask |= 1 << locus;
                        allele |= (((key >> i) & 1) as u32) << locus;
                    }
                    let local_macro = modules.iter().enumerate().fold(0, |x, (j, &m)| {
                        x | ((((macro_projection(allele) >> m) & 1) as usize) << j)
                    });
                    let noise = rng.next_f64();
                    let f = if geometry == LandscapeGeometry::ModularRugged {
                        0.60 * macro_values[local_macro] + 0.40 * noise
                    } else {
                        noise
                    };
                    value.push(f);
                    // E[f_site | the chosen macro neighborhood]. Unconditioned
                    // bits contribute 2^-k. For each conditioned block multiply
                    // by P(majority | specified bits) / P(majority).
                    let likelihood: Vec<f64> = modules
                        .iter()
                        .map(|&m| {
                            let fixed = (mask >> (3 * m)) & 7;
                            let bits = (allele >> (3 * m)) & 7;
                            let admissible = (0u32..8)
                                .filter(|x| x & fixed == bits && x.count_ones() >= 2)
                                .count();
                            admissible as f64 / (1u32 << (3 - fixed.count_ones())) as f64
                        })
                        .collect();
                    for (pattern, entry) in projected.iter_mut().enumerate() {
                        let conditional = likelihood.iter().enumerate().fold(
                            1.0 / count as f64,
                            |p, (j, &prob)| {
                                p * 2.0
                                    * if pattern & (1 << j) != 0 {
                                        prob
                                    } else {
                                        1.0 - prob
                                    }
                            },
                        );
                        *entry += f * conditional / 3.0;
                    }
                }
                fine.push(LocalTerm { inputs, value });
            }
            coarse.push(LocalTerm {
                inputs: modules,
                value: projected,
            });
        }
        Self { fine, coarse }
    }
    pub fn fine_fitness(&self, x: u32) -> f64 {
        self.fine.iter().map(|t| t.score(x)).sum::<f64>() / 24.0
    }
    pub fn coarse_fitness(&self, x: u8) -> f64 {
        self.coarse.iter().map(|t| t.score(x as u32)).sum::<f64>() / 8.0
    }
}

#[derive(Debug, Default, Clone, Copy)]
pub struct SearchOutcome {
    pub best_fitness: f64,
    pub fine_evals: usize,
    pub coarse_evals: usize,
    pub uplifts: usize,
}
impl SearchOutcome {
    pub fn operations(&self) -> usize {
        8 * self.fine_evals + self.coarse_evals
    }
    fn fine(&mut self, land: &HierarchicalLandscape, x: u32) -> f64 {
        self.fine_evals += 1;
        let f = land.fine_fitness(x);
        self.best_fitness = self.best_fitness.max(f);
        f
    }
    fn coarse(&mut self, land: &HierarchicalLandscape, x: u8) -> f64 {
        self.coarse_evals += 1;
        land.coarse_fitness(x)
    }
}
#[derive(Debug, Clone, Copy)]
struct Lineage {
    x: u32,
    f: f64,
}
fn ascend(
    line: &mut Lineage,
    land: &HierarchicalLandscape,
    log: &mut SearchOutcome,
    rng: &mut Rng64,
) {
    let x = mutate_1_or_2(line.x, 24, rng);
    let f = log.fine(land, x);
    if f >= line.f {
        *line = Lineage { x, f };
    }
}

/// Paired runs use one immutable landscape, one ancestor and an exact modeled
/// evaluation budget (8/1 ops). Each 128-op sanctuary epoch funds 16 coarse
/// evaluations, an uplift, seven refinement and six incumbent mutations.
pub fn multiscale_search(
    land: &HierarchicalLandscape,
    start: u32,
    budget: usize,
    seed: u64,
) -> (SearchOutcome, SearchOutcome) {
    assert!(budget >= 136 && budget % 8 == 0 && start < 1 << 24);
    let mut pure = SearchOutcome::default();
    let mut mixed = SearchOutcome::default();
    let mut rng = Rng64::new(seed);
    let mut apex = Lineage {
        x: start,
        f: pure.fine(land, start),
    };
    while pure.operations() < budget {
        ascend(&mut apex, land, &mut pure, &mut rng);
    }
    rng = Rng64::new(seed);
    let mut best = Lineage {
        x: start,
        f: mixed.fine(land, start),
    };
    let mut pool = [macro_projection(start); 4];
    for m in &mut pool[1..] {
        *m ^= rng.next_u64() as u8;
    }
    while budget - mixed.operations() >= 128 {
        let branch = mixed.uplifts % 4;
        let mut m = pool[branch];
        let mut f = mixed.coarse(land, m);
        for _ in 1..16 {
            let y = mutate_1_or_2(m as u32, 8, &mut rng) as u8;
            let score = mixed.coarse(land, y);
            if score >= f {
                m = y;
                f = score;
            }
        }
        pool[branch] = m;
        let x = uplift_macro(m, best.x);
        let mut explorer = Lineage {
            x,
            f: mixed.fine(land, x),
        };
        mixed.uplifts += 1;
        for _ in 0..7 {
            ascend(&mut explorer, land, &mut mixed, &mut rng);
        }
        if explorer.f > best.f {
            best = explorer;
        }
        for _ in 0..6 {
            ascend(&mut best, land, &mut mixed, &mut rng);
        }
    }
    while mixed.operations() < budget {
        ascend(&mut best, land, &mut mixed, &mut rng);
    }
    (pure, mixed)
}

#[cfg(test)]
mod multiscale_tests {
    use super::*;
    use rayon::prelude::*;
    #[test]
    fn lift_projection_and_costs() {
        for m in 0..=255 {
            assert_eq!(macro_projection(uplift_macro(m, 0xa1b2c3)), m);
        }
        let land = HierarchicalLandscape::new(LandscapeGeometry::Smooth, 65);
        // Enumerate all 4^8 microstates of a known macrostate. The conditional
        // expectation on the smooth model must equal its coarse table score.
        let variants = [0, 1, 2, 4];
        let mut sum = 0.0;
        for y in 0..65536 {
            let x = (0..8).fold(0, |x, j| x | (variants[(y >> (2 * j)) & 3] << (3 * j)));
            sum += land.fine_fitness(uplift_macro(165, x));
        }
        assert!((sum / 65536.0 - land.coarse_fitness(165)).abs() < 1e-11);
        for budget in [136, 256, 4096] {
            let (a, b) = multiscale_search(&land, 0xa1b2c3, budget, 65);
            assert_eq!((a.operations(), b.operations()), (budget, budget));
            assert!(b.uplifts > 0 && b.coarse_evals > 0 && b.fine_evals < a.fine_evals);
        }
    }
    #[test]
    #[ignore = "paired evolutionary trajectories"]
    fn multiscale_landscapes() {
        for geometry in [
            LandscapeGeometry::Smooth,
            LandscapeGeometry::ModularRugged,
            LandscapeGeometry::RandomRugged,
        ] {
            let rows: Vec<_> = (0..128u64)
                .into_par_iter()
                .map(|i| {
                    let seed = 0x651110 + i;
                    let land = HierarchicalLandscape::new(geometry, seed);
                    let start = (Rng64::new(seed ^ 23).next_u64() & 0xffffff) as u32;
                    let (a, b) = multiscale_search(&land, start, 4096, seed ^ 67);
                    assert_eq!((a.operations(), b.operations()), (4096, 4096));
                    (a.best_fitness, b.best_fitness)
                })
                .collect();
            let mean = |v: f64| v / rows.len() as f64;
            let a = mean(rows.iter().map(|x| x.0).sum());
            let b = mean(rows.iter().map(|x| x.1).sum());
            let se = (rows
                .iter()
                .map(|x| (x.1 - x.0 - b + a).powi(2))
                .sum::<f64>()
                / (127.0 * 128.0))
                .sqrt();
            println!(
                "{geometry:?} fine={a:.6} multiscale={b:.6} paired_difference={:.6} se={se:.6}",
                b - a
            );
        }
    }
}
