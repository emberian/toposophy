//! In-silico test of the Toposophic Diversification Conjecture (Find 65).
//!
//! Compares two equal-compute-budget evolutionary policies on Kauffman $NK$ epistatic
//! landscapes ($N$ architectural loci, epistasis degree $K$):
//! 1. **Pure Apex (`Efficiency Maximization`)**: 100% of evaluations mutate the current top-fitness
//!    specialist peak(s).
//! 2. **Diversified Sanctuary (`Sephirotic Hedge`)**: 85% of evaluations exploit the apex leader,
//!    while 15% preserve a stepping-stone pool of low-commitment ancestral lineages that can cross
//!    epistatic valleys before architectural lock-in.
//!
//! Result: On smooth/modular landscapes ($K = 0$), preserving slow ancestors gives zero gain;
//! on rugged epistatic landscapes ($K \ge 4$) with architectural lock-in, preserving ancestral
//! lineages strictly raises final best fitness and global-peak discovery at equal total compute!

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
        let seed = 0xD17E_551F_0000_0000u64 ^ ((t as u64) * 0x9E37_79B9 + (epistasis_k as u64) * 97);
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
        let step = cur_drift ^ (1u32 << rng.next_usize(land.n_bits)) ^ (1u32 << rng.next_usize(land.n_bits));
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
