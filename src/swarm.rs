//! Fixed-density, local communication on periodic sheets and volumes (Find 47).
//! Headings turn within a plane in both habitats. Only a sensing plane receives
//! the environmental cue. All clocks advance synchronously by one finite hop.
use crate::diversification::Rng64;
use rayon::prelude::*;
use std::f64::consts::{FRAC_PI_2, PI};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Coordination {
    Diffusion,
    Relay,
}

/// Local environmental cues on the primary plane and, optionally, the
/// antipodal plane. Opposing sensors receive the other phase of the cycle.
#[derive(Clone, Copy, Debug)]
pub struct LocalCues {
    pub interval_hops: u32,
    pub turn_radians: f64,
    pub opposing_plane: bool,
}

/// Each regular lattice site occupies one spatial cell. The periodic integer
/// cell key is a perfect hash. Building the radius graph checks at most 27
/// cells per site. The resulting neighbor list is reused by stationary agents.
pub struct Habitat {
    pub sides: [usize; 3],
    pub dimension: usize,
    pub density: f64,
    pub range: f64,
    offsets: Vec<[i32; 3]>,
    neighbors: Vec<u32>,
}
impl Habitat {
    /// Near-isotropic integer box with exactly the requested population.
    pub fn new(n: usize, d: usize, density: f64, range: f64) -> Self {
        assert!((d == 2 || d == 3) && density > 0.0 && n >= 16 && n <= u32::MAX as usize);
        let mut best = [n, 1, 1];
        let zmax = if d == 2 {
            1
        } else {
            (n as f64).cbrt().round() as usize + 1
        };
        for z in 1..=zmax {
            if n % z != 0 {
                continue;
            }
            for y in z..=((n / z) as f64).sqrt() as usize {
                if (n / z) % y != 0 {
                    continue;
                }
                let x = n / (y * z);
                if x < best[0] || (x == best[0] && z > best[2]) {
                    best = [x, y, z];
                }
            }
        }
        assert!(
            best[1] >= 3 && (d == 2 || best[2] >= 3),
            "box has a degenerate periodic direction"
        );
        let spacing = density.powf(-1.0 / d as f64);
        let radius = range / spacing;
        assert!(
            (1.0..2.0).contains(&radius),
            "single-cell neighborhood requires 1 <= range/spacing < 2"
        );
        let mut offsets = vec![];
        for z in -1i32..=1 {
            for y in -1i32..=1 {
                for x in -1i32..=1 {
                    let r2 = x * x + y * y + z * z;
                    if (d == 3 || z == 0) && r2 > 0 && r2 as f64 <= radius * radius {
                        offsets.push([x, y, z]);
                    }
                }
            }
        }
        let k = offsets.len();
        let mut neighbors = vec![0; n * k];
        neighbors
            .par_chunks_mut(k)
            .enumerate()
            .for_each(|(id, row)| {
                let pos = [
                    id % best[0],
                    id / best[0] % best[1],
                    id / (best[0] * best[1]),
                ];
                for (slot, offset) in row.iter_mut().zip(&offsets) {
                    let [x, y, z] = std::array::from_fn(|j| {
                        (pos[j] as i64 + offset[j] as i64).rem_euclid(best[j] as i64) as usize
                    });
                    *slot = (x + best[0] * (y + best[1] * z)) as u32;
                }
            });
        Self {
            sides: best,
            dimension: d,
            density,
            range,
            offsets,
            neighbors,
        }
    }
    pub fn population(&self) -> usize {
        self.sides.iter().product()
    }
    pub fn degree(&self) -> usize {
        self.offsets.len()
    }
    pub fn forward_weight(&self) -> f64 {
        self.offsets.iter().filter(|v| v[0] == 1).count() as f64 / (self.degree() + 1) as f64
    }

    /// Exact quotient dynamics when every site on the same x-plane has the
    /// same initial state, forcing and zero noise. Every site's neighbors have
    /// identical counts on planes x-1,x,x+1 (an equitable partition).
    pub fn planar_turn(&self, mode: Coordination) -> (usize, f64) {
        let l = self.sides[0];
        let w = self.forward_weight();
        let mut angle = vec![0.0; l];
        let mut next = angle.clone();
        angle[0] = FRAC_PI_2;
        let weights: Vec<_> = (0..l).map(|x| (PI * x as f64 / l as f64).sin()).collect();
        let threshold = weights.iter().sum::<f64>() * FRAC_PI_2 / std::f64::consts::E;
        for t in 1.. {
            next[0] = FRAC_PI_2;
            for x in 1..l {
                let (left, right) = (angle[x - 1], angle[(x + 1) % l]);
                next[x] = match mode {
                    Coordination::Diffusion => angle[x] + w * (left + right - 2.0 * angle[x]),
                    Coordination::Relay => angle[x].max(left).max(right),
                };
            }
            std::mem::swap(&mut angle, &mut next);
            let turned = match mode {
                Coordination::Relay => angle.iter().all(|a| *a == FRAC_PI_2),
                Coordination::Diffusion => {
                    angle
                        .iter()
                        .zip(&weights)
                        .map(|(a, w)| (FRAC_PI_2 - a) * w)
                        .sum::<f64>()
                        <= threshold
                }
            };
            if turned {
                return (t, order(&angle));
            }
        }
        unreachable!()
    }

    /// Full site-by-site time stepping. At x=0 the local field alternates
    /// between zero and the specified turn angle at each interval. A second, out-of-phase cue can be
    /// supplied at x=L/2. eta is uniform angular error per update in radians.
    /// Relay uses the freshest timestamp; diffusion averages unwrapped angles.
    pub fn track(
        &self,
        mode: Coordination,
        steps: u32,
        cues: LocalCues,
        eta: f64,
        seed: u64,
    ) -> Tracking {
        let LocalCues {
            interval_hops: env_hops,
            turn_radians,
            opposing_plane: opposed_cue,
        } = cues;
        assert!(
            env_hops > 0
                && eta >= 0.0
                && steps > 0
                && steps < u32::MAX
                && turn_radians > 0.0
                && turn_radians <= PI
        );
        let n = self.population();
        let k = self.degree();
        let l = self.sides[0];
        let mut state = vec![Signal::default(); n];
        let mut next = state.clone();
        let forced = |x: usize, t: u32| {
            let high = ((t / env_hops) % 2 == 0) != (opposed_cue && x == l / 2);
            Signal {
                angle: if high { turn_radians } else { 0.0 },
                stamp: t + 1,
            }
        };
        for (i, s) in state.iter_mut().enumerate() {
            if i % l == 0 || (opposed_cue && i % l == l / 2) {
                *s = forced(i % l, 0);
            }
        }
        let mut first_relay = None;
        let mut first_diff = None;
        let weights: Vec<_> = (0..l).map(|x| (PI * x as f64 / l as f64).sin()).collect();
        let initial = weights.iter().sum::<f64>() * turn_radians * n as f64 / l as f64;
        let mut minimum_order = 1.0_f64;
        let mut last_projection = None;
        for t in 1..=steps {
            next.par_iter_mut()
                .with_min_len(2048)
                .enumerate()
                .for_each(|(i, out)| {
                    let x = i % l;
                    if x == 0 || (opposed_cue && x == l / 2) {
                        *out = forced(x, t);
                        return;
                    }
                    let mut signal = state[i];
                    let row = &self.neighbors[i * k..(i + 1) * k];
                    match mode {
                        Coordination::Diffusion => {
                            for &j in row {
                                signal.angle += state[j as usize].angle;
                            }
                            signal.angle /= (k + 1) as f64;
                        }
                        Coordination::Relay => {
                            for &j in row {
                                let neighbor = state[j as usize];
                                if neighbor.stamp > signal.stamp {
                                    signal = neighbor;
                                }
                            }
                        }
                    }
                    if eta > 0.0 {
                        let mut rng = Rng64::new(seed ^ (i as u64) ^ ((t as u64) << 32));
                        signal.angle += (2.0 * rng.next_f64() - 1.0) * eta;
                    }
                    *out = signal;
                });
            std::mem::swap(&mut state, &mut next);
            if t < env_hops && !opposed_cue {
                match mode {
                    Coordination::Relay
                        if first_relay.is_none() && state.iter().all(|s| s.stamp > 0) =>
                    {
                        first_relay = Some(t)
                    }
                    Coordination::Diffusion if first_diff.is_none() || t == steps => {
                        let fraction = state
                            .iter()
                            .enumerate()
                            .map(|(i, s)| weights[i % l] * (turn_radians - s.angle))
                            .sum::<f64>()
                            / initial;
                        last_projection = Some(fraction);
                        if first_diff.is_none() && fraction <= 1.0 / std::f64::consts::E {
                            first_diff = Some(t);
                        }
                    }
                    _ => {}
                }
            }
            // Record order at cadence and switch boundaries as well as the endpoint.
            if t % 8 == 0 || t == steps || t % env_hops == 0 {
                minimum_order = minimum_order.min(signal_order(&state));
            }
        }
        Tracking {
            order: signal_order(&state),
            minimum_sampled_order: minimum_order,
            turn_hops: first_diff.or(first_relay),
            first_mode_fraction: if steps < env_hops {
                last_projection
            } else {
                None
            },
            opposed_neighbor_fraction: self
                .neighbors
                .par_chunks(k)
                .enumerate()
                .map(|(i, neighbors)| {
                    neighbors
                        .iter()
                        .filter(|&&j| (state[i].angle - state[j as usize].angle).cos() < 0.0)
                        .count()
                })
                .sum::<usize>() as f64
                / (n * k) as f64,
            target_alignment: state
                .iter()
                .map(|s| (s.angle - forced(0, steps).angle).cos())
                .sum::<f64>()
                / n as f64,
        }
    }
}
#[derive(Clone, Copy, Default)]
struct Signal {
    angle: f64,
    stamp: u32,
}
fn order(a: &[f64]) -> f64 {
    let (x, y) = a.iter().fold((0.0, 0.0), |(x, y), a| {
        let (s, c) = a.sin_cos();
        (x + c, y + s)
    });
    x.hypot(y) / a.len() as f64
}
fn signal_order(a: &[Signal]) -> f64 {
    let (x, y) = a
        .par_chunks(4096)
        .map(|chunk| {
            chunk.iter().fold((0.0, 0.0), |(x, y), v| {
                let (s, c) = v.angle.sin_cos();
                (x + c, y + s)
            })
        })
        .reduce(|| (0.0, 0.0), |(x, y), (u, v)| (x + u, y + v));
    x.hypot(y) / a.len() as f64
}

#[derive(Debug)]
pub struct Tracking {
    pub order: f64,
    pub minimum_sampled_order: f64,
    pub turn_hops: Option<u32>,
    pub first_mode_fraction: Option<f64>,
    /// Fraction of neighbor pairs whose final headings differ by over 90 degrees.
    pub opposed_neighbor_fraction: f64,
    pub target_alignment: f64,
}

/// Exact discrete e-fold of the first Dirichlet sine mode and last relay
/// arrival on a periodic slab of length L. exp_m1/log1p retain precision for
/// large swarms. The two observables specify what counts as a completed turn.
pub fn turn_hops(l: usize, forward_weight: f64, mode: Coordination) -> u64 {
    assert!(l >= 3 && forward_weight > 0.0 && forward_weight <= 0.5);
    match mode {
        Coordination::Relay => (l / 2) as u64,
        Coordination::Diffusion => {
            let loss = 4.0 * forward_weight * (PI / (2.0 * l as f64)).sin().powi(2);
            (-1.0 / (-loss).ln_1p()).ceil() as u64
        }
    }
}

/// First cubic/square lattice population whose turn exceeds the available
/// whole hops. Also valid for non-integer ratios of the physical timescales.
pub fn critical_population(d: u32, w: f64, mode: Coordination, hop_s: f64, env_s: f64) -> u128 {
    assert!((d == 2 || d == 3) && hop_s > 0.0 && env_s >= 0.0 && (env_s / hop_s) < 1e12);
    let available = (env_s / hop_s).floor() as u64;
    let mut hi = 3usize;
    while turn_hops(hi, w, mode) <= available {
        hi *= 2;
    }
    let mut lo = 3;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if turn_hops(mid, w, mode) > available {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    (lo as u128).pow(d)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn full_slab_matches_spectrum_and_finite_relay_cone() {
        for (n, d) in [(100, 2), (1000, 3)] {
            let g = Habitat::new(n, d, 1.0, 1.5);
            for mode in [Coordination::Relay, Coordination::Diffusion] {
                let exact = turn_hops(g.sides[0], g.forward_weight(), mode);
                assert_eq!(g.planar_turn(mode).0 as u64, exact);
                assert_eq!(
                    g.track(
                        mode,
                        exact as u32 + 1,
                        LocalCues {
                            interval_hops: 10000,
                            turn_radians: FRAC_PI_2,
                            opposing_plane: false
                        },
                        0.0,
                        47
                    )
                    .turn_hops,
                    Some(exact as u32)
                );
            }
        }
    }
    #[test]
    fn threshold_and_large_size_limits() {
        for (d, w) in [(2, 1.0 / 3.0), (3, 5.0 / 19.0)] {
            for b in [1000, 10000] {
                for mode in [Coordination::Diffusion, Coordination::Relay] {
                    let n = critical_population(d, w, mode, 0.1, b as f64 * 0.1);
                    let l = (n as f64).powf(1.0 / d as f64).round() as usize;
                    assert_eq!((l as u128).pow(d), n);
                    assert!(turn_hops(l, w, mode) > b && turn_hops(l - 1, w, mode) <= b);
                }
            }
        }
        for (l, w, diff, relay) in [
            (3163, 1.0 / 3.0, 3041025, 1581),
            (1000000, 1.0 / 3.0, 303963550927, 500000),
            (216, 5.0 / 19.0, 17964, 108),
            (10000, 5.0 / 19.0, 38502050, 5000),
        ] {
            assert_eq!(turn_hops(l, w, Coordination::Diffusion), diff);
            assert_eq!(turn_hops(l, w, Coordination::Relay), relay);
        }
    }
    #[test]
    #[ignore = "spatial time series through 250,000 agents"]
    fn spatial_turns() {
        for d in [2, 3] {
            for n in [100, 1000, 10000, 100000, 250000] {
                let g = Habitat::new(n, d, 1.0, 1.5);
                for mode in [Coordination::Diffusion, Coordination::Relay] {
                    let (t, mt) = g.planar_turn(mode);
                    assert_eq!(t as u64, turn_hops(g.sides[0], g.forward_weight(), mode));
                    let pilot = if mode == Coordination::Relay {
                        t
                    } else {
                        t.min(64)
                    } as u32;
                    let quiet = g.track(
                        mode,
                        pilot,
                        LocalCues {
                            interval_hops: pilot + 1,
                            turn_radians: FRAC_PI_2,
                            opposing_plane: false,
                        },
                        0.0,
                        47,
                    );
                    if mode == Coordination::Diffusion {
                        let l = g.sides[0] as f64;
                        let lambda =
                            1.0 - 4.0 * g.forward_weight() * (PI / (2.0 * l)).sin().powi(2);
                        assert!(
                            (quiet.first_mode_fraction.unwrap() - lambda.powi(pilot as i32)).abs()
                                < 1e-9
                        );
                    }
                    if mode == Coordination::Relay {
                        assert_eq!(quiet.turn_hops, Some(t as u32));
                    }
                    let cues = LocalCues {
                        interval_hops: 24,
                        turn_radians: FRAC_PI_2,
                        opposing_plane: true,
                    };
                    let noisy = g.track(mode, 96, cues, 0.025, 47);
                    if n == 250000 {
                        let reversal = g.track(
                            mode,
                            96,
                            LocalCues {
                                turn_radians: PI,
                                ..cues
                            },
                            0.025,
                            47,
                        );
                        println!(
                            "reversal d={d} {mode:?} order={:.5} opposed_neighbors={:.5}",
                            reversal.order, reversal.opposed_neighbor_fraction
                        );
                    }
                    println!("swarm d={d} N={n} L={} k={} {mode:?} T={t} Mturn={mt:.5} tracking_minM={:.5} tracking_M={:.5} cue_alignment={:.5}",g.sides[0],g.degree(),noisy.minimum_sampled_order,noisy.order,noisy.target_alignment);
                }
            }
        }
    }
}
