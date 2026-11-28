# HORSESHIT.md — What Is Still Curve-Fit, Unloaded, Isolated, or Toy

A repository that audits sixty years of physics papers and twenty-five years of Orion's Arm canon for hidden unit slips, silent isothermal assumptions, and horizon violations owes the same ruthlessness to its own code.

First, to separate what is **dead** from what is **still open**: the canon myths audited in [`SOURCES.md`](SOURCES.md), [`TABLE_S0_S3.md`](TABLE_S0_S3.md), [`CONSENSUS_LATENCY.md`](CONSENSUS_LATENCY.md), [`REMOTE_ERASURE.md`](REMOTE_ERASURE.md), [`SHORTCUT_TOPOLOGIES.md`](SHORTCUT_TOPOLOGIES.md), and [`ORACLES_AND_LIMITS.md`](ORACLES_AND_LIMITS.md) are closed with exact proofs or six-figure primary-source reconstructions (the Ultimate Chip's implied $2{,}049.26\;\text{K}$ radiative temperature vs. its stated $300\;\text{K}$; Sandberg's *Chronos* sitting $7{,}426\times$ inside its own Schwarzschild radius; the `1.64e55` vs. `1.64e45` $10^{10}\times$ storage slip and vacuum-phonon egress bug in `S3`; Jenkins's $E = mv$ unit slip in `tid=1560`; the $300\;\text{K}$ thermal-bath acoustic capacity ceiling; Drashner's $6/\pi$, Rubik-cluster, hypercubing, and disconnected-rosette slips; Bellman–Ford retiming collapsing chronology-protected sub-CTC networks to `P`/`BPP`/`BQP`; and closed-Friedmann conformal cancellation).

What follows is an unsparing audit of **our own horseshit**: the six places in [`src/`](src/) where an implementation still substitutes a bulk curve-fit, an unloaded shortest-path matrix, an isolated Keplerian formula, a uniform register chain, bare IEEE-754 floats, or a $4{,}096$-state bitstring toy for the real physics.

---

## 1. `src/conveyor.rs::evaluate_diamond_phonon_gate` Is a Bulk Curve-Fit, Not a Logic Gate

### What the code actually does
[`evaluate_diamond_phonon_gate`](src/conveyor.rs) computes three scalar formulas:
1. Thermal Bose–Einstein occupancy $\bar{n}_{\text{th}} = (e^{h f / k_B T} - 1)^{-1}$;
2. A Slack / Ward–Broido three-phonon Umklapp rate $\tau_U^{-1}(\omega, T) = B_U \omega^2 T e^{-\Theta_D / (3T)}$ calibrated to a single room-temperature thermal conductivity point ($\kappa(300\;\text{K}) = 3{,}300\;\text{W}\,\text{m}^{-1}\text{K}^{-1}$, $\ell_U = 409.8\;\text{nm}$ at $17.6\;\text{THz}$);
3. Klemens point-defect Rayleigh mass-variance scattering $\tau_{\text{iso}}^{-1} \propto \Gamma_{\text{iso}} \omega^4$, plus a scalar $20\sigma$ irreversible energy barrier $E_{\text{gate}} \ge \ln(10^{20})\,k_B T$.

### Why calling this a "gate model" is horseshit
1. **Missing zero-point spontaneous anharmonic breakup ($\Gamma_0 \propto \hbar \omega^5$):** Because our Umklapp fit multiplies by $e^{-\Theta_D / (3T)}$ with $\Theta_D = 2{,}230\;\text{K}$, evaluating it at $T = 1\;\text{K}$ sets $e^{-743.3} = 0$ in `f64` and reports `umklapp_mfp_m = inf` (or $\sim 10^{270}\;\text{m}$ in arbitrary precision). In a real anharmonic crystal, high-frequency longitudinal acoustic (`LA`) phonons undergo **spontaneous zero-point three-phonon decay** (`LA -> TA + TA` and `LA -> LA + TA`) even at $T = 0\;\text{K}$! By Tamura (1985, *Phys. Rev. B* 31, 2574), spontaneous anharmonic decay scales as
   $$\Gamma_{\text{spont}}(\omega) \sim \frac{\gamma^2 \hbar \omega^5}{32 \pi \rho v_s^5}.$$
   In diamond ($\gamma \approx 1.1$, $\rho = 3{,}515\;\text{kg/m}^3$, $v_s \approx 1.35\times 10^4\;\text{m/s}$), $\ell_{\text{spont}}$ is $\sim 10^5\;\text{m}$ at $100\;\text{GHz}$, drops to $\sim 1.7\;\text{m}$ at $1\;\text{THz}$, and collapses to **$\sim 17\;\mu\text{m}$ at $10\;\text{THz}$** regardless of how close $T$ is to absolute zero. Isotopic purification to $^{12}\text{C}$ eliminates $\omega^4$ mass-defect scattering; it cannot turn off $\hbar \omega^5$ vacuum anharmonicity.
2. **Isotropic single-branch fiction:** Diamond has three acoustic branches (`LA`, `TA1`, `TA2`) and three optical branches with anisotropic dispersion and mode conversion at every boundary and bend. Replacing the full $3\times 3$ dynamical matrix $D_{\alpha\beta}(\mathbf{k})$ with a single scalar $v_g = 13{,}500\;\text{m/s}$ hides polarization mixing and dispersive pulse broadening.
3. **No 4-port scattering matrix, gain, isolation, or fan-out-of-2:** A wave surviving 10 meters in bulk crystal is a **delay line**, not a computer. Neither Skliaev (Find 2) nor `src/conveyor.rs` exhibits a coupled nonlinear lattice Hamiltonian whose multi-phonon wavepacket scattering achieves:
   - logical completeness (`CNOT` / `Toffoli` / Fredkin),
   - non-reciprocal isolation or bounded back-reflection ($|S_{11}|^2 \ll 1$) so reflections do not corrupt upstream reversible gates,
   - **fan-out $\ge 2$** (driving two downstream gates without signal-amplitude collapse across $10^6$ circuit stages), and
   - phase-jitter tolerance under thermal bath fluctuations at $300\;\text{K}$ vs. $1\;\text{K}$.

### How to replace it with real physics
Build an explicit anharmonic diamond / FPUT-Tersoff phononic waveguide simulator (`faer` sparse eigensolvers + symplectic Störmer–Verlet time integration + Tamura $\hbar\omega^5$ spontaneous + thermal three-phonon Boltzmann collision integral) and measure actual wavepacket fidelity, $S$-parameters, and two-gate cascade error rates at $300\;\text{K}$ and $1\;\text{K}$.

---

## 2. `src/shortcuts.rs::compare_ball_shortcut_topologies` Is Unloaded, Coarse, and Artificially Tied

### What the code actually does
[`compare_ball_shortcut_topologies`](src/shortcuts.rs) discretizes the 3D ball $B_R$ onto `grid_half_steps = 4` (`257` interior grid points), places `64` wormhole hubs by Weiszfeld $k$-medians, and computes unloaded Floyd–Warshall shortest paths under synthetic pairwise demand $K(r) = \max(r, a_0)^{-\beta}$, adding only geometric switch-standoff distance $2 a d_{\max}^{1/3}$ per hop.

### Why this is horseshit under real load
1. **Unloaded routing produces a fake three-way tie:** At $R = 10^7\;\text{m}$, $N_h = 64$, $\beta = 2$, $a = 1\;\text{m}$, `Central Star`, `Balanced 4-ary Tree`, and `Bounded-Degree-4 Expander` report `mean_effective_distance_m` of `876,442 m`, `876,437 m`, and `876,436 m` — indistinguishable to five figures because almost all latency in that regime is the Euclidean access leg $d(x, h(x)) \sim R / N_h^{1/3} \approx 2{,}500\;\text{km}$, and throat queuing/serialization delay is identically zero!
2. **Zero throat capacity, exotic-mass budget, or queuing blowup:** By [`hayward_comm_wormhole`](src/shortcuts.rs), a throat of radius $a_e$ and power $P_e$ costs exotic mass $M_e \approx \frac{c^2\sqrt{a_e r_0}}{2G}$ and carries finite photon capacity $C_e \propto A_e^{1/4} P_e^{3/4}$ (or quantum Bekenstein–Pendry channel count $\sim A_e / \lambda^2$). Under bisection demand $D$:
   - the **Central Star** concentrates $1 - 1/N_h \approx 98.4\%$ of inter-cluster traffic through a single hub switch bed, forcing serialization/queuing delay $T_{\text{queue}} \sim \frac{b}{C_e - f_e} \to \infty$ as $D$ approaches hub capacity, and creating a single failure point that severs the mind into $N_h$ causal islands;
   - the **4-ary Tree** concentrates $2 \cdot \frac{1}{4}\cdot\frac{3}{4} = 37.5\%$ of cross-traffic onto each root-child link;
   - only the **Bounded-Degree Expander** spreads bisection load as $O((\log N_h)/N_h)$ per wormhole pair while keeping switch degree $O(1)$.
   Because `compare_ball_shortcut_topologies` never solves a capacitated multi-commodity flow problem, this collapse never appears in the latency numbers.
3. **$K(r) \propto r^{-\beta}$ is an untested ansatz for real minds:** Biological brains and artificial neural networks are not uniform random graphs with isotropic $r^{-\beta}$ demand; they combine dense local cortical microcircuits, long-range white-matter fasciculi / sparse Mixture-of-Experts all-to-all dispatch, and global workspace broadcast.

### How to replace it with real physics
Formulate the joint **capacitated multi-commodity wormhole routing + throat-sizing convex program** (`clarabel` / `highs` + `petgraph`):
$$\min_{f, a_e, P_e} \sum_{s,t} D_{st} \sum_{e} f_e^{st}\left(\frac{\ell_e}{c} + \frac{b}{C_e(a_e, P_e) - \sum_{u,v} f_e^{uv}}\right) \quad \text{s.t.}\quad \sum_e \frac{c^2\sqrt{a_e r_0}}{2G} \le M_{\text{worm}},\;\;\sum_e P_e \le P_{\text{worm}},$$
and run it on both empirical connectome adjacency matrices (e.g., the 165,122-neuron *Drosophila* `MaleCNS` connectome in [`chreatures`](https://github.com/emberian/chreatures)) and real Transformer / MoE activation traffic matrices.

---

## 3. `src/oracles.rs::evaluate_hierarchical_binary_fuel_tree` Ignores Galactic Field-Star Ionization and Secular Kozai–Lidov Chaos

### What the code actually does
[`evaluate_hierarchical_binary_fuel_tree`](src/oracles.rs) replaces concentric $K=8$ Hill rings (which we proved cannot hold $> 2.46\times 10^{27}\;\text{kg}$ passively inside $1\;\text{pc}$) with a 4-tier $2^4 = 16$ hierarchical binary tree of purified zero-metallicity brown dwarfs ($m_b = 1.1875\times 10^{29}\;\text{kg} = 0.0597\,M_\odot < 0.085\,M_\odot$), checking:
- inner separation $a_1 = 3.0\times 10^9\;\text{m} > 3 R_b$,
- Mardling–Aarseth pairwise period/separation ratio $a_{k+1}/a_k = 8 \implies a_4 = 1.536\times 10^{12}\;\text{m} = 10.27\;\text{AU}$, and
- circular Peters (1964) gravitational-wave inspiral time $\tau_{\text{GW}}(a_1, e_1=0) = 1.22\times 10^{14}\;\text{yr} > 10^{13}\;\text{yr}$.

### Why claiming $10^{13}$-year passive stability from those three checks is horseshit
1. **Heggie's Law (1975) ionizes a $10.27\;\text{AU}$ binary in a Galactic disk:** In a solar-neighborhood disk environment (stellar density $n_* \approx 0.1\;\text{pc}^{-3}$, typical perturber mass $m_* \approx 0.5\,M_\odot$, 3D relative velocity $v_{\text{rel}} \approx 60\text{–}90\;\text{km/s}$), a binary with total mass $M_{\text{tot}} = 1.9\times 10^{30}\;\text{kg} \approx 0.955\,M_\odot$ has hard/soft boundary
   $$a_{\text{hard}} \sim \frac{G M_{\text{tot}}}{v_{\text{rel}}^2} \approx 0.11\text{–}0.25\;\text{AU}.$$
   At $a_4 = 10.27\;\text{AU} \gg a_{\text{hard}}$, the top binary tier is **dynamically soft**: encounters with passing field stars systematically pump energy into the orbit until it unbinds! By Weinberg, Shapiro & Wasserman (1987, *ApJ* 312, 367), the diffusive + catastrophic ionization lifetime of a $1\,M_\odot$, $10\;\text{AU}$ binary in the Galactic disk is
   $$\tau_{\text{ion}} \sim \frac{v_{\text{rel}}}{40\, G n_* m_* a_4 \ln\Lambda} \sim 2\text{–}6 \times 10^{12}\;\text{yr} < 10^{13}\;\text{yr}.$$
   Thus **passive** $10^{13}$-year survival of the $10.27\;\text{AU}$ tree holds **only** if the Hypernode resides in the Galactic halo / intergalactic void ($n_* \lesssim 10^{-4}\;\text{pc}^{-3}$, where $\tau_{\text{ion}} > 10^{15}\;\text{yr}$), or if the system compresses $a_4 \lesssim 0.3\;\text{AU}$ (which fails $a_{k+1}/a_k \ge 5$ across 4 tiers without hitting $\tau_{\text{GW}} < 10^{13}\;\text{yr}$ on the innermost pair!), or if the mind spends active station-keeping $\Delta v$ after stellar flybys.
2. **Secular Lidov–Kozai eccentricity pumping across 4 nested tiers:** Over $10^{13}\;\text{yr}$, the inner brown-dwarf pairs execute $\sim 3\times 10^{15}$ orbits! Our code plugs $e_1 = 0$ into Peters's formula. In a 4-tier quadruple-of-quadruples (`2^4 = 16` equal masses), mutual inclinations $i_{\text{mut}} \gtrsim 39.2^\circ$ — or secular chaotic resonances even at lower inclination (Hamers & Portegies Zwart 2016) — drive eccentricity oscillations that multiply the GW decay rate by $(1 - e_1^2)^{-7/2}$, collapsing $\tau_{\text{GW}}$ by orders of magnitude unless strictly coplanar ($i_{\text{mut}} \ll 1^\circ$) and/or quenched by general-relativistic apsidal precession ($\dot{\omega}_{\text{GR}} = \frac{3 G^{3/2}(2m_b)^{3/2}}{c^2 a_1^{5/2}(1-e_1^2)} \gg \dot{\omega}_{\text{LK}}$).

### How to replace it with real physics
Implement a 1PN (post-Newtonian) symplectic Wisdom–Holman / 4th-order Yoshida $N$-body integrator coupled to a Monte Carlo field-star impulse generator (`rayon`), verifying secular eccentricity bounds across $16$ bodies and mapping the exact survival probability $P_{\text{survive}}(10^{13}\;\text{yr} \mid n_*, \sigma_*)$ from Galactic disk to intergalactic void.

---

## 4. `src/pebble.rs` Pebbles Uniform 256-Bit Chains Over Noiseless Zero Tapes

### What the code actually does
[`compile_bennett`](src/pebble.rs) compiles an $N$-step state machine $S_{t+1} = F_t(S_t)$ where every snapshot has fixed width `STATE_WORDS = 4` (`256 bits`) into a strictly bijective stream of `CNOT`, `ToffoliAnd`, `RotateLeft/Right`, `AddWord/SubWord`, and `ConveyorSwapOut` gates, matching Bennett's $(2k-1)^n$ step count and $(k-1)n + 2$ pebble count and checking bit-exact invertibility.

### What is still simplified
1. **Whole-state 1D snapshots instead of variable-width SSA circuit DAGs:** Real workloads (cryptographic hashes, matrix multiplies, branching predicates) are general DAGs $G = (V, E)$ with uneven live-cut widths. Checkpointing a flat register file at every step ignores graph treewidth, dominator trees, and Sherman–Levine–Knill / Meuli DAG pebbling, which govern the true memory-vs-recomputation Pareto frontier of a cold reversible core.
2. **Perfectly pure incoming `0` carriers ($\epsilon_{\text{init}} = 0$):** `ConveyorSwapOut` pops exact `0u64` words from a `VecDeque<u64>`. Physically, a bit carrier cooled at a remote radiator of temperature $T_{\text{rad}}$ arrives with residual thermal bit-flip probability $\epsilon_{\text{init}} = (1 + e^{\Delta E / k_B T_{\text{rad}}})^{-1} > 0$. Swapping an imperfectly zeroed bit into the cold reversible core both injects computational bit errors and imports binary entropy $H_2(\epsilon_{\text{init}})\,\text{bits}$ into the core!

### How to replace it with real physics
Compile general SSA circuit DAGs (`petgraph`) with heuristic + exact treewidth/SAT reversible pebble schedulers on real benchmark circuits (SHA-256, Poseidon2, `INT8`/`FP8` GEMM tiles), and add noisy carrier-intake channels ($\epsilon_{\text{init}} > 0$) coupled to reversible syndrome extraction (showing the overhead of fault-tolerant reversible error correction on the zero-bit supply).

---

## 5. `src/units.rs::Qty` Checks Exact Units Over Uncertified IEEE-754 `f64`

### What the code actually does
[`Qty`](src/units.rs) pairs a bare `val: f64` with `Dim([i16; 6])` representing rational unit powers in multiples of $1/12$, catching any dimensional mismatch across radiative $T^{1/4}$ and spatial $V^{1/3}$ formulas.

### What is still simplified
- **No outward-rounded interval enclosures:** `f64` arithmetic carries no rounding-error bound, silently underflows `(-2230.0 / 3.0_f64).exp()` to `0.0` in `conveyor.rs:173`, overflows `log_r_ratio.exp()` above `650.0` in `oracles.rs:296`, and solves the boundary quorum quartic $3\hat{\rho}^4 - 8\hat{\rho}^3 + 16q = 0$ (`consensus.rs`) by `f64` bisection without returning a machine-certified bracket $[\underline{\rho}, \overline{\rho}]$.

### How to replace it
Replace `val: f64` (or parameterize `Qty<S>`) with an outward-rounded extended-exponent interval type (`inari` / `dashu-float` or a self-contained IEEE-754 directed-rounding `[lo, hi] * 2^exp` scalar) so every inequality in `table.rs`, `bounds.rs`, and `consensus.rs` is a machine-certified mathematical enclosure.

---

## 6. `src/diversification.rs` Uses Fixed-Dimension $N=12$ Bitstrings, and Find 47 Has Zero Simulation Code

### What the code actually does
[`compare_diversification_on_nk`](src/diversification.rs) compares a single greedy climber against a 6-lineage ancestral sanctuary on Kauffman $NK$ landscapes of fixed length $N = 12$ ($4{,}096$ states), confirming that neutral sanctuary radiation helps on rugged ($K = 6$) landscapes and lags slightly on additive ($K = 0$) landscapes.

### Why this barely scratches Find 65 and leaves Find 47 untouched
1. **Same genotype dimension $N$ for "low-level" and "high-level" minds:** In [`diversification.rs`](src/diversification.rs), a sanctuary lineage and an apex lineage are both $12$-bit strings evaluated on the exact same $K=6$ epistatic table — they differ only in starting point and mutation schedule. AI Vin's actual *Toposophics Diversification Conjecture* (`tid=1597`) is **multi-scale**: smaller `S0`/`S1` minds inhabit coarse-grained, lower-dimensional, lower-epistasis subspaces ($N_{\text{low}} \ll N_{\text{high}}$, $K_{\text{low}} \ll K_{\text{high}}$) where basin traversal is exponentially faster, and periodically lift discovered macro-features into higher-toposophic substrates.
2. **Find 47's $10^7$-agent local-sensing coordination ceiling is completely unbuilt:** Orion's Arm stipulates that unaugmented local-sensing swarms hit an organizational ceiling around $10^7$ members without higher-level cognitive fusion. Nowhere in `src/` do we simulate a spatial swarm of $N \in [10^2, 10^7]$ finite-bandwidth local-sensing agents to test whether throughput/consensus actually undergoes a jamming, hydrodynamic, or epidemic-stale-gradient phase transition near $10^7$ — or whether $10^7$ is pure worldbuilding folklore whose true scaling law is governed by spatial dimension $d$, sensing range $r_s$, and message rate $b$.

### How to replace it
1. Replace fixed-$N$ bitstrings in `diversification.rs` with hierarchical multi-scale block-$NK$ / circuit-synthesis landscapes where low-compute agents search coarse low-$K$ abstractions and inject macro-blocks into high-$N$ learners under strict equal-FLOP accounting.
2. Build a parallel spatial-hash local-sensing swarm simulator (`rayon`) scaling across $N = 10^2 \dots 10^7$ agents in 2D and 3D to measure the exact collective decision latency, stale-gradient breakdown, and communication-jamming critical point from physics rather than canon stipulation.
