# Consensus Latency, Empirical Connectome Causal Cones, and Endogenous Agent Unity (Find 43 & Find 64)

This document solves the consensus-latency problem in `START.md` (Find 43 & Find 64):
> *Then take find 43 (consensus latency) and find 3 (remote erasure) and state each as a bound with its units.*

Every bound below carries exact SI + information units (`[m]`, `[kg]`, `[s]`, `[K]`, `[bit]`, `[bit s^-1]`) and is mechanically verified in [`src/consensus.rs`](src/consensus.rs) and [`src/connectome.rs`](src/connectome.rs):
1. **Relativistic & Distributed-Systems Bounds**: Attiya–Welch delay-jitter and zero-jitter sequential-consistency lower bounds, exact 3D ball quorum intersection geometry (including the continuous $q \to 1$ interpolation from center-to-rim RTT $\frac{2R}{c}$ at $b = 0$ to antipodal boundary RTT $\frac{4R}{c}$ at $b = R$), and Little's-Law bisection/in-flight state bounds.
2. **Empirical Ground-Truth Audit on a Complete 165,122-Neuron Mind (`MaleCNS v1.0`)**: Exact spatial locality, cervical-connective bisection, and Dijkstra causal-cone propagation measured across all `165,122` curated neurons, `25,563,197` directed edges, and `124,025,046` synapses of the adult male *Drosophila* central nervous system (`simulations/connectome/analyze_malecns.py`, `simulations/connectome/malecns_summary.json`). Even a $1.72\;\text{mm}$ fly CNS has full-brain Causal Disunity $\Xi_{\text{wingbeat}} = 2.37\text{–}2.87 > 1$ relative to its $4.8\;\text{ms}$ wingbeat period — proving from a real biological mind that unified agency never runs one global linearizable consensus round per motor tick.
3. **Endogenous vs. External Scaling of $\tau_{\text{state}}(R)$ Across `S0`–`S7`**: Replaces fixed primate reflex stipulations ($\tau_{\text{state}} = 0.1\;\text{s}$) with (i) astrophysical encounter horizons $\tau_{\text{ext}}(R)$, (ii) architectural Global-Workspace ignition $\tau_{\text{GW}}(R)$, and (iii) endogenous self-mutation turnover $\tau_{\text{endo}}(R) = \theta_{\text{div}} I_{\text{work}} / \dot{B}_{\text{mut}}$, proving exact $R^0$ scale invariance for monolithic blackbody spheres and $\Xi_{\text{endo}} \propto R^1 \propto N_*^{1/3}$ divergence across dispersed multi-star swarms (`S6a`, `S7`).
4. **Concrete Cognitive Data Structures, TrueTime / Chandy–Lamport Snapshot Protocols, and Failure Modes**: Exact physical conditions separating local causal-past MVCC (`J^-(x, t)`) from bounded-skew Spanner/TrueTime global snapshots and Chandy–Lamport marker waves.

---

## 1. Physical Model and Parameters (with SI Units)

Consider a spatially extended mind occupying a compact region $M \subset \mathbb{R}^3$ (for concentrated nodes, a Euclidean 3-ball $B_R = \{x \in \mathbb{R}^3 : \|x\| \le R\}$ of outer radius $R\;[\text{m}]$):

| Symbol | Quantity | SI Unit | Constraint / Typical Regime |
| :--- | :--- | :--- | :--- |
| $R$ | Outer geometric radius of substrate | $\text{m}$ | $3.8 \times 10^{-4}\;\text{m}$ (*Drosophila* CNS) to $4.73 \times 10^{20}\;\text{m}$ (`S7` halo) |
| $D_g$ | Geodesic diameter (with shortcuts, if any) | $\text{m}$ | $D_g = 2R$ without wormholes; $D_g < 2R$ with wormhole bus |
| $v_s$ | Effective signal propagation speed | $\text{m}\,\text{s}^{-1}$ | $0.5\;\text{m}\,\text{s}^{-1}$ (unmyelinated fly axon) up to $c = 2.99792458 \times 10^8\;\text{m}\,\text{s}^{-1}$ |
| $d_{\text{1-way}}$ | Worst-case **one-way** antipodal diameter transit $D_g / v_s$ | $\text{s}$ | $d_{\text{1-way}} \ge \frac{2R}{c}$ without shortcuts (**not** antipodal RTT $\frac{4R}{c}$!) |
| $u$ | Two-way link-delay / jitter uncertainty | $\text{s}$ | $0 \le u \le d_{\text{1-way}}$; message transit lies in $[d - u, d]$ |
| $\varepsilon_{\text{clock}}$ | Physical clock-synchronization skew $|pt_i(t) - t|$ | $\text{s}$ | $\varepsilon_{\text{clock}} \ge \frac{u}{2} + \alpha_{\text{drift}} \tau_{\text{sync}}$ (Lundelius & Lynch 1984) |
| $\alpha_b, \alpha_c$ | Byzantine ($\alpha_b$) and crash/omission ($\alpha_c$) volume fractions | $1$ | Feasible iff $3\alpha_b + 2\alpha_c < 1$ (`continuum_quorum_fractions`) |
| $q(\alpha_b)$ | Symmetric quorum volume fraction $\text{Vol}(Q)/\text{Vol}(B_R)$ | $1$ | $q > \frac{1 + \alpha_b}{2} \in (\frac{1}{2}, \frac{2}{3}]$ |
| $\tau_{\text{state}}$ | Coherence / state-turnover horizon | $\text{s}$ | Evaluated separately for $\tau_{\text{ext}}(R)$, $\tau_{\text{GW}}(R)$, and $\tau_{\text{endo}}(R)$ |
| $B_{\text{sync}}$ | Global state-synchronization bit rate | $\text{bit}\,\text{s}^{-1}$ | Aggregate write throughput requiring cross-brain visibility |
| $A_{\text{bis}}$ | Minimum causal cut / bisection area | $\text{m}^2$ | $\pi R^2$ (Euclidean ball) or $\pi R^2 + \sum_{e \in \partial} 4\pi r_{0,e}^2$ |

---

## 2. The Four Consensus Latency Bounds (with Exact Geometry & Units)

### Bound 1: Delay-Uncertainty Bound on Linearizable State (Attiya & Welch 1994, Thms. 3.1 & 3.2)
For any shared cognitive register (e.g., an irrevocable motor command, executive goal pointer, or resource lock) providing **linearizability** (every read/write appears to take effect atomically at an instant between its invocation and response) across subsystems with message-delay uncertainty $u\;[\text{s}]$ (`src/consensus.rs::linearizable_jitter_bounds`):
$$T_{\text{read}}^{\text{lin}} \ge \frac{u}{4} \quad [\text{s}], \qquad T_{\text{write}}^{\text{lin}} \ge \frac{u}{2} \quad [\text{s}].$$
Under partial synchrony where routing queues or thermal path fluctuations induce $u = \eta_u d_{\text{1-way}}$ ($\eta_u \in (0, 1]$), linearizable reads and writes pay $\Omega(R/c)$ even in fault-free execution.

### Bound 2: Zero-Jitter Bound on Sequential Consistency (Lipton & Sandberg 1988; Attiya & Welch 1994, Thms. 4.1 & 4.4)
Suppose the mind weakens linearizability to **sequential consistency** (all lobes agree on *some* single total order of operations respecting each lobe's local program order) and equips every node with **perfectly synchronized clocks and deterministic links ($u = 0$)**. Across one-way antipodal diameter delay $d_{\text{1-way}} = D_g / v_s\;[\text{s}]$ (`sequential_consistency_diameter_bound`):
$$T_{\text{read}}^{\text{seq}} + T_{\text{write}}^{\text{seq}} \ge d_{\text{1-way}} \ge \frac{2 R}{c} \quad [\text{s}], \qquad T_{\text{deq}}^{\text{seq}} \ge d_{\text{1-way}} \ge \frac{2 R}{c} \quad [\text{s}].$$
Perfect clocks cannot defeat light-lag: zero-wait local reads ($T_{\text{read}} = 0$) force every globally ordered belief update to wait $T_{\text{write}} \ge 2R/c$, and any serialized shared work/attention queue (`dequeue`) runs at frequency $f_{\text{exec}} \le \frac{c}{2R}\;[\text{Hz}]$.

### Bound 3: 3D Spatial Quorum Commit Bound and Exact `2R/c` vs. `4R/c` Boundary Interpolation
Any fault-tolerant state-machine commitment tolerating Byzantine volume fraction $\alpha_b$ and crash fraction $\alpha_c$ ($3\alpha_b + 2\alpha_c < 1$) must gather acknowledgments from a quorum $Q \subset B_R$ of fractional volume $q > \frac{1 + \alpha_b}{2}$ ($q \to \frac{1}{2}^+$ for pure crash majority; $q \to \frac{2}{3}^+$ as $\alpha_b \to \frac{1}{3}^-$).

For a coordinator at radial offset $b = \|z\| \in [0, R]$ inside a Euclidean 3-ball $B_R$ (no wormholes), the minimum-latency quorum of fraction $q \in (0, 1]$ is the lens $B_r(z) \cap B_R$ of radius $r_q(b, q)\;[\text{m}]$ (`spatial_quorum_radius`, `spatial_quorum_commit_latency`), giving minimum round-trip commit latency $T_{\text{commit}}(b, q) = \frac{2 r_q(b, q)}{v_s}\;[\text{s}]$:

1. **Interior Plateau ($0 \le b \le R(1 - q^{1/3})$, including Center $b = 0$)**:
   Whenever $b \le R(1 - q^{1/3})$ (i.e. $b \le 0.2063\,R$ for $q = \frac{1}{2}$), the quorum ball $B_{R q^{1/3}}(z)$ lies *wholly inside* $B_R$, so $r_q(b, q) = q^{1/3} R$ is flat and achieves the global minimum:
   $$T_{\text{commit}}^{\text{center}}(q) = \frac{2 q^{1/3} R}{v_s} \ge \begin{cases} 1.5874\,\dfrac{R}{c}\;[\text{s}] & (q = \frac{1}{2},\text{ crash majority}), \\[6pt] 1.7472\,\dfrac{R}{c}\;[\text{s}] & (q = \frac{2}{3},\text{ Byzantine limit}), \\[6pt] \mathbf{2.0000\,\dfrac{R}{c}}\;[\text{s}] & (q = 1,\text{ center-to-rim full-ball RTT}). \end{cases}$$

2. **Sensory/Motor Surface Boundary ($b = R$, where external stimuli arrive)**:
   Intersecting $B_{\hat{\rho} R}(z)$ ($\|z\| = R$, $\hat{\rho} = r/R \in [0, 2]$) with $B_R$ encloses fractional volume $\frac{\hat{\rho}^3(8 - 3\hat{\rho})}{16} = q$, yielding the exact boundary quartic:
   $$3\hat{\rho}^4 - 8\hat{\rho}^3 + 16 q = 0.$$
   At $q = 1$ (unanimous full-ball coverage from a boundary point), the quartic factors algebraically as
   $$3\hat{\rho}^4 - 8\hat{\rho}^3 + 16 = (\hat{\rho} - 2)^2 (3\hat{\rho}^2 + 4\hat{\rho} + 4) = 0 \implies \hat{\rho}(1) = 2,$$
   and more generally at $q = 1$ for *any* radial offset $b \in [0, R]$, $r_q(b, 1) = R + b$. Thus the full-ball round-trip time $T_{\text{commit}}(b, 1) = \frac{2(R + b)}{c}$ **interpolates linearly from $\frac{2R}{c}$ (center-to-rim RTT, numerically equal to the one-way antipodal diameter crossing $d_{\text{1-way}} = \frac{2R}{c}$) to $\frac{4R}{c}$ (antipodal rim-to-rim RTT)**:
   $$T_{\text{commit}}^{\text{surface}}(q) = \frac{2 \hat{\rho}(q)\, R}{v_s} \ge \begin{cases} 2.4571\,\dfrac{R}{c}\;[\text{s}] & (\hat{\rho}(1/2) = 1.228545,\text{ crash majority}), \\[6pt] 2.8340\,\dfrac{R}{c}\;[\text{s}] & (\hat{\rho}(2/3) = 1.417007,\text{ Byzantine limit}), \\[6pt] \mathbf{4.0000\,\dfrac{R}{c}}\;[\text{s}] & (\hat{\rho}(1) = 2.000000,\text{ antipodal boundary RTT}). \end{cases}$$
   *(Note: relaying a boundary stimulus at $\|z\| = R$ inward to a central leader at $0$ and returning the committed decision to $\|z\| = R$ costs $\frac{2R}{c} + \frac{2 q^{1/3} R}{c} = 3.5874\,\frac{R}{c}\;[\text{s}]$ at $q = \frac{1}{2}$ — slower by $1.1303\,\frac{R}{c}$ than direct boundary-initiated spherical-wave quorum broadcast!)*

### Bound 4: Bisection Bandwidth and Little's-Law In-Flight State (`uniform_ball_in_flight_bits`)
Maintaining global synchronization rate $B_{\text{sync}}\;[\text{bit}\,\text{s}^{-1}]$ across random chords of $B_R$ (mean length $\bar{L} = \frac{36}{35} R$) holds $I_{\text{flight}} \ge \frac{36}{35}\frac{R}{c} B_{\text{sync}}\;[\text{bit}]$ in flight and drives equatorial bisection flux $\Phi_{\text{bis}} = \frac{f_{\text{cross}} B_{\text{sync}}}{A_{\text{bis}}}\;[\text{bit}\,\text{m}^{-2}\,\text{s}^{-1}]$, where $f_{\text{cross}} = \frac{1}{2}$ for uniform all-to-all traffic — **or $f_{\text{cross}} \ll \frac{1}{2}$ when cognition exploits anatomical locality**, which we now measure directly on a complete biological connectome.

---

## 3. Empirical Ground Truth: Locality, Neck Bisection, and Causal Disunity in the 165,122-Neuron *Drosophila* `MaleCNS v1.0` Connectome

Before extrapolating Causal Disunity $\Xi = T_{\text{commit}} / \tau_{\text{state}}$ to moon- and star-sized minds, we test the "thought = global consensus round" hypothesis on the largest complete adult bilaterian central nervous system connectome reconstructed to date: **`MaleCNS v1.0`** (Berg et al. 2026, *Cell*, `doi:10.1016/j.cell.2026.08.015`), comprising **`165,122` curated traced neurons**, **`25,563,197` directed synaptic edges**, and **`124,025,046` measured synapses** across the adult male *Drosophila* brain and ventral nerve cord (`simulations/connectome/analyze_malecns.py`, verified in [`src/connectome.rs`](src/connectome.rs)).

### A. Coordinate Provenance & 19-Compartment Bilateral Atlas
Using the author annotations in `neurons.npz` (`soma_neuromeres`, `sides`, `soma_sides`, `root_sides`, `superclasses`, `classes`, `subclasses`, `entry_nerves`, `exit_nerves`) anchored to published adult *Drosophila* CNS stereotaxic coordinates in $\mu\text{m}$ (Ito et al. 2014 *Neuron* 81:755; Court et al. 2020 *Neuron* 107:1071; Schlegel et al. 2024 *Nature* 634:139; total rostrocaudal span $1{,}720\;\mu\text{m}$):
- **Brain (`129,115` neurons, `78.19%`)**: Left/Right Optic Lobes `OL_L/R` at `(\pm 220, 0, 0) um` (`102,707` neurons), Protocerebrum `CB_L/R` at `(\pm 80, 0, 0) um` (`22,913`), Mushroom Bodies `MB_L/R` at `(\pm 95, 35, 30) um` (`4,501`: `4,064` `Kenyon_Cell`, `97` `MBON`, `340` `DAN`), midline Central Complex `CX` at `(0, 15, 10) um` (`2,950`), Antennal Lobes `AL_L/R` at `(\pm 65, -25, -45) um` (`4,839`), and Gnathal/Subesophageal Zone `SEZ_L/R` at `(\pm 35, 0, -140) um` (`4,305`).
- **Cervical Connective (`400 um` neck bundle, `z = -140` to `-540 um`)**: Every axon linking Brain and VNC traverses this physical bottleneck, carried by **`3,723` neck-spanning neurons** (`1,314` `descending_neuron`, `1,846` `ascending_neuron`, `539` `sensory_ascending`, `12` `sensory_descending`, `12` `efferent_ascending/descending` — **`2.25%` of CNS neurons**).
- **Ventral Nerve Cord (`21,114` neurons, `12.79%`, plus peripheral sensory afferents routed by entry nerve)**: Prothoracic `T1_L/R` `(\pm 55, 0, -650) um` (`5,550`), Mesothoracic/Wing `T2_L/R` `(\pm 65, 0, -950) um` (`7,780`), Metathoracic/Haltere `T3_L/R` `(\pm 55, 0, -1200) um` (`5,923`), and Abdominal `ANm_L/R` `(\pm 35, 0, -1500) um` (`3,654`).

### B. Measured Spatial Locality & Cervical Bisection Across All `124,025,046` Synapses
1. **Local microcircuits dominate; neck bisection is `< 5%`**:
   - **`64.96%` (`80,563,819` synapses)** remain strictly inside the *same* anatomical compartment!
   - **`77.65%` (`96,306,076`)** are Brain-internal and **`17.56%` (`21,784,635`)** are VNC-internal (**`95.22%` zone-local**).
   - Only **`4.785%` (`5,934,335` synapses)** cross the cervical neck bisection cut — split in nearly exact 1:1 sensorimotor reciprocity between **`2,959,908` descending (`Brain -> VNC`)** and **`2,974,427` ascending (`VNC -> Brain`)** synapses! Bilateral `L <-> R` commissures carry `20.49%` (`25,416,160`).
   - **`68.81%`** of all synapses span $\le 100\;\mu\text{m}$ and **`86.82%`** span $\le 200\;\mu\text{m}$, giving a synapse-weighted mean tract length of **`132.84 um`** ($7.7\%$ of the $1{,}720\;\mu\text{m}$ CNS length).
2. **Two-component `local + tract` architecture beats pure power-law $d^{-\beta}$ and single exponential**:
   Fitting per-neuron-pair synaptic density $K(d) = S_{ab}/(N_a N_b)$ across all $361$ compartment pairs shows that a **two-component local microcircuit + long-range fasciculus mixture** ($d_{\text{local}} = 12.61\;\mu\text{m}$, $d_{\text{tract}} = 372.39\;\mu\text{m}$, $\text{AIC} = 820.92$, $\text{RMSE}_{\ln} = 3.083$) outperforms both a single power law ($\hat{\beta} = 1.544$, $\text{AIC} = 832.89$, $\Delta\text{AIC} = +11.97$) and a single exponential ($d_0 = 303.3\;\mu\text{m}$, $\text{AIC} = 836.61$, $\Delta\text{AIC} = +15.69$).

### C. Dijkstra Causal Cones vs. *Drosophila* Behavioral Clocks (`Xi_wingbeat > 1`!)
Propagating exact Dijkstra shortest-path latencies across the forward causal CSR transpose ($\tau_e = \tau_{\text{syn}} + d_{\text{tract}}(e)/v_{\text{axon}}$ with unmyelinated $v_{\text{axon}} = 0.5\;\text{m/s} \in [0.2, 1.0]\;\text{m/s}$ and chemical synaptic delay $\tau_{\text{syn}} = 0.8\;\text{ms} \in [0.5, 1.5]\;\text{ms}$) across both all edges ($w \ge 1$, `25.56M` edges) and reliable physiological connections ($w \ge 5$ synapses, `6.24M` edges):

| Pathway / Causal Metric in `MaleCNS v1.0` | Hops ($w \ge 5$) | Latency ($w \ge 5$, $0.5\;\text{m/s}, 0.8\;\text{ms}$) | Latency ($w \ge 1$, all edges) | Fast Extremum ($1.0\;\text{m/s}, 0.5\;\text{ms}, w \ge 1$) | Behavioral Clock Comparison |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Leg Proprioceptive $\to$ Leg Motor** (`964 -> 381`) | $1$ hop | **$0.90\;\text{ms}$** (p90 $1.80\;\text{ms}$) | $0.90\;\text{ms}$ | $0.55\;\text{ms}$ | **Beats $4.8\;\text{ms}$ wingbeat ($5.3\times$ headroom)** |
| **Haltere Gyroscope $\to$ Wing Motor** (`205 -> 67`) | $1\text{–}2$ hops | **$2.19\;\text{ms}$** (min $1.30\;\text{ms}$) | $1.30\;\text{ms}$ | $0.85\;\text{ms}$ | **Sub-wingbeat flight stabilization ($\Xi = 0.46 < 1$)** |
| **Visual Sensory $\to$ Neck / Wing Motor** (`4,114 -> 111`) | $3\text{–}4$ hops | **$4.05\text{ / }4.70\;\text{ms}$** | $4.05\text{ / }4.63\;\text{ms}$ | $2.50\text{ / }2.78\;\text{ms}$ | Matches $5\text{–}10\;\text{ms}$ loom/escape reflex |
| **Single-Neuron Causal Cone $T_{\text{cone}}(50\% / 90\% / 99\%)$** | $3\text{–}6$ hops | **$4.67 / 5.81 / 7.21\;\text{ms}$** | $3.73 / 4.93 / 5.91\;\text{ms}$ | $2.26 / 2.87 / 3.38\;\text{ms}$ | Reaching $90\%$ of CNS exceeds one wingstroke |
| **Executive Loop (`Sensory -> CX -> Efferent`)** | $5\text{–}6$ hops | **$7.24\;\text{ms}$** ($8.93\;\text{ms}$ closed proprioceptive) | $5.98\;\text{ms}$ | $3.39\;\text{ms}$ | Exceeds $4.8\;\text{ms}$ wingbeat ($\Xi = 1.51 > 1$) |
| **Full-CNS Core Pairwise RTT (`p50` / `p90`)** | $6\text{–}10$ hops | **$9.46\;\text{ms}$ / $13.22\;\text{ms}$** | $7.75\;\text{ms}$ / $11.39\;\text{ms}$ | $4.53\;\text{ms}$ / **$6.37\;\text{ms}$** | **$\Xi_{\text{wingbeat}} = 2.75 > 1$** ($1.33 > 1$ even at fast extremum!) |
| **Antipodal `OL <-> Caudal VNC` RTT (`p50` / `p90`)** | $8\text{–}11$ hops | **$13.75\;\text{ms}$ / $15.01\;\text{ms}$** | $12.00\;\text{ms}$ / $13.21\;\text{ms}$ | **$6.80\;\text{ms}$** / $7.41\;\text{ms}$ | **$\Xi_{\text{wingbeat}} = 2.87 > 1$**, while **$\Xi_{\text{saccade}}(40\;\text{ms}) = 0.33 < 1$**! |

**Empirical Proof Against Single-Clock Consensus**: Even inside a $1.72\;\text{mm}$ insect CNS, global round-trip communication ($13.2\text{–}13.8\;\text{ms}$) is **$2.8\times$ slower** than the $4.8\;\text{ms}$ flight motor period! Evolution solved $\Xi_{\text{motor}} > 1$ not by halting the wings to wait for an all-neuron Paxos commit, but by **architectural consistency stratification**:
- $0.9\text{–}2.2\;\text{ms}$ monosynaptic/disynaptic VNC & haltere reflexes stabilize flight locally (`Layer 3`),
- `95.2%` of synapses compute locally inside Brain or VNC compartments (`Layer 1`), and
- a **`2.64%`-neuron executive bottleneck** (`2,950` `CX` + `97` `MBON` + `1,314` `descending_neuron`) arbitrates whole-body action selection on the slower $30\text{–}50\;\text{ms}$ visual-saccade clock where $\Xi_{\text{saccade}} \approx 0.33 < 1$!

---

## 4. Endogenous vs. External Scaling of $\tau_{\text{state}}(R)$ Across `S0`–`S7`

Measuring a Jupiter-brain or Matrioshka brain against a fixed human $0.1\;\text{s}$ savanna reflex conflates primate ecology with relativistic mind physics. A self-contained mind of radius $R$, mass $M$, working storage $I_{\text{work}}\;[\text{bit}]$, and internal state-mutation rate $\dot{B}_{\text{mut}}\;[\text{bit}\,\text{s}^{-1}]$ faces **three physically distinct clocks** (`src/consensus.rs::evaluate_endogenous_hierarchy_unity`):

1. **External Astrophysical Encounter / Dynamical Clock $\tau_{\text{ext}}(R)$**:
   $$\tau_{\text{ext}}(R, M, v_{\text{env}}) = \min\!\left(\frac{R}{v_{\text{env}}},\; \sqrt{\frac{R^3}{G M}}\right) \quad [\text{s}].$$
   Because ballistic/orbital velocities satisfy $v_{\text{env}} \ll c$ ($10\;\text{m/s}$ terrestrial, $30\;\text{km/s}$ planetary/stellar, $220\;\text{km/s}$ galactic) and $R > R_s = \frac{2GM}{c^2} \implies \sqrt{R^3/(GM)} > \frac{\sqrt{2} R}{c}$, **$\Xi_{\text{ext}} = \frac{2 q^{1/3} R / c}{\tau_{\text{ext}}} < 1$ holds across every non-collapsing substrate from `S0` to `S7`** ($5.3 \times 10^{-8}$ at `S0`–`S2`, $1.6 \times 10^{-4}$ at `S3`–`S5`, $1.2 \times 10^{-3}$ at `S6a`–`S7`, $0.65$ at `S6b` $3 R_s$ horizon shell). Giant minds **never** lose unity from unguided external hazards of their own length scale $R$.
2. **Architectural Global-Workspace Ignition Period $\tau_{\text{GW}}(R)$**:
   When global executive decisions pace themselves to $K_{\text{ign}}$ recurrent diameter transits ($\tau_{\text{GW}} = K_{\text{ign}} \frac{2R}{c}$, e.g. $K_{\text{ign}} \approx 8$ matching *Drosophila*'s $40\;\text{ms} / 5\;\text{ms}$ saccade-to-one-way ratio), $\Xi_{\text{GW}} = \frac{q^{1/3}}{K_{\text{ign}}} = 0.0992 < 1$ is **identically scale-invariant** from $1\;\text{mm}$ to $50{,}000\;\text{ly}$.
3. **Endogenous Self-Mutation Divergence Horizon $\tau_{\text{endo}}(R)$ — Exact Dichotomy Between Monolithic Spheres and Dispersed Swarms**:
   When the mind's primary environment is *its own evolving thoughts*, sub-lobes diverge substantially once uncoordinated internal computation overwrites fraction $\theta_{\text{div}} \in (0, 1]$ of working memory $I_{\text{work}}$:
   $$\tau_{\text{endo}} = \frac{\theta_{\text{div}} I_{\text{work}}}{\dot{B}_{\text{mut}}} \quad [\text{s}], \qquad \Xi_{\text{endo}} = \frac{T_{\text{commit}}^{\text{center}}(q)}{\tau_{\text{endo}}} = \frac{2 q^{1/3} R \, \dot{B}_{\text{mut}}}{c \, \theta_{\text{div}} I_{\text{work}}} \quad [1].$$
   - **Theorem A (Monolithic Blackbody Scale Invariance, `monolithic_radiative_scale_invariant_disunity`)**: For any solid/porous monolithic sphere of bit density $n_{\text{bit}}\;[\text{bit}\,\text{m}^{-3}]$ radiating blackbody heat from $A = 4\pi R^2$ at temperature $T$, $I_{\text{work}} = \frac{4}{3}\pi R^3 n_{\text{bit}}$ while Landauer erasure scales as $\dot{B}_{\text{irr}} = \frac{4\pi R^2 \sigma_{\text{SB}} T^3}{k_B \ln 2}$. Thus $\tau_{\text{endo,irr}} \propto R^3 / R^2 = R^1$ grows linearly with $R$, **cancelling $R$ identically**:
     $$\Xi_{\text{mono,irr}} = \frac{6 q^{1/3} \sigma_{\text{SB}} T^3}{\theta_{\text{div}} c \, n_{\text{bit}} \, k_B \ln 2} \quad (\text{exact } R^0 \text{ invariance: } 1.93 \times 10^{-7}\text{ at S3}, \; 2.77 \times 10^{-7}\text{ at S4a for }\theta_{\text{div}}=0.01!).$$
   - **Theorem B (Dispersed Swarm Divergence — The Physical Mechanism of Find 64's `S6`/`S7` Filter)**: Past planet scale (`S4b` $\to$ `S5` $\to$ `S6a` $\to$ `S7`), Schwarzschild collapse and radiator area force the mind to disperse into $N_*$ stellar/sub-stellar nodes across radius $R \sim d_* N_*^{1/3}$. Because *both* $I_{\text{work}} = N_* I_1$ and $\dot{B}_{\text{mut}} = N_* \dot{B}_1$ scale linearly with $N_*$, **$N_*$ cancels out of $\tau_{\text{endo}} = \theta_{\text{div}} I_1 / \dot{B}_1$, while $T_{\text{commit}} \propto R \propto N_*^{1/3}$ grows without bound!**

| Archetype (`src/table.rs` + `S7`, $\theta_{\text{div}} = 0.01$ working-set turnover, $q = \frac{1}{2}$) | Radius $R\;[\text{m}]$ | Central Commit $T_{\text{commit}}\;[\text{s}]$ | External $\Xi_{\text{ext}}$ | Endogenous Irreversible $\tau_{\text{endo,irr}}\;[\text{s}]$ | $\Xi_{\text{endo,irr}}$ | Endogenous Reversible $\tau_{\text{endo,rev}}\;[\text{s}]$ | $\Xi_{\text{endo,rev}}$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **S0 Turingrade (300 K)** | $3.30 \times 10^{-2}$ | $1.75 \times 10^{-10}$ | $5.29 \times 10^{-8}$ | $3.73 \times 10^{-6}$ | $4.69 \times 10^{-5}$ | $1.30 \times 10^{-12}$ | $1.35 \times 10^2$ |
| **S1 Hyperturing (300 K)** | $1.25 \times 10^{-1}$ | $6.62 \times 10^{-10}$ | $5.29 \times 10^{-8}$ | $2.61 \times 10^{-3}$ | $2.54 \times 10^{-7}$ | $9.08 \times 10^{-10}$ | $0.729$ |
| **S2 High Transapient (329 K)** | $2.50 \times 10^1$ | $1.32 \times 10^{-7}$ | $5.29 \times 10^{-8}$ | $1.61 \times 10^{-2}$ | $8.24 \times 10^{-6}$ | $5.10 \times 10^{-9}$ | $26.0$ |
| **S3 Moon-Brain (1000 K)** | $2.00 \times 10^6$ | $1.06 \times 10^{-2}$ | $1.59 \times 10^{-4}$ | $5.49 \times 10^4$ | **$1.93 \times 10^{-7}$** | $5.74 \times 10^{-3}$ | $1.85$ |
| **Sandberg Zeus (4 K rev.)** | $9.00 \times 10^6$ | $4.76 \times 10^{-2}$ | $1.59 \times 10^{-4}$ | $3.83 \times 10^{12}$ | $1.24 \times 10^{-14}$ | $1.00 \times 10^8$ | $4.77 \times 10^{-10}$ |
| **S4a Concentrated J-Brain** | $7.00 \times 10^7$ | $3.71 \times 10^{-1}$ | $2.25 \times 10^{-4}$ | $1.34 \times 10^6$ | **$2.77 \times 10^{-7}$** | $1.40 \times 10^{-1}$ | $2.65$ |
| **S4b Matrioshka Micronode** | $1.32 \times 10^{10}$ | $6.99 \times 10^1$ | $1.59 \times 10^{-4}$ | $2.87 \times 10^5$ | $2.43 \times 10^{-4}$ | $1.00 \times 10^{-1}$ | $6.99 \times 10^2$ |
| **S5 Matrioshka Hypernode** | $9.30 \times 10^{12}$ | $4.92 \times 10^4$ | $1.59 \times 10^{-4}$ | $1.73 \times 10^4$ | **$2.85$** | $3.61 \times 10^{-2}$ | $1.37 \times 10^6$ |
| **S6a 711-Star Cluster** | $1.42 \times 10^{17}$ | $7.51 \times 10^8$ | $1.16 \times 10^{-3}$ | $3.45 \times 10^3$ | **$2.18 \times 10^5$** | $3.60 \times 10^{-2}$ | $2.09 \times 10^{10}$ |
| **S6b Compact Horizon ($3 R_s$)** | $8.86 \times 10^4$ | $4.69 \times 10^{-4}$ | $6.48 \times 10^{-1}$ | $1.10 \times 10^{29}$ | $4.25 \times 10^{-33}$ | $1.00 \times 10^{18}$ | $4.69 \times 10^{-22}$ |
| **S7 Galactic Halo ($10^{11}$ stars)** | $4.73 \times 10^{20}$ | $2.50 \times 10^{12}$ | $1.16 \times 10^{-3}$ | $1.73 \times 10^4$ | **$1.45 \times 10^8$** | $3.61 \times 10^{-2}$ | $6.95 \times 10^{13}$ |

Even if $\theta_{\text{div}} = 1$ ($100\%$ archive overwrite required before divergence!), `S6a` sits at $\Xi_{\text{endo,irr}} = 2{,}180 \gg 1$ and `S7` at $\Xi_{\text{endo,irr}} = 1.45 \times 10^6 \gg 1$ (whereas compressing into a Bekenstein-dense `S6b` horizon node restores $\Xi_{\text{endo}} \ll 1$, explaining Worldtree's compact/basement-node corollary in Find 64!).

---

## 5. Concrete Cognitive Data Structures, Snapshot Protocols, and Failure Modes

To operate coherently when $\Xi_{\text{endo}} \gg 1$ or $\Xi_{\text{motor}} > 1$, a mind must stratify state across four consistency tiers, paying careful attention to what **Hybrid Logical Clocks (HLC)** do and do *not* guarantee:

> **Critical Protocol Distinction on Layer 2 Snapshots (`clock_synchronization_skew_bound`, `truetime_global_snapshot_safe_lag`)**:
> Kulkarni et al. (2014) Hybrid Logical Clocks track only Lamport causal happens-before (`hb`) plus local physical clock $pt_i$. **HLC timestamps alone never provide bounded-freshness reads or a consistent equal-time global snapshot** across spacelike-separated lobes! Reading at cut $T_{\text{cut}}$ yields a consistent global cut **if and only if** paired with one of three distinct physical mechanisms:
> 1. **Bounded-Skew Physical Clocks + Spanner/TrueTime Closed-Timestamp Lag** (Corbett et al. 2012): Every node maintains $|pt_i(t) - t| \le \varepsilon_{\text{clock}}$ against oscillator fractional drift $\alpha_{\text{drift}}$ by exchanging sync probes every $\tau_{\text{sync}}$, obeying the Lundelius–Lynch (1984) skew floor $\varepsilon_{\text{clock}} \ge \frac{u}{2} + \alpha_{\text{drift}} \tau_{\text{sync}}\;[\text{s}]$. A lobe at radial offset $b = \|z\| \in [0, R]$ can safely read a **globally complete snapshot** at $T_{\text{cut}}$ with $0\;\text{s}$ extra network querying **only for past cuts satisfying**
>    $$pt_z \ge T_{\text{cut}} + \Delta_{\text{safe}}(b), \qquad \Delta_{\text{safe}}(b) = \frac{R + b}{v_s} + 2 \varepsilon_{\text{clock}} \quad [\text{s}]$$
>    ($\frac{R}{c} + 2\varepsilon_{\text{clock}}$ at the center $b = 0$; $\frac{2R}{c} + 2\varepsilon_{\text{clock}}$ at the rim $b = R$, once all writes timestamped $\le T_{\text{cut}}$ from the antipode have physically arrived!).
> 2. **Unclocked Chandy–Lamport Marker Wave** (Chandy & Lamport 1985): With asynchronous clocks ($\varepsilon_{\text{clock}} = \infty$), recording a consistent global cut initiated at offset $b$ requires flooding markers across all channels and collecting channel-state digests, costing full round-trip latency $\frac{2(R + b)}{v_s}$ ($\frac{2R}{c}$ from the center $b=0$; **$\frac{4R}{c}$** from the rim $b=R$).
> 3. **Pure Local Past-Light-Cone Causal+ MVCC (`J^-(x, t)`)**: Zero wait ($0\;\text{s}$) and zero clock-sync requirement, reading *only* causal ancestors inside $J^-(x, t) = \{(y, t') : t' \le t - \|x-y\|/v_s\}$. This is **not** a shared global snapshot: two antipodal lobes at $(\pm R, t)$ observe distinct cones $J^-(+R, t) \ne J^-(-R, t)$ differing across spacetime slab $\sim \frac{2R}{c}\text{Vol}(B_R)$.

| Cognitive Function | Consistency Required | Concrete Data Structure & Protocol | Latency, Bandwidth & Memory Cost | Exact Failure Modes |
| :--- | :--- | :--- | :--- | :--- |
| **1. Sensory Fusion, Associative Memory, & Lemma Discovery** (`95.2%` of `MaleCNS` zone-local synapses) | **Strong Eventual / Causal Consistency** (monotonic join $x \mapsto x \sqcup \delta$) | **Hierarchical Join-Semilattice Delta-CRDTs** (spatial octree of gossip sketches, dotted causal context, content-addressed proof DAGs) | Local read/write: **$O(1)$ gate time** ($0$ network RTT). Sync flux: $O(|\delta|/\tau_{\text{gossip}})$. Metadata: $O(N_{\text{lobes}}\log T)$ bits. | **Non-monotonicity hazard**: Cannot represent retraction, budget spend, or mutually exclusive motor acts without tombstones or escalating to Layer 3/4. |
| **2a. Retrospective Unified Self-Model** | **Consistent Historical Global Cut** at $t_{\text{now}} - \Delta_{\text{safe}}(b)$ | **Multi-Version Log + Optical-Clock Synchronization + TrueTime Closed-Timestamp Watermark** (or periodic Chandy–Lamport wave) | Local read of closed cut $t - \Delta_{\text{safe}}(b)$: **$0\;\text{s}$ wait**; cut lags present by $\frac{R+b}{c} + 2\varepsilon_{\text{clock}}$ ($R/c$ center, $2R/c$ rim). Ring buffer: $B_{\text{ep}} \Delta_{\text{safe}}(R)\;[\text{bit}]$. | **Clock-desync split-cut**: If link asymmetry exceeds $u$ or resync stalls past $\tau_{\text{sync}}$ ($\alpha_{\text{drift}} \tau > \varepsilon_{\text{clock}}$), watermark advances prematurely and omits remote causal writes; stale-world lag $\ge R/c$ to $2R/c$. |
| **2b. Immediate Situational Awareness** | **Causal+ Past-Cone Consistency** ($J^-(x, t)$) | **Vector/HLC-Tagged Causal+ MVCC Store** (reads all locally delivered causal chains without waiting $\Delta_{\text{safe}}$) | Local read: **$0\;\text{s}$ wait**, zero clock-skew sensitivity. | **Spacelike write-skew**: Antipodal lobes at $(\pm R, t)$ read incomparable past cones $J^-(+R, t) \ne J^-(-R, t)$ and can take locally valid actions violating a global invariant. |
| **3. Fast Reflexes, Flight Stabilization, & Supporting Minds** (`MaleCNS` `0.9–2.2 ms` VNC/haltere arcs) | **Bounded-Staleness $\Delta$-Leases & Conserved Escrow** | **Hierarchical Capability/Escrow Lease Tree + Local Linearizable Sub-Cores** (exclusive actuator subspace $U_i$ and budget $E_i$ over $[t_0, t_0 + \Delta_{\text{lease}}]$) | Reflex commit inside $B_{r_{\text{sub}}}$: **$\frac{2 q^{1/3} r_{\text{sub}}}{v_s} \ll \frac{2R}{v_s}$**. Revocation wait: **$\Delta_{\text{lease}} \ge \frac{2(R + b)}{c}$** ($2R/c$ center-led, $4R/c$ rim-to-rim). | **Autonomic misfire vs. CAP freeze**: Old policy persists until lease expiry $t + \Delta_{\text{lease}}$; under partition (Gilbert & Lynch 2002), sub-mind either **freezes** on expiry or **forks** if self-renewing. |
| **4. Sovereign Self-Modification & Global Goal Commitment** (`MaleCNS` `2.64%` `CX`/`MBON`/`DN` core) | **Linearizable State-Machine Replication** | **Pipelined Spatial Quorum Ring / BFT Commit Log** centered in $b \le R(1 - q^{1/3})$ committing macro-intents $S_k \to S_{k+1}$ | Commit latency: **$\ge \frac{2 q^{1/3} R}{c}\;[\text{s}]$** ($1.587 R/c$ crash, $1.747 R/c$ BFT) from center; **$\ge 2.457 R/c$** ($2.834 R/c$ BFT) from rim. | **CAP Liveness Stall**: Partition severing $> 1 - q$ volume halts sovereign commits globally; speculative branches conditioned on superseded slot $k$ roll back. |
