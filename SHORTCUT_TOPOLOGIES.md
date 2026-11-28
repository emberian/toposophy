# Shortcut Topologies on a 3-Ball, Capacitated Wormhole Routing, and Chronology-Horizon Physics (Find 4 & Find 5)

This document solves **Find 4** (*Archailect Architecture*: optimal wormhole shortcut placement, throat sizing, and multi-commodity congestion routing on a 3D brain volume) and **Find 5** (*W-Brains*: the computational complexity and physical makespan-compression limit of chronology-protected sub-CTC wormhole networks, including Visser vacuum-polarization back-reaction and Roman-ring defocusing). All derivations are implemented with exact dimensional checks and interior-point conic solvers (`clarabel`) in [`src/shortcuts.rs`](src/shortcuts.rs) and [`src/connectome.rs`](src/connectome.rs).

---

## 1. Forensic Audit of Drashner's *Archailect Architecture* (Find 4)

Source: *Archailect Architecture* (`eg-article/48eb4e4ee73d4`, Todd Drashner, 2003-07-19) and *Wormhole Engineering in Orion's Arm* (Adam Getchell, 2006). Recomputing Drashner's Moon-brain, Jupiter-brain, and Dyson-swarm numbers (`src/shortcuts.rs::audit_drashner_architecture`) exposes four geometric and graph-theoretic bugs:

1. **Cube-for-Sphere Simplification ($6/\pi = 1.910\times$ Volume Factor)**:
   - *Moon ($d = 3{,}476\;\text{km}$)*: Drashner explicitly adopts cubical modules and quotes $4.20 \times 10^{10}\;\text{km}^3$ ($3476^3 = 4.1999 \times 10^{10}\;\text{km}^3$); a spherical Moon-brain of radius $R = 1{,}738\;\text{km}$ has volume $\frac{\pi}{6} d^3 = 2.1991 \times 10^{10}\;\text{km}^3$ ($814.5$ module-volumes of $(300\;\text{km})^3$, vs. $1{,}556$ in the enclosing cube).
   - *Jupiter ($d = 143{,}000\;\text{km}$)*: Drashner quotes $143{,}000^3 = 2.924207 \times 10^{15}\;\text{km}^3$ (cube) vs. sphere volume $1.5311 \times 10^{15}\;\text{km}^3$.
2. **Rubik-Cluster Cavity Volume, Packing inside $B_{1738\;\text{km}}$, & Inter-Cluster Path Length ($5.91\times$ Mean / $10.39\times$ Max vs. "$2\text{–}3\times$")**:
   - Grouping $26$ cubical modules of side $s = 300\;\text{km}$ around an empty $1 \times 1 \times 1$ central wormhole cavity occupies gross cube side $3s = 900\;\text{km}$ and volume $27 s^3$ ($60 \times 27 \times 300^3 = 4.374 \times 10^{10}\;\text{km}^3 > 4.20 \times 10^{10}\;\text{km}^3$). Inside the actual sphere $B_{1738\;\text{km}}$, total volume bounds any packing of $900\;\text{km}$ clusters to $\lfloor 2.1991 \times 10^{10} / 900^3 \rfloor = 30$, and **10** disjoint axis-aligned $900\;\text{km}$ cubes fit on a shifted grid (centers $(x, y) \in \{(0,0), (\pm 1, 0), (0, \pm 1)\}$, $z \in \{-0.6, +0.4\}$ in units of $900\;\text{km}$, farthest corner radius $\sqrt{1.5^2 + 0.5^2 + 1.1^2}\times 900 = 1{,}733.5\;\text{km} < 1{,}738\;\text{km}$, improving on the 8-cube centered octant packing while still ruling out 60 clusters).
   - With exact unit-cube mean norm $\mu_{\text{cube}} = \frac{\sqrt{3}}{8} + \frac{\ln(2+\sqrt{3})}{4} - \frac{\pi}{48} = 0.48029598$, a random processor in the 26-module Rubik shell sits at mean distance $\frac{3^4 - 1}{3^3 - 1}\mu_{\text{cube}} s = 1.4778338\,s$ from its central mouth. Inter-cluster unloaded optical paths average **$2.9557\,s = 886.7\;\text{km}$ ($5.91\times$ the $150\;\text{km}$ baseline)** with worst case **$3\sqrt{3}\,s = 1{,}558.8\;\text{km}$ ($10.39\times$ baseline)** before switch queueing.
3. **Jupiter "Hypercubing" $26\times$ Multiplication Slip (`1,335` vs. `34,927` Wormholes)**:
   - For $s = 7{,}500\;\text{km}$ ($6{,}932$ modules in $267$ Rubik clusters), placing $5$ internal wormholes per module requires $5 \times 6{,}932 + 267 = \mathbf{34{,}927\;\text{wormhole pairs}}$, whereas Drashner multiplied $5 \times 267 = 1{,}335$.
4. **Dyson Rosette Perfect-Matching Disconnection (`3,648` vs. Alternating Matchings or `4,611` Full Cycles)**:
   - Allocating $24$ disjoint-mouth wormholes *"around the track"* of a $48$-brain Klemperer ring forms a **1-regular perfect matching**; if all 10 rings in a plane use aligned matchings and radial links, each 480-node orbital plane fractures into $12$ components (48 across all 4 planes, which Drashner notes would need additional inter-plane links: reconnectable by 47 extra bridges, by alternating the 24-edge matchings on adjacent rings plus 3 inter-plane links, or by `4,611` pairs if every 48-node ring is made a full cycle plus 3 inter-plane bridges).

---

## 2. Shortcut Scaling Laws and Capacitated Multi-Commodity Wormhole Optimization (`clarabel` SOCP)

### A. Geometric Standoff & Locality Scaling Laws on $B_R$
For $W$ wormhole pairs ($2W$ mouths in $B_R$) with Hayward asymptotic-flatness keep-out radius $a = 10^4 r_0\;[\text{m}]$ around every mouth (Getchell 2006, pp. 11–14):
- **Exotic support mass per wormhole**: $M_e(r_{0,e}) = \frac{c^2 \sqrt{a_e r_{0,e}}}{2 G} = \frac{50 c^2}{G} r_{0,e}\;[\text{kg}]$ ($6.733 \times 10^{19}\;\text{kg}$ at $r_0 = 1\;\text{nm}$).
- **Smith photon throat capacity**: Across throat area $A_e = 4\pi r_{0,e}^2$ driven at carrier power $P_e\;[\text{W}]$,
  $$C_e(r_{0,e}, P_e) = \frac{4 \sigma_{\text{SB}}^{1/4}}{3 k_B \ln 2} (4\pi r_{0,e}^2)^{1/4} P_e^{3/4} \propto r_{0,e}^{1/2} P_e^{3/4} \quad [\text{bit}\,\text{s}^{-1}]$$
  ($4.048 \times 10^{21}\;\text{bit/s}$ at $r_0 = 1\;\text{nm}$, $P = 1\;\text{MW}$).
- **Unloaded geometric diameter & mean distance**: Volume covering of $B_R$ combined with per-hop relay standoff $\ge 2a$ yields worst-case diameter $H_W(a) = \Theta\!\left(\max\!\left\{\frac{R}{(W+1)^{1/3}},\, a\ln(1 + R/a)\right\}\right)\;[\text{m}]$.

### B. Why Unloaded Shortest Paths Fail — and the Exact Multi-Commodity SOCP Formulation
Evaluating unloaded shortest paths on $B_R$ creates an artificial tie between stars, trees, and expanders because access legs $d(x, h(x)) \sim R / N_h^{1/3}$ dominate when queueing is ignored. Under real cognitive traffic $D_{uv}\;[\text{bit}\,\text{s}^{-1}]$, finite exotic-mass budget $\sum_{e=1}^W M_e \le M_{\text{worm}}$, total throat power $\sum_{e=1}^W P_e \le P_{\text{worm}}$, and local switch-cavity thermal dissipation bound $\sum_{e \ni h} \frac{1}{2} P_e \le \eta_{\text{hub}} \frac{P_{\text{worm}}}{N_h}$ (preventing an entire planet's megawatts from concentrating into one $10\;\text{m}$ hub cavity), every throat $e$ of capacity $C_e$ carrying bidirectional flow $f_e = f_{u \to v} + f_{v \to u} < C_e$ incurs **packet serialization + $M/M/1$ queueing delay** $\frac{b}{C_e - f_e}\;[\text{s}]$ per packet of mean size $b\;[\text{bit}]$.

In [`src/shortcuts.rs::solve_capacitated_wormhole_network`](src/shortcuts.rs), we solve this in two exact Nesterov–Todd **Second-Order Cone Programs (SOCPs)** via `clarabel`:
1. **Joint Multi-Commodity Critical-Load & Throat-Power Allocation SOCP**:
   Aggregating commodities by source $k \in \{0, \dots, N_h - 1\}$ ($N_h\times$ smaller than pair-disaggregated flow with identical edge totals $f_e$), we represent Smith's $P_e^{3/4}$ capacity law **without approximation** using two nested 3D second-order cones per wormhole ($w_e^2 \le \hat{P}_e \cdot 1$ and $\hat{z}_e^2 \le \hat{P}_e \cdot w_e \implies \hat{z}_e \le \hat{P}_e^{3/4}$):
   $$\begin{pmatrix} \hat{P}_e + 1 \\ \hat{P}_e - 1 \\ 2 w_e \end{pmatrix} \in \mathcal{Q}^3, \qquad \begin{pmatrix} \hat{P}_e + w_e \\ \hat{P}_e - w_e \\ 2 \hat{z}_e \end{pmatrix} \in \mathcal{Q}^3, \qquad C_e = \kappa_e \hat{z}_e,$$
   maximizing sustainable throughput multiplier $\lambda$ ($D_{\text{crit}} = \lambda_{\max} D_{\text{tot}}$).
2. **Exact Multi-Commodity Propagation + $M/M/1$ Queueing Latency SOCP**:
   By Little's Law, expected traffic-weighted serialization + queueing delay across throat $e$ is $\frac{b}{D_{\text{tot}}}\frac{f_e}{C_e - f_e} = \frac{b}{D_{\text{tot}}}\left(\frac{C_e}{C_e - f_e} - 1\right)$. Introducing slack $s_e = C_e - f_e \ge 0$ and epigraph variable $u_e \ge \frac{C_e}{s_e}$ yields an **exact 3D Second-Order Cone constraint**:
   $$u_e s_e \ge C_e \iff \left\| \begin{pmatrix} u_e - s_e \\ 2\sqrt{C_e} \end{pmatrix} \right\|_2 \le u_e + s_e \iff \begin{pmatrix} u_e + s_e \\ u_e - s_e \\ 2\sqrt{C_e} \end{pmatrix} \in \mathcal{Q}^3,$$
   minimizing exact mean end-to-end latency $\bar{T} = \bar{\tau}_{\text{access}} + \frac{1}{D_{\text{tot}}}\sum_a \frac{\ell_a}{c} f_a + \frac{b}{D_{\text{tot}}}\sum_{e=1}^W (u_e - 1)\;[\text{s}]$ to $10^{-10}$ relative duality gap!

### C. Rising-Load Phase Transitions on the Empirical `MaleCNS` 19-Compartment Traffic Matrix
Scaling the measured $19 \times 19$ `MaleCNS v1.0` inter-compartment synapse matrix (`43.46M` inter-compartment synapses; `64.96%` of all `124.03M` synapses stay intra-compartment!) up to an `S3` Moon-brain ($R = 2{,}000\;\text{km}$, $M_{\text{worm}} = 2 \times 10^{21}\;\text{kg}$, $P_{\text{worm}} = 20\;\text{MW}$, $\eta_{\text{hub}} = 2.0$, $b = 10^{19}\;\text{bit}$, $\bar{d}_{\text{access}} = 125\;\text{km}$, pure wormhole bus) breaks the unloaded tie completely (`compare_capacitated_connectome_topologies`):

| Topology on `MaleCNS` 19-Hub Moon-Brain | Pairs $W$ | Max Hub Deg | Critical Load $D_{\text{crit}}\;[\text{bit/s}]$ | Mean Latency at $5 \times 10^{21}\;\text{bit/s}$ | Mean Latency at $1.5 \times 10^{22}\;\text{bit/s}$ | Mean Latency at $2.5 \times 10^{22}\;\text{bit/s}$ | Mean Latency at $4.0 \times 10^{22}\;\text{bit/s}$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Central Star (Drashner Hub-Bus)** | $18$ | **$18$** | **$1.498 \times 10^{22}$** | $18.88\;\text{ms}$ ($\rho = 0.334$) | **$\infty$ (BLOWN UP, $\rho = 1.002$)** | **$\infty$** | **$\infty$** |
| **Balanced 4-ary Switch Tree** | $18$ | $5$ | **$1.610 \times 10^{22}$** | $7.28\;\text{ms}$ ($\rho = 0.311$) | $41.22\;\text{ms}$ ($\rho = 0.932$, choking!) | **$\infty$ (BLOWN UP)** | **$\infty$** |
| **Bounded-Degree-4 Expander** | $38$ | **$4$** | **$3.450 \times 10^{22}$** | $8.79\;\text{ms}$ ($\rho = 0.253$) | $14.17\;\text{ms}$ ($\rho = 0.645$) | $30.41\;\text{ms}$ ($\rho = 0.855$) | **$\infty$ (BLOWN UP)** |
| **Connectome-Matched Small-World Tract** | **$36$** | $5$ | **$5.714 \times 10^{22}$** | **$6.64\;\text{ms}$** ($\rho = 0.158$) | **$8.12\;\text{ms}$** ($\rho = 0.427$) | **$10.55\;\text{ms}$** ($\rho = 0.594$) | **$18.94\;\text{ms}$** ($\rho = 0.784$) |

1. **Central Star saturates first ($D_{\text{crit}} = 1.50 \times 10^{22}\;\text{bit/s}$)**: Packing all $18$ central mouths into hub `0` throttles per-mouth power by hub `0`'s thermal cap and funnels $100\%$ of non-hub traffic through one cavity.
2. **4-ary Tree saturates second ($D_{\text{crit}} = 1.61 \times 10^{22}\;\text{bit/s}$)**: Although hub degree is $\le 5$, its root-child throats carry heavy cross-hemisphere / descending bisection load and spike to $41.2\;\text{ms}$ at $1.5 \times 10^{22}\;\text{bit/s}$ before diverging.
3. **Connectome-Matched Small-World Tract beats even the generic Degree-4 Expander ($3.81\times$ Star capacity, $1.66\times$ Expander capacity with 2 fewer wormholes!)**: Allocating bounded-degree shortcuts and throat mass directly along empirical `MaleCNS` tracts (`OL_L <-> CB_L`, `OL_R <-> CB_R`, bilateral commissures, and cervical descending/ascending tracts) eliminates multi-hop relay amplification on heavy pathways, sustaining **$4.0 \times 10^{22}\;\text{bit/s}$ at $18.9\;\text{ms}$** where Star, Tree, and generic Expander have all collapsed to $+\infty$.

---

## 3. Find 5: Chronology Foliations and the Visser Back-Reaction Makespan Theorem

### A. Reality Check on Nakahara et al. (2004/2006) & Credit to Johnson (1977) and `nexus`
First, `arXiv:quant-ph/0411153v2` (*"Warp-Drive Quantum Computation"*, published in *Phys. Lett. A* 350, 27–30 as *"Reducing execution time of quantum algorithms by additional permutation gates"*, cited in Getchell & Bowers 2007 *W-Brain*) contains **no wormholes or spacetime shortcuts**: staying in the **same 2-qubit NMR Hilbert space** (with no ancillary qubits), it synthesizes $W U_{\text{alg}}$ for an output-basis permutation matrix $W$ (cutting 10 pulses to 4 and $J$-coupling time from $1/J$ to $1/(2J)$) and undoes $W$ by classical relabeling of measurement outcomes.

Second, on a *stationary* directed graph $G = (V, E, w)$ where every simple cycle has positive net coordinate delay $W(C)/c = \sum_{e \in C} w_e \ge \delta_{\text{chron}} > 0\;[\text{s}]$, computing vertex clock offsets $\phi : V \to \mathbb{R}$ ($t'(v) = t - \phi(v)$) such that every edge has strictly positive retimed weight $\widetilde{w}_e = w_e + \phi(u) - \phi(v) \ge \delta_{\text{chron}} / |V| > 0$ (`verify_chronology_foliation`) is **Johnson's (1977) potential reweighting / Farkas' lemma** combined with an explicit simple-cycle slack check. The genuine relativistic chronology theory — proving simple-cycle reduction on **moving subluminal mouth worldlines without staticity**, refuting equal-time snapshot heuristics under Lorentz boosts, and establishing **McShane–Whitney $\kappa^*$-Lipschitz global spacelike foliation equivalence** in Lean 4 — is proved in sister repository [`nexus`](https://github.com/emberian/nexus) (`CHRONOLOGY.md`, `proofs/Chronology.lean`, `src/static_net.rs`).

Once a global spacelike foliation exists with cycle chronology slack $\delta_{\text{chron}} > 0$ on a uniform polynomial-size family of bounded-precision circuits, any closed walk over external window $T_{\text{ext}}$ decomposes into simple cycles of sequential hop depth $m \le |V|\lfloor T_{\text{ext}} / \delta_{\text{chron}} \rfloor$, keeping bounded-margin uniform families inside **$\mathbf{P}$ / $\mathbf{BPP}$ / $\mathbf{BQP}$** rather than Deutsch-CTC $\mathbf{PSPACE}$ (Aaronson & Watrous 2009). The actual physics problem of Find 5 is therefore: **how small can $\delta_{\text{chron}}^*$ physically become near a chronology horizon before semiclassical vacuum polarization or quantum gravity destroys a wormhole throat, and does an $N$-wormhole Roman ring beat a single wormhole?**

### B. Exact Derivation: Sub-Critical Back-Reaction & Optimal Roman-Ring Makespan Bound
Consider a symmetric static **$N$-wormhole Roman ring** ($N \ge 1$) of total ambient flat-space perimeter $L_C = N \ell\;[\text{m}]$ inside a brain of outer radius $R_{\text{brain}}\;[\text{m}]$ ($\ell = L_C / N \gg r_0$), where each wormhole has spherical throat radius $r_0\;[\text{m}]$, classical exotic support mass $M_{\text{ex}}\;[\text{kg}]$, and backward coordinate time shift $-T\;[\text{s}]$ ($c T < \ell$). Let $\delta_{\text{chron}} = N(\ell/c - T) > 0\;[\text{s}]$ be the net cycle slack.

1. **Invariant Closed Spacelike Geodesic Length (Visser 1992 Eq. 2.6; Visser 1997 Eq. 2)**:
   The shortest once-around closed spacelike geodesic $\gamma$ threading all $N$ throats has invariant proper length $\sigma_{\text{chron}} = N \sigma_1$, where the per-segment synchronous proper spacing $\sigma_1 = \sqrt{\ell^2 - c^2 T^2}\;[\text{m}]$ satisfies the exact cancellation-free relation:
   $$\delta_{\text{chron}} = \frac{N \sigma_1^2}{c\left(\ell + \sqrt{\ell^2 - \sigma_1^2}\right)} \simeq \frac{N^2 \sigma_1^2}{2 L_C c} \quad [\text{s}] \qquad (\sigma_1 \ll \ell).$$

2. **Chebyshev Spherical-Throat Van Vleck Defocusing (Visser 1997 Eqs. 6–9)**:
   At a throat surface, repeated defocusing across the $N - 1$ other spherical throats of radius $r_0$ suppresses the van Vleck determinant exactly by the Chebyshev polynomial of the second kind $U_{N-1}(\cosh\theta) = \frac{\sinh(N\theta)}{\sinh\theta}$ ($\cosh\theta = 1 + \ell/r_0$):
   $$\Delta_\gamma(N, r_0, \ell) = \left[\frac{N}{U_{N-1}(1 + \ell/r_0)}\right]^2 \simeq N^2 \left(\frac{r_0}{2\ell}\right)^{2(N-1)} \qquad (\ell \gg r_0).$$
   In the mouth rest frame as $\sigma_1 \to 0^+$, the renormalized Casimir stress-energy density / radial throat tension diverges as (Visser 1992 Eq. 3.23; Visser 1997 Eqs. 8–9):
   $$|\rho_{\text{vac}}| \simeq |\tau_{\text{vac}}| = \frac{4 C_{\text{field}} \hbar c \, \Delta_\gamma \, \ell^2}{N^4 \sigma_1^6} \quad [\text{J}\,\text{m}^{-3}],$$
   where $C_{\text{field}} > 0$ is the dimensionless conformal field-content sum.

3. **Three-Layer "Defense in Depth" Survival Floor (`analyze_roman_ring_backreaction`)**:
   For every throat in the ring to survive without collapse or horizon formation inside semiclassical GR ($\ell_P = \sqrt{\hbar G / c^3} = 1.6163 \times 10^{-35}\;\text{m}$), $\sigma_1$ must simultaneously exceed three physical barriers:
   - **Throat Disruption Bound** (vacuum energy inside $V_{\text{throat}} = \frac{4}{3}\pi r_0^3$ below exotic support energy $|M_{\text{ex}}| c^2$, generalizing Visser 1992 Eq. 3.24):
     $$\sigma_{1,\text{disrupt}} = \left(\frac{16\pi}{3} C_{\text{field}} \frac{\Delta_\gamma}{N^4} \frac{\ell_P^2 \ell^2 r_0^3}{G M_{\text{ex}} / c^2}\right)^{1/6} \quad [\text{m}].$$
   - **Linearized Gravitational Back-Reaction Bound** (mouth metric perturbation $|\delta g_{tt}| \le 1$, Visser 1992 Eq. 4.6 + Visser 1997 Eq. 8):
     $$\sigma_{1,\text{backreact}} = \left(8\pi C_{\text{field}} \frac{\Delta_\gamma}{N^4} \ell_P^2 \ell^4\right)^{1/6} \quad [\text{m}].$$
   - **Planck Reliability Horizon** (synchronous-frame inter-mouth spacing $\ge \ell_P$, Visser 1997 p. 3):
     $$\sigma_{1,\text{Planck}} = \ell_P \quad [\text{m}].$$

**Theorem (Sub-Critical Makespan Compression & Optimal Roman-Ring Size $N^*$)**:
*Let $\sigma_1^*(N) = \max\bigl(\sigma_{1,\text{disrupt}},\, \sigma_{1,\text{backreact}},\, \ell_P\bigr)$. Then the minimum survivable cycle chronology slack is $\delta_{\text{chron}}^*(N) = \frac{N (\sigma_1^*)^2}{c(\ell + \sqrt{\ell^2 - (\sigma_1^*)^2})}\;[\text{s}]$, bounding serial makespan compression across $B_{R_{\text{brain}}}$ by:*
$$\mathcal{S}_{\max}(N) \equiv \frac{2 R_{\text{brain}} / c}{\delta_{\text{chron}}^*(N)} \simeq \frac{4 R_{\text{brain}} L_C}{N^2 \, \sigma_1^*(N)^2} \quad [1].$$
*Under fixed total ring exotic mass $M_{\text{ring}} = N M_{\text{ex}}$, $\mathcal{S}_{\max}(N)$ is **strictly non-monotonic** with a sharp interior maximum at $N^* = 1 + \left\lceil \frac{2\ln(\ell/\ell_P) + \frac{1}{2}\ln(8\pi C_{\text{field}})}{\ln(2\ell / r_0)} \right\rceil$:*
1. *For $N = 1$ ($\Delta_\gamma = 1$), gravitational back-reaction halts the ring far above the Planck scale at $\sigma_1^*(1) = (8\pi C_{\text{field}})^{1/6}\ell_P^{1/3} L_C^{2/3} \gg \ell_P$.*
2. *For $2 \le N \le N^*$, spherical-throat defocusing $\Delta_\gamma \propto (r_0 / 2\ell)^{2(N-1)}$ crushes $\sigma_1^*(N)$ exponentially toward $\ell_P$, increasing $\mathcal{S}_{\max}(N)$ by $\sim 10^{10}$ per added wormhole!*
3. *For $N > N^*$, $\sigma_1^*(N) = \ell_P$ is pinned at the Planck floor, so $\delta_{\text{chron}}^*(N) = \frac{N^2 \ell_P^2}{2 L_C c}$ **grows as $N^2$**, penalizing excess hops.*

#### Quantitative Audit on an `S3` Moon-Brain Ring ($R_{\text{brain}} = 2{,}000\;\text{km}$, $L_C = 4{,}000\;\text{km}$, $M_{\text{ring}} = 6 \times 10^{20}\;\text{kg}$, $C_{\text{field}} = 10^{-2}$)

| Ring Wormholes $N$ | Segment $\ell\;[\text{km}]$ | $\ln \Delta_\gamma$ (Exact Chebyshev) | Critical Spacing $\sigma_1^*\;[\text{m}]$ | Min Cycle Slack $\delta_{\text{chron}}^*\;[\text{s}]$ | Max Makespan Compression $\mathcal{S}_{\max}$ | Binding Physical Barrier |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **$N = 1$** (Single loop) | $4{,}000$ | $0.00$ | $5.061 \times 10^{-8}$ ($50.6\;\text{nm}$) | $1.068 \times 10^{-30}$ | $1.249 \times 10^{28}$ | `GravitationalBackReaction` |
| **$N = 2$** (Roman pair) | $2{,}000$ | $-67.48$ | $2.623 \times 10^{-13}$ | $1.148 \times 10^{-40}$ | $1.163 \times 10^{38}$ | `GravitationalBackReaction` |
| **$N = 4$** | $1{,}000$ | $-203.81$ | $1.409 \times 10^{-23}$ | $1.325 \times 10^{-60}$ | $1.007 \times 10^{58}$ | `GravitationalBackReaction` |
| **$N = 6$** | $666.7$ | $-340.73$ | $1.010 \times 10^{-33}$ | $1.530 \times 10^{-80}$ | $8.719 \times 10^{77}$ | `GravitationalBackReaction` |
| **$N^* = 7$ (Global Optimum)** | **$571.4$** | **$-409.28$** | **$1.616 \times 10^{-35}$ ($\ell_P$)** | **$5.337 \times 10^{-84}$** | **$2.500 \times 10^{81}$** | **`PlanckReliabilityHorizon`** |
| **$N = 8$** | $500.0$ | $-477.87$ | $1.616 \times 10^{-35}$ ($\ell_P$) | $6.971 \times 10^{-84}$ | $1.914 \times 10^{81}$ | `PlanckReliabilityHorizon` ($N^2$ loss) |
| **$N = 12$** | $333.3$ | $-752.51$ | $1.616 \times 10^{-35}$ ($\ell_P$) | $1.568 \times 10^{-83}$ | $8.507 \times 10^{80}$ | `PlanckReliabilityHorizon` ($N^2$ loss) |

*(Crucially, even at $N^* = 7$, a signal looping $K$ times through a port within external wait $T_{\text{ext}}$ is additionally throttled by local gate switching $\tau_{\text{gate}} \ge \frac{h}{2 E_{\text{gate}}}$ and total Smith photon throat capacity $C_e(r_0, P_e) \cdot T_{\text{ext}}$: sub-CTC Roman rings fold **narrow-state sequential latency** across space without ever multiplying total spacetime gate-seconds or violating `BQP`!)*
