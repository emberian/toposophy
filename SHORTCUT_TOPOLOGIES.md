# Shortcut Topologies on a 3-Ball and Chronology-Protected Wormhole Complexity (Find 4 & Find 5)

This document solves **Find 4** (*Archailect Architecture*: optimal wormhole shortcut placement on a 3D brain volume under physical throat and standoff constraints) and **Find 5** (*W-Brains*: the exact computational complexity and parallel depth speedup of chronology-protected sub-CTC wormhole networks). All derivations are implemented and tested in `src/shortcuts.rs`.

---

## 1. Forensic Audit of Drashner's *Archailect Architecture* (Find 4)

Source: *Archailect Architecture* (`eg-article/48eb4e4ee73d4`, Todd Drashner, 2003-07-19) and *Wormhole Engineering in Orion's Arm* (Adam Getchell, 2006).

Recomputing every step of Drashner's Moon-brain, Jupiter-brain, and Dyson-swarm calculations exposes four geometric and graph-theoretic bugs:

1. **Cube-for-Sphere Volume Substitution ($6/\pi = 1.910\times$ Overcount)**:
   - *Moon ($d = 3{,}476\;\text{km}$)*: Drashner quotes $42{,}000{,}000{,}000\;\text{km}^3$, which is the **enclosing cube** $3476^3 = 4.1999 \times 10^{10}\;\text{km}^3$. The actual Moon sphere has volume $\frac{\pi}{6} d^3 = 2.1991 \times 10^{10}\;\text{km}^3$ ($814.5$ module-volumes of $(300\;\text{km})^3$, not $1{,}556$).
   - *Jupiter ($d = 143{,}000\;\text{km}$)*: Drashner quotes $2{,}924{,}207{,}000{,}000{,}000\;\text{km}^3$, which is literally $143{,}000^3$ (cube!), versus sphere volume $1.5311 \times 10^{15}\;\text{km}^3$.
2. **Rubik-Cluster Cavity Volume & True Slowdown ($5.91\times$ Mean / $10.39\times$ Max vs. "$2\text{–}3\times$")**:
   - Grouping $26$ cubical modules of side $s = 300\;\text{km}$ around an empty $1 \times 1 \times 1$ central wormhole cavity occupies gross volume $27 s^3$ for $26 s^3$ of compute ($60 \times 27 \times 300^3 = 4.374 \times 10^{10}\;\text{km}^3 > 4.20 \times 10^{10}\;\text{km}^3$; inside a true $R = 1{,}738\;\text{km}$ sphere, at most **8 intact $900\;\text{km}$ clusters** fit on an axis-aligned grid).
   - Using the exact mean norm of a unit cube $\mu_{\text{cube}} = \frac{\sqrt{3}}{8} + \frac{\ln(2+\sqrt{3})}{4} - \frac{\pi}{48} = 0.48029598$, the exact mean distance from a uniformly random processor in the 26-module Rubik shell to its central wormhole mouth is:
     $$\bar{d}_{\text{Rubik}}(s) = \frac{3^4 - 1}{3^3 - 1}\,\mu_{\text{cube}}\, s = \frac{80}{26}\mu_{\text{cube}}\,s = 1.4778338\,s$$
     ($1.0847\,s$ for the 6 face modules, $1.4730\,s$ for the 12 edge modules, $1.7799\,s$ for the 8 corner modules; worst-case corner vertex $\frac{3\sqrt{3}}{2}s = 2.5981\,s$).
   - Across two distinct clusters routed through a central switch, the unloaded optical path has **mean $2.9557\,s = 886.7\;\text{km}$ ($2.96\;\text{ms}$)** and **maximum $3\sqrt{3}\,s = 1{,}558.8\;\text{km}$ ($5.20\;\text{ms}$)** — a **$5.91\times$ mean** and **$10.39\times$ worst-case** slowdown relative to Drashner's $150\;\text{km}$ baseline, before switch delay or throat serialization!
3. **Jupiter "Hypercubing" $26\times$ Multiplication Slip (`1,335` vs. `34,927` Wormholes)**:
   - For $s = 7{,}500\;\text{km}$ ($6{,}932$ modules in $267$ Rubik clusters), Drashner writes: *"Using 5 'internal' wormholes inside a 7500km module, we can speed up its operations to only 10x slower... we end up with a total of 1335 wormholes."*
   - He multiplied $5 \times \mathbf{267\;\text{clusters}} = 1{,}335$ instead of $5 \times \mathbf{6{,}932\;\text{modules}} + 267 = \mathbf{34{,}927\;\text{wormholes}}$! Moreover, inside a $7{,}500\;\text{km}$ cube, even all 10 mouths of 5 wormhole pairs cover at most $10 \cdot \frac{4\pi}{3}(1500/7500)^3 = 33.5\%$ of the module's volume within $1{,}500\;\text{km}$.
4. **Dyson Rosette Perfect-Matching Disconnection Bug (`3,648` vs. `4,611` Wormholes)**:
   - On each 48-node Klemperer ring, Drashner allocates 24 antipodal wormholes and 24 wormholes *"around the track"* (*"they have 2 mouths remember, so you only need half as many wormholes as brains"*).
   - **Graph error**: A cycle on 48 vertices has **48 edges** (requiring 48 wormhole pairs, degree 2 at every node, hence 96 mouths), whereas 24 edges with disjoint mouths form a **1-regular perfect matching**! Paired with 24 antipodal edges and aligned radial links across 10 rings, each 480-node orbital plane fractures into **12 disconnected components**, and the 4 orbital planes ($4 \times 912 = 3{,}648$ pairs) have zero inter-plane links. Full wormhole connectivity requires $4 \times (240 + 480 + 432) + 3 = \mathbf{4{,}611\;\text{wormhole pairs}}$.

---

## 2. Optimal Shortcut Facility Location on a 3-Ball $B_R$

### A. Ideal Zero-Standoff Scaling Law ($a = 0$)
Place $W$ zero-latency wormhole pairs ($2W$ mouths $p_1, \dots, p_{2W} \in B_R$). Let $H^P_{ij}$ be the shortest-path metric on the $2W$ mouths where paired mouths have edge weight $0$ and distinct mouths $(p_i, p_j)$ have Euclidean weight $\|p_i - p_j\|$. Then point-to-point distance in $B_R$ is:
$$d_P(x, y) = \min\!\left(\|x - y\|,\; \min_{1 \le i, j \le 2W} \bigl(\|x - p_i\| + H^P_{ij} + \|p_j - y\|\bigr)\right) \quad [\text{m}].$$

**Theorem 1 (Cube-Root First-Mouth Law)**:
For any placement $P$ of $W$ wormhole pairs in $B_R$:
1. *Volume-covering lower bound*: From any source $x \in B_R$, points reachable within metric distance $t$ lie inside $B(x, t) \cup \bigcup_{j=1}^{2W} B(p_j, t)$, whose volume is at most $(2W + 1)\frac{4}{3}\pi t^3$. Hence worst-case diameter $H_W = \min_P \sup_{x,y} d_P(x,y)$ and uniform-traffic mean distance $M_W(1) = \min_P \mathbb{E}[d_P(X,Y)]$ satisfy:
   $$H_W \ge \frac{R}{(2W + 1)^{1/3}} \quad [\text{m}], \qquad M_W(1) \ge \frac{3}{4}\,\frac{R}{(2W + 1)^{1/3}} \quad [\text{m}].$$
2. *Constructive upper bound*: Partitioning $[-R, R]^3$ into $k^3$ sub-cubes ($k = \lfloor (W + 1)^{1/3}\rfloor$, projecting centers onto $B_R$) and linking them by a spanning star or tree uses $\le k^3 - 1 \le W$ pairs and achieves $H_W \le \min(2R, 2\sqrt{3} R / k)$. Thus **achieving fixed latency $T$ as $R$ grows requires $W = \Theta\!\left((R / (v_s T))^3\right)$ wormhole pairs**.

### B. Locality-Biased Connectome / Activation Traffic ($K(r) = r^{-\beta} \mathbf{1}_{r \ge a_0}$)
Biological connectomes and Rent's-rule VLSI/neural fabrics exhibit power-law distance bias $p(\|x-y\| = r) \propto r^{2-\beta} g(r)\,dr$ on $B_R$ (with microscopic processor pitch $0 < a_0 \ll s \equiv R / (W + 1)^{1/3} \ll R$). Splitting the radial expectation at the hub spacing $s$ yields five exact asymptotic regimes for optimal mean communication distance $M_W(\beta)$:

| Locality Exponent $\beta$ | Physical Meaning | Optimal Mean Path $M_W(\beta)\;[\text{m}]$ | Benefit of $W$ Wormholes |
| :--- | :--- | :--- | :--- |
| $0 \le \beta < 3$ | Long-range / global-workspace heavy ($3\text{D}$ volume dominated) | $\Theta_\beta\!\left(\dfrac{R}{(W+1)^{1/3}}\right)$ | Full $W^{-1/3}$ speedup on average traffic |
| $\beta = 3$ | Scale-invariant critical wiring ($\int r^{-1} dr$ per shell) | $\Theta\!\left(s\,\dfrac{1 + \ln(R/s)}{\ln(R/a_0)}\right)$ | $W^{-1/3}\ln W$ speedup |
| $3 < \beta < 4$ | Moderately local connectome (rare long axons dominate delay) | $\Theta_\beta\!\left(a_0^{\beta - 3}\, s^{4 - \beta}\right)$ | Sub-cube-root $W^{-(4-\beta)/3}$ speedup |
| $\beta = 4$ | Marginal local lattice | $\Theta\!\left(a_0\bigl[1 + \ln(s/a_0)\bigr]\right)$ | Logarithmic tail compression only |
| $\beta > 4$ | Nearest-neighbor cellular automaton | $\Theta_\beta(a_0)$ | Mean latency already $O(a_0)$; shortcuts only rescue **worst-case global consensus** ($H_W \propto W^{-1/3}$)! |

### C. Physical Hayward Wormhole Standoff, Mass, Throat Capacity, and Graph Choice
In Getchell (2006, pp. 11–12), a communicable Hayward wormhole of throat radius $r_0\;[\text{m}]$ imposes:
1. **Asymptotic flatness keep-out ball**: radius $a \approx 10^4 r_0\;[\text{m}]$ around every mouth (packing bound $2 W a^3 \le R^3$).
2. **Mass budget**: $M_{\text{wh}}(r_0) \approx \frac{c^2 \sqrt{a r_0}}{2 G} = 50\,\frac{c^2 r_0}{G}\;[\text{kg}]$ ($6.73 \times 10^{19}\;\text{kg}$ at $r_0 = 1\;\text{nm}$; $60$ pairs already cost $4.04 \times 10^{21}\;\text{kg} = 58\%$ of the S3 Moon-brain's entire mass!).
3. **Throat photon bandwidth**: $C_H(r_0, P) = \frac{4 \sigma_{\text{SB}}^{1/4}}{3 k_B \ln 2} (4\pi r_0^2)^{1/4} P^{3/4}\;[\text{bit}\,\text{s}^{-1}]$ ($4.048 \times 10^{21}\;\text{bit/s}$ at $r_0 = 1\;\text{nm}, P = 1\;\text{MW}$).

**Theorem 2 (Standoff-Modified Scaling & Why Stars Lose to Bounded-Degree Trees/Expanders)**:
Because two distinct mouths at a relay switch must sit at separation $\ge 2a$, any path taking $j$ wormhole jumps traverses $\ge 2(j-1)a$ of flat space. Tiling space into $a$-cubes bounds reachable volume after length $t$ by $\exp(O(1 + t/a)) a^3$, proving the **standoff-limited optimum**:
$$H_W(a),\; M_W(1; a) = \Theta\!\left(\max\!\left\{\frac{R}{(W + 1)^{1/3}},\; a \ln\!\left(1 + \frac{R}{a}\right)\right\}\right) \quad [\text{m}].$$
Crucially, packing $k$ mouths into Drashner's **single central switch** forces switch-bed radius $H_{\text{switch}} \ge a(W^{1/3} - 1)$, funnels $100\%$ of inter-cluster traffic through one fabric, and creates a single point of failure:

| Architecture on Moon Ball ($R = 1{,}738\;\text{km}$, $N=27$ Weiszfeld $k$-Medians Hubs, $a = 10\;\text{m}$) | Pairs $W$ | Mean Distance $[\text{km}]$ | Max Distance $[\text{km}]$ | Peak Single-Pair Traffic Share | Max Switch Degree |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **No Shortcuts (Euclidean $B_R$)** | $0$ | $1{,}804\;\text{km}$ | $3{,}454\;\text{km}$ | $0$ | $0$ |
| **Central Star / Drashner Hub-Bus** | $26$ | $876\;\text{km}$ | $1{,}532\;\text{km}$ | $0.071$ ($100\%$ through central hub!) | **$26$** ($O(W)$) |
| **Balanced $4$-ary Switch Tree** | $26$ | $876\;\text{km}$ | $1{,}532\;\text{km}$ | $0.375$ (root children) | **$5$** ($O(1)$) |
| **Bounded-Degree-4 Expander Mesh** | $50$ | $876\;\text{km}$ | $1{,}532\;\text{km}$ | **$0.060$** (no root bottleneck; fault-tolerant!) | **$4$** ($O(1)$) |

---

## 3. Find 5: Complexity of Chronology-Protected Sub-CTC Wormhole Networks

Source: *W-Brain, Distributed Wormhole Brain* (`eg-article/48474892bdb15`, Getchell & Bowers 2007), citing Nakahara et al. (2004/2006), *"Warp-Drive Quantum Computation"*.

### 1. Reality Check on Nakahara et al. (2004)
Reading `arXiv:quant-ph/0411153v2` in full confirms it contains **no wormholes, curved metrics, or causal shortcuts**: it merely embeds an $n$-qubit liquid-state NMR Hamiltonian into a larger ancillary unitary $U(2^{n+1})$ to execute a faster pulse sequence at higher ancilla energy, obeying the standard Margolus–Levitin bound.

### 2. Formal Model and Exact Complexity Theorem for Sub-CTC Networks
Model a relativistic/wormhole computer as a finite directed multigraph $G = (V, E)$ of $N = |V|$ processing ports, where each directed edge $e = (u \to v)$ carries coordinate time offset $w_e = \tau_{\text{gate/link}}(e) + \Delta t_{\text{wh}}(e) \in \mathbb{R}\;[\text{s}]$ ($\Delta t_{\text{wh}}(e) < 0$ represents a backward coordinate time jump across a time-shifted wormhole!).
- Under **unrestricted Closed Timelike Curves** ($w_e$ allowing zero-delay closed loops with Deutsch self-consistency), Aaronson & Watrous (2009) proved $\text{P}_{\text{CTC}} = \text{BQP}_{\text{CTC}} = \mathbf{PSPACE}$.
- Under **Hawking/Roman Chronology Protection** (`getchell2006` pp. 9–11), Cauchy-horizon vacuum polarization destroys any network before a closed non-positive cycle forms, enforcing a strict positive **chronology margin** $\delta_{\text{chron}} > 0\;[\text{s}]$ on every simple directed cycle $C \subset G$:
  $$\sum_{e \in C} w_e \ge \delta_{\text{chron}} > 0 \quad [\text{s}].$$

**Theorem 3 (Bellman–Ford Retiming & `P` / `BQP` Collapse of Chronology-Protected Networks)**:
1. **Strict Global Foliation**: Every chronology-protected network $(V, E, w)$ admits a polynomial-time constructible vertex clock offset $\phi : V \to \mathbb{R}$ (computed in $O(N |E|)$ Bellman–Ford relaxations on edge weights $w_e - \delta_{\text{chron}}/N$, implemented in `src/shortcuts.rs::verify_chronology_foliation`) such that under retimed local coordinates $t'(v) = t(v) + \phi(v)$, **every edge — including negative-$\Delta t$ wormholes — advances strictly forward in time**:
   $$\widetilde{w}_e \equiv w_e + \phi(u) - \phi(v) \ge \frac{\delta_{\text{chron}}}{N} > 0 \quad \forall\, e = (u \to v) \in E.$$
2. **Closed-Walk Depth Bound**: For any computation injected at port $u$ and read out at the *same* observer port $u$ after external elapsed time $T_{\text{ext}}\;[\text{s}]$ (or at port $v$ where a physical return path $v \leadsto u$ of delay $r\;[\text{s}]$ exists), $\phi(u)$ telescopes and the maximum sequential causal hop depth $m$ satisfies:
   $$m \le N \left\lfloor \frac{T_{\text{ext}}}{\delta_{\text{chron}}} \right\rfloor \quad \text{(same-port)}, \qquad m + m_{\text{return}} \le N \left\lfloor \frac{T_{\text{ext}} + r}{\delta_{\text{chron}}} \right\rfloor \quad \text{(two-port)}.$$
3. **Exact Complexity Classes**: For polynomial-time uniform hardware families ($N, \text{gate rate}, T_{\text{ext}} \le \text{poly}(n)$) with inverse-polynomial chronology protection ($\delta_{\text{chron}}(n) \ge n^{-O(1)}$ — guaranteed physically whenever $\delta_{\text{chron}} \ge t_{\text{Planck}}$ on fixed scale!), retiming topologically sorts the spacetime history into an ordinary polynomial-size acyclic circuit DAG:
   $$\text{CP-Net}_{\text{det}} = \mathbf{P}, \qquad \text{CP-Net}_{\text{prob}} = \mathbf{BPP}, \qquad \text{CP-Net}_{\text{quantum}} = \mathbf{BQP}.$$
   Sub-CTC wormholes **never** grant `PSPACE` or hypercomputation; what they genuinely buy is **latency / makespan compression up to factor $\frac{2R/c}{\delta_{\text{chron}}}$** (folding a multi-light-year serial circuit into a short external wait $T_{\text{ext}} \ge \frac{m}{N}\delta_{\text{chron}}$, still bounded by Smith/Bekenstein throat bit-flux $\sum_{e \in \text{cut}} C_H(A_e, P_e)$).
