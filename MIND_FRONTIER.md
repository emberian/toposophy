# The mind frontier

At the $2.151\,M_\odot$ TOV mass limit, the reference compact star has a radius of 11.73 km. Put just 0.001% more mass into the same family and two long-lived nodes need an enclosing radius of 3.14 million km. Their globally mixed gate rate falls by five orders of magnitude. The best architecture for one globally mixed state depends on the hardware available. An orbital diamond array already leads at this mass in the reference model. With a tenfold reduction in residual compact-register errors, the single star wins at the peak and the overall curve drops by a factor of 4.62.

The three curves below count different workloads. **Aggregate** sums independent operations, **Integrated** pipelines streams with occasional distant dependencies, and **Coherent** bounds the clock of every participating gate by the time needed to mix state across the whole design. All rates are useful forward operations per distant second. The comparison uses the full specified mass for each architecture. With a budget that permits parking surplus mass outside the mind, the best achievable rate is the running maximum over smaller designs.

Run `cargo run --release --quiet -- --frontier` for all three designs at 91 logarithmic masses from a gram through $10^{36}$ kg, plus points immediately below, at and above four phase or stellar boundaries. The CSV includes physical and useful rates, radius, serial depth, temperatures, proper switch time, distant luminosity, mass partitions, storage, retained trace fraction and budget utilization. `--frontier-boundaries` refines the crossovers and prints the stellar comparisons. `Scenario::optimize_all` evaluates arbitrary in-range masses and `optimize_objective` selects a single workload.

## Gate physics

A refrigerator removing heat $Q_c$ across a temperature lift needs reversible work $Q_c(T_r/T_c-1)$. At second-law efficiency $0<\eta_{II}\le1$ the actual work is larger by $1/\eta_{II}$. The local radiator rejects both the cold heat and the work. With $T_r\ge T_c$ its heat per physical gate is

$$
\Pi=1+\frac{T_r/T_c-1}{\eta_{II}},\qquad
E_g=\Pi\left[\frac{\xi_{\rm visc}(T_c)}{\tau}+\varepsilon_h(T_c)
                +s(T_c)k_BT_c\ln2\,\tau\right].
$$

At equal temperatures $\Pi=1$ for every efficiency. At unit efficiency $\Pi=T_r/T_c$. At large lift $\Pi\sim T_r/(\eta_{II}T_c)$. The reference uses $\eta_{II}=0.5$. An algorithmic erasure performed at the warm sink adds $k_BT_r\ln2$ per discarded bit. Frank treats the competition between adiabatic loss and leakage. The parameters below specify candidate devices, including assumptions a materials measurement could change. [Frank](https://cise.ufl.edu/research/revcomp/physlim/plpaper.html)

| Gate | Viscous or resistive action $\xi$ (J s) | Reference inputs |
|---|---|---|
| Diamond mechanical | A uniform stroke $d$ against viscous drag $b$ loses $bd^2/\tau$. We calibrate $b=m_{eff}\omega Q_{v,ref}^{-1}(T_c/T_{ref})^3$. | $m_{eff}=10^{-22}$ kg, $\omega=2\pi\,10^{10}$ rad/s, $d=1$ nm, $Q_{v,ref}^{-1}=10^{-4}$ at 100 K. Complete gate mass $3\times10^{-21}$ kg. |
| Josephson phase | Integrating $V^2/R$ for a phase ramp gives $\xi=(\Phi_0\Delta\phi/2\pi)^2/R$. | One flux quantum, shunt $1000\,\Omega$, $10^{-18}$ kg/gate, core up to 8 K. |
| Compact spin | For a moment following a rotating field with a response lag, $\xi=E_{align}t_{rel}(\Delta\theta)^2$. | $10^{-15}$ J, $10^{-18}$ s, angle $\pi$, $10^{-23}$ kg/gate. The compact collective register is hypothetical. |
| Conducting carbon, $^{13}$C spin | Same rotating-field action with $E_{align}=\hbar\omega$, $\omega=2\pi\,10^8$ rad/s, $t_{rel}=10^{-9}$ s and angle $\pi$. | $2\times10^{-23}$ kg/gate, 10 ns minimum stroke, $Q_h=3\times10^7$, $10^{-22}$ J minimum drive. |
| Conducting carbon, electron-damped lattice | Mechanical action with $m_{eff}=2\times10^{-24}$ kg, $\omega=2\pi\,10^{12}$ rad/s, $d=10^{-11}$ m and $Q_v^{-1}(T_c)=10^{-3}(T_c/100\,\mathrm K)^2$. | $2\times10^{-23}$ kg/gate, $Q_h=100$, $10^{-20}$ J minimum drive. |

**Loss per half-cycle.** A loss angle $1/Q_h$ dissipates $2\pi E_{sig}/Q_h$ per full cycle. A switching half-cycle costs $\varepsilon_h=\pi E_{sig}/Q_h$. We take $E_{sig}=\max[E_{drive,min},u_{ret}(\hbar\omega/2)\coth(\hbar\omega/2k_BT_c)]$. This interpolates between zero-point and thermal mode energy with an assumed retention margin $u_{ret}=40$. Fit viscous drag and the structural loss angle separately over the operating band. The required stored signal energy, device stroke and drive floor also need device-specific measurements. Structural loss is frequency independent only over the range where that description holds. [Saulson](https://doi.org/10.1103/PhysRevD.42.2437) · [Nanobeam loss-angle measurement](https://arxiv.org/abs/1703.07134)

For reference diamond at 4 K the drive floor $10^{-20}$ J exceeds the thermal retention requirement. With $Q_h=10^7$ the result is $3.14\times10^{-27}$ J per passive half-cycle. The viscous action is $4.02\times10^{-38}$ J s, so $\tau_h=\xi/\varepsilon_h=12.8$ ps. Above $\tau_h$ slowing the clock gives diminishing energy savings. At 18.11 K the thermal signal requirement overtakes the drive floor. The calculated loss scale consequently depends on temperature, drive and $Q_h$. The Josephson and compact-spin examples assume negligible structural loss in their respective operating bands.

**Error erasure.** With residual flips $\Gamma_0$, attempt rate $\nu_a$ and barrier $\Delta$, the baseline flip rate is $\lambda=\Gamma_0+\nu_a e^{-\Delta/(k_BT_c)}$. Independent Poisson flips sampled every $\delta$ give an odd-parity probability $p=(1-e^{-2\lambda\delta})/2$. Ideal syndrome compression costs $s=H_2(p)/\delta$ bits/s per live lane, including information in the no-error outcomes. We require $p\le0.01$ and assume recovery at that rate. Diamond uses $\Gamma_0=0.01$ Hz, $\nu_a=10^{11}$ Hz, $\Delta/k_B=3500$ K and $\delta=10^{-8}$ s. Error heat continues to accrue while a lane waits. Decoder work, interconnect dissipation and leakage of archival memory would reduce achievable throughput.

In the conducting-carbon spin hypothesis, conduction electrons also relax a $^{13}$C nucleus. The independent-electron Korringa relation gives $T_1TK_s^2=S=\hbar(\gamma_e/\gamma_{13})^2/(4\pi k_B)$. For symmetric flips in the high spin-temperature limit the additional flip rate is $1/(2T_1)=K_s^2 T/(2S)$. The illustrative spin Knight shift $K_s=10^{-4}$ gives $1.20\times10^{-3}$ Hz/K. A measured Knight shift or correlation correction would change this term. This model presupposes mobile carriers and addressable spins in the high-pressure region. [Korringa](https://doi.org/10.1016/0031-8914(50)90105-4)

**Clock optimum.** For $N=M_{logic}/m_{dev}$ lanes and local radiator power $P$, the adiabatic-only capacities are $N/\tau$ and $P\tau/(\Pi\xi)$. Their crossing gives

$$
\tau_* = \sqrt{\frac{\Pi\xi N}{P}},\qquad q_* = \sqrt{\frac{PN}{\Pi\xi}} .
$$

At fixed power the optimal clock period and useful parallel capacity both grow as $N^{1/2}$ in this limit. The isolated minimum-energy clock including syndromes is $\tau_E=\sqrt{\xi/(s k_B T_c\ln2)}$. Beyond it the error term grows faster than the remaining drag savings. The optimizer searches the full cold-temperature interval up to $\min(T_r,T_{c,max})$, including the passive endpoint. Even in the drag limit the minimized coefficient is $\Pi\xi$, and the other loss terms change its optimum. [Margolus & Levitin](https://arxiv.org/abs/quant-ph/9710043) · [Lloyd](https://arxiv.org/abs/quant-ph/9908043)

## Available matter

The RK4 solver integrates areal radius $r$, enclosed gravitational mass $m$ and local pressure $P$. With $e=\epsilon/c^2$ in kg/m³,

$$
\frac{dm}{dr}=4\pi r^2e,\qquad
\frac{dP}{dr}=-\frac{G(e+P/c^2)(m+4\pi r^3 P/c^2)}{r^2(1-2Gm/(rc^2))}.
$$

A central series initializes the first shell. The solver locates phase interfaces and the zero-pressure surface within radial steps, then inverts the increasing mass branch by shooting on central pressure. For solid matter the cold first law $du=P\,d\rho/\rho^2$ supplies internal energy so $e=\rho(1+u/c^2)$. The two sides of a first-order transition have equal pressure and different density.

| Substrate | Pressure law and domain | Computed result |
|---|---|---|
| Carbon | FC8 Vinet with $\rho_0=3515$ kg/m³, $K_0=443$ GPa and $K'_0=3.65$. At 1.03 TPa the BC8 density jumps 2.6%. Post-transition Vinet slopes follow the BC8 and simple-cubic DFT curves, with their relative volumes normalized to the imposed jump. The simple-cubic branch begins at 2.75 TPa. A log-pressure smoothstep blends its density into the Salpeter–Zapolsky TFD fit between 3 and 30 TPa. | Maximum planetary radius 27,550 km at 2.79 Jupiter masses. The imposed central fusion cutoff of $3\times10^{12}$ kg/m³ yields $1.364\,M_\odot$ and 1,822 km. This is the endpoint of this cold sequence. A fusion lifetime depends on composition and the reaction model. |
| Iron | Seager’s compressed $\epsilon$-Fe Vinet law with $\rho_0=8300$ kg/m³, $K_0=156.2$ GPa and $K'_0=6.08$, bridged into TFD over 10–40 TPa. The low-pressure extrapolation describes an ideal iron host. | The resulting iron body is smaller than the carbon body at the same planetary mass. The imposed density cutoff for electron capture is $1.1\times10^{12}$ kg/m³. |
| Self-bound quark matter | Illustrative three-flavour bag EOS $P=(\epsilon-4B)/3$ with $B=50$ MeV/fm³. The sound speed is $c/\sqrt3$. This material choice presupposes stable self-bound matter. | Static mass maximum $2.151\,M_\odot$ at 11.73 km. The optimizer uses the increasing-mass branch. Other bag constants change the peak as $B^{-1/2}$. |

The nonrelativistic TFD branch uses the published pressure-density fit including exchange and the corrected expression for $\phi$. From $10^{18}$ to $10^{20}$ Pa it blends into the relativistic Fermi electron pressure plus the negative bcc Madelung lattice pressure at $Z/A=6/12$ or $26/56$. This is a matched cold EOS. Shell-dependent bonding, further high-pressure carbon polymorphs, relativistic exchange and detailed crust or nuclear composition are outside the approximation. The broad carbon turnover provides a separate check on the interpolation. Halving the radial step changes the mass and radius of each quoted turning-point or endpoint model by less than one part in $10^5$. [Salpeter & Zapolsky](https://doi.org/10.1103/PhysRev.158.876) · [Seager et al.](https://arxiv.org/abs/0707.2895) · [Mashian & Loeb, Fig. 2](https://arxiv.org/abs/1603.06943) · [Benedict et al.](https://arxiv.org/abs/1311.4577) · [Gourgoulhon et al.](https://www-n.oca.eu/Bijaoui/doc_ab/ab1001/Gourgoulhon1.pdf)

A diamond monolith is eligible only up to the FC8 central boundary. The iron-host Josephson assembly has an assumed 1 GPa device qualification limit. For an orbital array the ambient-pressure devices reside on separate tiles. The outer radius must contain the specified total mass at the allowed mean fill and satisfy $R\ge GM/v_{max}^2$. The reference uses at most 1% of ambient diamond density and $v_{max}=0.01c$. It charges 8% of mass for support and an additional 12% for orbital infrastructure. Accessible compact nodes start at $0.8\,M_\odot$ by scenario choice. Above the TOV maximum a compact cluster uses $\lceil M/M_{TOV}\rceil$ separated equal-mass nodes. Its usable area is bounded by both the sum of node surfaces and the enclosing shell. The isolated-node lapse times the weak exterior lapse approximates the separated-cluster redshift.

For post-FC8 carbon the integrator records the **enclosed** mass where pressure drops below 1.03 TPa. Only this mass can buy compressed logic and memory. A newly transformed center starts with essentially zero eligible mass. The model makes both candidate registers available through the carbon fusion cutoff. The spin variant counts 1.1% of carbon nuclei as $^{13}$C sites before the memory utilization factor. A small band gap or the absence of controllable spin states would further restrict these candidates. Carbon bodies retain the reference noncompact 1200 K radiator qualification.

**Compact-node survival.** For a circular isolated binary of relative semimajor axis $a$, Peters gives

$$
t_{GW}=\frac{5c^5a^4}{256G^3m_1m_2(m_1+m_2)}.
$$

For identical masses the denominator contains $512G^3m^3$. Two $1.5\,M_\odot$ nodes at $a=4.4\times10^7$ m merge in **356 years**. Ten Gyr requires $a_{GW}=3.20\times10^9$ m. Initial eccentricity shortens the lifetime at fixed $a$. In the cluster model $R\ge a_{GW}N^{1/3}$ is an assumed conservative spacing rule, including for $N=2$. The other floors are the virial speed and volumetric packing limits. A stored supply uses its service life for inspiral, and an external supply specifies that horizon separately. [Peters, 1964](https://doi.org/10.1103/PhysRev.136.B1224)

Managed orbits incur the orbital infrastructure mass charge. For an unguided many-body system we additionally require $t_{rh}=0.138\,N\sqrt{r_h^3/(GM)}/\ln(0.11N)\ge t_{life}$, with assumed half-mass radius $r_h=R/2$. The diffusion estimate applies here from $N=32$. An unguided binary uses the circular inspiral limit. Unguided multiples of 3–31 would require an explicit stable hierarchy outside this homogeneous family. Encounters, eccentricities and time-dependent routing require a dynamical model to establish long-term performance. [Equal-mass cluster relaxation](https://doi.org/10.1088/0067-0049/204/2/15)

Monoliths use the homogeneous substrate mass-radius profile as a structural envelope. The thermal calculation treats the active layer at its surface lapse. Interior transport, cooling a compact object and sustaining an insulating or magnetically addressable circuit at these pressures would require their own designs. In orbital geometries capacities use a spherical escape envelope and a weak exterior field. Arbitrarily distant bare receivers could enlarge its geometric radius at essentially unchanged aggregate rate. The reported search extends to the radius whose full shell would use the entire mass as radiator film or to the required packing/orbit radius if larger.

## What the optimizer pays for

Let $q$ be useful forward operations per distant second. Each produces $b$ trace bits, a fraction $z$ of which is retained for a workload-specified interval $t_h$. The reference streaming program can uncompute each retained bit with one inverse gate. It executes $g=1+bz$ physical gates per useful op and discards $b(1-z)+b_{IO}$ bits. This cost model identifies a workload explicitly. A different reversible schedule or a logically reversible input stream changes the answer.

Throughout, $D=2R/c$ is the **one-way diameter crossing** from one antipode to the other. It also equals the center–surface–center round trip in flat space. An antipode-to-antipode round trip takes $2D=4R/c$. The serial depth of a sequence of diameter-dependent layers is at most $1/D$ per distant second. Routing, processing and strong-field propagation can increase the delay.

| Objective | Live gate lanes $N$ | Storage in bits $I$ | Timing |
|---|---|---|---|
| Aggregate | $qg\tau/\alpha$ | $N+qbzt_h$ | Independent forward operations |
| Integrated (pipelined) | $q(g\tau/\alpha+fD)$ | $N+qbzt_h+qf b_{msg}D$ | A fraction $f=0.01$ of useful ops waits for a distant dependency. Other lanes continue. |
| Coherent (global mixing) | $qg\tau/\alpha$ | $N+qbzt_h+qg b_{msg}D$ | Every physical layer exchanges state across the design. $\tau/\alpha\ge D/\kappa$, hence $qg\le\kappa N/D$. |

There is one live state bit per active lane. Trace bits are archival, and the last storage term holds messages in flight. In Coherent the exchange overlaps the layer clock and every physical operation issues a message. At the default $\kappa=1$ a lane can take at most one physical step per diameter crossing. This models an ideal global exchange with sufficient links. An arbitrary all-to-all workload would need its own traffic matrix. The reference trace is 0.25 bit/op kept for 1 ms, with 64 bits per message and $10^{-5}$ irreducible output bits/op.

For $\tau_{dyn}=1/\sqrt{G\bar\rho}$, substituting $\bar\rho=3M/(4\pi R^3)$ gives $D/\tau_{dyn}=\sqrt{3/(2\pi)}\sqrt{R_s/R}<0.691$ for every exterior radius. A signal-only deadline of one dynamical time is automatically satisfied under this flat crossing estimate. Integrated additionally requires $D+g\tau/\alpha\le k_{dyn}\tau_{dyn}$ when $f>0$. Coherent requires $\max(D,\tau/\alpha)\le k_{dyn}\tau_{dyn}$ because exchange overlaps the physical layer. A sufficiently slow gate or an explicitly tighter $k_{dyn}$ can bind either design. The reference uses $k_{dyn}=1$.

For Integrated, heat during a stall adds $\Pi\,s k_BT_c\ln2\,\alpha fD$ per useful op. Together with $gE_g$ and the warm algorithmic erasures this gives total local heat $E$. Then $P_{loc}=qE/\alpha$, $P_\infty=\alpha^2P_{loc}$ and $A=P_{loc}/[f_{esc}\sigma(T_r^4-(T_{CMB}/\alpha)^4)]$. The background is 2.725 K at infinity. Film costs $10^{-3}$ kg/m², including the monolith exterior. Noncompact surfaces reach at most 1200 K. Compact stars have a separate optimistic $10^8$ K emission ceiling. [Schwarzschild escape cone](TABLE_S0_S3.md)

Logic costs $N m_{dev}$. Memory costs $I m_{site}/\eta_{site}$ with 5% site utilization and pays for independent material. Carbon and iron use atomic sites and the compact model assumes a baryon-scale site. Total memory also satisfies the Bekenstein bound. The physical switching period must exceed both the device response time and $h/(4E_{drive})$. The total physical gate rate must respect the redshifted Lloyd ceiling. The long-chain ML ceiling is available separately for workloads that count distinct global states.

The default stored supply charges a plant at $10^4$ W/kg of local power and fuel at $\eta_f=0.007$ over $10^{10}$ distant years. Fuel mass is $P_{loc}\alpha t_{life}/(\eta_f c^2)$. This assumes conversion of the allocated fuel at the specified efficiency. `Supply::External` instead specifies the delivered luminosity at infinity and the receiver’s local W/kg. Either mode charges area and mass for the resulting heat. Compute, memory, radiator, plant, fuel, infrastructure and reserve sum to the input mass.

## Solution and crossover masses

At fixed temperatures, geometry and retained trace fraction all demands scale linearly with $q$. Dividing demand per unit rate by available resource gives a reciprocal capacity $F_i=a_i\tau+b_i/\tau+d_i$. Minimize $\max_i F_i$ over the allowed clock interval. Its minimum is at a clock endpoint, an individual stationary point, or an intersection. Enumerating these roots solves the clock and the mass partition directly. Radius is profiled on a logarithmic interval including its endpoints. Four starting points of bounded pure-Rust COBYLA then search the temperatures and trace fraction in each eligible architecture. Numerical comparisons across branches select the larger useful rate. Active budget fractions in the CSV expose coincident constraints that would look like a single limit if only the last floating-point comparison were printed. [COBYLA](https://docs.rs/cobyla/1.0.4/cobyla/fn.minimize.html)

The aggregate optimum has a passive 5.86 K sink, a 70.8 ns proper clock and $q_A/M=3.44\times10^{23}$ useful op/s/kg. About 77.6% of the mass buys fuel and 2.42% buys film. A further 20% supports the orbital architecture. With a fixed service life the available power grows with mass. The computed $q_A\propto M$ is thus consistent with the fixed-power square-root law.

The brackets below resolve changes on the best branches found by the search. Their widths describe numerical refinement. Uncertainty in the input device losses is larger.

| Mass (kg) | Change in the reference solution |
|---|---|
| $[58.4,58.7]$ | The Coherent clock reaches one diameter crossing per physical layer. Below this crossover its device clock gives the tighter turnover limit. |
| $[9.21,9.24]\times10^5$ | Integrated spends as long waiting as executing gates, $fD=g\tau/\alpha$. This equality marks a smooth change of costs. |
| $[7.13,7.17]\times10^{12}$ to $[7.72,7.76]\times10^{13}$ | The Integrated passive sink is pinned near 18.11 K at the transition between drive-limited and thermal retention energy. Solving either continuation of the loss law locates the ends. |
| $[1.354,1.358]\times10^{15}$ | The short diameter of a solid FC8 body lets it overtake orbital diamond for Coherent. Orbital diamond continues to win Integrated. |
| $[4.67,4.69]\times10^{18}$ | The refrigerated Integrated solution overtakes the passive one. Its smaller radius reduces synchronization stalls. |
| $[5.85,5.88]\times10^{19}$ | The enclosing area of the orbital architecture again makes it the best Coherent candidate. |
| $[4.08,4.11]\times10^{20}$ | The Integrated radius reaches the 1% packing floor. |
| $[3.66,3.69]\times10^{22}$ | The Integrated radiator reaches 1200 K. Above this mass expansion supplies area at fixed temperature. |

**Why a radius plateau survives.** In the fuel-dominated, thermally limited regime $P\propto M$ and $T_r\propto M^{1/4}/\sqrt R$. When the fixed gate loss and the syndrome cost of a stall give $E\simeq T_r(a+bR)$, the useful rate is proportional to $M^{3/4}\sqrt R/(a+bR)$. Differentiation gives $R=a/b$ and $q\propto M^{3/4}$. The earlier solution at $f=0.01$ treated all mechanical loss as viscous and gave a radius of about **250 km**. The separated loss channels change $a/b$. Between $2.15\times10^{14}$ and $3.16\times10^{16}$ kg the new passive solution goes from **1,290 to 1,440 km**, with a measured exponent of **0.752**. Near thermal activation and the transition to refrigeration the radius varies appreciably. The earlier run is reproducible at commit `8826119`.

With the packing floor active, $R\propto M^{1/3}$ and $T_r\propto M^{1/12}$. In the reduced balance this gives $q\propto M^{11/12}/(a+b'M^{1/3})$. At the hot-skin limit, fuel and radiating area both scale with $M$, so $R\propto M^{1/2}$. The error-erasure heat of a live lane is proportional to its residence time. At large $D$ this time approaches $fD$ for Integrated and $D$ per physical tick for Coherent. Both rates approach $M^{1/2}$ in the sampled regime, while their global serial limits fall as $M^{-1/2}$. Coherent still admits parallel changes to many bits in one state turnover. Neither a turnover frequency nor a useful gate count alone specifies a cognitive capability.

### Three numerical frontiers

The upper line is Aggregate, the middle line Integrated and the lower line Coherent. The curves coincide at small masses to plotting precision. Both axes are base-ten logarithms. The CSV includes the extra stellar-boundary samples used in the comparison below.

```mermaid
xychart-beta
    x-axis "log10 mass (kg)" -3 --> 36
    y-axis "log10 useful operations per distant second" 20 --> 60
    line [20.54, 22.70, 24.87, 27.04, 29.20, 31.37, 33.54, 35.70, 37.87, 40.04, 42.20, 44.37, 46.54, 48.70, 50.87, 53.04, 55.20, 57.37, 59.54]
    line [20.54, 22.70, 24.87, 27.04, 29.20, 31.37, 33.52, 35.57, 37.38, 39.01, 40.46, 42.01, 43.43, 44.56, 45.64, 46.73, 47.81, 48.89, 49.98]
    line [20.54, 22.70, 24.87, 27.04, 29.19, 31.25, 33.08, 34.72, 36.19, 37.77, 39.14, 40.16, 41.38, 42.46, 43.63, 44.73, 45.81, 46.89, 47.98]
```

| Mass (kg) | Aggregate (op/s) | Integrated (op/s) | Coherent (op/s) | Integrated radius (m) | Coherent radius (m) | Coherent turnover limit (Hz) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.001 | 3.44e+20 | 3.44e+20 | 3.44e+20 | 0.0439 | 0.0439 | 1.41e+07 |
| 1.08 | 3.72e+23 | 3.72e+23 | 3.72e+23 | 1.44 | 1.44 | 1.41e+07 |
| 1.17e+03 | 4.01e+26 | 4.01e+26 | 4.01e+26 | 47.3 | 46.7 | 3.21e+06 |
| 1.26e+06 | 4.33e+29 | 4.33e+29 | 4.07e+29 | 1.55e+03 | 1.14e+03 | 1.32e+05 |
| 1.36e+09 | 4.68e+32 | 4.59e+32 | 2.54e+32 | 4.7e+04 | 5.24e+03 | 2.86e+04 |
| 1.47e+12 | 5.05e+35 | 3.72e+35 | 5.21e+34 | 3.45e+05 | 1.09e+04 | 1.38e+04 |
| 1.58e+15 | 5.46e+38 | 1.08e+38 | 6.02e+36 | 1.35e+06 | 4.76e+03 | 3.15e+04 |
| 1.71e+18 | 5.89e+41 | 1.61e+40 | 8.66e+38 | 5.69e+06 | 4.88e+04 | 3.07e+03 |
| 1.85e+21 | 6.36e+44 | 2.09e+42 | 2.57e+40 | 2.32e+06 | 2.32e+06 | 64.5 |
| 2e+24 | 6.87e+47 | 1.31e+44 | 1.07e+42 | 4.64e+07 | 4.64e+07 | 3.23 |
| 2.15e+27 | 7.42e+50 | 4.41e+45 | 4.25e+43 | 1.52e+09 | 1.52e+09 | 0.0983 |
| 2.33e+30 | 8.01e+53 | 1.45e+47 | 1.45e+45 | 5.01e+10 | 5.01e+10 | 0.00299 |
| 2.51e+33 | 8.65e+56 | 4.76e+48 | 4.76e+46 | 1.65e+12 | 1.65e+12 | 9.11e-05 |
| 1e+36 | 3.44e+59 | 9.5e+49 | 9.5e+47 | 3.28e+13 | 3.28e+13 | 4.56e-06 |

### Resolving the TOV discontinuity

The extra samples prevent a logarithmic mass grid from skipping the narrow single-body window. Under the reference 100 Hz compact residual flip rate, orbital diamond leads throughout that window. At $0.99999\,M_{TOV}$, $M_{TOV}$ and $1.00001\,M_{TOV}$ its coherent rates are $1.963950$, $1.963957$ and $1.963969\times10^{45}$ op/s respectively (all three share the same power of ten).

| Mass | Coherent candidate | Radius (m) | Useful op/s |
|---|---|---:|---:|
| Carbon fusion cutoff, $1.364\,M_\odot$ | $^{13}$C spin | $1.82\times10^6$ | $3.83\times10^{40}$ |
| Same mass | Coulomb lattice | $1.82\times10^6$ | $1.13\times10^{38}$ |
| Same mass | Compact spin | $1.15\times10^4$ | $6.23\times10^{44}$ |
| $M_{TOV}$ | Single compact star | $1.17\times10^4$ | $9.88\times10^{44}$ |
| $1.00001\,M_{TOV}$ | Two compact nodes, 10 Gyr | $3.14\times10^9$ | $3.33\times10^{39}$ |
| $M_{TOV}$ | Winning orbital diamond | $6.79\times10^{10}$ | $1.96\times10^{45}$ |

At the carbon cutoff the compressed spin register beats the electron-damped lattice by a factor of 338. Both use the full permitted 1200 K surface temperature. The hypothetical compact surface can radiate at millions of kelvin. Raising the qualified temperature of a carbon-body radiator or changing the spin shift would test different material assumptions.

Within the compact family the first binary loses a factor of about $2.97\times10^5$ in useful rate. The orbital alternative smooths over that loss in the default winning envelope. To test when it can affect **one optimized mind**, keep every geometry, lifetime and thermal parameter fixed and reduce only the compact register’s spontaneous flip rate from 100 to 10 Hz. A single star now wins at $M_{TOV}$ with $9.08\times10^{45}$ coherent op/s. Just above the peak, orbital diamond wins with $1.96\times10^{45}$, a **4.62-fold drop**. This sensitivity measures how much the answer depends on an unmeasured device property. Allowing a hybrid single star with an unused reservoir or a separately optimized mix of node masses would change the exact-mass comparison.

### Comparison with Orion’s Arm

The S0–S2 budgets lie on the nearly extensive part of the aggregate and pipelined curves. The coherent optimum already pays a whole-state timing cost at S2. At the S3 lunar budget the Integrated array is on the packing floor. By the S4 Jupiter budget the radiator is at its allowed temperature. At S5 the white-dwarf and compact-star families can enter, while the default winner remains an orbital design. At S6 there is ample parallel throughput even though a succession of whole-mind exchanges is slow. The ISCO shell in the audit uses an external accretion luminosity and answers a separate heat-budget question. The table gives all three optimizations and their timing limits at the same OA masses. [Reconstructed OA cells and mass comparisons](TABLE_S0_S3.md) · [Brain sizes](https://www.orionsarm.com/eg-article/4a53a8f690f09) · [Matrioshka Hypernode](https://www.orionsarm.com/eg-article/484737879bb05)
