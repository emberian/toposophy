# The mind frontier

A kilogram buys gate sites, memory, radiator area, support and a share of the power supply. What it buys in useful operations depends on how often the workload needs a distant result. Across the reference mass grid a distributed diamond device wins on aggregate throughput and on the globally coupled workload. At the largest mass the two optima differ by over ten orders of magnitude. The integrated design spends most of its energy keeping live state recoverable during communication.

Run `cargo run --release --quiet -- --frontier` for both optimized designs at each of 91 logarithmic masses from a gram through $10^{36}$ kg. The CSV includes the physical and useful rates, radius, serial depth, both temperatures, proper switching period, distant luminosity, all mass allocations, storage, trace retention and constraint utilizations. `--frontier-boundaries` refines the default crossovers. `Scenario::optimize` accepts other power supplies, materials and workloads. These are conditional upper estimates for the modeled architectures. Neither a universal optimum over physical devices nor a numerical measure of intelligence follows from mass alone.

## Gate physics

For a forward physical gate operating for a proper time $\tau$, with a cold bath $T_c$ and a radiator at $T_r\ge T_c$, the local radiator heat is

$$
E_g=\frac{T_r}{\eta_C T_c}\left[\frac{\xi(T_c)}{\tau}+k_BT_c\ln2\,s(T_c)\tau\right].
$$

Here $s$ is the entropy rate of the error syndrome in bit/s per live lane. The heat multiplier is the specified fractional-efficiency model for total heat disposal. A reversible refrigerator at unit efficiency rejects $Q_c T_r/T_c$ to the warm sink. The reference efficiency also charges losses when the two baths have equal temperature. Logical output or discarded history adds $\gamma_{alg} k_B T_r\ln2$ per useful operation. Frank discusses the competition between adiabatic dissipation and leakage. The following action coefficients are derived from specific response models. Their numerical parameters are illustrative engineering inputs. [Frank, accepted manuscript](https://cise.ufl.edu/research/revcomp/physlim/plpaper.html)

| Gate | Action $\xi$ in J s | Reference parameters |
|---|---|---|
| Diamond mechanical mode | Uniform stroke $d$ against viscous damping $b=m_{eff}\omega/Q$ dissipates $\int b\dot x^2dt=b d^2/\tau$. | $m_{eff}=10^{-22}$ kg, $\omega=2\pi\,10^{10}$ rad/s, $d=1$ nm, $Q^{-1}=10^{-5}+10^{-4}(T_c/100\,\mathrm K)^3$. Complete gate mass $3\times10^{-21}$ kg. |
| Damped Josephson phase gate | Integrating $V^2/R$ for a uniform phase ramp with $V=(\Phi_0/2\pi)\dot\phi$ gives $\xi=(\Phi_0\Delta\phi/2\pi)^2/R$. | One flux quantum, effective loss resistance $1000\,\Omega$, gate mass $10^{-18}$ kg, core at most 8 K. |
| Compact spin gate | A moment tracking a slowly rotating field with lag angle $t_{rel}\dot\theta$ dissipates $E_{align}t_{rel}\dot\theta^2$. Thus $\xi=E_{align}t_{rel}(\Delta\theta)^2$. | $E_{align}=10^{-15}$ J, $t_{rel}=10^{-18}$ s, angle $\pi$, gate mass $10^{-23}$ kg. This is a hypothetical dissipative collective degree of freedom in the compact substrate. |

For a measured resonator, insert the mode mass, angular frequency, displacement and **energy** quality factor into `ActionModel::Mechanical`. A phonon lifetime from a collision calculation must correspond to that mode and loss convention. A lattice linewidth alone does not determine the device mass, stroke, interfaces or control losses. Josephson resistance is the dissipative shunt seen by the driven mode. A measured spin response can replace the specified relaxation time.

The error process has rate $\lambda=\Gamma_0+\nu_a\exp[-\Delta/(k_BT_c)]$. Independent Poisson flips sampled every $\delta$ give an odd-parity probability $p=(1-e^{-2\lambda\delta})/2$. A recoverable binary syndrome stream needs $s=H_2(p)/\delta$ bits/s after ideal compression. Multiple independent checks or an inefficient decoder can increase this cost. We require $p\le0.01$ and assume a code capable of reliable recovery there. The device parameters specify $\Gamma_0$, attempt frequency, barrier and correction cadence. The default mechanical device uses $0.01$ Hz, $10^{11}$ Hz, $3500\,k_B\,\mathrm K$ and $10^{-8}$ s. The cold residual represents spontaneous or anharmonic errors and is device-dependent. For this model $s\tau$ grows as the operation slows even at zero thermal activation. Dedicated decoder work, interconnect losses, memory leakage beyond protected live lanes and finite gate yield would lower achievable useful throughput.

**Clock optimum.** In the adiabatic limit $N=M_{logic}/m_{dev}$ independent lanes can do $N/\tau$ gates/s. At local power $P$ the energy budget permits $P\eta_C T_c\tau/(T_r\xi)$. One constraint decreases with $\tau$ while the other increases. At their crossing,

$$
\tau_* = \sqrt{\frac{T_r\xi N}{\eta_C T_c P}},\qquad
q_* = \sqrt{\frac{\eta_C T_c}{T_r}\frac{P N}{\xi}} .
$$

At fixed power adding lanes makes the clock slower as $N^{1/2}$ and the aggregate rate higher as $N^{1/2}$. A fixed light delay then spans fewer clock periods. For an isolated gate with $s>0$ the minimum-energy clock is $\tau_E=\sqrt{\xi/(s k_B T_c\ln2)}$. Beyond it, slowing down increases heat per gate. The numerical clock solver reproduces the adiabatic crossing and the energy test checks both sides of $\tau_E$. [Margolus & Levitin](https://arxiv.org/abs/quant-ph/9710043) · [Lloyd](https://arxiv.org/abs/quant-ph/9908043)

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

Monoliths use the homogeneous substrate mass-radius profile as a structural envelope. The thermal calculation treats the active layer at its surface lapse. Interior transport, cooling a compact object and sustaining an insulating or magnetically addressable circuit at these pressures would require their own designs. In orbital geometries capacities use a spherical escape envelope and a weak exterior field. Arbitrarily distant bare receivers could enlarge its geometric radius at essentially unchanged aggregate rate. The reported search extends to the radius whose full shell would use the entire mass as radiator film or to the required packing/orbit radius if larger.

## What the optimizer pays for

Let $q$ be useful forward operations per distant second. Each produces $b$ trace bits, a fraction $z$ of which is retained for a workload-specified interval $t_h$. The reference streaming program can uncompute each retained bit with one inverse gate. It executes $g=1+bz$ physical gates per useful op and discards $b(1-z)+b_{IO}$ bits. This cost model identifies a workload explicitly. A different reversible schedule or a logically reversible input stream changes the answer.

For a diameter-crossing dependency take $D=2R/c$, and set the synchronized fraction $f$ to zero for the aggregate objective or 0.01 for the integrated objective. Direct dependencies are serial within a lane. Independent lanes can overlap work. The necessary gate count and storage are

$$
 N=q(g\tau/\alpha+fD),\qquad
 I=q\left[g\tau/\alpha+fD+bzt_h+f b_{msg}D\right].
$$

One live state bit belongs to each lane. The last term is the bandwidth-delay product for the unfinished distant messages. It enforces $q f b_{msg}\le I_{flight}/D$. The $fD$ stall term limits useful progress even if message buffers are cheap. Across the whole mind a succession of diameter-dependent layers has serial depth at most $1/D$, in layers/s. The integrated solution also requires $D+g\tau/\alpha\le k_{dyn}/\sqrt{G\bar\rho}$. This deadline changes with the design. We use $k_{dyn}=1$ and the optimistic diameter light time; actual routing and strong-field delays can be longer. The default trace is 0.25 bits/op held for 1 ms, each message carries 64 bits, and irreducible output costs $10^{-5}$ bits/op.

While a lane waits it continues to accumulate random errors. Its additional heat per useful operation is $s k_BT_r\ln2\,\alpha fD/\eta_C$. Call the resulting total local heat per useful operation $E$. Then $P_{loc}=q E/\alpha$ and $P_\infty=\alpha^2P_{loc}$. Radiator area is $A=P_{loc}/[f_{esc}\sigma(T_r^4-(T_{CMB}/\alpha)^4)]$, with a 2.725 K background at infinity. Sheet mass is $A\sigma_{rad}$, including on the exposed exterior of a monolith. The reference film costs $10^{-3}$ kg/m², and the noncompact radiator material is limited to 1200 K. The compact surface has a separate optimistic emission ceiling. The Schwarzschild escape cone and proper-time conversion are derived in [the table audit](TABLE_S0_S3.md).

Logic costs $N m_{dev}$. Memory costs $I m_{site}/\eta_{site}$ with 5% site utilization and pays for independent material. Carbon and iron use atomic sites and the compact model assumes a baryon-scale site. Total memory also satisfies the Bekenstein bound. The physical switching period must exceed both the device response time and $h/(4E_{drive})$. The total physical gate rate must respect the redshifted Lloyd ceiling. The long-chain ML ceiling is available separately for workloads that count distinct global states.

The default stored supply charges a plant at $10^4$ W/kg of local power and fuel at $\eta_f=0.007$ over $10^{10}$ distant years. Fuel mass is $P_{loc}\alpha t_{life}/(\eta_f c^2)$. This assumes conversion of the allocated fuel at the specified efficiency. `Supply::External` instead specifies the delivered luminosity at infinity and the receiver’s local W/kg. Either mode charges area and mass for the resulting heat. Compute, memory, radiator, plant, fuel, infrastructure and reserve sum to the input mass.

## Solution and crossover masses

At fixed temperatures, geometry and retained trace fraction all demands scale linearly with $q$. Dividing demand per unit rate by available resource gives a reciprocal capacity $F_i=a_i\tau+b_i/\tau+d_i$. Minimize $\max_i F_i$ over the allowed clock interval. Its minimum is at a clock endpoint, an individual stationary point, or an intersection. Enumerating these roots solves the clock and the mass partition directly. Radius is profiled on a logarithmic interval including its endpoints. Four starting points of bounded pure-Rust COBYLA then search the temperatures and trace fraction in each eligible architecture. Numerical comparisons across branches select the larger useful rate. Active budget fractions in the CSV expose coincident constraints that would look like a single limit if only the last floating-point comparison were printed. [COBYLA](https://docs.rs/cobyla/1.0.4/cobyla/fn.minimize.html)

The aggregate optimum spends about 65.4% of its reference mass on fuel, 12.7% on radiators and 1.90% on gate lanes. Its sink and core are both near 3.92 K, above the incoming background. Its clock is about 2.01 µs. With unchanged specific costs, extensive resources give $q_A\propto M$ in the weak-field limit. The calculated coefficient is $2.513\times10^{24}$ useful op/s/kg across the grid. More mass here purchases more power as well as more gates. The square-root result at *fixed* power describes a different experiment.

The integrated optimum uses the available mass and nearly all the enclosing radiating area. The table gives the equalities that mark changes in the reference solution. The brackets come from solving on the winning branch, relaxing the specific constraint when necessary. Their width describes numerical root refinement. Material uncertainty and the local nonlinear search limit their physical precision.

| Mass interval or crossover (kg) | Active physics on the integrated branch |
|---|---|
| $10^{-3}$ to $[1.81,1.82]\times10^8$ | Gate residence exceeds mean synchronization stall. Material and thermal budgets give nearly extensive scaling at the low-mass end. At the crossover $fD=g\tau/\alpha$. This is an equality of two costs in a smooth objective. |
| Through $[4.79,4.82]\times10^{13}$ | Shorter paths justify hotter, smaller radiators. Core and radiator track one another until $T_r$ reaches the mechanical minimum of $\xi(T_c)/T_c$ at 36.84 K. The varying temperature, material losses and background flux produce a continuously varying slope. |
| Through approximately $2.27\times10^{18}$ | The cold stage stays at its drag optimum and the radiator heats up. With fuel dominating, $P\propto M$. Then $T_r\propto M^{1/4}R^{-1/2}$. Heat per useful op is proportional to $T_r(a+bR)$, with $bR$ due to syndrome recovery during waits. Maximizing $q\propto M^{3/4}\sqrt R/(a+bR)$ gives $R=a/b$, $q\propto M^{3/4}$. Numerical radius is about 250 km in this regime. The solver locates contact with the packing floor at $[2.270,2.277]\times10^{18}$ kg. |
| Through $[3.66,3.69]\times10^{22}$ | The fill constraint sets $R\propto M^{1/3}$, so $T_r\propto M^{1/12}$. The same reduced balance gives $q\propto M^{11/12}/(a+b'M^{1/3})$, tending toward exponent $7/12$ as waits dominate. The radiator reaches its specified material temperature before this asymptote is exact. |
| Through $10^{36}$ | With fixed maximum $T_r$ and fuel-limited specific power, the enclosing area grows as $M$ and $R\propto M^{1/2}$. The growing syndrome expenditure during waits gives $q_B\propto M^{1/2}$ asymptotically. The serial layer rate scales as $M^{-1/2}$. The packing floor becomes slack. |

These powers are exact exponents of their stated limiting balances. The full problem includes finite switching costs, background radiation and redshift. There is no exact power law throughout the smooth crossovers. Neither the quantum ceiling, the Bekenstein ceiling nor the dynamical deadline becomes the active constraint on the winning reference branch. A carbon monolith loses FC8 eligibility at $6.9723\times10^{25}$ kg and radius 14,938 km. Orbital tiles remain in the low-pressure phase across that mass. The allowed compact branch is too costly in area or gate dissipation to win this comparison.

### Numerical frontier

Both rate columns count useful forward operations per distant second. The final columns belong to the separately optimized integrated design. Global layers/s bounds a *serial* sequence of distant dependencies. Large numbers of independent local operations can fit within one layer.

| Mass (kg) | Aggregate (op/s) | Integrated (op/s) | Integrated radius (m) | Radiator (K) | Global layers/s |
|---:|---:|---:|---:|---:|---:|
| 0.001 | 2.51e+21 | 2.51e+21 | 0.101 | 3.92 | 1.49e+09 |
| 1.08 | 2.71e+24 | 2.71e+24 | 3.3 | 3.92 | 4.54e+07 |
| 1.17e+03 | 2.93e+27 | 2.93e+27 | 109 | 3.92 | 1.38e+06 |
| 1.26e+06 | 3.16e+30 | 3.12e+30 | 3.52e+03 | 3.94 | 4.26e+04 |
| 1.36e+09 | 3.42e+33 | 2.47e+33 | 8.11e+04 | 4.63 | 1.85e+03 |
| 1.47e+12 | 3.69e+36 | 6.71e+35 | 2.19e+05 | 16.1 | 684 |
| 1.58e+15 | 3.98e+39 | 1.31e+38 | 2.45e+05 | 87.5 | 611 |
| 1.71e+18 | 4.3e+42 | 2.48e+40 | 2.49e+05 | 499 | 602 |
| 1.85e+21 | 4.64e+45 | 2.76e+42 | 2.32e+06 | 935 | 64.5 |
| 2e+24 | 5.01e+48 | 1.28e+44 | 4.64e+07 | 1.2e+03 | 3.23 |
| 2.15e+27 | 5.41e+51 | 4.24e+45 | 1.52e+09 | 1.2e+03 | 0.0983 |
| 2.33e+30 | 5.85e+54 | 1.39e+47 | 5.01e+10 | 1.2e+03 | 0.00299 |
| 2.51e+33 | 6.31e+57 | 4.58e+48 | 1.65e+12 | 1.2e+03 | 9.11e-05 |
| 1e+36 | 2.51e+60 | 9.14e+49 | 3.28e+13 | 1.2e+03 | 4.56e-06 |

### What changes across the OA levels

The S0–S2 source rows tie capability to biological equivalence, upload density and a chip count. Their masses fall on the almost extensive part of both reference curves. At the S3 lunar mass the integrated design is already on the packing floor. More mass buys a higher aggregate rate, while the global layer rate has fallen to tens per second. At the S4 Jupiter budget the reference integrated radiator has reached its temperature ceiling and the cold carbon monolith has passed the FC8 boundary. The S5 fuel reservoir and the S6 cluster scale extend the same constrained trend. The stipulated jumps between OA levels do not emerge as jumps in thermodynamic or causal constraints. The ISCO shell answers a separate accretion-powered heat-budget question. Section 4 of the table gives both optimized rates at each OA mass. [Reconstructed cells and mass comparisons](TABLE_S0_S3.md) · [OA brain sizes](https://www.orionsarm.com/eg-article/4a53a8f690f09) · [OA Hypernode](https://www.orionsarm.com/eg-article/484737879bb05)

Changing only the allowable noncompact skin temperature to 2000 K makes a carbon monolith the best integrated candidate at $10^{22}$ kg in this search. Its smaller diameter pays for the hotter surface under that material assumption. The substrate ranking also depends on action, response time and error rate. The large-mass exponent depends on protecting live state during a global dependency. Setting the synchronization fraction to zero removes this cost and recovers the aggregate objective. Setting a fixed external luminosity removes the extensive fuel supply. The equations specify how to recalculate each case without assigning a new energy per reversible op.
