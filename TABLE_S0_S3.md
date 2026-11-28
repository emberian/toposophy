# Reconstructing the S0–S3 brain table

## 1. What an operation counts

A gate changes logical state. An erasure discards one unknown bit and exports at least $k_BT\ln 2$ of heat. A rate in bit/s becomes a gate rate only after specifying erased bits per gate. Reversible gates can use arbitrarily little heat in an ideal quasistatic model. Real device losses, errors and the time to switch enter the frontier separately. [Landauer](https://doi.org/10.1147/rd.53.0183) · [Frank](https://cise.ufl.edu/research/revcomp/physlim/plpaper.html)

Margolus and Levitin give $\tau_\perp\ge h/(4E)$ for one orthogonalization. A qubit that repeatedly flips can saturate $4E/h=2E/(\pi\hbar)$ transitions per second, as in Lloyd’s laptop. For an exact cycle visiting $n$ mutually orthogonal states the bound is $[n/(n-1)]2E/h$. Its long-chain limit is $2E/h=E/(\pi\hbar)$. The factor of two follows from the count of distinct states. The mass-normalized ceilings below assign the whole rest energy to excitation above the ground state. [Margolus & Levitin, Eqs. 2 and 13](https://arxiv.org/abs/quant-ph/9710043) · [Lloyd, §1](https://arxiv.org/abs/quant-ph/9908043)

For an ideal black surface, $P=\sigma A T^4$ in a cold vacuum. Eliminating $T$ gives Smith’s radiative erasure ceiling $B=P^{3/4}(\sigma A)^{1/4}/(k_B\ln2)$. The outward thermal photon entropy channel carries at most $4B/3$. An acoustic channel inside a solid replaces $\sigma$ with $\sigma q c^2/(2c_s^2)$ for $q$ polarizations of speed $c_s$ in the continuum regime. An isotope memory also needs enough addressable atoms. The Bekenstein ceiling is $2\pi RMc/(\hbar\ln2)$.

The gravitational radius is $R_s=2GM/c^2$. A Newtonian uniform sphere has $P_c=2\pi G\rho^2R^2/3$. Equating that pressure to the diamond bulk modulus gives the length below. The modulus measures stiffness. The cold equilibrium phase boundary used here is 1.03 TPa, followed by a simple-cubic branch at 2.75 TPa. Calculations predict a small gap in cold BC8. Ramp-compressed diamond can remain metastable past the equilibrium transition. The frontier requires FC8 for the diamond device. [Correa, Bonev & Galli](https://pubmed.ncbi.nlm.nih.gov/16432191/) · [Benedict et al.](https://arxiv.org/abs/1311.4577) · [Lazicki et al.](https://doi.org/10.1038/s41586-020-03140-4)

### Physical coefficients

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| carbon sites per cm3 | — | 1.76399e23 | atoms/cm³ | derived |
| long chain | — | 2.71278e50 | op/s/kg | derived |
| two state gate | — | 5.42557e50 | op/s/kg | derived |
| Bekenstein coefficient | — | 2.57691e43 | bit/(m kg) | derived |
| Smith at unit area and power | — | 1.61248e21 | bit/s | derived |
| uniform radius at bulk modulus | — | 16015.6 | km | derived |

## 2. Ultimate Chip

The two published bit rates reconstruct from different saturated channels. The photon calculation uses one broad face. The acoustic calculation uses one branch over both broad faces and Smith’s sound speed of 18,000 m/s. Either bath temperature follows from the channel’s power and area. Heat conduction or a partially occupied channel changes those boundary conditions. The storage calculation uses the circumscribing radius for the Bekenstein bound. [Ultimate Chip](https://www.orionsarm.com/eg-article/48507b746e356)

### Ultimate Chip

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| face side | 1 | 1 | cm | stipulated |
| thickness | 1 | 1 | mm | stipulated |
| material density | 3520 | 3520 | kg/m³ | stipulated |
| volume | — | 0.1 | cm³ | derived |
| one face | — | 1.00000e-4 | m² | derived |
| total area | — | 2.40000e-4 | m² | derived |
| mass | 0.352 | 0.352 | g | derived |
| carbon atoms | — | 1.76649e22 |  | derived |
| power | 100 | 100 | W | stipulated |
| bath | 300 | 300 | K | stipulated |
| volumetric load | — | 1.00000e9 | W/m³ | derived |
| Smith radiative rate | 5.09911e21 | 5.09911e21 | bit/s | derived |
| one face equilibrium | 300 | 2049.26 | K | different thermal boundary |
| one face at bath | — | 0.04593 | W | derived |
| all faces at bath | — | 0.110232 | W | derived |
| conductive erasure ceiling | — | 3.48313e22 | bit/s | derived |
| conductive to radiative rate | — | 6.83087 |  | derived |
| storage | 4.88000e20 | 4.88000e20 | bit | stipulated |
| storage density | — | 4.88000e21 | bit/cm³ | derived |
| carbon atoms per bit | — | 36.1987 |  | derived |
| Bekenstein enclosing half diagonal | — | 6.42998e37 | bit | derived |
| phonon channel | 8.77000e23 | 8.77419e23 | bit/s | derived |
| phonon equilibrium | 300 | 15.879 | K | saturated acoustic channel |
| phonon flux at bath | — | 1.27407e7 | W | derived |

## 3. Canon cells and their reconstruction

The source column gives the published value where available. Each comparison uses the units printed in that row. The one-second storage convention assigns one bit of memory per op/s of capacity through S2. Cube dimensions follow from volume. Redundant backups scale in volume with the number of copies. The packaged dimensions include the casing and auxiliary data. [Toposophic Level and Brain Size](https://www.orionsarm.com/eg-article/4a53a8f690f09)

### S0 Near-Baseline Human

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| volume | 1500 | 1500 | cm³ | stipulated |
| mass | 1.5 | 1.5 | kg | stipulated |
| bulk density | — | 1000 | kg/m³ | derived |
| cube side | 11.5 | 11.4471 | cm | derived |
| speed | 1.00000e18 | 1.00000e18 | op/s | free |
| storage | 1.00000e18 | 1.00000e18 | bit | free |
| triplicate backup side | 3 | 3 | mm | stipulated |
| triplicate backup volume | — | 27 | mm³ | derived |
| backup density | — | 1.11111e20 | bit/cm³ | derived |
| carbon atoms per backup bit | — | 1587.59 |  | derived |
| packaged backup | 1 | 1 | cm³ | stipulated |
| erasure ceiling at 20 W and 310 K | — | 6.74155e21 | bit/s | derived |
| erasure headroom | — | 6741.55 |  | derived |

### S0 Turingrade AI

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| volume | 150 | 150 | cm³ | stipulated |
| mass | 527 | 527.25 | g | derived |
| mass with OA density | — | 528 | g | derived |
| maintenance mass fraction | 75 | 75 | % | stipulated |
| cube side | 5.3 | 5.31329 | cm | derived |
| speed | 1.00000e18 | 1.00000e18 | op/s | derived |
| storage | 1.00000e18 | 1.00000e18 | bit | derived |
| triplicate backup side | 3 | 3 | mm | stipulated |
| triplicate backup volume | — | 27 | mm³ | derived |
| backup density | — | 1.11111e20 | bit/cm³ | derived |
| carbon atoms per backup bit | — | 1587.59 |  | derived |
| packaged backup | 1 | 1 | cm³ | stipulated |

### S0 Superturingrade AI

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| volume lo | 165 | 165 | cm³ | stipulated |
| mass lo | 580 | 580.8 | g | derived |
| cube side lo | 5.8 | 5.48481 | cm | cube root slip |
| speed lo | 1.10000e18 | 1.10000e18 | op/s | stipulated |
| storage lo | — | 1.10000e18 | bit | derived |
| backup side lo | 3.1 | 3.09684 | mm | derived |
| packaged volume lo | 1 | 1 | cm³ | stipulated |
| volume hi | 375 | 375 | cm³ | stipulated |
| mass hi | 1300 | 1320 | g | derived |
| cube side hi | 7.2 | 7.21125 | cm | derived |
| speed hi | 1.00000e20 | 1.00000e20 | op/s | stipulated |
| storage hi | — | 1.00000e20 | bit | derived |
| backup side hi | 14.4 | 13.9248 | mm | derived |
| packaged volume hi | 125 | 125 | cm³ | stipulated |
| volume factor lo | — | 1.1 |  | derived |
| volume factor hi | — | 2.5 |  | derived |
| maximum packaged side | — | 5 | cm | derived |
| high cube area | — | 312.013 | cm² | derived |
| volume of printed low side | — | 195.112 | cm³ | derived |
| high side from rounded low backup | — | 14.3889 | mm | derived |
| high end minimum 300 K erasure power | — | 0.287098 | W | derived |
| high end cube 300 K blackbody | — | 14.3307 | W | derived |

The S1 upload processor fixes a compute density. Multiplying that density by the stipulated cube volume determines the speed ratio to S0. For the backup we infer the density from the printed storage and single-copy volume. Using the rounded sub-S1 volume already explains its approximate side length.

### S1 Hyperturing

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| cube side | 25 | 25 | cm | stipulated |
| volume | 15625 | 15625 | cm³ | derived |
| mass | 55 | 55 | kg | derived |
| speed | 1.56000e22 | 1.56250e22 | op/s | derived |
| storage | 1.56000e22 | 1.56250e22 | bit | derived |
| ratio to baseline | — | 15625 |  | derived |
| biological equivalent mass | — | 68.75 | kg | derived |
| biological equivalent volume | — | 62500 | cm³ | derived |
| minimum erasure power at 300 K | — | 44.859 | W | derived |
| surface area | — | 0.375 | m² | derived |
| blackbody at 300 K | — | 172.238 | W | derived |
| backup volume 1x | 8.814 | 8.814 | cm³ | stipulated |
| backup density | — | 1.76991e21 | bit/cm³ | derived |
| fraction of carbon sites | — | 1.00193 | % | derived |
| backup side single | 2.07 | 2.06565 | cm | derived |
| backup side triple | 3 | 2.97919 | cm | derived |
| sub S1 processor | 1 | 1 | cm³ | stipulated |
| sub S1 backup volume | 0.6 | 0.565 | mm³ | derived |
| sub S1 backup side | 0.85 | 0.826703 | mm | derived |
| side of rounded sub S1 volume | — | 0.843433 | mm | derived |

The S2 reconstruction allocates one working copy of the published state alongside the compute chips. The shell temperature assumes the entire input power leaves through the six support faces. Refrigeration from the chip bath would consume part of this budget. At sub-S2 scale the quoted S1 chip count uses the printed S1 storage. The S0 additive-volume check allows fractional chips, as a divisible-material estimate. Whole independently packaged chips have a different minimum size.

### S2 High Transapient

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| chips | 1.00000e6 | 1.00000e6 |  | stipulated |
| support side | 50 | 50 | m | stipulated |
| compute volume | — | 100000 | cm³ | derived |
| power | — | 1.00000e8 | W | derived |
| support area | — | 15000 | m² | derived |
| support temperature | — | 585.564 | K | derived |
| conductive ceiling at 300 K | — | 3.48313e28 | bit/s | derived |
| speed | 5.10000e27 | 5.09911e27 | op/s | derived |
| storage | 5.10000e27 | 5.10000e27 | bit | derived |
| on chip storage | — | 4.88000e26 | bit | derived |
| backup volume 1x | 1.045 | 1.04508 | m³ | derived |
| backup side single | 1.015 | 1.01481 | m | derived |
| backup side triple | 1.46 | 1.4636 | m | derived |
| active volume | 1.14510e6 | 1.14508e6 | cm³ | derived |
| active mass | 4031 | 4030.69 | kg | derived |
| sub S2 S1 whole chips | 32 | 32 |  | derived |
| whole chips for unrounded S1 storage | — | 33 |  | derived |
| sub S2 S1 volume | 3200 | 3200 | mm³ | derived |
| sub S2 S1 side | 1.5 | 1.47361 | cm | derived |
| sub S2 S1 triplicate side | 2.15 | 2.12532 | cm | derived |
| sub S2 S0 memory | — | 0.204918 | mm³ | derived |
| sub S2 S0 fractional compute | — | 0.0196113 | mm³ | derived |
| sub S2 S0 additive volume | 0.215 | 0.224529 | mm³ | derived |
| sub S2 S0 side | 0.6 | 0.607796 | mm | derived |
| sub S2 S0 triplicate side | 0.85 | 0.876593 | mm | derived |
| triplicate side from printed volume | — | 0.864012 | mm | derived |

The S3 working memory occupies one percent of the stated total volume. Its printed memory conflicts with both its own backup prose and a single-bit-per-atom encoding. The printed broadcast rate reconstructs by applying the chip’s acoustic multiplier. Outside the surface the available thermal channel is electromagnetic. The backup calculation gives both the unrounded reconstruction and the duration obtained from the article’s rounded prose storage. Throughout the tables a light diameter $D=2R/c$ is a one-way crossing between antipodes, equal in flat space to a center–surface–center round trip. An antipode-to-antipode round trip takes $2D=4R/c$. Strong-field entries give the flat geometric lower bound.

### S3 Moon-Brain

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| radius | 2000 | 2000 | km | stipulated |
| mass | 7.00000e21 | 7.00000e21 | kg | stipulated |
| surface area | — | 5.02655e13 | m² | derived |
| light diameter | — | 0.0133426 | s | derived |
| volume | 3.35000e10 | 3.35103e10 | km³ | derived |
| mean density | — | 208.891 | kg/m³ | derived |
| diamond volume fraction | — | 5.9344 | % | derived |
| Schwarzschild radius | — | 10.3966 | µm | derived |
| uniform central pressure | — | 24.3985 | MPa | derived |
| blackbody power at 1000 K | — | 2.85024e18 | W | derived |
| speed | 2.97000e38 | 2.97833e38 | op/s | derived |
| memory volume | — | 3.35103e23 | cm³ | derived |
| storage table cell | 1.64000e55 | 1.63530e45 | bit | conflicts with prose and atomic encoding |
| backup data storage | 1.64000e45 | 1.63530e45 | bit | derived |
| table to prose ratio | — | 1.00000e10 |  | derived |
| carbon atoms | — | 3.51292e47 |  | derived |
| printed bits per atom | — | 4.66849e7 |  | derived |
| Bekenstein | — | 3.60767e71 | bit | derived |
| chip acoustic multiplier | — | 172.073 |  | derived |
| rate using chip multiplier | — | 5.12490e40 | bit/s | derived |
| surface comm rate | 5.12000e40 | 3.97111e38 | bit/s | vacuum photon ceiling |
| backup at printed rate | — | 8.89757 | h | derived |
| backup reconstructed | — | 47.6621 | days | derived |
| backup rounded prose storage | — | 47.799 | days | derived |
| power for printed vacuum rate | — | 1.85649e21 | W | derived |
| temperature for printed vacuum rate | — | 5051.88 | K | derived |

## 4. Extending the hierarchy

The comparison uses three independently optimized workloads. Aggregate counts independent operations, Integrated allows pipelined lanes to overlap their distant dependencies, and Coherent limits the physical clock of every active lane to one operation per one-way diameter crossing. The radiator, power supply, clock period and participating hardware share one budget. An orbital assembly can continue to gain parallel throughput after a single FC8 body crosses its phase boundary. The integrated rate also pays for state in flight and for cross-system dependencies. The numerical curves, crossover intervals and their workload dependence are in [Mind Frontier](MIND_FRONTIER.md).

These comparisons assign the entire listed mass to a new design. S2 uses the published active mass as the total allowance. S5 and S6 include their fuel. The last two columns give the pipelined design’s light limit $c/(2R)$ and the coherent design’s whole-state turnover limit $\min[c/(2R),\alpha/\tau]$. Both count layers per distant second.

| Comparison budget | Total kg | Aggregate op/s | Pipelined op/s | Coherent op/s | Integrated light limit (layers/s) | Coherent turnover limit (layers/s) |
|---|---:|---:|---:|---:|---:|---:|
| S0 Turingrade | 5.27e-1 | 1.82e23 | 1.82e23 | 1.82e23 | 1.49e8 | 1.41e7 |
| S1 | 5.50e1 | 1.89e25 | 1.89e25 | 1.89e25 | 1.46e7 | 1.41e7 |
| S2 active mass | 4.03e3 | 1.39e27 | 1.39e27 | 1.38e27 | 1.70e6 | 1.74e6 |
| S3 | 7.00e21 | 2.41e45 | 5.18e42 | 5.54e40 | 4.14e1 | 4.14e1 |
| S4 Jupiter mass | 1.90e27 | 6.53e50 | 4.14e45 | 3.98e43 | 1.05e-1 | 1.05e-1 |
| S5 hypernode | 1.93e30 | 6.64e53 | 1.32e47 | 1.32e45 | 3.29e-3 | 3.29e-3 |
| S6 cluster | 1.37e33 | 4.72e56 | 3.52e48 | 3.52e46 | 1.23e-4 | 1.23e-4 |

Sandberg’s Zeus specifies both mass and radius. Its mean density falls below the zero-pressure density of solid diamond. The homogeneous solid TOV solution therefore has a smaller radius. To fit both specifications we also solve a barotrope with persistent internal space, $\rho_{bulk}(P)=f\rho_C(P)$, and solve for $f$. This effective closure describes one possible wiring interior. Pore stability requires a material model of its own. Neither pressure calculation calls for a carbon phase transition. The wiring estimate uses the surface mean chord, link cross section, mean degree, fraction of distant links and node volume in Sandberg’s appendix. The processing and storage maxima there allocate the same nodes to alternative uses. [Sandberg, Appendix 10](https://www.orionsarm.com/fm_store/Brains2.pdf)

### Sandberg · Zeus

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| radius | 9000 | 9000 | km | stipulated |
| mass | 1.00000e25 | 1.00000e25 | kg | stipulated |
| mean density | — | 3274.79 | kg/m³ | derived |
| uniform central pressure | — | 121.428 | GPa | derived |
| solid TOV radius | — | 8472.83 | km | derived |
| solid TOV pressure | — | 170.834 | GPa | derived |
| fitted volume fraction | — | 85.1242 | % | derived |
| fitted TOV radius | — | 9000 | km | derived |
| fitted TOV pressure | — | 131.94 | GPa | derived |
| light diameter | — | 0.0600415 | s | derived |
| wiring to node volume | 2200 | 2222.22 |  | derived |
| cortex thickness | — | 1349.6 | m | derived |
| net radiation into 3 K | 1.00000e10 | 1.01005e10 | W | derived |
| erasure at rounded power | 2.60000e32 | 2.61235e32 | bit/s | derived |
| all processing upper estimate | 1.00000e49 | 1.00000e49 | op/s | stipulated |
| all storage upper estimate | 1.00000e47 | 1.00000e47 | bit | stipulated |

Uranos spends a fraction of intercepted starlight as work. The relevant radiating area depends on which fraction of the stellar energy has to leave that surface. The chord average assumes points uniformly distributed over a spherical surface.

### Sandberg · Uranos

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| mass | 1.70000e26 | 1.70000e26 | kg | stipulated |
| radius | 1 | 1 | AU | stipulated |
| work power | 3.00000e25 | 3.00000e25 | W | stipulated |
| collector temperature | 395 | 395 | K | stipulated |
| isothermal erasures | 7.90000e45 | 7.93625e45 | bit/s | derived |
| area for work heat at 395 K | — | 2.17331e22 | m² | derived |
| full shell temperature at work power | — | 208.263 | K | derived |
| processing estimate | 1.00000e51 | 1.00000e51 | op/s | stipulated |
| storage estimate | 1.00000e52 | 1.00000e52 | bit | stipulated |
| light diameter | — | 998.01 | s | derived |
| random surface chord delay | 660 | 665.34 | s | derived |

Chronos places the core inside even the extremal Kerr coordinate horizon for the proposed mass. The Newtonian speed comparison diagnoses the breakdown of its rotational-support argument. A collection of orbiting compact objects requires a fresh size and latency calculation.

### Sandberg · Chronos

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| core mass | 5.00000e35 | 5.00000e35 | kg | stipulated |
| radius | 100 | 100 | km | stipulated |
| target density | 1.00000e20 | 1.00000e20 | kg/m³ | stipulated |
| mass in solar units | — | 251450 | solar masses | derived |
| Schwarzschild radius | — | 742616 | km | derived |
| horizon to radius | — | 7426.16 |  | derived |
| extremal Kerr coordinate radius | — | 371308 | km | derived |
| Newtonian circular speed over c | — | 60.935 |  | derived |
| assumed temperature | 1.00000e9 | 1.00000e9 | K | stipulated |
| estimated luminosity | 1.00000e39 | 1.00000e39 | W | stipulated |
| quoted erasures | 7.00000e53 | 7.00000e53 | bit/s | stipulated |
| quoted gates | 1.00000e85 | 1.00000e85 | op/s | stipulated |
| quoted memory | 5.00000e61 | 5.00000e61 | bit | stipulated |

For comparison with the original compact S6 example, take a stationary black surface at the Schwarzschild ISCO. With $u=R_s/R$ the lapse is $\alpha=\sqrt{1-u}$. Inside the photon sphere the critical outward cone admits a Lambertian flux fraction $f=\sin^2\chi_c=27u^2(1-u)/4$, by integrating $\cos\chi\,d\Omega$. At and outside the photon sphere the entire outward hemisphere escapes. At the ISCO the remaining capture cone points inward. A static surface at this radius and an orbiting emitter have different rest frames.

For an empty sky, $P_\infty=\alpha^2 f\sigma A T_{loc}^4$ with $A=4\pi R^2$, and $T_\infty=\alpha T_{loc}$. Returning rays do not remove heat. Local net heat disposal is $P_\infty/\alpha^2$ per proper second. Multiplication by $d\tau/dt=\alpha$ gives $P_\infty/(k_B T_\infty\ln2)$ erasures per distant second. The Bekenstein expression at the shell is a formal comparison in strong gravity. The entropy of the horizon uses the black-hole area law.

### S6b · static ISCO radiator

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| mass | 1.98847e31 | 1.98847e31 | kg | stipulated |
| Schwarzschild radius | — | 29533.4 | m | derived |
| photon sphere | — | 44300.1 | m | derived |
| ISCO | — | 88600.2 | m | derived |
| areal surface | — | 9.86459e10 | m² | derived |
| lapse | — | 0.816497 |  | derived |
| outward escape fraction | — | 1 |  | derived |
| luminosity at infinity | 1.00000e31 | 1.00000e31 | W | stipulated |
| local net power | — | 1.50000e31 | W | derived |
| flat space temperature | — | 6.50245e6 | K | derived |
| local temperature | — | 7.19615e6 | K | derived |
| Tolman temperature at infinity | — | 5.87563e6 | K | derived |
| erasures per proper second | — | 2.17812e47 | bit/s | derived |
| erasures per infinity second | — | 1.77843e47 | bit/s | derived |
| photon egress at infinity | — | 2.37124e47 | bit/s | derived |
| flat diameter time lower bound | — | 5.91077e-4 | s | derived |
| rest energy gate ceiling at infinity | — | 8.80884e81 | op/s | derived |
| formal Bekenstein at shell | — | 4.53997e79 | bit | derived |
| horizon entropy | — | 1.51332e79 | bit | derived |

The hypernode has separate budgets for building material, processor mass and fuel. Powering the quoted S2 population and powering every gram as a full-power chip are different operating points. The lifetime calculation uses Julian years. The source column in the lifetime and specific-power comparisons records the previous audit’s estimates. [Matrioshka Hypernode](https://www.orionsarm.com/eg-article/484737879bb05)

### Find 7 · Matrioshka Hypernode

| Quantity | Source | Reconstruction | Unit | Basis |
|---|---:|---:|---|---|
| building material | 2.76000e28 | 2.76000e28 | kg | stipulated |
| processor mass | 2.00000e28 | 2.00000e28 | kg | stipulated |
| fuel | 1.90000e30 | 1.90000e30 | kg | stipulated |
| heavy mass fraction of sun | — | 1.388 | % | derived |
| chips from all building material | — | 7.84091e31 |  | derived |
| modosophont population rate | — | 2.77000e46 | op/s | derived |
| S1 population rate | — | 2.77680e46 | op/s | derived |
| S2 population rate | — | 2.76930e46 | op/s | derived |
| S2 population chip count | — | 5.43000e24 |  | derived |
| S2 population chip mass | — | 1.91136e21 | kg | derived |
| fraction of building mass in those chips | — | 6.92522e-8 |  | derived |
| S2 population chip power | — | 5.43000e26 | W | derived |
| S2 power in solar units | — | 1.4185 |  | derived |
| all processor chips | — | 5.68182e31 |  | derived |
| all chip power | — | 5.68182e33 | W | derived |
| all chip solar luminosities | — | 1.48428e7 |  | derived |
| fuel rest energy | — | 1.70763e47 | J | derived |
| all chip lifetime | 954000 | 952366 | yr | earlier rounded estimate |
| one sun conversion lifetime | — | 1.41358e13 | yr | derived |
| one sun fusion lifetime | — | 9.89503e10 | yr | derived |
| one sun specific power | 19 | 1.91400e7 | nW/kg | earlier audit unit error |
| one sun power per chip | — | 6.73728 | µW | derived |

## Code-Verification Ledger

Every numerical row above is rendered from a named cell in `src/table.rs`. Spaces in a printed quantity correspond to underscores in `AuditedCell.name`. The SI result is `derived_value`, the comparison is `canon_value`, and the displayed unit and scale belong to the same cell. The executable emits the same blocks with `--table-markdown`.

| Section | Rust producer and fields | Regression |
|---|---|---|
| Physical coefficients | `audit_bounds`, every named cell | `table::tests::every_published_cell`, `bounds::tests::orthogonalization_and_escape_cone` |
| Ultimate Chip | `audit_ultimate_chip` and `chip_cells`, all dimensions, powers, rates, temperatures and capacities | `table::tests::every_published_cell` |
| Human, Turingrade and Superturingrade | `audit_s0_to_s3_table`, three S0 records including backup, packaging, endpoint and thermal cells | `table::tests::every_published_cell` |
| S1, S2 and S3 | Same function, all named working state, backup, sublevel, shell and broadcast cells | `table::tests::every_published_cell` |
| Zeus, Uranos and Chronos | `audit_sandberg`, including `fitted_TOV_pressure` and `solid_TOV_pressure` from `eos::SubstrateEos` | `table::tests::every_published_cell`, `eos::tests::structure_and_turning_points` |
| S0–S6 frontier comparison | `frontier_mass_anchors`, `MassAnchor.aggregate`, `.integrated` and `.coherent` rates, integrated serial depth and coherent turnover limit | `table::tests::optimized_anchor_cells` |
| S6b | `isco_radiator` and `audit_isco`, all local and distant quantities | `table::tests::every_published_cell`, `table::tests::isco_balance_rejects_both_directions` |
| Find 7 | `audit_hypernode`, all population, luminosity, specific-power and lifetime cells | `table::tests::every_published_cell` |

**Prose-only derived numerical cells** ∅.
