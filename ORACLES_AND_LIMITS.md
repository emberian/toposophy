# Prediction, readout, fuel storage and spatial coordination

Finds 37, 75 and 81 ask how much a mind can predict and communicate. Finds 7, 65 and 47 ask how orbital storage, evolutionary search and collective turns depend on their physical or computational environment.

## 1. Find 37: Quantitative Rates for What Gods Cannot Forecast (and What They Can Steer)

Source: *Limits of Transapient Power* (`eg-article/47fae575daf11`, Stephen Inniss, 2004-09-16).

### A. Chaotic Prediction: Bits, Samples, and Ops per Extra Day of Weather
Consider a chaotic dynamical system with unstable Lyapunov exponents $\lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_u > 0\;[\text{s}^{-1}]$, initial measurement uncertainty $\delta_0$, continuous unmodeled micro-forcing $|w| \le w_0$, and acceptable forecast tolerance $\varepsilon$:

1. **Deterministic & Forced Horizon Bound**:
   $$\varepsilon \ge \delta_0 e^{\lambda_1 H} + \frac{w_0}{\lambda_1}\left(e^{\lambda_1 H} - 1\right) \quad \Longrightarrow \quad H_{\max} \le \frac{1}{\lambda_1}\ln\!\left(\frac{\varepsilon + w_0/\lambda_1}{\delta_0 + w_0/\lambda_1}\right) \quad [\text{s}].$$
2. **Sensor Information & Sample-Count Scaling per Lyapunov Time ($t_L = 1/\lambda_1$)**:
   - Covering the unstable manifold to $\pm \varepsilon_i$ at horizon $H$ requires $b(H) \ge \frac{H}{\ln 2}\sum_{i=1}^u \lambda_i + O(1)\;[\text{bit}]$ of initial-condition specification: **$\log_2 e = 1.4427\;\text{bits}$ per unstable mode per e-fold** (for $10^6$ atmospheric modes at $\lambda = 1\;\text{day}^{-1}$, $+1\;\text{day}$ demands $1.44 \times 10^6$ noiseless extra initial bits).
   - Under Gaussian sensor noise $\sigma_m$, reducing standard error $\sigma_m / \sqrt{N_{\text{samp}}}$ by $e^{-\lambda_1 \Delta H}$ multiplies simultaneous independent sensor samples by **$e^{2\lambda_1 \Delta H}$** ($7.389\times$ per e-fold; extending a $1\;\text{day}^{-1}$ weather forecast by **10 years = 3,652.5 days** requires $e^{7305} \approx 10^{3172}$ sensor samples — exceeding the $10^{80}$ baryons of the observable universe by $3{,}092$ orders of magnitude!).
3. **Compute Multiplier Gain**:
   When compute budget $F \cdot W_{\text{wall}}$ scales spatial/ensemble resolution across $d_{\text{eff}}$ active dimensions ($\delta_0 \propto \kappa^{-1/d_{\text{eff}}}$), multiplying total operations by factor $\kappa$ extends the forecast horizon by only:
   $$\Delta H(\kappa) = \frac{\ln \kappa}{d_{\text{eff}}\,\lambda_1} \quad [\text{s}].$$
   Jumping **twenty orders of magnitude** in compute from S0 ($10^{18}\;\text{op/s}$) to an S3 Moon-brain ($2.98 \times 10^{38}\;\text{op/s}$, $\kappa = 2.98 \times 10^{20}$) on $d_{\text{eff}} = 3$, $\lambda_1 = 1\;\text{day}^{-1}$ buys **$\Delta H = 15.7\;\text{extra days}$** — confirming Inniss's ten-year New London rain impossibility!

### B. Self-Prediction & Same-Level Peer Prediction (Resource-Bounded Diagonal Barrier)
For any deterministic (or bounded-error randomized) predictor $P$ running within step budget $B$ (the physical op budget available to an S-$k$ mind within decision window $\tau$), an agent $A$ of step budget $B + c$ ($c = O(1)$ negation wrapper, or an adversarial peer of equal budget $B$ using a pseudorandom commitment / mixed Nash strategy) computes `(pred, steps) = simulate_bounded(P, desc(A), B)` and takes action `¬pred` (`src/oracles.rs::diagonal_self_prediction_refutation`). Hence **exact self-prediction or adversarial peer prediction within the agent's own causal decision horizon is impossible at every toposophic level $S_k$**, independent of raw ops/s.

### C. The "Chaos Wand": Closed-Loop Trajectory Steering Rate
Inniss notes that although an archailect cannot *passively predict* weather a decade ahead, it *can* guide the system through continuous small interventions. By the **Nair–Evans–Mareels–Moran Data-Rate Theorem** and **Pesin's Identity**, holding an unstable trajectory inside a bounded target tube of radius $\varepsilon_{\text{tube}}$ requires continuous sensor-to-actuator feedback information rate strictly exceeding the Kolmogorov–Sinai entropy production rate:
$$\dot{I}_{\text{wand}} > \frac{1}{\ln 2}\sum_{\lambda_i > 0} \lambda_i \quad [\text{bit}\,\text{s}^{-1}], \qquad P_{\text{wand,logic}} \ge k_B T_{\text{act}} \sum_{\lambda_i > 0} \lambda_i \quad [\text{W}]$$
plus mechanical actuation power $P_{\text{wand,mech}} \sim \frac{1}{2} M_{\text{air}} \sum_{\lambda_i > 0} \lambda_i \sigma_{\text{pert}}^2\;[\text{W}]$ to cancel unmodeled velocity perturbations $\sigma_{\text{pert}}$ before nonlinear growth! For $10^6$ synoptic/mesoscale unstable modes at $\lambda \sim 1\;\text{day}^{-1} = 1.16 \times 10^{-5}\;\text{s}^{-1}$, the information rate is a tiny **$\dot{I}_{\text{wand}} \approx 16.7\;\text{bit/s}$**, turning an impossible $10^{3172}$-sample open-loop forecast into a trivial closed-loop control task!

---

## 2. Find 81 & Find 75: The Tipler Oracle Exchange Rate and Certificate Theorem

Sources: *Tipler Oracle* (`eg-article/48507a11adbd7`, Drashner 2007-10-05) and Forum `tid=7059` (*Operational Incompleteness*, Cognisynth & Drashner, Jan–Mar 2026).

### A. Exact Conformal Integration of a Closed $k = +1$ Friedmann Baby Universe
Model the Oracle's interior as a closed $k = +1$ Friedmann–Lemaître–Robertson–Walker 3-sphere $S^3$ of scale factor $a(t)\;[\text{m}]$, spatial volume $V_3(a) = 2\pi^2 a^3\;[\text{m}^3]$, and maximum turnaround antipodal proper diameter $D_{\max} = \pi a_{\max}\;[\text{m}]$:

1. **Matter-Dominated (Dust) Interior**:
   Turnaround ($\dot{a} = 0$ at $a = a_{\max}$) fixes $\rho_{\max} = \frac{3 c^2}{8\pi G a_{\max}^2}$, giving conserved rest mass and cycloid proper lifetime ($a(\eta) = \frac{a_{\max}}{2}(1 - \cos\eta)$, $c t(\eta) = \frac{a_{\max}}{2}(\eta - \sin\eta)$, $\eta \in [0, 2\pi]$):
   $$M_{\text{dust}} = \frac{3\pi c^2}{4 G}\,a_{\max} \quad [\text{kg}], \qquad T_{\text{dust}} = \frac{\pi a_{\max}}{c} = \frac{D_{\max}}{c} \quad [\text{s}].$$
   Integrating Margolus–Levitin $\dot{O} \le \frac{2 M_{\text{dust}} c^2}{h}$ over $[0, T_{\text{dust}}]$ yields:
   $$N_{\text{ops}}^{\text{dust}} = \frac{3\pi^2 c^3}{2 G h}\,a_{\max}^2 = \frac{3\pi}{4}\left(\frac{a_{\max}}{\ell_P}\right)^2 \quad [\text{op}]$$
   where $\ell_P = \sqrt{\hbar G / c^3} = 1.616255 \times 10^{-35}\;\text{m}$.
2. **Radiation-Dominated Interior (Conformal Cancellation Theorem!)**:
   For relativistic plasma/radiation, $u_{\text{rad}}(a) = \frac{3 c^4}{8\pi G}\frac{a_{\max}^2}{a^4}$, so instantaneous total energy $E_{\text{rad}}(a) = 2\pi^2 a^3 u_{\text{rad}}(a) = \frac{3\pi c^4}{4 G}\frac{a_{\max}^2}{a}$ **diverges as $1/a$** near both singularities ($a(\eta) = a_{\max}\sin\eta$, $\eta \in [0, \pi]$, $T_{\text{rad}} = \frac{2 a_{\max}}{c}$). Yet under $dt = \frac{a(\eta)}{c}\,d\eta$, the singular scale factor $a(\eta)$ **cancels identically**:
   $$N_{\text{ops}}^{\text{rad}} = \int_0^\pi \frac{2}{h}\left(\frac{3\pi c^4}{4 G}\frac{a_{\max}^2}{\cancel{a(\eta)}}\right)\frac{\cancel{a(\eta)}}{c}\,d\eta = \frac{3\pi^2 c^3}{2 G h}\,a_{\max}^2 = \frac{3\pi}{4}\left(\frac{a_{\max}}{\ell_P}\right)^2 \quad [\text{op}]!$$
   *(Using Lloyd's pairwise flip convention $\frac{2E}{\pi\hbar} = \frac{4E}{h}$ multiplies both dust and radiation budgets by an exact factor of $2$, giving $\frac{3\pi}{2}(a_{\max}/\ell_P)^2$; verified numerically to $< 10^{-6}$ relative error by Simpson quadrature in `src/oracles.rs`.)* Thus **isotropic closed-universe blueshift does not yield infinite Margolus–Levitin operations**, and dust and radiation interiors share the exact same geometric operation budget!
3. **Causal-Diamond Restriction from a Single Stationary Mouth**:
   Without internal shortcuts, only fluid elements inside the causal diamond $J^+(\chi=0, \eta_i) \cap J^-(\chi=0, \eta_p)$ can both depend on the injected question and return signals to the mouth before crunch. Because radial null rays satisfy $|\Delta\chi| \le \Delta\eta$, a bang-to-crunch stationary mouth reaches the antipode $\chi = \pi$ in dust — capturing exact fraction **$\frac{1}{2} + \frac{8}{3\pi^2} = 0.77019$** of $N_{\text{ops}}$ — whereas in radiation ($\eta \in [0, \pi]$) the horizon reaches only the equator $\chi = \pi/2$ at turnaround, capturing exact fraction **$\frac{1}{4} - \frac{1}{\pi^2} = 0.14868$** unless internal wormhole links couple the antipodal hemisphere.

### B. Four readouts at fixed geometry

Write $\Lambda=a_{\max}/r_0$, $A=4\pi r_0^2$ and $t_d=\pi a_{\max}/c$. The exchange rate below divides the full $2E/h$ interior operation **budget** by a specified channel **capacity**. Actual work, transmitted bits and accessible causal volume can each be smaller. For a one-shot packet, the ratio is $(3\ln2/4)\Lambda^2$. Allowing a fresh such packet every $r_0/c$ throughout $t_d$ gives $(3\ln2/4\pi)\Lambda$. The refresh cadence and lifetime are streaming assumptions.

For an optimal electromagnetic field using the aperture and launched power $P$, define $T_{\rm eff}=(P/(\sigma A))^{1/4}$. The capacity is $I_\gamma=t_d\,4P/(3k_B T_{\rm eff}\ln2)$. Both powered transmission and a blackbody at fixed temperature obey

$$
\mathcal X_\gamma=\frac{9 k_B c\ln2}{16\ell_P^2}\,\frac{\Lambda r_0 T_{\rm eff}}{P}.
$$

Eliminating $r_0$ gives $\mathcal X_\gamma=[9 k_B c\ln2/(16\ell_P^2\sqrt{4\pi\sigma})]\,\Lambda/(T_{\rm eff}\sqrt P)$. At fixed $r_0$, this scales as $P^{-3/4}$. For a thermal throat substitute $P=4\pi r_0^2\sigma T^4$, giving $\mathcal X_\gamma\propto\Lambda/(r_0 T^3)$. For a laser or X-ray transmitter $T_{\rm eff}$ parameterizes the maximum entropy flux available at that power and area. A specific coherent beam needs a modulation scheme, bandwidth and receiver to assign an achieved bit rate.

All six rows use $D_{\max}=30$ light-years, $a_{\max}=9.03433\times10^{16}$ m, $t_d=30$ Julian years and $N_{\rm ops}=7.3618\times10^{103}$. The last two evaluate the geometric readouts at $r_0=\ell_P$. A throat that actually shrinks in time needs its capacity integrated along $r_0(t)$. [Executable scenarios](src/oracles.rs)

| Readout | $r_0$ (m) | $\Lambda$ | $P$ (W) | $T_{\rm eff}$ (K) | Capacity (bits) | Budget / capacity (ops/bit) |
|---|---:|---:|---:|---:|---:|---:|
| Holographic stream | $10^{-9}$ | $9.0343\times10^{25}$ | — | — | $4.9244\times10^{78}$ | $1.4950\times10^{25}$ |
| One-shot packet | $10^{-9}$ | $9.0343\times10^{25}$ | — | — | $1.7350\times10^{52}$ | $4.2431\times10^{51}$ |
| Active photon beam, optimal coding ceiling | $10^{-9}$ | $9.0343\times10^{25}$ | $10^6$ | $3.4419\times10^7$ | $3.8323\times10^{30}$ | $1.9210\times10^{73}$ |
| Thermal glow, entropy-flux ceiling | $10^{-9}$ | $9.0343\times10^{25}$ | $7.1256\times10^{-13}$ | $1000$ | $9.3989\times10^{16}$ | $7.8326\times10^{86}$ |
| Planck-radius final packet | $1.6163\times10^{-35}$ | $5.5897\times10^{51}$ | — | — | $4.5324$ | $1.6243\times10^{103}$ |
| Planck-radius stream for 30 years | $1.6163\times10^{-35}$ | $5.5897\times10^{51}$ | — | — | $7.9590\times10^{52}$ | $9.2496\times10^{50}$ |

**Message-length bound.** An exterior observer receiving $b$ classical bits can distinguish at most $2^b$ fixed-length transcripts. A final one-way packet rules out subsequent challenge–response rounds. A short witness with a cheap verifier is one application. The counting argument also permits ordinary numerical answers, predictions and unverifiable advice. It supplies no proof that answers must belong to a particular complexity class. The Planck-radius rows extrapolate semiclassical formulas. An unmodulated equilibrium glow carries entropy without necessarily carrying a chosen answer. At 1,000 K the thermal peak wavelength is about 2.9 micrometres, much larger than the nanometre throat. The glow row assumes the continuum blackbody flux law at that area. An actual subwavelength channel requires a mode and coupling model.

## 3. Find 7 — storing a disassembled star

### What the five constraints exclude

Fix $M=1.90\times10^{30}$ kg, $t=10^{13}$ yr and $M_c=2.76\times10^{28}$ kg. Under the specified Hill-packing model, the annulus cannot hold the fuel. Under the equal-leaf, balanced binary model, **no tree meeting the fusion, circular Peters and specified spacing constraints has a hard outer orbit** at the stated disk dispersion. The steps of the exclusion are as follows. [Constraint calculation](src/oracles.rs)

1. Integrating the assumed continuum inequality $dS/(M_c+S)\le(3\pi/K^3)d\ln R$ gives $S\le M_c[(R_{\max}/R_{\min})^{3\pi/K^3}-1]$. At $K=8$, $R_{\min}=2000$ AU and $R_{\max}=1$ pc the upper mass is $2.459\times10^{27}$ kg. Moving the inner edge changes the bound.
2. Strictly sub-fusion masses $m<0.085\,M_\odot$ require $N\ge\lfloor M/(0.085 M_\odot)\rfloor+1=12$. Any binary tree of depth $L$ has at most $2^L$ leaves, so $L\ge4$.
3. For circular equal masses $t_{\rm GW}=5c^5a_1^4/(512G^3m^3)$. Thus $a_1\ge(512G^3m^3t/(5c^5))^{1/4}$. For 16 leaves this is $1.60548\times10^9$ m. Eccentricity and finite radii can tighten the floor. [Peters (1964)](https://doi.org/10.1103/PhysRev.136.B1224)
4. Imposing $a_{k+1}\ge\eta a_k$ gives $a_L\ge a_{\rm GW}\eta^{L-1}$. Substituting $m=M/2^L$ gives the exact mass exponent $3/4-\log_2\eta$. At $\eta=4.7$ and 5 it is $-1.483$ and $-1.572$, respectively. The corresponding minimum outer separations at depth four are **1.114 and 1.341 AU**. Every further balanced split increases the floor. The spacing is a design assumption. The empirical Mardling–Aarseth triple criterion depends on mass ratio, eccentricity and inclination, and its circular, prograde $q_{\rm out}=1$ value is about 3.69. [Aarseth & Mardling](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/8FEA2D8FB8AB492EF4BDEFCEA43E67D8/S0074180900207249a.pdf/regularization-tools-for-binary-interactions.pdf)
5. With the requested convention $a_{\rm hard}=GM/(2\sigma_{3D}^2)$ and $\sigma_{3D}=\sqrt3\,\sigma_{1D}$, the boundary is **0.115 AU at 35 km/s and 0.0883 AU at 40 km/s**. The convention $GM/\sigma_{3D}^2$ doubles those numbers. Either lies below the balanced-tree floor. Heggie's scattering result concerns the statistical tendency of soft binaries to disrupt. At finite encounter rate $\Gamma$, a finite interval even has a strictly positive probability $e^{-\Gamma t}$ of zero encounters in the modeled impact annulus. Unequal-mass trees and other geometries also require their own dynamical argument. [Heggie (1975)](https://doi.org/10.1093/mnras/173.3.729)

For orientation, inserting $m_*=0.5M_\odot$, $b$-space Coulomb logarithm 10, $a=10.27$ AU, $n_*=0.1\,{\rm pc}^{-3}$ and $v=60$–90 km/s into the audit's estimate $v/(40G n_*m_* a\ln\Lambda_C)$ gives **$1.37$–$2.06\times10^{13}$ yr**. At $10^{-4}\,{\rm pc}^{-3}$ these values become $1.37$–$2.06\times10^{16}$ yr if the other inputs are held fixed. This estimates the encounter timescale alone. For the specified inner pair, gravitational radiation acts earlier. A stationary solar neighborhood for ten trillion years is an imposed experiment. The original wide-binary study also included molecular clouds and distinguished impulsive encounters from diffusion. [Weinberg, Shapiro & Wasserman (1987)](https://adsabs.harvard.edu/pdf/1987ApJ...312..367W)

### The direct secular experiment

Each of the 16 bodies starts with $m=M/16$, radius $7\times10^7$ m and an inner circular separation of $3\times10^9$ m. The inner period is 3.0013 days and its isolated circular merger time is $1.2192\times10^{14}$ yr. The seven wider Jacobi orbits initially have separations $a_1\eta^k$ and circular Kepler velocities. All adjacent orbital planes initially differ by the tabulated inclination. The nodes share a line of nodes and have distinct deterministic phases. With $\eta=8$ the outer period is 33.658 yr and the separation is 10.2675 AU.

All 120 Newtonian pair interactions act on the leaves. The map splits eight inner Kepler drifts from 112 cross-pair gravitational kicks. Each inner drift includes symmetric implicit-midpoint steps of the momentum-dependent, equal-mass two-body ADM 1PN Hamiltonian. If $\nu=1/4$, $u=G(2m)/r$, and $p_r=\hat r\cdot p$, its correction per unit reduced mass is
$$
c^{-2}\left[(3\nu-1)p^4/8-u((3+\nu)p^2+\nu p_r^2)/2+u^2/2\right].
$$
The signed Yoshida composition $S(wh)S((1-2w)h)S(wh)$, $w=(2-2^{1/3})^{-1}$, raises the symmetric split to fourth order. The energy diagnostic uses this same Hamiltonian. This dominant-pair option omits relativistic cross-tier terms. A second integrator evaluates the full many-body 1PN ADM Hamiltonian in all sixteen canonical momenta, including the cross-pair velocity terms and the three-body potential $\tfrac12\sum_i m_i(\sum_{j\ne i}Gm_j/r_{ij})^2/c^2$. Its implicit midpoint step is centered between Newtonian substeps within each signed Yoshida stage. The reported time series contains all eight osculating inner eccentricities and synchronized energy errors. An osculating pericentre below two physical radii or radial overlap of sibling envelopes ends the secular interpretation. [Yoshida (1990)](https://doi.org/10.1016/0375-9601(90)90092-3) · [Lousto & Nakano, ADM equations](https://arxiv.org/abs/0710.5542)

An isolated $e=0.3$ inner pair advanced $1.21778\times10^{-6}$ rad per orbit over 64 periods. The Einstein value $6\pi G(2m)/(a_1 c^2(1-e^2))$ is $1.21777\times10^{-6}$. For a circular parent, comparing $\dot\omega_{\rm GR}$ with the adjacent quadrupole scale $n_1(a_1/a_2)^3$ gives $2.20\times10^{-5}$ at $\eta=5$ and $9.03\times10^{-5}$ at 8, initially. The physical GR torque is too weak to predict generic Lidov–Kozai quenching here.

| Tier ratio | Adjacent tilt | Gravity | Steps / inner period | Outer periods reached | Largest sampled inner $e$ | Largest sampled fractional energy error |
|---:|---:|---|---:|---:|---:|---:|
| 5 | 0.5° | Newton | 16 | 2,048 | .12590 | $1.16\times10^{-5}$ |
| 5 | 0.5° | Newton + inner 1PN | 16 | 2,048 | .15914 | $1.14\times10^{-5}$ |
| 5 | 0.5° | Full many-body 1PN | 4 macrosteps, 3 Newtonian substeps per half stage | 2,048 | .15684 | $3.57\times10^{-4}$ |
| 8 | 0.5° | Newton + inner 1PN | 16 / 32 | 2 / 2 | .013567 / .013592 | $2.51\times10^{-6}$ / $1.59\times10^{-7}$ |
| 8 | 45° | Newton | 16 | 21.19 (envelopes overlap) | .95071 | $9.63\times10^{-3}$ |
| 8 | 45° | Newton + inner 1PN | 16 | 21.48 (envelopes overlap) | .93763 | $6.41\times10^{-3}$ |
| 8 | 45° | Newton + inner 1PN | 32 | 23.49 (contact pericentre) | .95988 | $2.24\times10^{-3}$ |
| 8 | 45° | Newton + inner 1PN | 64 | 15.20 (contact pericentre) | .95594 | $2.67\times10^{-4}$ |

The full many-body 1PN calculation on the nominal inclined mobile reached a contact pericentre after 12.84 outer periods ($e_{\max}=0.963$, peak fractional energy error 0.00189, eight macrosteps per inner period with two Newtonian substeps per half stage). Alternating the tilt signs at fixed 45° adjacent inclination changed the nominal contact time to 42.22 outer periods in the inner-1PN map at 32 steps per inner period. At ratio five and the same resolution, the successive-tilt initial condition lost its hierarchy at 0.818 outer periods, while alternating tilts reached contact pericentre at 3.224. At ratio five and 16 steps per inner period the near-scattering energy error reaches order unity in the 1PN run. Its ejection energy is numerically unresolved. At 64, 128 and 256 steps the envelope criterion trips at 0.822, 0.840 and 0.828 outer periods, with peak fractional energy errors $5.0\times10^{-7}$, $4.1\times10^{-9}$ and $4.9\times10^{-8}$. The early loss of the original compact hierarchy survives this check. The inclined trajectories terminate at the stated geometric thresholds before 2,048 periods.

The compact near-coplanar trajectories cover 8,315 years. Over two nominal near-coplanar outer periods, halving the timestep reduces the energy error by a factor of 15.8. In the inclined nominal runs the orbital hazard persists under refinement while its time and type change. The data support large eccentricity excitation and fail to establish a precise collision epoch. An osculating contact threshold interrupts integration before an actual finite-radius collision. Comparing the long compact Newtonian and 1PN runs also gives no evidence for generic suppression of the eccentricity peak.

### Galactic encounters and engineering costs

The event clock is Poisson with $\Gamma=\pi(b_{\max}^2-b_{\min}^2)n_*\langle v\rangle$. Impact parameters are uniform in area, directions isotropic, and incident speeds are **flux weighted**. For a Maxwell relative-speed population with component dispersion $\sigma$, $v^2/(2\sigma^2)$ at an encounter has a Gamma$(2,1)$ distribution. Here $\sigma=40$ km/s, $m_*=0.5 M_\odot$, $b_{\min}=0$ and $b_{\max}=256$ AU unless specified. All 15 orbits see the **same** passer. The differential impulse is formed from regularized test-particle hyperbolic impulses on the leaves. Slow distant passages ($b>3a$, $nb/v>3$, angular frequency $n$) use the integrated, orbit-averaged tidal quadrupole. At equal component masses the secular octupole vanishes. The slow map rotates angular momentum and changes pre-existing eccentricity at fixed semimajor axis. It omits the exponentially small nonsecular excitation of an initially circular equal-mass pair. Between events, the orbit-averaged Peters equations evolve $a,e$ with fractional $a$ steps of at most 0.005. [Heggie & Rasio (1996)](https://arxiv.org/abs/astro-ph/9506082)

The long calculation takes its osculating elements from two directly integrated outer periods at $0.5^\circ$ and 32 steps per inner orbit. It randomizes mean anomalies at encounters. It omits inter-encounter conservative secular torques, tides, stellar evolution, clouds and close three-body exchanges. Retention requires all original pairs to stay bound, above contact and radially hierarchical. This is stricter than retention of any bound remnant. The survival fractions below are conditional on this encounter model. The direct integrations cover a separate and much shorter timescale.

| Placement and separation | Encounters in 512 histories | Passive retained at $10^{13}$ yr (95% Wilson interval) | Controlled within fuel-energy allowance |
|---|---:|---:|---:|
| Disk, $\eta=8$, 10.27 AU | 162,001 | 483/512 = 94.3% (92.0–96.0%) | 504/512 |
| Halo, $\eta=8$, same relative velocities | 171 | 512/512 = 100% (99.3–100%) | 512/512 |
| Disk, $\eta=5$, 2.51 AU | 162,001 | 503/512 = 98.2% (96.7–99.1%) | 510/512 |
| Disk, $\eta=8$, $b_{\max}=512$ AU | 647,611 | 478/512 = 93.4% (90.9–95.2%) | 505/512 |

Each row uses seed 0x57a275 and 512 independent stellar histories. Quantiles use the sorted order statistic at zero-based index $\lfloor512p\rfloor$. The halo comparison changes density alone. Doubling the impact cutoff multiplies the expected number of encounters by four. In the nominal disk, 22 histories first lost a bound pair and seven first crossed sibling envelopes. The two-period handoff changes the nominal disk count from 477/512 for exactly circular independent initial orbits to 483/512 for the directly evolved state. The ideal controller cancels the modeled differential accelerations in every history. The final column counts histories in which the controller completes the interval with exhaust kinetic energy at most $10^{-8}Mc^2$ at exhaust speed 100 km/s. That allowance is an explicit engineering choice. The intervals quantify sampling uncertainty within the model.

**Placement.** For a prescribed boost from rest to $v$, let $s=c\,\mathrm{atanh}(v/c)$. Ideal directed exhaust at rest-frame speed $u$ costs the fraction $1-\exp(-s/u)$ of initial mass. At 250 and 400 km/s a photon rocket converts **0.08336% and 0.13334%** of initial mass to directed light. A mass-ejecting engine at $u=0.03c$ expends **2.741% and 4.350%**, respectively. A Shkadov mirror with net thrust $F=\chi L/c$ instead converts $1-\exp[-s/(\chi c)]$ to light. At $\chi=0.5$ and hydrogen fusion yield 0.007, this requires processing **23.8% or 38.1%** of the initial stellar mass, retaining the ash. At a constant solar luminosity the illustrative energy budgets for a $1.90\times10^{30}$ kg system take **23.6 or 37.7 billion years**. That processed hydrogen is unavailable as unburned fuel after disassembly. Retaining the full specified inventory would require extra starting fuel or an external energy source. An actual trajectory needs a Galactic potential, a burn history and stellar evolution. A quoted boost alone specifies none of these. [Badescu & Cathcart](https://www.dynamical-systems.org/zwicky/stellarengines.pdf)

**Station-keeping.** A counterfactual controlled copy follows a circular mobile through the same passes. At each leaf it applies $-(\mathbf a_i-\bar{\mathbf a})$ continuously, preserving relative motion in the freely falling frame. Common Galactic drift is allowed. The measurement sums $\int|\mathbf a_i-\bar{\mathbf a}|\,dt$ per leaf, then averages with equal masses. Each passage uses $t=(b/v)\tan u$ and midpoint quadrature in $u$. This charges for opposing a slow tide even when its net impulse is small. It assumes unlimited instantaneous thrust, a passing point star on a straight path, and separate control of intrinsic dynamics. The alternative controller also cancels the common acceleration from the sampled stars, holding the prescribed Galactic track. Finite thrust and direct stellar collisions are outside both models.

In the nominal disk the mass-weighted cumulative trim has median **3,556 m/s**, 5th–95th percentiles **2,111–10,188 m/s**, and mean **4,753 m/s** using 64 quadrature panels. At 32 panels the median is 3,557 m/s and mean 4,698 m/s. The largest impulses affect the mean disproportionately. Extending the encounter radius to 512 AU gives a median of 4,186 m/s at 32 panels. The halo median is zero in this truncated field, with mean 1.92 m/s over all histories.

For each leaf, a rocket with exhaust speed $u$ spends mass fraction $f_i=1-\exp(-\Delta v_i/u)$ in the small-burn limit, with exhaust kinetic energy fraction $f_i[1-\sqrt{1-u^2/c^2}]$. Average those fractions over the 16 leaves. For $u=100$ km/s the median nominal disk history needs **3.493% of initial mass** and **$1.944\times10^{-9}Mc^2$** in exhaust kinetic energy at unit conversion efficiency. The latter is small, while the propellant is substantial. A perfectly directed photon engine at the median trim would instead expend about $1.19\times10^{-5}Mc^2$. Holding the Galactic track raises the median cumulative trim to **53,478 m/s**, the mass expenditure to **41.42%**, and the exhaust energy fraction to **$2.304\times10^{-8}$** for the same 100 km/s engine. With a 512 AU cutoff the track-holding trim reaches 107,123 m/s. The absolute trim is particularly sensitive to distant perturbers. These are propulsion budgets for prescribed trajectories. Significant propellant depletion would change the gravitational potential unless mass were replenished, and the costs depend on feedback bandwidth and engine efficiency.

For circular orbits, separately offsetting intrinsic GW loss at fixed $a$ costs $v_{\rm leaf}t/(8t_{\rm GW})$ per tier, from orbital work or angular momentum balance. At $\eta=8$ summing the four magnitudes gives an upper budget of **373.0 m/s** (372.6 m/s at the innermost tier). The reported flyby costs above and the controlled retention test exclude this separate term.

## 4. Find 65 — coarse search and uplift

The high-level genotype has 24 fine bits in eight triplets. A triplet's majority is its macro bit. Uplift preserves each fine triplet whose majority already matches and complements each differing triplet. All 256 macro configurations therefore have a fine representative, and projecting an uplift always returns the requested macro configuration. [Model and equal-budget runs](src/diversification.rs)

A smooth landscape has additive fine loci. In the modular landscape each fine contribution reads all nine bits in its own macro module and two partner modules ($K_{\rm fine}=8$). Its table combines a shared macro contribution of weight 0.60 with independent fine detail of weight 0.40. In the random landscape each fine term instead reads its own bit and eight randomly selected fine loci. Each rugged coarse term conditions the three corresponding fine contributions on three macro votes ($K_{\rm coarse}=2$) and averages over compatible fine assignments. This equals the full conditional mean in the modular case. In the random case dependencies outside the chosen macro neighborhood are marginalized. Both policies receive the same immutable tables.

A specialist evaluation costs eight modeled operations and a macro evaluation costs one. The specialist spends 4,096 operations on 512 fine evaluations. The mixed policy spends exactly the same budget on **450 fine and 496 coarse evaluations**, including initial evaluations, macro search, 31 uplifts and their refinements. Both start at the same ancestor. Construction of the shared landscape is common to both policies. Operation prices specify an economic model rather than measured processor instructions.

| Geometry | Fine-only final best | Sanctuary final best | Paired difference ± standard error |
|---|---:|---:|---:|
| Smooth | 0.668897 | 0.668883 | $-0.000014\pm0.000014$ |
| Modular rugged | 0.680669 | 0.710861 | $+0.030192\pm0.003547$ |
| Random rugged | 0.701385 | 0.713398 | $+0.012012\pm0.003515$ |

These are 128 paired, independently seeded landscapes per geometry. The largest measured gain occurs where macro structure predicts fine fitness. The mixed policy also refines a separate explorer, so its gain against a single incumbent includes the effect of additional search branches. The experiment makes no global-optimum claim for the $2^{24}$-state fine landscape.

## 5. Find 47 — how long does a spatial swarm take to turn?

A local cue reaches a sensing plane at $x=0$ in a periodic sheet or volume. Agents occupy fixed spatial cells of side $s=\rho_a^{-1/d}$, have sensing range $r_s=1.5s$, and update synchronously once per $\tau_{\rm hop}$. The spatial cell key gives a reusable radius graph in linear time at fixed density and range. The 2D graph has eight neighbors, the 3D graph eighteen. Headings rotate in the same plane in both habitats. Diffusion averages local unwrapped angles, including the agent's own. Relay copies the freshest local timestamp and heading. Optical or acoustic carrier speed enters through the achievable hop cadence. [Spatial dynamics](src/swarm.rs)

**Exact turn law for this graph.** Consider a persistent quarter-turn applied only at $x=0$. Write $L$ for the number of sites along $x$. On the identical cross-sections of the noiseless graph the residual heading obeys

$$
u_x(t+1)=w u_{x-1}(t)+(1-2w)u_x(t)+w u_{x+1}(t),\quad u_0=u_L=0.
$$

Counting neighbors gives $w=3/9$ or $5/19$. Multiplication by $\sin(\pi x/L)$ and summation shows that the first-mode projection shrinks by **exactly** $\lambda=1-4w\sin^2(\pi/(2L))$ every hop. Its first e-fold takes $H_D=\lceil-1/\ln\lambda\rceil$ hops. The relay can cross at most one plane per hop and a nearest-plane path exists to every site. Its last arrival takes **exactly** $H_R=\lfloor L/2\rfloor$ hops. These observables specify the physical meaning of a turn. The constants depend on the stimulus, threshold, topology and update rule.

For bounded aspect ratio $H_D\sim L^2/(w\pi^2)$ and $H_R\sim L/2$. More generally a local isotropic kernel has diffusivity proportional to its mean squared hop length per unit time. At fixed dimension and homogeneous density, $k_{\rm nbr}\propto \rho_a r_s^d$, giving $T_D\propto\tau_{\rm hop}(N/k_{\rm nbr})^{2/d}$ and $T_R\propto\tau_{\rm hop}(N/k_{\rm nbr})^{1/d}$ for families of geometrically similar kernels. A timestamp relay models ballistic information transfer. Measurements of propagating turns in starling flocks motivate comparing that transport class with diffusion. [Attanasi et al.](https://arxiv.org/abs/1303.7097)

**Exact threshold for tracking a deadline.** Let $B=\lfloor\tau_{\rm env}/\tau_{\rm hop}\rfloor$. For square or cubic populations the first failing population is $(\min\{L\ge3:H(L)>B\})^d$. For diffusion with $B>0$, failure means $4w\sin^2(\pi/(2L))<1-e^{-1/B}$. For relay it means $L\ge 2B+2$. Equal neighbor counts alone do not specify a threshold for arbitrary graphs. A missed deadline can coexist with nearly perfect global alignment on a stale heading.

| $N$ | 2D $L$ | Diffusive hops | Relay hops | Noisy $M_D,M_R$ | 3D $L$ | Diffusive hops | Relay hops | Noisy $M_D,M_R$ |
|---:|---:|---:|---:|---|---:|---:|---:|---|
| 100 | 10 | 31 | 5 | .893, .707 | 5 | 10 | 2 | .869, .722 |
| 1,000 | 40 | 487 | 20 | .944, .707 | 10 | 39 | 5 | .893, .706 |
| 10,000 | 100 | 3,040 | 50 | .958, .705 | 25 | 241 | 12 | .929, .706 |
| 100,000 | 400 | 48,634 | 200 | .986, .704 | 50 | 963 | 25 | .949, .707 |
| 250,000 | 500 | 75,991 | 250 | .989, .721 | 100 | 3,851 | 50 | .961, .706 |

Each entry uses exactly $N$ agents in the most compact admissible integer box (minimizing its longest side). Quiet turn times were time-stepped on the exact plane partition and checked against the discrete laws. The full-agent relay reached the last site on the predicted hop for all ten boxes. Full-agent quiet diffusion also reproduced $\lambda^t$ through the smaller of 64 hops and one e-fold. The noisy columns are full-agent runs with opposite cues at $x=0,L/2$, switching every 24 hops, uniform per-update angular noise in $[-0.025,0.025]$ rad, seed 47 and 96 hops. $M=|\sum_i(\cos\theta_i,\sin\theta_i)|/N$. At 250,000 agents the 2D diffusive swarm has $M=0.989$ while its mean cosine alignment to the current $x=0$ cue is only 0.036. At the same size, reversing the competing cues by 180° instead of 90° gave $(M_D,M_R)=(0.966,0.226)$ in 2D and $(0.876,0.00023)$ in 3D. In the 3D relay only 3.33% of neighbor pairs differed by over 90° despite the near-zero global order. The swarm formed locally aligned domains with opposing headings. Thus environmental structure can destroy global order at 250,000 while a uniform cue on the same graph coordinates every agent in 50 hops.

| Formal population on the same regular geometry | $L$ | Exact diffusive hops | Exact relay hops |
|---|---:|---:|---:|
| Sheet, $3163^2=10,004,569$ | 3,163 | 3,041,025 | 1,581 |
| Sheet, $10^{12}$ | 1,000,000 | 303,963,550,927 | 500,000 |
| Volume, $216^3=10,077,696$ | 216 | 17,964 | 108 |
| Volume, $10^{12}$ | 10,000 | 38,502,050 | 5,000 |

The last table evaluates the proved finite-size laws without allocating those populations. For an illustrative insect sheet, the order-of-magnitude substitution $k=10$, hop time 0.1 s and environmental time 100–1,000 s yields $10^4$–$10^5$ by the bare diffusive scaling. With the explicit eight-neighbor kernel the first failing square populations are 3,364 and 33,124. For a 3D optical micro-drone example with $s=1$ m, $r_s=1.5$ m, 1 ms end-to-end local updates and a 1 s deadline, the 18-neighbor kernel gives **132,651** agents for diffusion and **8,024,024,008** for relay. These are specified engineering cadences. The results supply no universal size transition at ten million agents.

### Reproducing the trajectories

The reported runs used a native optimized x86-64 build. Chaotic event epochs can change with floating-point implementation as well as timestep. The ordinary library tests cover units, projections, operation accounting, periastron advance and the graph spectrum. The longer release-mode trajectory runs are available individually.

```sh
export RUSTFLAGS="-C target-cpu=native"
cargo test --release --lib oracles::mobile_runs::secular_histories -- --exact --ignored --nocapture
cargo test --release --lib inclined_secular_histories -- --ignored --nocapture
cargo test --release --lib folded_inclinations -- --ignored --nocapture
cargo test --release --lib eih_histories -- --ignored --nocapture
cargo test --release --lib compact_encounter_refinement -- --ignored --nocapture
cargo test --release --lib orbit_refinement -- --ignored --nocapture
cargo test --release --lib field_histories -- --ignored --nocapture
cargo test --release --lib multiscale_landscapes -- --ignored --nocapture
cargo test --release --lib spatial_turns -- --ignored --nocapture
```

The public library also exposes trajectories directly. Each row of `samples` contains all eight inner eccentricities. The encounter handoff returns `None` when the direct integration ended before its requested endpoint.

```rust
use toposophy::oracles::{evolve_fuel_mobile, flybys_after_mobile, EncounterField};

let tree = evolve_fuel_mobile(8.0, 0.5, true, 2, 32);
for row in &tree.samples {
    println!("{} {} {}", row.outer_orbits, row.inner_e[0], row.relative_energy_error);
}
let histories = flybys_after_mobile(&tree, EncounterField::disk(), 0x57a275, 512, 64)
    .expect("tree reached the encounter handoff");
let retained = histories.iter().filter(|h| h.retained()).count();
```
