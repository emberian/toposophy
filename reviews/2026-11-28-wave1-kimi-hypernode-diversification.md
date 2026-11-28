# Wave 1 cross-family run: Kimi, Find 7 cold storage and Find 65 diversification

_Archived from the supervising session's scratch directory on 2026-11-28 during harvest; local absolute paths rewritten to repo-relative or `paperbin/` form. Content otherwise verbatim._

---

<!-- source: out_kimi_hypernode_diversification.md -->

# Independent study: Find 7 cold storage and Find 65 diversification

## Main results

1. **The thermal, collapse, and collision constraints are easy; long-term orbital packing is not.** A cold, solid-H2 body with mass `1.0e20 kg`, radius `6.2035e5 m`, and equilibrium temperature below `3 K` is far below every fusion threshold and has negligible sublimation loss over `1e13 yr`.
2. **No astrophysically compact, passive, Hill/Chirikov-screened catalogue stores the whole `1.9e30 kg`.** Even allowing the body mass to vary optimally, an eight-mutual-Hill-radius ring architecture inside a 1 pc radius stores at most `2.46e27 kg`, only `0.13%` of the required mass. This upper bound even ignores the solid-body and fluid-Jeans restrictions.
3. An explicit, exact-mass, recursively generated **formal** catalogue is given below: `19,000,000,000` bodies in `11,291,016` rings. It passes the stated Hill, resonance-overlap screening, Maxwell-ring, and collision-optical-depth checks. Its outer radius is `10^20583.564 m`, however. It is therefore a demonstration of infeasibility, not a buildable orbit catalogue.
4. **Hill spacing and resonance criteria are not a rigorous `1e13 yr` Newtonian stability proof.** Such a proof would require, at minimum, propagation of the actual non-spherical, self-gravitating N-body system with perturbation bounds. The word “certified” below is limited to the explicitly listed inequalities.
5. For Find 65, preserving ancestors gives a **strict** advantage exactly when it opens a route to the global basin that the specialist cannot use, and does so cheaply enough. If a specialist is greedily trapped (`q_S = 0`) and one preserved lineage has success probability `q_A > 0` per attempt, specialist-only success is zero while preservation gives success probability `1-(1-q_A)^n`, tending to one. With stochastic valley crossing on both sides, preservation lowers expected compute if and only if its amortized success-per-compute is better.

---

## 0. Source premises and scope

The source file `sources/47-claude-orions-arm.md` and the two encyclopedia extracts supply the following premises:

- **Find 7:** `2.76e28 kg` of building material and `1.9e30 kg` of H2/He are obtained from a solar-mass star. The hypernode lifetime is “well over 10 trillion years.” Storage in “conveniently sized masses” is asserted, not derived.
- **Find 47:** “several million units” is a setting assertion about autonomous nanoswarms doing complex tasks in a natural environment without external control. It is not a theorem about passive orbiting bodies and is not used here as a fundamental dynamical bound. It does mean that appealing to active control of `1.9e10` bodies would require a separate control derivation, not a reference to Find 47.
- **Find 65:** lower lineages are preserved because other, higher optima may be inaccessible from the current specialist peak and reachable only by returning to earlier branches.
- **Find 80:** Sandberg’s designs motivate reversible, low-dissipation computation. No numerical heat-leak credit is taken here. Any processor heat inside the storage region must be added to the core luminosity in the temperature equation below.

Constants used are `G = 6.67430e-11 m^3 kg^-1 s^-2`, `k_B = 1.380649e-23 J K^-1`, `sigma = 5.670374419e-8 W m^-2 K^-4`, `c = 299792458 m s^-1`, one Julian year `= 365.25*86400 s`, `M_J = 1.89813e27 kg`, and `M_sun = 1.98847e30 kg`. Thus

`tau = 1e13 yr = 3.15576e20 s`.

The storage model assumes circular, initially non-eccentric, coplanar rings in an isolated system. Enclosed mass is tracked self-consistently. Galactic tides, passing stars, giant molecular clouds, radiation bursts, cosmic rays, material creep, and controller failures are not silently set to zero in a real design; their exclusion is precisely why the formal catalogue is not a physical certification.

---

# Part I — Find 7: disassembled stellar-mass cold storage

## 1. Core power and equilibrium temperature

Take the effective hydrogen-to-helium conversion efficiency to be `eta = 0.007`. Burning the whole store uniformly over the requested lifetime gives an average core luminosity

`L_avg = eta M_store c^2 / tau`

`= 0.007 (1.9e30)(299792458)^2 / 3.15576e20`

`= 3.7878178e24 W = 0.0098950 L_sun`.

This is about 1% of the former solar luminosity. The source’s alternative of running at the former solar luminosity is not compatible with `1e13 yr` at this mass and efficiency; the lifetime must be bought by lowering the burn rate.

For an isothermal blackbody storage body at radius `R`, including the present microwave background `T_bg = 2.725 K`,

`T_b(R) = [L_core/(16 pi sigma R^2) + T_bg^4]^(1/4)`.

Requiring `T_b <= 3 K` gives

`R >= R_T = sqrt[L_core/(16 pi sigma (3^4 - T_bg^4))]`

`= 2.2669331e14 m` at `L_core = L_avg`.

Choose the catalogue’s inner radius

`R_min = R_0 = 3.0e14 m`

`= 2005.38 au = 0.0097223 pc`.

At `R_0`, `T_b = 2.8915358 K`. To keep the inner bodies below `3 K` even with a duty cycle, instantaneous power radiated inside `R_0` must satisfy

`L_core + L_compute,inside <= 16 pi sigma R_0^2 (3^4-T_bg^4)`

`= 6.6336750e24 W`.

Using a constant `2.725 K` background for `1e13 yr` is conservative for ordinary cosmological cooling. Any nonthermal irradiation or concentrated conversion burst needs a separate bound.

## 2. Body mass, radius, pressure, and collapse/ignition constraints

Let `rho_b` be effective bulk density and `mu_H2 = 3.347447e-27 kg`. For a spherical body,

`r_b = [3 m_b/(4 pi rho_b)]^(1/3)`.

A conservative cold-store body is specified by

- `m_b = 1.0e20 kg`;
- `rho_b = 100 kg m^-3` (representative effective density for a hydrogen-ice-dominated composite);
- `r_b = 620350.4909 m`;
- number of bodies `N_tot = M_store/m_b = 1.9e10`;
- central hydrostatic pressure for a uniform sphere `P_c = (2 pi/3) G rho_b^2 r_b^2 = 5.3794589e5 Pa`;
- surface escape speed `v_esc = sqrt(2 G m_b/r_b) = 146.68959 m s^-1`.

The ignition margins are enormous:

- `m_b/M_J = 5.26834e-8`;
- `m_b/(13 M_J) = 4.05257e-9`, using `13 M_J` as a nominal deuterium-burning scale;
- `m_b/(0.07 M_sun) = 7.18427e-10`, using `0.07 M_sun` as a nominal hydrogen-burning scale.

For an initially uniform fluid body, use the virial/Jeans collapse scale

`M_Jeans = (5 k_B T/(G mu_H2))^(3/2) [3/(4 pi rho_b)]^(1/2)`.

At `T = 2.725 K` and `rho_b = 100 kg m^-3`,

`M_Jeans = 1.19373035e21 kg`, so `m_b/M_Jeans = 0.0837710 < 0.1`.

Thus the selected body is below the fluid Jeans scale by nearly a factor of 12, as well as being pressure-supported as a cold solid. More generally, this design rule requires

`m_b <= min[0.1 M_Jeans(T,rho_b), 13 M_J, 0.07 M_sun]`.

The solid/liquid equation of state still matters: melting, impact heating, or phase separation cannot be waved away. The very low collision rate below is what keeps impact heating from undermining the solid assumption.

## 3. Thermal Jeans escape, sublimation, and helium containment

### 3.1 Open-body thermal Jeans diagnostic

For H2 vapor, define the escape parameter

`lambda_esc = mu_H2 v_esc^2/(k_B T_b) = 2 G m_b mu_H2/(r_b k_B T_b)`.

At the inner catalogue temperature `T_b = 2.8915358 K`, `lambda_esc = 1.806`; at `2.725 K`, it is `1.9145`. If one demanded that an **open gaseous atmosphere** retain all but a fraction `f=1e-6` for `1e13 yr`, an attempt-rate bound would require approximately

`lambda_esc >= ln(nu tau/f) = 90.9408`,

for molecular attempt frequency `nu = 1e13 s^-1`. The selected body does **not** meet that open-atmosphere condition. Any free H2 atmosphere is therefore lost; this is not hidden by the calculation.

That does not imply loss of the solid. Sublimation is controlled by the solid’s binding energy, not merely by the ratio of thermal speed to escape speed. In addition, the composite storage body must be sealed if retention of vapor itself is required.

### 3.2 Solid-H2 sublimation bound

Use `E_s/k_B = 1044 K` for the H2 sublimation energy scale and `nu = 1e13 s^-1` as a generous attempt frequency. Treating every molecule as though it were continually at a free surface gives the deliberately conservative whole-body fractional-loss bound

`f_sub <= nu tau exp(-E_s/(k_B T_b))`.

A loss below `f=1e-6` is guaranteed by this bound if

`T_b <= (E_s/k_B)/ln(nu tau/f) = 11.47883 K`.

At the inner body’s `2.8915358 K`,

`f_sub <= 4.96e-124`.

The `3 K` design point is therefore vastly safer than the `11.48 K` sublimation ceiling. This estimate does not cover sputtering by cosmic rays or impacts; those are excluded from the isolated formal model and must be bounded in a real environment.

### 3.3 Helium is not passive bare ice under these conditions

Bare helium cannot be certified like H2 ice: its latent heat is tiny, and helium remains liquid/superfluid rather than forming an ordinary passive solid at low pressure. The H2/He store therefore requires **closed pressure vessels** for helium, or an equivalently derived trapping/containment scheme. A sealed liquid-helium vessel prevents net evaporative loss; an unsealed He/H2 ice ball does not meet the requested `1e13 yr` retention condition. The source’s unspecified “H2 and He masses” are insufficient to certify bare mixed ice.

## 4. Collision optical depth, Safronov number, and coagulation

For `N_i` bodies of radius `r_b` associated with a thin shell at `R_i`, define the geometric radial optical depth

`tau_coll,i = N_i r_b^2/(4 R_i^2)`.

The Kepler period and local relative-speed scale are

`P_i = 2 pi sqrt(R_i^3/(G M_i))`,

`V_i^2 = G M_i/R_i`.

Define the standard Safronov number and gravitational-focusing factor by

`Theta_i = G m_b/(r_b V_i^2) = m_b R_i/(r_b M_i)`,

`F_i = 1 + 2 Theta_i`.

A conservative random-phase shell-crossing estimate gives, over `tau`,

`n_cross,i = 2 tau/P_i`,

`E[collisions_i] <= N_i n_cross,i tau_coll,i F_i`.

For the first catalogue ring (`N_0 = 585`, `R_0 = 3e14 m`):

- `P_0 = 7.6225517e5 yr`;
- `n_cross,0 = 2.6237933e7`;
- `tau_coll,0 = 6.2535644e-16`;
- `Theta_0 = 1.7521652e-4`, so focusing is negligible;
- `E[collisions_0] <= 4.32358e-5`.

Summing the same expression over the generated catalogue gives

`E[collisions] < 1.531e-3`.

The first million rings contribute `1.5306943e-3`; the remaining rings are so large and dilute that their contributions are negligible. By Markov’s inequality, even this diffusive crossing model gives less than `0.1531%` probability of any collision. In the exact unperturbed non-crossing-ring model, the geometric collision count is zero instead. Consequently a coagulation cascade is not a plausible failure mode unless some other mechanism first destroys the orbital spacing.

A dense single shell is not certified by this result: the low optical depth relies on the actual multi-ring distribution.

## 5. Hill spacing, Chirikov overlap screening, and ring stability

At ring `i`, let

- `S_i` be the storage mass in all interior rings;
- `M_i = M_core + S_i`, with `M_core = 2.76e28 kg`;
- `mu_i = m_b/M_i`;
- `x_i = (m_b/(3 M_i))^(1/3)`, the single-body Hill-radius ratio;
- `h_i = 2^(1/3) x_i = (2 m_b/(3 M_i))^(1/3)`, the equal-pair mutual-Hill ratio.

Choose `K = 8`. Each ring has equally spaced bodies with phases

`phi_ij = 2 pi j/N_i`, `j = 0,...,N_i-1`,

where

`C_i = floor[2 pi/(K h_i)]`.

Thus along-track separation satisfies `2 pi R_i/N_i >= K h_i R_i`.

For adjacent rings, impose exact mutual-Hill separation in the midpoint approximation:

`R_(i+1)-R_i = K h_i (R_i+R_(i+1))/2`.

Writing `delta_i = (R_(i+1)-R_i)/R_i`, the solution is

`delta_i = K h_i/(1-K h_i/2)`,

`R_(i+1) = R_i(1+delta_i)`.

For mean-motion resonance overlap, use the additional screening inequality

`delta_i >= 1.46 mu_i^(2/7)`.

The generated catalogue’s minimum ratio of left to right side is `1.5518284`, so all rings pass. This is a standard overlap screening criterion, not a deep-time existence theorem.

For each equally spaced coorbital ring, Maxwell’s linear stability condition for a massive ring is

`N_i^2 mu_i < 2.298`.

The catalogue maximum is `0.00124012`, more than three orders of magnitude below that threshold.

## 6. Concrete recursive orbit catalogue

The complete catalogue is specified by the following algorithm; no interpolation or fitted mass law is involved.

1. Set `R_0 = 3e14 m`, `M_0 = 2.76e28 kg`, `N_tot = 1.9e10`, `n_0 = 0`, and `i=0`.
2. Compute `x_i`, `h_i`, `C_i`, and `delta_i` from the equations above.
3. Put `N_i = min(C_i, N_tot-n_i)` bodies on ring `i`, equally spaced in phase.
4. Set `n_(i+1) = n_i+N_i`, `M_(i+1) = M_i+N_i m_b`, and `R_(i+1) = R_i(1+delta_i)`.
5. Stop when `n_(i+1)=N_tot`. Every orbit uses `e=0`, inclination `0`, and speed `sqrt(G M_i/R_i)` in the enclosed-central-mass approximation.

The resulting exact-mass catalogue is:

| Quantity | Value |
|---|---:|
| Bodies | `19,000,000,000` |
| Stored mass | exactly `1.9e30 kg` |
| Rings | `11,291,016` |
| First-ring body count | `585` |
| Last-ring body count | `2264` (capacity `2410`) |
| First mutual-Hill ratio `h_0` | `0.001341734395` |
| First radial fractional spacing `delta_0` | `0.010791794046` |
| Last mutual-Hill ratio | `0.000325809661` |
| Outer `log10(R_max/m)` | `20583.56412199` |
| Outer `log10(P/yr)` | `30858.59054757` |
| Maximum `N_i^2 mu_i` | `0.001240116846` |
| Minimum resonance-spacing ratio | `1.551828399` |
| Collision expectation bound | `<1.531e-3` |

Selected rows make the scale growth explicit. `n_i` is the number of bodies interior to the row.

| `i` | `log10(R_i/m)` | `N_i` | `M_i (kg)` | `n_i` |
|---:|---:|---:|---:|---:|
| 0 | 14.477121255 | 585 | `2.76e28` | 0 |
| 1 | 14.481782962 | 585 | `2.76000585e28` | 585 |
| 99 | 14.938614322 | 585 | `2.76057915e28` | 57,915 |
| 999 | 19.132526707 | 585 | `2.76584415e28` | 584,415 |
| 9,999 | 60.926096522 | 589 | `2.81868660e28` | 5,868,660 |
| 99,999 | 465.248546963 | 625 | `3.36506499e28` | 60,506,499 |
| 999,999 | 3665.913516459 | 909 | `1.034512817e29` | 758,512,817 |

At approximately 1 pc, the catalogue has reached only ring 432 and `252,720` bodies, storing just `2.52720e25 kg`. All later rings are outside a typical solar-system tidal environment. The final radius is also vastly larger than the causal distance `c tau = 9.46073e28 m`; the outer bodies cannot be reached or controlled from the core during the mission.

This is a complete numerical orbit generator, but its radius makes the answer physically absurd. That absurdity is the quantitative result, not a detail to hide.

## 7. Why making bodies bigger or choosing a cleverer fixed mass does not rescue a compact catalogue

Consider any equal-body coorbital rings satisfying the same mutual-Hill spacing. In the many-ring continuum limit, the storage mass `S` added per logarithmic radial interval obeys

`dS/dlnR <= [2 pi/(K h)] [1/(K h)] m`

`= 2 pi m/(K^2 h^2)`.

For a multi-ring architecture with `K h <= 1`, the identity `h^3 = 2m/(3M)` gives `m <= 3M/(2K^3)` and therefore

`dS/dlnR <= 3 pi M/K^3`, where `M=M_core+S`.

Integrating from `R_0` to `R_max`, with `L = ln(R_max/R_0)`, yields the body-mass-independent upper bound

`S <= M_core [exp(3 pi L/K^3)-1]`.

Equivalently, storing `S=1.9e30 kg` requires at least

`L >= (K^3/(3 pi)) ln(1+S/M_core)`.

For `K=8`:

- required `L >= 230.67516`;
- required `log10(R_max/m) >= 114.65807` even with optimally varying body masses and without imposing the small solid-body/Jeans constraint;
- at `R_max=1 pc`, `L=4.6333292` and the upper bound is only `S=2.4572840e27 kg`.

For comparison, even using only the two-body Hill non-crossing scale `K=2 sqrt(3)`, the 1 pc upper bound is `5.131e28 kg`, still below the store, and the minimum radius is `10^22.611 m`. The conservative Chirikov screen is therefore not the sole problem; basic non-crossing packing already excludes a compact passive design.

This bound assumes non-crossing coplanar rings. Putting intersecting inclined rings at the same radius does not evade it: over deep time their phase freedom permits node encounters, so a separate close-encounter/control proof would be required.

## 8. Certification status and required design change

The recursive catalogue certifies only these statements in its idealized enclosed-central-mass model:

- exact mass accounting;
- the displayed thermal and sublimation bounds;
- the displayed collision-optical-depth bound;
- at least eight mutual Hill radii between adjacent rings and along-track neighbours;
- the stated resonance-overlap and Maxwell-ring screening inequalities.

It does **not** certify `1e13 yr` stability of the real self-gravitating discrete-ring system. The inner ring alone executes about `1.31e7` orbits. Secular chaos, ring self-gravity, eccentricity growth, and external tides require verified N-body integration or interval-arithmetic/control bounds over the mission horizon. No such integration is supplied by the source, and the analytical inequalities above cannot substitute for one.

The physically supportable conclusion is therefore:

> A compact, passive, certified-stable `1e13 yr` solar-mass H2/He swarm does not follow from the Find 7 premise. A real design needs active orbit control with a failure-correctness proof, mechanically contained bulk storage, a much larger isolated volume with a tide model, or a different storage architecture. Claiming “conveniently sized masses” is not enough.

---

# Part II — Find 65: when preserving slow ancestors strictly helps

## 9. Landscape and search operators

Let a genotype be `x in X={0,1}^L`. An NK fitness function is

`f_NK(x) = (1/L) sum_(a=1)^L f_a(x_a; x_(a1),...,x_(aK))`,

where each `f_a` has its own sampled lookup table and `K` controls epistatic ruggedness. Define a deterministic greedy-ascent operator `G` that repeatedly chooses an improving Hamming-one neighbour until reaching a local optimum. Its basin map is `B_G(x)`.

Let `s` be a high-fitness specialist local optimum and `g` a global optimum with `f(g)>f(s)`. If every greedy path starting in the specialist basin ends at a non-global optimum, then `g` is inaccessible by greedy ascent from `s`.

Preserved ancestors form an archive `A={a_1,...,a_m}`. An attempt from lineage `i` consists of:

1. sample a mutant using a kernel `M_i(y)` that may cross neutral or deleterious states;
2. run greedy ascent from `y`;
3. count a success if the result is `g`.

Define

`q_i = Pr[B_G(Y_i)=g]`, `Y_i ~ M_i`,

and let `c_i` be the total compute cost of that mutation-plus-ascent attempt. Low capacity and slowness are represented by larger `c_i` or a smaller attempt rate; they do not change the logical accessibility result.

The specialist has analogous `q_S` and `c_S`. Pure greedy ascent without valley crossing has `q_S=0` whenever `s` is a non-global local optimum.

## 10. Strict probability theorem

**Theorem.** Suppose `q_S=0`, at least one preserved ancestor has `q_i>0`, attempts are independent, and its cost is finite. Then:

- specialist-only search never reaches `g`;
- after `n` preserved-lineage attempts, `P_A(n) = 1-(1-q_i)^n > 0` for every `n>=1`;
- `lim_(n->infinity) P_A(n)=1`;
- expected compute after an upfront preservation cost `C_0` is finite: `C_0+c_i/q_i`.

**Proof.** Failure on every independent attempt has probability `(1-q_i)^n`. The specialist remains trapped by assumption. The geometric distribution has mean `1/q_i`. QED.

This is the exact non-sentimental version of the contingency-diversification conjecture. The archive preserves a basin-access option that greedy specialization destroys.

For several lineages selected independently with probabilities `w_i`, define

`q_A = sum_i w_i q_i`,

`c_A = sum_i w_i c_i`.

Then `P_A(n)=1-(1-q_A)^n` and mean attempt compute is `c_A`. If all archived lineages run in parallel each round instead, use

`q_round = 1-prod_i(1-q_i)`,

`c_round = sum_i c_i`.

## 11. Expected-compute and fixed-budget conditions

Specialist-only expected compute is

`E[C_S] = c_S/q_S`,

with the convention `E[C_S]=infinity` when `q_S=0`.

A preserved portfolio with upfront or amortized preservation compute `C_0` has

`E[C_A] = C_0+c_A/q_A`.

Thus preservation **strictly lowers expected compute** exactly when

`C_0+c_A/q_A < c_S/q_S`.

Without startup cost, this reduces to the intuitive efficiency condition

`q_A/c_A > q_S/c_S`.

Diversity alone is not sufficient: a lineage with tiny `q_i` and huge `c_i` can waste compute. Continuing maintenance can be absorbed into `c_A` per attempt or amortized into `C_0` over repeated searches.

At fixed compute budget `B`, the two success probabilities are

`P_S(B) = 1-(1-q_S)^floor(B/c_S)`,

`P_A(B) = 1-(1-q_A)^floor((B-C_0)/c_A)` for `B>C_0`.

These expressions make the claim directly testable rather than metaphorical.

## 12. Minimal hierarchical deceptive landscape

A three-level construction demonstrates the mechanism without randomness in the fitness tables:

- An ancestor branch point `a` has low fitness.
- Branch S leads to specialist `s` with `f(s)=100`. Every Hamming-one improving move in S remains in S, and every neighbour of `s` has fitness below `100`.
- Branch G leads through a neutral/deleterious valley to `g` with `f(g)=110`.
- Once greedy ascent reaches `s`, there is no monotone path to `g`; returning through `a` or jumping valleys is necessary.

Then `q_S=0` for pure greedy search. Any mutation path from `a` into `B_G` with positive probability supplies `q_A>0`. If a valley path requires `ell` particular mutations and acceptance probabilities `p_j`, that path alone gives a lower bound

`q_A >= (product of its mutation probabilities)(product of p_j) >0`.

For a specialist allowed thermal valley crossing, a path with barriers `Delta_j` typically acquires factors `exp(-beta Delta_j)`, making `q_S` positive but potentially exponentially small. Preserving the branch ancestor can shorten the path or lower its barriers. This is the precise sense in which “working back down and out the other side” can beat ascent from the highest known peak.

## 13. Numerical compute example

Use common normalized compute units and set

- specialist: `q_S=1e-12`, `c_S=1e6`;
- preserved ancestor: `q_A=1e-4`, `c_A=1e8`;
- preservation startup: `C_0=1e10`.

Although an ancestor attempt costs 100 times more, its success probability is `1e8` times larger. Therefore

`E[C_S] = 1e6/1e-12 = 1e18`,

`E[C_A] = 1e10+1e8/1e-4 = 1.01e12`.

Preservation lowers expected compute by about a factor `9.9e5`. At budget `B=1e13`,

- specialist attempts: `1e7`; success probability approximately `1.0e-5`;
- ancestor attempts: `99,900`; success probability `1-(0.9999)^99900 = 0.999954` approximately.

For a purely greedy specialist, replace both specialist results by zero success and infinite expected compute.

## 14. Falsifiable NK experimental protocol

A rigorous computational study should compare matched-compute algorithms, not unmatched wall-clock runs:

1. Generate paired NK landscapes with fixed seeds, varying `K` (for example `0,2,4,8,16`) and interaction topology.
2. Construct hierarchical deceptive instances separately as positive controls and single-funnel `K=0` instances as negative controls.
3. Obtain the specialist by high-capacity greedy/memetic search. Preserve ancestors from earlier generations in the archive treatment.
4. Give both treatments the same mutation, valley-acceptance, and greedy-ascent primitives. Specialist-only search must be allowed to restart or cross valleys if that is part of the claimed baseline; otherwise the trivial `q_S=0` theorem applies.
5. Charge every mutation, fitness evaluation, ascent step, archive-maintenance operation, and restart to the same compute budget.
6. Measure `q`, `c`, success versus budget, and expected compute across independent landscapes. Use paired landscape seeds and confidence intervals.
7. For small `L`, enumerate genotypes to verify that `g` is truly global. For larger `L`, report “best found” unless an exact solver certifies optimality.

Predictions are deliberately conditional:

- On a single-funnel landscape, preserving ancestors only adds cost.
- On rugged landscapes where specialist and ancestor basins have equivalent success/compute, preservation has no strict advantage.
- On deceptive landscapes where ancestors retain cheaper access to otherwise unreachable global basins, preservation strictly increases success and can reduce expected compute by arbitrarily large factors.

That conditional statement is the testable mathematical content of Find 65.

---

## Final conclusion

Find 7’s missing storage derivation has a negative answer under passive deep-time stability: cold solid bodies are thermally straightforward, but Hill-safe orbital packing cannot contain a solar mass in a compact system. The explicit formal catalogue quantifies the failure instead of concealing it. Find 65, by contrast, has a clean positive mechanism: an archive of slow ancestors preserves positive-probability access to global basins after greedy specialist ascent has lost it, and it is computationally worthwhile whenever `C_0+c_A/q_A < c_S/q_S`.

