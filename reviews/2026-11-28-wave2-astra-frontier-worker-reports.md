# Wave 2 worker reports: GPT-6.2 Astra, lead 1 (table repair, TOV EOS, mind frontier), passes 1 and 2

_Archived from the supervising session's scratch directory on 2026-11-28 during harvest; local absolute paths rewritten to repo-relative or `paperbin/` form. Content otherwise verbatim._

---

<!-- source: astra_lead1_frontier.last.md -->

Implemented and committed the table repair, cold-matter TOV solver, and 91-mass frontier optimizer on `w2-frontier`. The worktree is clean. **All 18 tests passed**, and the normal executable completed on the designated Linux host under the 8 GB cap.

The [table audit](./TABLE_S0_S3.md) mechanically verifies **230 numerical rows and seven optimized mass comparisons**. Several results differ materially from the brief:

| Quantity | Verified result |
|---|---:|
| Zeus central pressure, uniform sphere | 121.43 GPa |
| Zeus central pressure, Vinet model fitted to both stated mass and radius | 131.94 GPa at 85.12% fill |
| S2 skin temperature for 100 MW across 15,000 m² | 585.56 K |
| Hypernode power per processor mass at one solar luminosity | 19.14 mW/kg |
| S6b static ISCO radiator | 100% outward escape, 7.196 MK locally, \(1.778\times10^{47}\) erasures per distant second |

The carbon sequence reaches its maximum planetary radius at **27,550 km and 2.79 Jupiter masses**. The chosen causal quark EOS reaches **2.15 solar masses at 11.73 km**.

In the [mind frontier](./MIND_FRONTIER.md), orbital diamond devices give the best rates found under the reference fuel, material, and workload assumptions. At \(10^{36}\) kg the aggregate optimum delivers **\(2.51\times10^{60}\)** useful op/s. Requiring 1% of operations to synchronize across the system reduces the separately optimized integrated rate to **\(9.14\times10^{49}\)** useful op/s. The integrated design reaches its 1200 K radiator ceiling near **\(3.68\times10^{22}\) kg**. These boundaries depend on device parameters and workload. Raising the allowed skin temperature to 2000 K makes a carbon monolith win the integrated comparison at \(10^{22}\) kg.

Commits: `cba0723`, `82bea7a`, `8826119`.
---

<!-- source: astra_lead1_pass2.last.md -->

Committed Pass 2 as `709ee87` on `w2-frontier`. The worktree is clean.

**The TOV cutoff produces a sharp drop in the compact-star family.** At \(2.151\,M_\odot\), the single star delivers \(9.88\times10^{44}\) coherent operations/s. Adding 0.001% more mass requires two long-lived nodes and drops their rate to \(3.33\times10^{39}\) operations/s. Orbital diamond wins on both sides under the reference assumptions. Reducing only the hypothetical compact register’s residual flip rate from 100 Hz to 10 Hz makes the single star win at the peak and produces a **4.62-fold drop in the overall coherent frontier**.

- The refrigerator multiplier is exactly one at zero lift. Separating hysteresis from viscous drag gives reference diamond a **\(3.14\times10^{-27}\) J** half-cycle loss at 4 K.
- The pipelined constant-radius regime survives. Its measured throughput exponent is **0.752**. The revised loss law moves the plateau from the earlier 250 km to roughly **1,290–1,440 km**.
- Two \(1.5\,M_\odot\) stars initially separated by \(4.4\times10^7\) m merge in **356 years** on circular orbits. Ten Gyr requires **\(3.20\times10^9\) m** initial separation. [Peters, 1964](https://doi.org/10.1103/PhysRev.136.B1224)

The updated documents show all three objectives together, compare both compressed-carbon gate families, and distinguish a one-way diameter crossing from an antipodal round trip. [Mind frontier](./MIND_FRONTIER.md) · [Verified OA tables](./TABLE_S0_S3.md)

All **20 tests** and `cargo run --quiet` passed on the designated Linux host under the 8 GB cap. I also checked mass, power, and timing balances across all **309 exported designs**. The repository hygiene scan passed.
