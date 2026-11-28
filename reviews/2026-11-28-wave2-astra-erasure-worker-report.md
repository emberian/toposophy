# Wave 2 worker report: GPT-6.2 Astra, lead 3 (SSA DAG pebbling, remote erasure design curves)

_Archived from the supervising session's scratch directory on 2026-11-28 during harvest; local absolute paths rewritten to repo-relative or `paperbin/` form. Content otherwise verbatim._

---

<!-- source: astra_lead3_erasure.last.md -->

Implemented the SSA pebbling compiler, all three workloads, and the coupled thermal, mechanical, and external-beam design curves. The remote build verified **2,708 scheduled gate streams** against the reference evaluator, including clean forward workspace and exact backward restoration. The full SHA-256 `abc` vector and the existing pebbling tests also passed.

- **SHA-256.** At 417 workspace bits, greedy 16-round SHA executes 76,228 gate cycles and exports 6,144 intermediate bits. The round-aware circuit produces the same output in **35,618 cycles with 33 scratch bits and zero intermediate exports**.
- **External beam.** At 1 mm, the tight SHA workload reaches a modeled **7.85 × 10¹⁸ useful op/s/m³** at one part per million absorption, versus **1.96 × 10¹⁷** for local thermal erasure. The coherent-phase result is a coded capacity ceiling. The simulator also models orthogonal single-photon carriers for an exact logical swap.
- **Jupiter-mass geometry.** Under the stated power, radiator-mass, and regenerative-guide assumptions, a thin shell wins both objectives at different radii. The latency-optimized SHA shell retains **97.4%** of maximum aggregate throughput while reducing diameter light time from **10.2 hours to 91.2 seconds**. Structural feasibility remains open.

The report contains all **201 nondominated generic scheduler points**, the distance tables from 1 mm to 10⁸ m, and reproduction commands. [REMOTE_ERASURE.md](REMOTE_ERASURE.md)

**Git is the remaining blocker.** All six changed files are staged and pass the hygiene scan. The required whole-tree scan finds pre-existing account-name links in `README.md` and `HORSESHIT.md`, both outside this branch’s ownership. The commit and push are pending your decision on the staged-files-only exception.
