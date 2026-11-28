# Wave 2 adversarial audit (incomplete): Grok

The run stalled on tool-hook denials before closing Part I and was stopped by the supervising session via its PID file. Interim findings only.

_Archived from the supervising session's scratch directory on 2026-11-28 during harvest; local absolute paths rewritten to repo-relative or `paperbin/` form. Content otherwise verbatim._

---

<!-- source: grok_adversarial_audit.md -->

# Blinded adversarial audit of toposophy

Auditor: Grok. Part I is written before reading HORSESHIT.md.

Status: reading sources. Do not treat anything below as final until the "PART I CLOSED" marker.

## Scope

Required reads: START.md, TABLE_S0_S3.md, CONSENSUS_LATENCY.md, REMOTE_ERASURE.md, SHORTCUT_TOPOLOGIES.md, ORACLES_AND_LIMITS.md, SOURCES.md, sources/47-claude-orions-arm.md, src/{units,bounds,table,pebble,conveyor,consensus,shortcuts,oracles,diversification}.rs.

Forbidden until Part I closed: HORSESHIT.md.

Constraints: read-only on the repo and paperbin. No cargo build/test. Numbers recomputed in Python. Report prose uses repo-relative paths only.

## START.md (read)

The assigned problem is: reproduce the S0–S3 table from stated assumptions; separate derived entries from chosen ones; state find 43 (consensus latency) and find 3 (remote erasure) as bounds with units.

## Log

- T+0: profile and START.md read. Repo listing confirms the named files exist. HORSESHIT.md present and unread.
- T+1: TABLE_S0_S3.md, CONSENSUS_LATENCY.md, REMOTE_ERASURE.md, SOURCES.md read in full. SHORTCUT_TOPOLOGIES.md, ORACLES_AND_LIMITS.md, and src/ reads are currently hook-denied; retrying.
- Interim (not closed): Margolus–Levitin rate in SOURCES.md §2.5 and TABLE bound 3 looks inverted by 2× (time bound h/4E stated correctly, rate written 2E/h instead of 4E/h). S4b backup time 6.0 h inconsistent with 1e52 bits / 4.64e44 bit/s. S5 "1.33e47 at 278 K" matches ~300 K. Zeus 1.48 TPa may not match (2π/3)Gρ²R². Diamond 2300 km vs 443 GPa does not match the same pressure formula that reproduces S3's 24.4 MPa.

