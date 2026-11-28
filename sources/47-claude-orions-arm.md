# From `47-claude-orions-arm`

Collected 2026-11-27. See the note in README.md on what is reliable here.

### 1. The S0 to S3 brain table: mass, volume, ops/sec, backup size, per toposophic level
A single table that commits the setting to numbers for every kind of mind: a baseline is 1.5 kg and 1e18 ops/s; an S1
hyperturing is 55 kg, a 25 cm cube, 1.56e22 ops/s; an S2 is 4,031 kg of Ultimate Chips in a 50 m support structure,
5.1e27 ops/s; an S3 is a 2000 km moon-brain of 7e21 kg, 2.97e38 ops/s, with a surface bandwidth that makes its own
backup take nine hours.
- Source: "Toposophic Level and Brain Size", https://www.orionsarm.com/eg-article/4a53a8f690f09 (Drashner and others, 2009 onward).
  "A typical S:3 has memory capacity of 1.64e45 bits, and a maximum bandwidth at the surface of 5.12e40 bits/sec. This
  means it would take nearly nine hours to transmit the S:3's mind to another location or copy it into a Backup".
  (The same table row prints 1.64e55 bits two lines earlier: an internal inconsistency nobody has reconciled.)
- How far: S0 to S3 are worked. Drashner in forum thread 2548 (2016-12-11): "we still need to write up entries for S4
  and S5 and are still working on the parameters for S6." The ratios between levels (15,600x, then ~3e5x, then ~6e10x)
  are stipulated, not derived from any theory of what a singularity is.
- Building it: a checked "mind budget calculus": a small formal theory with units in which each row of the table is a
  theorem from stated physical bounds (Landauer at the stated temperature, Bremermann, Bekenstein, phonon or photon
  bandwidth through the bounding surface, heat rejection area). First hard problem: the rows mix ops, bits and bit/s
  without saying which bound binds; you must decide what an "op" is. Made of: a units-carrying real-analysis library
  and a handful of inequalities. At the end: the table regenerated with every cell tagged "derived", "consistent but
  free" or "violates bound X", and S4 to S6 rows filled in by the same machine.
- Opens: every later article (hypernodes, backups, copy times, ascension durations) hangs off these cells.

---

### 2. The Ultimate Chip, and the argument about whether reversible logic breaks it
The S2 processor is specified to five significant figures: a 1 cm x 1 cm x 1 mm diamondoid slab, 0.352 g, 300 K, 100 W,
phonon logic, 5.09911e21 bit/s processed, 4.88e20 bits stored, 8.77e23 bit/s of I/O.
- Source: "Ultimate Chip", https://www.orionsarm.com/eg-article/48507b746e356 (Adam Getchell and Todd Drashner, 2007-04-04).
  "Ultimate chips use phonon (quantized vibration packets) based computation and data transmission methods which are
  much more efficient than photon based designs at temperatures below ~1000 degrees Kelvin in a diamondoid substrate."
  Tachyon's counter-figure in the thread below comes from Warren D. Smith's notes on physical limits of computation.
- The disagreement: forum thread "Helical Logic Computation", https://www.orionsarm.com/forum/showthread.php?tid=282
  (2013-06). JohnnyYesterday brings Merkle and Drexler's helical logic: "At the energy dissipation rate of 10^-27
  joules per logic operation, times 10^27 operations per second, gets you a total power consumption of ... 1 watt."
  Tachyon: "That sounds a bit high. General physical limits gives about 10e22 bits/s-cm^3". Drashner concedes: "To
  date, we do NOT have reversible computing really addressed in the setting, mainly because we haven't been able to
  find much solid info on it." They stop there; the chip stays irreversible and room-temperature.
- Building it: an actual design study of a phonon logic gate in a diamond lattice (phononic crystals, isotopically
  patterned C12/C13 as the article's own memory scheme suggests), simulated with lattice dynamics, to find where the
  5e21 figure sits relative to what a gate needs. First hard problem: a phonon switch with gain and fan-out at 300 K
  (phonon-phonon scattering is exactly what destroys your signal). Made of: molecular dynamics plus a Boltzmann
  transport solver. At the end: either a gate library with measured energy per switch, or the reason the chip has to
  run cold, which changes the whole brain table.
- Opens: phononic computing is a real, thin literature; a serious gate design is publishable physics, not fan work.

---

### 3. "Clearing bits far away from computation": a thermodynamic architecture nobody finished
A newcomer proposes splitting a computer into a cold reversible core and a remote hot eraser, shuttling garbage bits
out and fresh zeros in, so the dense part never has to shed Landauer heat locally.
- Source: Bob Jenkins, https://www.orionsarm.com/forum/showthread.php?tid=1560 (2015-06-05). "You don't have to clear
  bits at the same place that computation consumes zeros. You could clear bits someplace safe to generate heat, toss a
  bunch of bits to the computation, swap zeros for random bits, then toss the random bits back to be cleared again."
- How far: four pages, mostly the admins trying to understand it ("I'm not entirely clear on what you're describing");
  Jenkins explains Bennett-style uncomputation and bit swapping. Nobody computes the transport cost: the zeros are a
  material resource with a flux, and the channel carrying them has its own dissipation and its own surface-area limit.
- Building it: a model of a computer as a three-part heat engine (reversible core, bit conveyor, remote eraser) with a
  theorem bounding computation density by zero-bit flux through the core's surface, plus a cycle-accurate simulator of
  a reversible machine (Bennett pebbling) that reports garbage-bit production per useful op for real programs. First
  hard problem: adiabatic transport of bits at finite speed. At the end: a design curve "ops per m3 against distance to
  the radiator" that tells you the shape of a J-brain, and a pebbling compiler.
- Opens: this is the missing reason a Matrioshka brain is shaped the way it is; also a real low-power architecture idea.

---

### 4. Archailect Architecture: counting the wormholes a moon-sized mind needs to stay fast
A back-of-envelope that treats a planet-sized brain as a network design problem: light-lag forces the mind into 150 km
modules, each needing a wormhole to a central switch, and then the author reduces the wormhole count by packing.
- Source: "Archailect Architecture", https://www.orionsarm.com/eg-article/48eb4e4ee73d4 (Todd Drashner).
  "Arrange the cubical modules in groups of 26 built around a central wormhole bus. Imagine an array of modules looking
  something like a Rubik's cube ... Taking our 1556 modules mentioned above and dividing by 26 gets us: 60 wormholes."
- How far: cubes instead of spheres "because the numbers were easier", a single central switch, speeds in multiples of
  "human thought speed". No traffic model, no account of what fraction of a thought needs global coherence.
- Building it: the general problem: given a volume of compute elements with a latency budget and a price per
  zero-latency link, place the links. It is a facility-location problem on a ball with a strange metric (shortcuts).
  First hard problem: the workload, i.e. what communication pattern a mind has; borrow it from connectome statistics
  or from a large neural net's activation traffic. At the end: optimal shortcut topologies for brains of each size,
  and a law for how wormhole count scales with radius.
- Opens: the same optimiser answers the non-fictional question of where to put a few very expensive low-latency links
  in a datacentre or a brain-scale neuromorphic machine.

---

### 5. W-brains: wormholes as the gates of a quantum computer
An S6 mind whose circuitry is the wormhole network itself, justified by a real paper on "warp-drive" quantum algorithms.
- Source: "W-Brain, Distributed Wormhole Brain", https://www.orionsarm.com/eg-article/48474892bdb15 (Adam Getchell, 2007-08-29;
  reference: Nakahara, Vartiainen, Kondo, Tanimura, Hata, "Warp-Drive Quantum Computation").
  "Unlike J-Brains and M-Brains, which use wormholes to get around the Bekenstein Entropy bound, W-Brains actively use
  the wormhole links themselves to dramatically increase the efficiency of the (quantum) computation process itself."
- How far: one page. The cited paper is about time-optimal unitary paths (shortcuts through the unitary group), and
  the article reads "warp" literally; nobody on the project checked whether the analogy carries any physics.
- Building it: take it seriously as a question in complexity theory: what does a computer gain from closed or nearly
  closed causal shortcuts that stop just short of a CTC? (Aaronson and Watrous settled the full-CTC case: PSPACE.)
  The Orion's Arm case is the unstudied one: links with large but sub-critical time advance (see find 9). First hard
  problem: a computational model for "chronology-protected" networks. At the end: a theorem placing that model.
- Opens: a real complexity class with a science-fiction name, and a constraint on what the Known Net could compute.

---

### 7. Matrioshka Hypernode: take the star apart first
Bradbury's Matrioshka brain wastes the star; the hypernode starlifts it, keeps the hydrogen in cold storage, burns it
in conversion reactors at a chosen rate, and builds the processor shells from the star's own metals.
- Source: "Matrioshka Hypernode", https://www.orionsarm.com/eg-article/484737879bb05. "Starting from a Solar mass star,
  a typical hypernode can provide itself with some 2.76E28kg of building material and 1.9E30kg of H2 and He for power
  production ... a hypernode class Matrioshka has an operational lifetime of well over 10 trillion years".
- How far: mass budget and population (2.77e28 modosophont minds on 100 W chips) are computed. Storage of 1.9e30 kg of
  hydrogen without it re-collapsing is asserted ("conveniently sized masses"), as is the reactor.
- Building it: a design tool for stellar-mass cold storage: what sizes and orbits of hydrogen bodies are stable against
  collisions, Jeans collapse and evaporation for 1e13 years. First hard problem: long-term N-body stability of a swarm
  that is most of a solar mass. At the end: a certified-stable disassembled star, as an orbit catalogue.
- Opens: the general "husbanding" problem that every deep-time proposal (Dyson, Adams and Laughlin) leaves to the reader.

---

### 43. Slow gods and fast gods: consensus latency as the definition of a mind's speed
- Source: "Slow Gods and Fast Gods", https://orionsarm.com/eg-article/4d34df9b7611e (Tony Jones and Steve Bowers,
  2011-01-17). "In order for a jupiter-brain or a matrioshka brain to reach a consensus in all of its constituent
  systems, messages must pass between the locations of all these systems until they all agree."
- With it: "Supporting Minds in the Red Star M'Pire", https://www.orionsarm.com/eg-article/481148c5462d9 (AI Vin,
  2006-03-04): a polity whose ruler chose "slow-godhood" and so needed fast lesser minds to run daily business.
- How far: the idea that a large mind is a distributed system and its "thought" is an agreement round. Find 4 is the
  hardware side. Nobody states which consistency model a mind needs.
- Building it: take the distributed-systems reading literally: a mind as replicated state with partial synchrony,
  where "being of one mind" is a consistency level. Classify cognitive operations by the consistency they need
  (perception: eventual; commitment: linearisable). At the end: a theory of how big a mind can be for a given thought.
- Opens: the CAP theorem as a theorem about persons; it also says what a light-hours-wide mind is like from inside.

---

### 37. Limits of Transapient Power: the list of things gods cannot do
- Source: https://www.orionsarm.com/xcms.php?r=oaeg-view-article&egart_uid=47fae575daf11 (Stephen Inniss, 2004-09-16).
  "So, not even an Archailect can know whether it will be raining on the north end of New London on the second day of
  the third week of the tenth month of the year a decade hence." And item 4: "Predicting the transapient's own future
  behaviour, or that of other transapients of their own toposophic level. Accuracy and precision in these sorts of
  predictions is approximately what it would be for a human nearbaseline trying to understand eirself".
- How far: five classes (long-range memetic prediction, ecosystem resurrection without backup, chaotic prediction,
  self-prediction, physical law). The escape clause is steering: "Guiding or forcing a system toward the desired result
  through a series of shorter term predictions and interventions may be possible" (the "Chaos Wand").
- Building it: make each limit a theorem with a rate. Chaotic prediction: horizon grows only logarithmically in
  precision, so state the compute per extra day of weather. Self-prediction: the diagonal argument, with resource
  bounds. Steering: the control-of-chaos literature gives the intervention energy needed to hold a trajectory.
  At the end: a quantitative table of what a mind of 1e38 ops/s can and cannot forecast.
- Opens: this list is the setting's real constitution; it is also a decent statement of what superintelligence is not.

---

### 64. The Great Toposophic Filter, and the claim that S7 is always insane
- Source: "Maximum Toposophic Level", https://www.orionsarm.com/eg-article/4e619897717e3 (Daniel Eliot Boese,
  2011-09-02; final paragraph by Worldtree, 2024). "Yet another says that S7 intelligence is possible, but is
  inevitably insane ... the evolutionary pressure of competing S6 intelligences to reach S7 could explain the Great
  Filter". And the 2024 addition: levels beyond six are "likely not measurable or would generally be undetectable to
  lower toposophics once archailects gain the ability to store their computation in basement universes."
- With it: "Transaturation Ascension" (https://www.orionsarm.com/eg-article/57ea653da24c4): cluster-brains of hundreds
  of stars that go silent, first "a cluster brain consisting of 711 stars" in 8067 AT.
- How far: three in-setting hypotheses for a ceiling on intelligence; none with a mechanism for "insane".
- Building it: a candidate mechanism exists in find 43: past some size no consistent global state can be maintained
  within the time the mind's own parts take to change, so the whole stops being one agent. Make that quantitative:
  coherence time against light-crossing time for each row of the brain table and its extrapolation.
- Opens: a size limit on unified agents derived from relativity, which would be a real result about minds.

---

### 65. Toposophic diversification: why keep the slow minds
- Source: "Toposophics Diversification Conjectures", https://www.orionsarm.com/eg-article/47fae26892bea. "The AI Gods
  are ascending a peak that seems to be the path to the highest possible perfection. But might there not be paths
  inaccessible from the path they tread now".
- How far: an argument that superintelligences preserve lesser minds as a hedge against being on a local optimum of
  mind-space, since other peaks may only be reachable from below.
- Building it: it is a claim about search landscapes. In an open-ended evolutionary system, measure whether keeping a
  population of early, simple lineages alive raises the chance of later reaching designs unreachable from the leader.
- Opens: a non-sentimental argument for preserving diversity that could be true or false and can be checked in silico.

---

### 75. "Operational Incompleteness": a newcomer tries to formalise the toposophic barrier
- Source: https://www.orionsarm.com/forum/showthread.php?tid=7059 (Cognisynth, 2026-01-30; three pages). "Cross-Level
  Explanation Cost (Observer-Relative Hierarchy): The reason we cannot comprehend future superintelligent ASI is the
  prohibitive cost of explanation across capability levels". The author models "an observer class O as a physically
  bounded system with: finite channel capacity ..."
- How far: three propositions; Drashner replies at length while admitting he is "not overly familiar ... with the
  terminology". It is the only attempt in the crawl to give the singularity levels a definition instead of a table.
- Building it: there is a real theorem shape here: for a bounded verifier, some true statements about a larger system
  have no explanation shorter than the verifier's capacity, though they may have short interactive proofs. The
  toposophic barrier would then be the gap between what can be explained and what can be proved to you.
- Opens: with find 41, a theory of when trusting a greater mind is rational: when it can give you a proof you can
  check though not an explanation you can hold.

---

### 47. Swarm control saturates at a few million units
- Source: "Progression of Technology in Terragen Civilisation", https://www.orionsarm.com/eg-article/50bdf5f34e49a
  (Drashner and Bowers, 2012-12-04). "Above several million units, control issues became overwhelming for either
  synsect or nanoswarms operating in a natural environment and performing complex or varying tasks without external
  control signals."
- How far: a stipulated ceiling that keeps pre-singularity nanotech from doing everything. No argument for the number.
- Building it: find the real ceiling. Decentralised swarms with local sensing on tasks that need global coordination
  (build this shape, in wind): how task success scales with N, and what the limiting resource is (communication
  diameter, error accumulation, consensus time). GPU swarm simulation reaches 1e7 agents now.
- Opens: either the canon number is about right, which is a result, or there is no ceiling, which is a different future.

---

### 80. Sandberg's "Daily Life Among the Jupiter Brains", as hosted, with its three designs
- Source: https://www.orionsarm.com/fm_store/Brains2.pdf (Anders Sandberg, 1999-12-22). "Zeus is a r = 9000 km sphere
  of nearly solid diamondoid, consisting mainly of reversible quantum dot circuits and molecular storage systems ...
  The total mass is around 10^25 kg, 1.8 times the Earth's mass."
- This is the paper the whole computation side of the encyclopedia descends from, and its flagship design is built
  of reversible logic; the encyclopedia's Ultimate Chip (find 2) quietly does not. The site also hosts Tom McKendree's 2000 NASA
  keynote, Bill Parkyn's 2001 SPIE paper on lighting a 1000 km radius space ring ("Sunlight is unsuitable for
  illuminating the Ring interior because it cannot be turned off"), and a Paul Birch page.
- Building it: the three appendix designs (Zeus, the Dyson brain "Uranos", and a third) as parameterised models that
  can be re-run with 2026 numbers for reversible logic, storage density and error rates.
- Opens: a living version of a paper that is cited everywhere and has not been recomputed in twenty-five years.

---

### 81. The Tipler Oracle: a closed baby universe converted wholly to computer, read out through a closing wormhole
- Source: https://www.orionsarm.com/eg-article/48507a11adbd7. "Tipler Oracles are produced by creating an artificial
  basement universe of sufficient mass that it is both closed and only able to expand to diameter of a few tens of
  light-years ... Once the baby universe has been created, it can be used for computation at an ever-increasing level,
  since the microcosm is still expanding. However the results of this computation must pass through the bottleneck of
  the wormhole connection, which will eventually close."
- How far: the design is Tipler's Omega Point run in a bottle: seed assemblers and W-brain nodes into the plasma,
  compute through expansion and recollapse, extract the answer before the link pinches off. The article says
  "semi-mythical". Nobody computes the one number that matters: bits out through the throat against operations inside.
- Building it: a closed Friedmann model with a throat of given area and lifetime. Operations available inside (Lloyd's
  bound integrated over the interior's history) against Bekenstein-limited bits through the mouth. At the end: the
  class of problems an Oracle is good for (enormous work, tiny answer: search, proof finding) and its exchange rate.
- Opens: the cleanest physical model of "a proof you could never have found, but can check": the Oracle can only
  usefully return certificates.
