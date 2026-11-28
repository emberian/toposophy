# Wave 1 cross-family run: Grok, S0-S3 table, sub-CTC wormholes, chaos and Tipler bounds

_Archived from the supervising session's scratch directory on 2026-11-28 during harvest; local absolute paths rewritten to repo-relative or `paperbin/` form. Content otherwise verbatim._

---

<!-- source: out_grok_table_oracles.md -->

# Independent derivation: S0–S3 audit, sub-CTC wormholes, chaos bounds, Tipler exchange rate

Read-only. Cells below were recomputed from the encyclopedia pages, Warren D. Smith’s 1995 limits paper, and Adam Getchell’s 2006 wormhole notes. `SOURCES.md` and `TABLE_S0_S3.md` were not opened. An “op” is an irreversible 2-to-1 bit destruction in Smith’s sense: minimum energy \(k_B T \ln 2\) joules (Smith, Answer 4A).

Constants used (SI, CODATA 2018 where defined):

| symbol | value |
|---|---|
| \(k_B\) | \(1.380649\times 10^{-23}\,\mathrm{J\,K^{-1}}\) |
| \(\ln 2\) | \(0.69314718056\) |
| \(k_B T \ln 2\) at \(300\,\mathrm{K}\) | \(2.8709789\times 10^{-21}\,\mathrm{J}\) |
| \(k_B T \ln 2\) at \(1000\,\mathrm{K}\) | \(9.5699296\times 10^{-21}\,\mathrm{J}\) |
| \(\sigma\) | \(5.670374419\times 10^{-8}\,\mathrm{W\,m^{-2}\,K^{-4}}\) |
| \(c\) | \(299792458\,\mathrm{m\,s^{-1}}\) |
| \(c_s\) | \(18000\,\mathrm{m\,s^{-1}}\) (Smith’s diamond example) |
| \(N_A\) | \(6.02214076\times 10^{23}\,\mathrm{mol^{-1}}\) |
| diamond density used by the table | \(3.52\,\mathrm{g\,cm^{-3}}\) |

Smith’s sustained irreversible rate (Answer 4D), photon cooling, \(T_{\mathrm{universe}}\to 0\):

\[
s \le \frac{\sigma^{1/4}}{k_B \ln 2}\, A^{1/4} P^{3/4}
= \frac{P}{k_B T \ln 2},\qquad T=\Bigl(\frac{P}{\sigma A}\Bigr)^{1/4}.
\]

Smith’s photon information flux (Answer 1B), which is the entropy flux \((4/3)\sigma T^3\) of a blackbody:

\[
\dot I \le \frac{4}{3}\,\frac{\sigma^{1/4}}{k_B \ln 2}\, A^{1/4} P^{3/4}
= \frac{4}{3}\, s.
\]

Phonon versus photon, fixed \((P,A)\), two polarizations and one speed \(c_s\) (the replacement \(c\to c_s\) inside the photon-gas count): the information rate is larger by \(\sqrt{c/c_s}\). Folded with the \(4/3\),

\[
\frac{\dot I_{\mathrm{phonon}}}{s_{\mathrm{photon}}}
= \frac{4}{3}\sqrt{\frac{c}{c_s}}
= 172.07304
\quad(c_s=18000\,\mathrm{m\,s^{-1}}).
\]

Smith’s own \(q=1\) comparison is smaller: \((1/2)^{1/4}\sqrt{c/c_s}=108.52\), which he rounds to “109 times” the photon bound. The encyclopedia’s bandwidth uses 172, not 109. Real diamond has three acoustic branches and a Debye temperature \(\Theta_D\sim 1800\text{–}2200\,\mathrm{K}\); the \(T^4\) phonon law is Smith’s low-temperature formula and is already failing at the \(2049\,\mathrm{K}\) implied by the chip’s digit string.

---

## Section 1 — Ultimate Chip and the S0–S3 table

Tags: **derived** (a stated cell is fixed by a formula and other stated cells), **chosen** (a free parameter), **consistent** (arithmetic agrees with a chosen parameter), **violates** (contradicts another cell or a physical bound under the article’s own stated conditions).

### 1.1 Ultimate Chip

Geometry stated: \(1\,\mathrm{cm}\times 1\,\mathrm{cm}\times 1\,\mathrm{mm}\).

| cell | stated | recomputation | tag |
|---|---|---|---|
| volume | (implicit) | \(1\times 1\times 0.1=0.100\,\mathrm{cm^3}=10^{-7}\,\mathrm{m^3}\) | derived |
| mass | \(0.352\,\mathrm{g}\) | \(3.52\,\mathrm{g\,cm^{-3}}\times 0.100\,\mathrm{cm^3}=0.352\,\mathrm{g}\) exactly | derived from chosen density \(3.52\,\mathrm{g\,cm^{-3}}\) |
| temperature | \(300\,\mathrm{K}\) | see power row | chosen label; contradicted by the rate’s digits |
| power | \(100\,\mathrm{W}\) | free | chosen |
| processing | \(5.09911\times 10^{21}\) bit/s | Smith 4D at \(A=1.0000\,\mathrm{cm^2}\), \(P=100\,\mathrm{W}\): \(5.0991078\times 10^{21}\,\mathrm{s^{-1}}\) | derived, wrong surface |
| storage | \(4.88\times 10^{20}\) bits | see below | chosen engineering density |
| bandwidth | \(8.77\times 10^{23}\) bit/s | \(5.0991078\times 10^{21}\times 172.073=8.7742\times 10^{23}\), rounds to \(8.77\times 10^{23}\) | derived from the 172 factor |

The five-significant-figure rate is not an independent measurement. It is Smith’s textbook evaluation of Answer 4D on a window of \(1\,\mathrm{cm^2}\) at \(100\,\mathrm{W}\). With \(\sigma=5.6704\times 10^{-8}\) and the defined \(k_B\) the same evaluation prints \(5.0991135\times 10^{21}\). Smith’s prose example says a \(1\,\mathrm{cm^2}\), \(100\,\mathrm{W}\) chip is limited to \(1.61\times 10^{22}\,\mathrm{s^{-1}}\). That example is \(\pi\) times the formula: \(\pi\times 5.09911\times 10^{21}=1.602\times 10^{22}\). Answer 1B’s numerical example (\(1\,\mathrm{m^2}\), \(1\,\mathrm{W}\) \(\to 2.15\times 10^{21}\,\mathrm{bit\,s^{-1}}\)) matches the formula without the extra \(\pi\). The encyclopedia followed the formula, not the misprinted 4D example.

**Surface error.** The slab’s radiating area is

\[
A=2(1\,\mathrm{cm}\times 1\,\mathrm{cm})+4(1\,\mathrm{cm}\times 1\,\mathrm{mm})=2.40\,\mathrm{cm^2}=2.40\times 10^{-4}\,\mathrm{m^2},
\]

not \(1\,\mathrm{cm^2}\). Smith 4D on the true area at \(100\,\mathrm{W}\) is \(6.347\times 10^{21}\,\mathrm{s^{-1}}\) at \(T=1646\,\mathrm{K}\).

**Temperature contradiction.** The \((A,P)\) pair that produces \(5.09911\times 10^{21}\) is a photon blackbody at

\[
T=\bigl(100/(\sigma\times 10^{-4})\bigr)^{1/4}=2049.26\,\mathrm{K},
\]

not \(300\,\mathrm{K}\). At the stated \(300\,\mathrm{K}\):

- One square centimetre of photon blackbody radiates \(\sigma T^4\times 10^{-4}=0.04593\,\mathrm{W}\), not \(100\,\mathrm{W}\).
- The real \(2.40\,\mathrm{cm^2}\) surface radiates \(0.11023\,\mathrm{W}\). Landauer at \(300\,\mathrm{K}\) on that power is \(3.84\times 10^{19}\) irreversible ops/s. The stated rate is **132.8 times** this photon-cooling ceiling.
- If \(100\,\mathrm{W}\) is sunk at \(300\,\mathrm{K}\) by conduction or by a phonon channel into a larger radiator, Landauer alone allows \(100/(k_B\cdot 300\cdot\ln 2)=3.483\times 10^{22}\,\mathrm{s^{-1}}\). The stated rate is then 14.64% of Landauer, i.e. \(6.83\,k_B T\ln 2\) per op. That is physically allowed, and it is **not** what the digits compute. The digits are the \(2049\,\mathrm{K}\) photon bound pasted onto a \(300\,\mathrm{K}\) label.

Bremermann’s \(mc^2/h\) on \(0.352\,\mathrm{g}\) is \(4.77\times 10^{46}\,\mathrm{s^{-1}}\). The chip is not near it, and does not claim to be.

**Storage is an encoding choice.** At molar mass \(12.011\,\mathrm{g\,mol^{-1}}\) the chip holds \(1.765\times 10^{22}\) carbon atoms. The backup articles’ own rule, one bit per \(^{12}\mathrm{C}/^{13}\mathrm{C}\) pair, would store \(8.82\times 10^{21}\) bits in \(0.352\,\mathrm{g}\) of equimolar mix (molar mass \(12.5\)), **18.1 times** the stated \(4.88\times 10^{20}\) bits. The stated density is \(0.02765\) bit/atom, about one bit per \(36.2\) atoms, i.e. \(4.88\times 10^{21}\,\mathrm{bit\,cm^{-3}}\). It sits far under the Bekenstein bound on the circumscribed sphere (\(\sim 10^{37}\) bits) and is not fixed by Landauer or by Smith 4D. Tag: **chosen**.

**Bandwidth** matches \((4/3)\sqrt{c/c_s}\) times the processing rate to three figures. It is not a separate measurement. Applying that factor on top of a photon-derived \(s\) double-counts the story: \(s\) was already the photon heat limit, and \(172\) is a phonon-information multiplier relative to that photon \(s\). At \(2049\,\mathrm{K}\), next to diamond’s Debye temperature, Smith’s phonon \(T^4\) law is outside its stated range (“considerably smaller than the Debye temperature”, “on the order of \(300\,\mathrm{K}\) for the usual materials”).

### 1.2 S0 near-baseline human

| cell | stated | recomputation | tag |
|---|---|---|---|
| mass | \(1.5\,\mathrm{kg}\) | anatomical round number (tissue is nearer \(1.3\text{–}1.4\,\mathrm{kg}\)) | chosen |
| volume | \(1500\,\mathrm{cm^3}\) | \(1.5\,\mathrm{kg}/1500\,\mathrm{cm^3}=1.00\,\mathrm{g\,cm^{-3}}\) | consistent with water density; both ends chosen |
| side | \(11.5\,\mathrm{cm}\) | \(11.5^3=1520.9\,\mathrm{cm^3}\); \(1500^{1/3}=11.447\,\mathrm{cm}\) | consistent to \(1.4\%\); rounded |
| speed | \(10^{18}\,\mathrm{s^{-1}}\) | Landauer at \(20\,\mathrm{W}\), \(300\,\mathrm{K}\) allows \(6.97\times 10^{21}\,\mathrm{s^{-1}}\). Stated rate is \(3500\) times under that | chosen human-equivalent; does not violate Landauer |
| storage | \(10^{18}\) bits | set equal to the op rate times \(1\,\mathrm{s}\) | chosen coupling, not a synapse count |
| backup memory cube | \(3\,\mathrm{mm}\) side, triple redundancy | pure pair-coded diamond for \(3\times 10^{18}\) bits is a cube \(\approx 0.32\,\mathrm{mm}\) on a side (\(\sim 800\times\) less volume) | chosen; the prose includes “connectivity and support” |
| packaged backup | \(\approx 1\,\mathrm{cm^3}\) | \(1/0.027\approx 37\times\) the \(3\,\mathrm{mm}\) cube | chosen casing overhead |

### 1.3 S0 Turingrade

| cell | stated | recomputation | tag |
|---|---|---|---|
| volume | \(150\,\mathrm{cm^3}\) | — | chosen |
| mass | \(527\,\mathrm{g}\) | \(527/150=3.5133\,\mathrm{g\,cm^{-3}}\) | derived from diamond-like density |
| side | \(5.3\,\mathrm{cm}\) | \(5.3^3=148.9\,\mathrm{cm^3}\); \(150^{1/3}=5.313\,\mathrm{cm}\) | consistent |
| speed, storage | \(10^{18}\,\mathrm{s^{-1}}\), \(10^{18}\) bits | copied from the human row | chosen target, not from the \(25\%\) active mass |
| \(75\%\) non-processing | stated | does not enter the speed arithmetic | chosen overhead |
| backup | same \(3\,\mathrm{mm}\) / \(1\,\mathrm{cm^3}\) | same data volume as the human | consistent |

Minimum Landauer power at \(300\,\mathrm{K}\) for \(10^{18}\,\mathrm{s^{-1}}\) is \(2.87\,\mathrm{mW}\). Not binding.

### 1.4 S0 superturingrade

| cell | stated | recomputation | tag |
|---|---|---|---|
| mass | \(580\,\mathrm{g}\)–\(1.3\,\mathrm{kg}\) | — | chosen range |
| volume | \(165\)–\(375\,\mathrm{cm^3}\) | low-end density \(580/165=3.515\,\mathrm{g\,cm^{-3}}\); high-end \(1300/375=3.467\,\mathrm{g\,cm^{-3}}\) | low end is diamond; high end is \(1.3\%\) light if the substrate is the same diamond |
| side | \(5.8\)–\(7.2\,\mathrm{cm}\) | \(7.2^3=373.2\,\mathrm{cm^3}\) matches \(375\). \(5.8^3=195.1\,\mathrm{cm^3}\), not \(165\). The cube root of \(165\,\mathrm{cm^3}\) is \(5.485\,\mathrm{cm}\) | **high end consistent; low end violates the stated volume** |
| speed | \(1.1\times 10^{18}\)–\(10^{20}\,\mathrm{s^{-1}}\) | — | chosen |
| storage | \(1.1\times 10^{18}\)–\(10^{20}\) bits | copied from the speed column | chosen coupling |
| backup side | \(3.1\)–\(14.4\,\mathrm{mm}\) | \(3\times(1.1)^{1/3}=3.097\,\mathrm{mm}\) matches \(3.1\). \(3\times 100^{1/3}=13.92\,\mathrm{mm}\), not \(14.4\). \(14.4/3=4.8\) and \(4.8^3=110.6\), i.e. a \(10\%\) volume slip | low end derived; high end approximate |
| packaged backup | \(1\)–\(125\,\mathrm{cm^3}\) | \(125=5^3\). Memory cube \(1.44^3\approx 3.0\,\mathrm{cm^3}\); packaging ratio \(\approx 42\), next to the human ratio \(\approx 37\) | chosen round outer cube |

### 1.5 S1 hyperturing

| cell | stated | recomputation | tag |
|---|---|---|---|
| side | \(25\,\mathrm{cm}\) | — | chosen |
| volume | \(15625\,\mathrm{cm^3}\) | \(25^3=15625\) exactly | derived |
| mass | \(55\,\mathrm{kg}\) | \(15625\times 3.52\,\mathrm{g}=55000\,\mathrm{g}\) | derived |
| speed | \(1.56\times 10^{22}\,\mathrm{s^{-1}}\) | \(15625\times 10^{18}=1.5625\times 10^{22}\), printed \(1.56\times 10^{22}\) | derived from a **chosen** \(10^{18}\,\mathrm{ops\,s^{-1}\,cm^{-3}}\) |
| storage | \(1.56\times 10^{22}\) bits | same number as the speed | chosen coupling |
| bio equivalent | \(+25\%\) mass, \(4\times\) volume | density \(68.75\,\mathrm{kg}/62500\,\mathrm{cm^3}=1.10\,\mathrm{g\,cm^{-3}}\) | consistent with wet tissue |
| single backup | \(8814\,\mathrm{mm^3}\approx 2.07\,\mathrm{cm}\) | \(2.066^3\,\mathrm{cm^3}\approx 8818\,\mathrm{mm^3}\). Bit density \(1.770\times 10^{21}\,\mathrm{cm^{-3}}\). Diamond has \(1.765\times 10^{23}\) atoms/cm³, so \(\approx 1\) bit per \(100\) atoms (\(0.3\%\) off a clean \(1/100\)) | side consistent with volume; density is a round atomic encoding, not pair-coding |
| triple unit | \(\approx 3\,\mathrm{cm}\) side | \(2.07\times 3^{1/3}=2.985\,\mathrm{cm}\) | derived |
| modosophont processor | \(1\,\mathrm{cm^3}\) | \(10^{18}\,\mathrm{s^{-1}}\) at the S1 volumetric rate | derived |
| modosophont backup | \(0.6\,\mathrm{mm^3}\), \(0.85\,\mathrm{mm}\) | \(8814\,\mathrm{mm^3}\times(10^{18}/1.56\times 10^{22})=0.565\,\mathrm{mm^3}\). \(0.85^3=0.614\,\mathrm{mm^3}\) | derived to rounding |

S1 volumetric rate \(10^{18}\,\mathrm{cm^{-3}\,s^{-1}}\) is \(510\) times below one Ultimate Chip (\(5.099\times 10^{22}\,\mathrm{cm^{-3}\,s^{-1}}\)). That gap matches the narrative that Ultimate Chips are an S2 device. It is still a choice, not a bound: Landauer at \(300\,\mathrm{K}\) on a \(25\,\mathrm{cm}\) diamond cube is far above \(1.56\times 10^{22}\,\mathrm{s^{-1}}\) once the waste-heat area is the cube’s \(0.375\,\mathrm{m^2}\).

### 1.6 S2 and the chip-count contradiction

Processing volume \(1{,}145{,}100\,\mathrm{cm^3}\) and chip volume \(0.100\,\mathrm{cm^3}\) give

\[
N_{\mathrm{vol}}=1.1451\times 10^{7}\ \text{chips}.
\]

Mass \(4031\,\mathrm{kg}/0.352\,\mathrm{g}=1.1452\times 10^{7}\) chips. From the density identity, \(1.1451\times 10^{7}\times 0.352\,\mathrm{g}=4030.75\,\mathrm{kg}\), which prints as \(4031\,\mathrm{kg}\). **Mass is derived from volume.**

Storage \(5.1\times 10^{27}\) bits at the chip density \(4.88\times 10^{20}\) bits/chip gives

\[
N_{\mathrm{store}}=5.1\times 10^{27}/4.88\times 10^{20}=1.0451\times 10^{7}\ \text{chips}
\]

(\(9.6\%\) under \(N_{\mathrm{vol}}\)).

Speed \(5.1\times 10^{27}\,\mathrm{s^{-1}}\) at \(5.09911\times 10^{21}\) per chip gives

\[
N_{\mathrm{speed}}=1.0002\times 10^{6}\ \text{chips}.
\]

**The speed cell is the million-chip product \(10^{6}\times 5.1\times 10^{21}\).** The volume cell is the 11.45-million-chip product. Running every chip in the stated volume at the stated chip rate produces \(5.839\times 10^{28}\,\mathrm{s^{-1}}\), **11.45 times** the stated brain rate. One of those two cells is wrong; they cannot be true together.

Backup volume \(1.045\,\mathrm{m^3}\) is the storage cell divided by the chip volumetric density \(4.88\times 10^{21}\,\mathrm{bit\,cm^{-3}}\):

\[
5.1\times 10^{27}/4.88\times 10^{27}\,\mathrm{m^{-3}}=1.0451\,\mathrm{m^3}.
\]

Side \(1.015\,\mathrm{m}\): \(1.015^3=1.0457\,\mathrm{m^3}\). Triple redundancy side \(1.015\times 3^{1/3}=1.464\,\mathrm{m}\), stated \(1.46\,\mathrm{m}\). **Backup geometry is derived from the storage cell and the chip density.** It inherits \(N_{\mathrm{store}}\), not \(N_{\mathrm{speed}}\).

The \(50\,\mathrm{m}\) support cube is \(1.25\times 10^{5}\,\mathrm{m^3}\). Processing volume is \(9.2\times 10^{-6}\) of that cube. The support size is chosen; it is not a packing of the chips.

“32 Ultimate Chips to run an S1 mind” is \(1.56\times 10^{22}/4.88\times 10^{20}=31.97\). **Derived, and it uses the storage limit, as the prose says.** \(32\times 0.100\,\mathrm{cm^3}=3200\,\mathrm{mm^3}\). Stated side \(1.5\,\mathrm{cm}\) cubes to \(3.375\,\mathrm{cm^3}\) against \(3.2\,\mathrm{cm^3}\). Triple side \(2.15\,\mathrm{cm}\) is \(1.5\times 3^{1/3}=2.16\,\mathrm{cm}\). Modosophont volume \(0.215\,\mathrm{mm^3}\) matches a \(0.60\,\mathrm{mm}\) cube (\(0.6^3=0.216\)); pure chip density would give \(0.205\,\mathrm{mm^3}\) for \(10^{18}\) bits (\(5\%\) slack).

The prose factor “\(10^{7}\) times a modosophont” is not the op ratio. The op ratio is \(5.1\times 10^{27}/10^{18}=5.1\times 10^{9}\). The \(10^{7}\) is a chosen “accessible portion”.

### 1.7 S3 moon-brain

| cell | stated | recomputation | tag |
|---|---|---|---|
| radius | \(2000\,\mathrm{km}\) including support | — | chosen |
| volume | \(3.35\times 10^{10}\,\mathrm{km^3}\) | \(\tfrac{4}{3}\pi (2000)^3=3.3510\times 10^{10}\,\mathrm{km^3}\) | derived, full sphere, not a shell |
| mass | \(7\times 10^{21}\,\mathrm{kg}\) | mean density \(0.209\,\mathrm{g\,cm^{-3}}\). Solid diamond at \(3.52\,\mathrm{g\,cm^{-3}}\) would be \(1.18\times 10^{23}\,\mathrm{kg}\). Fill factor \(0.059\) | chosen; not a solid Ultimate-Chip packing |
| speed | \(2.97\times 10^{38}\,\mathrm{s^{-1}}\) | photon Landauer on the sphere at \(1000\,\mathrm{K}\): see below | derived |
| storage | \(1.64\times 10^{55}\) bits in the table; \(1.64\times 10^{45}\) bits in the backup paragraph | factor \(10^{10}\) between the two sentences | **internal contradiction** |
| communication | \(5.12\times 10^{40}\,\mathrm{bit\,s^{-1}}\) | \(172.07\times\) the \(1000\,\mathrm{K}\) op rate | derived from the same factor as the chip |
| backup time | “nearly nine hours” | \(1.64\times 10^{45}/5.12\times 10^{40}=3.203\times 10^{4}\,\mathrm{s}=8.90\,\mathrm{h}\) | derived from the **prose** storage, not the table storage |

Sphere area \(A=4\pi R^2=5.02655\times 10^{13}\,\mathrm{m^2}\) at \(R=2.000\times 10^{6}\,\mathrm{m}\). A \(1000\,\mathrm{K}\) blackbody radiates

\[
P=\sigma A T^4=2.850\times 10^{18}\,\mathrm{W},
\]

and Landauer gives

\[
s=\frac{P}{k_B T\ln 2}=2.9783\times 10^{38}\,\mathrm{s^{-1}},
\]

which prints as \(2.97\times 10^{38}\). The temperature \(1000\,\mathrm{K}\) is the Ultimate Chip article’s own phonon/photon crossover (“below \(\sim 1000\) degrees Kelvin”), not a number printed in the S3 row. The row does not say \(1000\,\mathrm{K}\). The rate is what you get if the entire \(2000\,\mathrm{km}\) surface is the radiator at that crossover. This is the one S3 performance cell that is a real bound rather than a chip count.

At \(300\,\mathrm{K}\) the same surface allows only \(8.0\times 10^{36}\,\mathrm{s^{-1}}\), 37 times below the stated rate. A \(300\,\mathrm{K}\) S3 of this radius **violates** photon Landauer. The “hot” Ultimate Chip phrase is load-bearing: the rate requires \(\approx 1000\,\mathrm{K}\).

**Storage versus baryons.** \(7\times 10^{21}\,\mathrm{kg}\) of carbon is \(3.51\times 10^{47}\) atoms. Then \(1.64\times 10^{55}\) bits is \(4.67\times 10^{7}\) bits per atom. That **violates** one bit per baryon, independent of temperature, coding, and wormholes. \(1.64\times 10^{45}\) bits is \(4.7\times 10^{-3}\) bit/atom, about one bit per \(214\) atoms of the stated mass, which is an ordinary encoding density. The nine-hour sentence is arithmetic on \(1.64\times 10^{45}\), not on \(1.64\times 10^{55}\). The table cell is the impossible one. Using \(1.64\times 10^{55}\) with the stated bandwidth gives a copy time of \(1.0\times 10^{7}\) years, not nine hours.

The same mass packed as Ultimate Chips (\(3.52\,\mathrm{g\,cm^{-3}}\), \(5.099\times 10^{21}\,\mathrm{s^{-1}}\) per \(0.1\,\mathrm{cm^3}\)) would run at \(1.0\times 10^{47}\,\mathrm{s^{-1}}\) and store \(9.7\times 10^{45}\) bits. The stated speed is \(3\times 10^{8}\) times slower than that packing, which is what the radiative ceiling at \(1000\,\mathrm{K}\) requires: the mass is not the binding constraint, the surface is. The prose says lower-S hardware made from S3 technology “seems to use hardware that is effectively identical to Second Singularity systems”. That sentence and a \(1000\,\mathrm{K}\) surface-limited moon-brain can both be true only if most of the mass is not switching at the chip’s room-temperature spec.

The “\(10^{11}\) times a modosophont” clause is chosen. The op ratio to \(10^{18}\,\mathrm{s^{-1}}\) is \(2.97\times 10^{20}\).

### 1.8 What is chosen, what is derived, what breaks

Op ratios along the singularity steps, from the stated speeds:

\[
\frac{\mathrm{S1}}{\mathrm{S0}}=1.560\times 10^{4},\qquad
\frac{\mathrm{S2}}{\mathrm{S1}}=3.269\times 10^{5},\qquad
\frac{\mathrm{S3}}{\mathrm{S2}}=5.824\times 10^{10}.
\]

Source note 47’s “15,600×, then \(\sim 3\times 10^{5}\), then \(\sim 6\times 10^{10}\)” matches these quotients. Nothing in Landauer, Bekenstein, or the chip formula produces that sequence. S0’s \(10^{18}\,\mathrm{s^{-1}}\) is chosen. S1 multiplies a chosen \(10^{18}\,\mathrm{cm^{-3}\,s^{-1}}\) by \(25^3\). S2 multiplies a million chips by the chip rate and then ignores the 11.45 million chips implied by its own volume. S3 is the first rate that is actually a surface integral of \(k_B T\ln 2\) at a named physical temperature.

Broken or mixed cells, in one place:

1. Ultimate Chip rate digits are Smith 4D at \(1\,\mathrm{cm^2}\), \(100\,\mathrm{W}\), \(T=2049\,\mathrm{K}\), while the label says \(300\,\mathrm{K}\) and the slab has \(2.4\,\mathrm{cm^2}\). At \(300\,\mathrm{K}\) the stated rate is 133 times the slab’s own photon cooling limit.
2. Chip storage is \(\sim 18\times\) below the article’s own carbon-pair code, and bandwidth is \(172.07\times\) the (already inconsistent) rate.
3. Superturingrade’s low-end side \(5.8\,\mathrm{cm}\) cubes to \(195\,\mathrm{cm^3}\), not the stated \(165\,\mathrm{cm^3}\).
4. S2 has three chip counts: \(1.145\times 10^{7}\) (volume and mass), \(1.045\times 10^{7}\) (storage and backup), \(1.00\times 10^{6}\) (speed).
5. S3 storage is printed as both \(1.64\times 10^{55}\) and \(1.64\times 10^{45}\). Only \(10^{45}\) is compatible with one bit per baryon and with the nine-hour copy time. The copy time itself is derived and fine.
6. S3’s \(2.97\times 10^{38}\,\mathrm{s^{-1}}\) is a \(1000\,\mathrm{K}\) blackbody bound. It violates a \(300\,\mathrm{K}\) reading of the same radius. It does not violate Landauer once the moon-brain is hot.

---

## Section 2 — Chronology-protected sub-CTC wormhole networks

### 2.1 The object Getchell actually defines

Getchell (2006) takes Hawking’s chronology protection conjecture as an engineering rule: an exterior closed timelike curve puts a Cauchy horizon on the throat, and the back-reaction (Visser radiation between the mouths) destroys the wormhole. A single wormhole becomes a time machine when a time shift \(\Delta t\) is induced and the mouths are then brought closer, in flat-space travel time, than that shift. A **Roman configuration** is a network in which no single wormhole is a time machine and a cycle of them is. His two-wormhole test, with \(\Delta\) the time shift through a mouth pair and \(=\) the flat-space travel time, is

\[
\Delta(A\!\to\!A')+\Delta(B\!\to\!B') \;>\; (A'\,{=}\,B)+(B'\,{=}\,A).
\]

The safe-side rewrite is that the directed graph whose edge weights are coordinate delays has no non-positive cycle. Acyclicity of the time-shift graph is his sufficient condition; a positive margin \(\delta\) is the same condition opened by a finite gap. The W-brain article (Getchell 2007) is a different claim: it cites Nakahara, Vartiainen, Kondo, Tanimura, and Hata, “Warp-Drive Quantum Computation”, and reads “warp” as a wormhole. That paper is about time-optimal paths in the unitary group. It does not give a CTC a complexity class. The class comes from elsewhere.

Aaronson and Watrous (Proc. R. Soc. A, 2009), in Deutsch’s fixed-point model of a CTC: a polynomial-size classical or quantum computer with CTC registers satisfies

\[
\mathrm{P_{CTC}}=\mathrm{BQP_{CTC}}=\mathrm{PSPACE}.
\]

The accepting object is a stationary state of the evolution around the loop. The transcript of an exponential configuration graph never has to be written down. Lloyd’s postselected-CTC model is a different class (\(\mathrm{PP}\)) and is not used here.

### 2.2 Model

A **\(\delta\)-causal wormhole computer** on a spatial region of volume \(V\) is:

1. Processors \(i\) with local state of \(m_i\) bits. Processor \(i\) applies at most one local transition per proper time \(\tau_i>0\). In external coordinate time \(T\) it performs at most \(T/\tau_i\) transitions. The aggregate transition rate is capped by the same Landauer integral as Section 1,

   \[
   R=\sum_i\frac{1}{\tau_i}\le \rho(T_{\mathrm{th}})\,V,
   \]

   where \(\rho\) is the irreversible op rate per unit volume at the temperature the waste heat can actually leave.

2. Two edge sets. A spatial edge of length \(\ell_e\) has coordinate delay \(d_e=\ell_e/c\ge 0\). A wormhole edge has delay

   \[
   d_e=d_e^{\mathrm{throat}}-\Delta t_e,
   \]

   where \(\Delta t_e\) is Getchell’s induced time shift. \(d_e\) may be negative.

3. **Chronology protection.** In the graph of spatial edges plus wormhole edges, every directed cycle \(C\) satisfies

   \[
   \sum_{e\in C} d_e \ge \delta > 0.
   \]

   This is Hawking’s conjecture as a graph inequality, and it is Roman’s test with a uniform margin. It forbids a Deutsch fixed point: a fixed point needs a cycle whose delay is zero, so that the state is a consistency condition rather than a later event.

4. Throat \(e\) of area \(A_e\), operated as a blackbody channel at temperature \(T_{\mathrm{th}}\) in Smith’s stated window \(10^3\,\mathrm{K}\le T_{\mathrm{th}}\le 10^9\,\mathrm{K}\), has bit rate

   \[
   B_e=\frac{4}{3}\,\frac{\sigma T_{\mathrm{th}}^3}{k_B\ln 2}\,A_e.
   \]

   At fixed temperature, power scales with area and Answer 1B becomes linear in \(A_e\). Summed,

   \[
   B=\sum_e B_e=\frac{4\sigma T_{\mathrm{th}}^3}{3 k_B\ln 2}\sum_e A_e.
   \]

   Getchell’s numerical check of the same formula: \(r_0=1\,\mathrm{nm}\), \(P=1\,\mathrm{MW}\), \(A=4\pi r_0^2\), predicted bandwidth \(4.048\times 10^{21}\,\mathrm{bit\,s^{-1}}\). Recomputation with CODATA constants gives \(4.048\times 10^{21}\,\mathrm{bit\,s^{-1}}\).

The Ford–Roman quantum inequality bounds how large a negative energy, and therefore how large a \(\Delta t_e\), a given throat can support. No numerical QI floor is derived here. \(\delta\) is an input. The W-brain’s “billion-plus wormholes” is a count of edges, not a complexity result.

### 2.3 Complexity

**Theorem (unrolling).** Fix memory \(S=\sum_i m_i\) bits, aggregate rate \(R\), external time \(T\), cycle floor \(\delta>0\). Every closed loop can be traversed at most

\[
I\le \frac{T}{\delta}
\]

times. The machine’s transcript is an ordinary causal history of at most \(N\le R T\) local transitions. A Turing machine simulates the history in time \(O(N\cdot \mathrm{poly}(S))\) and space \(O(S+\log N)\).

**Corollary (polynomial resources).** If \(S\), \(R T\), and \(T/\delta\) are all polynomial in the input length, the languages decided are exactly \(\mathrm{P}\) for a classical transition function and exactly \(\mathrm{BQP}\) for a local quantum one. Causality lets the simulator execute the same gates in order. A wormhole changes delays. It does not change the gate set.

**Corollary (where PSPACE returns, and what it costs).** Polynomial memory and exponentially many iterations, \(T/\delta=2^{\mathrm{poly}(n)}\), decide exactly the languages a polynomial-space Turing machine decides, i.e. \(\mathrm{PSPACE}\), because a polynomial-space machine already runs for at most exponential time before it repeats a configuration. The \(\delta\)-causal machine pays that exponential transcript. Deutsch’s CTC decides the same class with a polynomial number of gates, because the accepting object is the fixed point and not the transcript.

**Resource separation, stated without assuming \(\mathrm{P}\ne\mathrm{PSPACE}\).**

| model | time | memory | class under that bound |
|---|---|---|---|
| \(\delta\)-causal, \(\delta\ge n^{-O(1)}\) | polynomial | polynomial | \(\mathrm{P}\) or \(\mathrm{BQP}\) |
| \(\delta\)-causal, \(T/\delta\) exponential | exponential | polynomial | \(\mathrm{PSPACE}\) |
| Deutsch CTC (Aaronson–Watrous) | polynomial | polynomial | \(\mathrm{PSPACE}\) |

Sending \(\delta\to 0^+\) inside a polynomial time bound does not recover the CTC class. A positive \(\delta\), however small, still charges one traversal per iteration. The fixed-point axiom is a different axiom, not the limit of a long unrolling inside polynomial time.

### 2.4 Depth, width, and \(\sum A_e\)

Total irreversible work in time \(T\) is at most the volume integral

\[
W\le \rho V T.
\]

\(\delta\) does not appear. Chronology-protected wormholes do not increase the number of ops the volume can perform.

They change the shape of the circuit. Let one communication layer carry \(w\) bits, and let the schedule give every layer-crossing edge a coordinate delay of at least \(\delta\) (the cycle floor; a systolic loop is itself a cycle). The layer lasts

\[
\tau=\max\Bigl(\delta,\;\frac{w}{B}\Bigr)
=\max\Biggl(\delta,\;
\frac{3 k_B\ln 2}{4\sigma T_{\mathrm{th}}^3}\,\frac{w}{\sum_e A_e}\Biggr).
\]

Depth and width inside external time \(T\):

\[
D\le\frac{T}{\tau},\qquad
W_{\mathrm{layer}}\le\min(\rho V\,\tau,\; B\tau,\; S).
\]

The product of depth and work-per-layer is at most \(\rho V T\), independent of \(\delta\) and of the throat area. Shrinking \(\delta\) buys depth and sells width per layer, until the throats cannot carry \(w\) bits in time \(\delta\). Past that point extra time shift does nothing and \(\tau\) sticks at \(w/B\).

Compare a simply-connected ball of the same volume, whose fastest global layer is the light-crossing time \(V^{1/3}/c\). When the wormhole layer is the binding delay (\(\tau=\delta\), which requires \(\sum A_e\) large enough that \(B\delta\ge w\)),

\[
\frac{D_{\mathrm{wormhole}}}{D_{\mathrm{light}}}
=\frac{V^{1/3}}{c\,\delta}.
\]

That is the parallel-depth speedup. The size speedup is 1: both machines are capped by \(\rho V T\). Written as a single pair,

\begin{align*}
\mathrm{depth\ speedup}(\delta,V,\textstyle\sum A_e)
&=\frac{V^{1/3}}{c\,\tau(\delta,\sum A_e)},\\[4pt]
\mathrm{work\ speedup}&=1,
\end{align*}

with \(\tau\) as above. A W-brain is a low-latency interconnect for a machine that was already going to do \(\rho V T\) ops. It is not an oracle for \(\mathrm{PSPACE}\) unless a cycle is allowed to close.

---

## Section 3 — Rates for prediction, self-prediction, and steering

The S3 rate derived in Section 1 is \(R_3=2.97\times 10^{38}\) irreversible bit-ops per second at \(1000\,\mathrm{K}\) on the \(2000\,\mathrm{km}\) sphere. The brief’s upper end, \(10^{48}\,\mathrm{s^{-1}}\), is not a cell in the S0–S3 table. Drashner’s note quoted in the source file says S4 and S5 had no published parameters. The formulas below are homogeneous in \(R\). Substituting \(10^{48}\,\mathrm{s^{-1}}\) multiplies every compute budget by \(3.4\times 10^{9}\) and changes no threshold that was already saturated at \(R_3\).

Inniss’s list, items 3 and 4 and the Chaos Wand sentence, are the targets. Item 3 says an archailect cannot know whether it will rain at one named place on New London a decade out, and that shorter interventions may still steer the system. Item 4 says self-prediction and peer-prediction at the same toposophic level have the quality of a person predicting themself.

### 3.1 Chaotic prediction

Let the variational equation along a trajectory have Lyapunov exponents \(\lambda_i\) in \(\mathrm{s^{-1}}\), of which \(u\) are positive. For a \(C^{1+\varepsilon}\) diffeomorphism with an absolutely continuous invariant measure, Pesin’s identity says the Kolmogorov–Sinai entropy equals the sum of the positive exponents:

\[
h_{\mathrm{KS}}=\sum_{i=1}^{u}\lambda_i\qquad(\mathrm{nats\,s^{-1}}).
\]

**Theorem (bits).** A forecast of length \(\tau\) that keeps the unstable volume from growing by more than a factor \(\Gamma\) requires, beyond the information for an infinitesimal forecast,

\[
\Delta I(\tau)\ge \frac{\tau}{\ln 2}\sum_{i=1}^{u}\lambda_i-\log_2\Gamma
\qquad\text{bits}.
\]

Special cases, one unstable direction, \(\lambda>0\):

- per Lyapunov time \(t_L=1/\lambda\): \(\Delta I=1/\ln 2=1.442695\) bits;
- per doubling time \(t_2=\ln 2/\lambda\): \(\Delta I=1\) bit exactly.

**Theorem (marginal compute).** Integrate \(d\) degrees of freedom, \(\nu\) steps per doubling time, \(\alpha\) arithmetic operations per step per degree of freedom, on \(b\)-bit words, with bit-complexity \(M(b)\) per arithmetic operation. After \(n\) doubling times, \(b(n)=b_0+n\) for a single unstable direction (and \(b(n)=b_0+n(\sum_i\lambda_i)/(\lambda_1\ln 2)\) for the full spectrum, counting in leading doubling times). The work to reach horizon \(n\) is

\[
W(n)=\alpha\nu d\sum_{j=0}^{n-1} M(b_0+j)
\qquad\text{bit-ops}.
\]

\(M(b)\ge b\), because each input bit is read. The cost of one more doubling time is then

\[
\Delta W(n)\ge \alpha\nu d\,(b_0+n).
\]

It grows linearly with the horizon. Schoolbook multiplication, \(M(b)=\Theta(b^2)\), makes \(\Delta W\) quadratic in \(n\). The Landauer energy of those bit-ops at temperature \(T\) is at least \(W\cdot k_B T\ln 2\) joules only for the bit-ops that are erased; reversible arithmetic can sit under that, and the inequality \(M(b)\ge b\) remains.

**Theorem (sensors).** Those \(\Delta I\) bits have to be true of the initial condition. Acquiring them and later erasing them at temperature \(T\) costs at least

\[
E_{\mathrm{meas}}\ge \Delta I\cdot k_B T\ln 2
\]

joules. For one mode and one Lyapunov time the \(\ln 2\) cancels and the floor is \(k_B T\) joules, which at \(300\,\mathrm{K}\) is \(4.14\times 10^{-21}\,\mathrm{J}\). The joule floor is irrelevant at archailect scales. What is relevant is whether the bits exist in the sensor stream.

Entropy injected by unresolved scales and by external forcing arrives at some rate \(h_{\mathrm{ext}}\) bits per second. Sensors deliver \(h_{\mathrm{sens}}\) bits per second about the unstable subspace. Once the machine is fast enough to assimilate the sensor stream, further ops do not create missing bits. The conditional entropy of a one-bit future event (rain or not) reaches order 1 after a horizon

\[
\tau_\star
=\frac{\ln 2}{\sum_i\lambda_i}\,I_0
\]

when \(h_{\mathrm{sens}}\ge h_{\mathrm{KS}}\), with \(I_0\) the initial bits about the unstable subspace, and after the shorter time set by \((h_{\mathrm{KS}}-h_{\mathrm{sens}})\) when the sensors lose. Compute enters as a threshold, not as a slope:

\[
W(\tau_\star)\le R\cdot t_{\mathrm{assim}}.
\]

If the inequality holds, the horizon is \(\tau_\star(I_0,h_{\mathrm{sens}},h_{\mathrm{KS}})\) and is independent of \(R\). If it fails, the horizon is the largest \(\tau\) with \(W(\tau)\le R\,t_{\mathrm{assim}}\), and Theorem (marginal compute) is the rate.

**S3 against a planetary atmosphere.** Take a modern-scale explicit model as a worked point, not as an OA cell: \(d=10^{9}\) degrees of freedom, \(\alpha=10^{2}\) arithmetic ops per cell per step, \(\nu=10^{2}\) steps per doubling time, \(b_0=64\), \(M(b)=b^2\). One doubling time costs

\[
\alpha\nu d b_0^2=10^{2}\cdot 10^{2}\cdot 10^{9}\cdot 4096=4.1\times 10^{16}\ \text{bit-ops}.
\]

\(R_3\) supplies that many bit-ops in \(1.4\times 10^{-22}\,\mathrm{s}\). Arithmetic width becomes comparable to a one-second budget of \(R_3\) only at

\[
(b_0+n)^2\sim\frac{2.97\times 10^{38}}{\alpha\nu d}\sim 3\times 10^{25},
\]

i.e. \(n\sim 10^{12}\) doublings. At a 2-day doubling time that horizon is \(10^{12}\) days. The prose storage \(1.64\times 10^{45}\) bits still holds the state. **Precision and op-count do not bind a decade, nor a geological era, for any atmosphere model of this size.**

The decade in Inniss’s sentence is about 1826 doublings if \(t_2=2\,\mathrm{days}=1.728\times 10^{5}\,\mathrm{s}\), which is 1826 extra bits per unstable mode. Carrying 2000-bit words through the model above costs \(\sim 4\times 10^{19}\) bit-ops per doubling time, still a fraction of a microsecond of \(R_3\).

The obstruction is \(I_0\) and \(h_{\mathrm{ext}}\). Sunlight intercepted by Earth is about \(1.7\times 10^{17}\,\mathrm{W}\). Interpreted as a Landauer ceiling at \(300\,\mathrm{K}\),

\[
\frac{1.7\times 10^{17}}{k_B\cdot 300\cdot\ln 2}\approx 6\times 10^{37}\ \text{bit-erasures per second},
\]

that is an upper bound on irreversible operations the planet’s insolation can pay for, not a count of weather-relevant bits. \(R_3\) is five times that ceiling. An S3 can assimilate any sensor stream the planet can thermodynamically support. Future solar fluctuations, and any forcing entropy the sensors do not see, are not in the present tape. Item 3’s decade-ahead rain bit stays undecided because \(\tau_\star\) runs out, not because \(R_3\) runs out. Raising the rate from \(10^{38}\) to \(10^{48}\,\mathrm{s^{-1}}\) does not move \(\tau_\star\).

### 3.2 Self-prediction and equal peers

**Theorem (diagonal).** Let \(\mathrm{Pred}\) be a program which on input \((\lceil A\rceil, x)\) halts in \(T(|x|)\) steps and prints a bit. Define \(D\) by \(D(x)=1-\mathrm{Pred}(\lceil D\rceil, x)\). Then \(D(x)\ne\mathrm{Pred}(\lceil D\rceil, x)\) for every \(x\) on which \(\mathrm{Pred}\) halts, and \(D\) itself halts in \(T(|x|)+O(|\mathrm{Pred}|+|x|)\) steps.

No predictor bounded by \(T\) is correct on every machine bounded by \(T\) plus one simulation. The overhead can be made a fixed polynomial; it cannot be removed, because the diagonal machine has to run the predictor.

**Theorem (lookahead).** An agent of op rate \(R\) that spends rate \(R_{\mathrm{model}}\le R\) on a self-model can finish a prediction of a decision whose own evaluation takes time \(\tau\), with lookahead \(\Delta t>0\), only if

\[
R_{\mathrm{model}}\ge R_{\mathrm{subject}}\frac{\tau}{\tau-\Delta t}>R_{\mathrm{subject}}.
\]

If the subject is the whole agent, \(R_{\mathrm{subject}}=R\) and \(R_{\mathrm{model}}\le R\), so \(\Delta t\le 0\). A full-fidelity copy running at the same rate finishes level with the action. It does not finish before it. A partial model of a subsystem with rate \(f R\), \(f<1\), can look ahead, and the unmodeled residue is free to diagonalize against the published prediction by the previous theorem.

Two equal agents make this a game. In matching pennies with a private fair bit, every strategy of a rate-\(R\) player has advantage \(0\) against a rate-\(R\) peer. If the peer’s bit is pseudorandom against time \(R\cdot\Delta t\), the advantage is negligible in that security definition. Item 4’s “about what a nearbaseline gets when predicting themself” is this equality case: the contested bit stays \(\Theta(1)\) bits of entropy per decision, and raising both players from \(R_3\) to \(10^{48}\,\mathrm{s^{-1}}\) together does not shrink it.

A concrete S3 cut: a decision that takes \(\tau=1\,\mathrm{s}\) of the whole \(2.97\times 10^{38}\,\mathrm{s^{-1}}\), wanted \(0.1\,\mathrm{s}\) early, needs a model of rate \(3.30\times 10^{38}\,\mathrm{s^{-1}}\). That model does not fit inside the moon-brain it is modeling. A second, strictly faster machine can predict the first. A peer at the same rate cannot, on the full state, with a positive lookahead.

### 3.3 The Chaos Wand

**Theorem (data rate).** For \(\dot x=Ax+Bu+w\), let \(\lambda_i\) be the eigenvalues with positive real part. Any controller that keeps the state mean-square bounded, with the noise and observation model of the data-rate theorem (Nair–Evans; Tatikonda–Mitter), must carry from sensor to actuator at least

\[
R_{\mathrm{ctrl}}\ge\sum_{\mathrm{Re}\,\lambda_i>0}\frac{\mathrm{Re}\,\lambda_i}{\ln 2}
\qquad\mathrm{bit\,s^{-1}}.
\]

Reason: an unstable volume element multiplies by \(\exp(t\sum\mathrm{Re}\,\lambda_i)\). Specifying the cell that contains the state costs that many nats. A slower channel leaves a residual volume that grows, and the second moment leaves every ball.

If each of those bits is erased at temperature \(T\), the controller’s information power is

\[
P_{\mathrm{info}}\ge k_B T\ln 2\cdot R_{\mathrm{ctrl}}
=k_B T\sum_{\mathrm{Re}\,\lambda_i>0}\mathrm{Re}\,\lambda_i
\qquad\mathrm{W}.
\]

The \(\ln 2\) cancels. This is the Landauer power of the feedback stream. It is not the actuator power.

Ott–Grebogi–Yorke control uses an arbitrarily small parameter kick in the zero-noise limit, paid for by a waiting time that grows as a power of \(1/\varepsilon\). Pyragas control uses a continuous delay feedback \(K\bigl(x(t-\tau)-x(t)\bigr)\) with \(\tau\) the orbit period. Neither construction repeals the inequality during the interval in which the orbit is actually being held. Both can use a much smaller mechanical energy than a brute-force cancellation of the flow, and both still need \(R_{\mathrm{ctrl}}\) bits per second while they hold it.

**Weather-scale information cost.** One mode with a 2-day doubling time has \(\lambda=\ln 2/t_2\) and

\[
R_{\mathrm{ctrl}}=\frac{1}{t_2}=5.787\times 10^{-6}\,\mathrm{bit\,s^{-1}}.
\]

For \(N_u\) such modes, \(R_{\mathrm{ctrl}}=N_u/t_2\) and, at \(300\,\mathrm{K}\),

\[
P_{\mathrm{info}}=N_u\,k_B\cdot 300\cdot\lambda=N_u\cdot 1.661\times 10^{-26}\,\mathrm{W}.
\]

Even \(N_u=10^{20}\) independent synoptic modes, which is far past any atmospheric count, costs \(5.8\times 10^{14}\,\mathrm{bit\,s^{-1}}\) and \(1.7\times 10^{-6}\,\mathrm{W}\) of erased feedback. \(R_3\) covers the bit rate. The information half of the wand is cheap for anything with a planetary doubling time.

The mechanical half is the energy of the intervention. Condensing or re-evaporating \(1\,\mathrm{mm}\) of water over \(1\,\mathrm{km^2}\) moves a latent heat

\[
2.5\times 10^{6}\,\mathrm{J\,kg^{-1}}\times 10^{6}\,\mathrm{kg}=2.5\times 10^{12}\,\mathrm{J}.
\]

The S3 surface radiates \(2.85\times 10^{18}\,\mathrm{W}\), so the energy budget of the moon-brain, as waste heat, contains many such events per second. That comparison does not say the waste heat is coupled into a chosen storm. Inniss’s condition is the one the theorem leaves standing: steering is possible when the actuators are already in the unstable system, and the bit rate they require is the sum above. Prediction without those actuators stops at \(\tau_\star\). The wand is the difference between the two theorems.

---

## Section 4 — Tipler oracle: ops inside, bits through the throat

### 4.1 Closed Friedmann interiors

The spatial slice is a 3-sphere of curvature radius \(a(t)\), geodesic pole-to-pole distance \(\pi a\), volume \(V=2\pi^2 a^3\). The brief’s diameter \(D_{\max}\) is identified with the curvature diameter \(2 a_{\max}\) in the table below, and the pole-to-pole alternative \(\pi a_{\max}=D_{\max}\) is the row \(a=D/\pi\). \(\Lambda=0\), \(k=+1\). Planck length \(\ell_P=\sqrt{\hbar G/c^3}=1.616255\times 10^{-35}\,\mathrm{m}\). Light-year \(9.460730\times 10^{15}\,\mathrm{m}\).

Dust, parametric cycloid, \(\eta\in[0,2\pi]\):

\[
a=\frac{a_{\max}}{2}(1-\cos\eta),\qquad
ct=\frac{a_{\max}}{2}(\eta-\sin\eta).
\]

Lifetime bang to crunch: \(t_{\mathrm{dust}}=\pi a_{\max}/c\). At turnaround \(\dot a=0\), so \(\rho=3c^2/(8\pi G a_{\max}^2)\) and

\[
M=\rho V=\frac{3\pi c^2 a_{\max}}{4G},\qquad
E=Mc^2=\frac{3\pi c^4 a_{\max}}{4G}.
\]

Radiation, \(\eta\in[0,\pi]\):

\[
a=a_{\max}\sin\eta,\qquad
ct=a_{\max}(1-\cos\eta),
\]

lifetime \(t_{\mathrm{rad}}=2 a_{\max}/c\), and \(E(a)=E_{\max}\cdot a_{\max}/a\) with the same \(E_{\max}\) at turnaround.

Margolus–Levitin: a system whose energy above a chosen ground state is \(E\) orthogonalizes at most at \(2E/(\pi\hbar)\) per second. The ground state used here is the empty comparison universe, so \(E\) is the matter or radiation energy on the slice. The Hamiltonian constraint of a closed cosmology sets the *total* energy, gravitational potential included, to zero. That constraint determines \(\dot a\). It does not stop local clocks. The integral below is Lloyd’s reading of Margolus–Levitin on the slice energy. It is not a gauge-invariant substitute for the constraint.

Dust, \(E\) constant:

\[
\nu\le\frac{2E}{\pi\hbar}=\frac{3}{2}\,\frac{c^4 a_{\max}}{G\hbar},
\]

\[
N_{\mathrm{dust}}=\nu\,t_{\mathrm{dust}}
=\frac{3\pi}{2}\,\frac{c^3 a_{\max}^2}{G\hbar}
=\frac{3\pi}{2}\left(\frac{a_{\max}}{\ell_P}\right)^2.
\]

Radiation: \(\nu(\eta)\propto 1/\sin\eta\) and \(dt\propto\sin\eta\,d\eta\), so the product is flat in conformal time. Integrating \(\eta\) from 0 to \(\pi\),

\[
N_{\mathrm{rad}}=\frac{3\pi}{2}\left(\frac{a_{\max}}{\ell_P}\right)^2,
\]

the same number. Near either singularity \(a\propto\sqrt{\tau}\) in proper time \(\tau\) to the bang or the crunch, so \(\nu\propto\tau^{-1/2}\) and \(\int\nu\,d\tau\) converges. Cutting out a Planck-curvature neighborhood removes a conformal-time fraction of order \(\ell_P/a_{\max}\), which does not change the leading figure. The instantaneous rate diverges. The integral does not.

The encyclopedia sentence “a near infinite amount of computation in a finite period of time” describes the divergent rate, and it describes Tipler’s shear-dominated Omega Point, where the energy in the computational degrees of freedom can grow fast enough that \(\int E\,dt\) diverges. Exact FLRW dust and exact FLRW radiation do not. If the throat pinches off at a finite scale factor, the lost tail of a radiation integral is the lost fraction of conformal time, not an infinite residue.

| \(a_{\max}\) | reading of “diameter” | dust lifetime | radiation lifetime | \(N_{\mathrm{ops}}\) | mass |
|---|---|---|---|---|---|
| \(D/\pi\) with \(D=10\,\mathrm{ly}\) | pole-to-pole \(10\,\mathrm{ly}\) | \(10.00\,\mathrm{yr}\) | \(6.37\,\mathrm{yr}\) | \(1.636\times 10^{103}\) | \(9.55\times 10^{43}\,\mathrm{kg}\) |
| \(5\,\mathrm{ly}\) | \(2a=10\,\mathrm{ly}\) | \(15.71\,\mathrm{yr}\) | \(10.00\,\mathrm{yr}\) | \(4.037\times 10^{103}\) | \(1.50\times 10^{44}\,\mathrm{kg}\) |
| \(10\,\mathrm{ly}\) | \(2a=20\,\mathrm{ly}\), or “\(10\,\mathrm{ly}\) radius” | \(31.42\,\mathrm{yr}\) | \(20.00\,\mathrm{yr}\) | \(1.615\times 10^{104}\) | \(3.00\times 10^{44}\,\mathrm{kg}\) |
| \(15\,\mathrm{ly}\) | \(2a=30\,\mathrm{ly}\) | \(47.12\,\mathrm{yr}\) | \(30.00\,\mathrm{yr}\) | \(3.633\times 10^{104}\) | \(4.50\times 10^{44}\,\mathrm{kg}\) |
| \(30\,\mathrm{ly}\) | \(2a=60\,\mathrm{ly}\) | \(94.25\,\mathrm{yr}\) | \(60.00\,\mathrm{yr}\) | \(1.453\times 10^{105}\) | \(9.01\times 10^{44}\,\mathrm{kg}\) |

“A few decades or centuries” in the article is the cycloid lifetime for curvature radii of tens of light-years, up to a couple of hundred light-years if one wants a full century (\(a_{\max}\approx 32\,\mathrm{ly}\) gives a dust life of about a century). The mass is a small galaxy’s, because \(M\propto a_{\max}\). That is what closure at this diameter costs. It is not a laboratory mass.

### 4.2 Bits through a throat of radius \(r_0\)

Three ceilings, all integrated over a throat that stays open for the whole dust lifetime \(t_{\mathrm{dust}}=\pi a_{\max}/c\). If a dust universe’s throat is open only for a proper-time fraction \(f\), both \(N\) and \(I\) scale by \(f\), because the dust op rate is constant and the bit rate is taken constant. Radiation ops are uniform in conformal time \(\eta\in[0,\pi]\) and proper time crowds near the bang and the crunch, so the ops fraction up to conformal time \(\eta_*\) is \(\eta_*/\pi\), not the proper-time fraction.

**Holographic / Bekenstein packing of the throat.** A surface \(A=4\pi r_0^2\) holds at most \(A/(4\ln 2\,\ell_P^2)\) bits. Refreshing once per light-crossing \(r_0/c\) gives

\[
B_{\mathrm{hol}}\le\frac{\pi c r_0}{\ln 2\,\ell_P^2},
\qquad
I_{\mathrm{hol}}\le B_{\mathrm{hol}}\,t_{\mathrm{dust}}
=\frac{\pi^2 r_0 a_{\max}}{\ln 2\,\ell_P^2}.
\]

Ops per outgoing bit:

\[
\frac{N}{I_{\mathrm{hol}}}
=\frac{3\ln 2}{2\pi}\,\frac{a_{\max}}{r_0}.
\]

The Planck length cancels. For \(r_0=1\,\mathrm{nm}\) and \(a_{\max}=10\,\mathrm{ly}\),

\[
I_{\mathrm{hol}}=5.16\times 10^{78}\ \mathrm{bits},
\qquad
\frac{N}{I_{\mathrm{hol}}}=3.13\times 10^{25}\ \mathrm{ops/bit}.
\]

At \(a_{\max}=15\,\mathrm{ly}\) (so \(2a_{\max}=30\,\mathrm{ly}\)) the same throat gives \(4.70\times 10^{25}\) ops/bit. Both numbers are \((3\ln 2/(2\pi))(a_{\max}/r_0)\).

**Smith Answer 1B at \(1000\,\mathrm{K}\),** inside the temperature window where he claims the formula, on area \(4\pi r_0^2\):

\[
B_{1000}=\frac{4}{3}\,\frac{\sigma (1000\,\mathrm{K})^3}{k_B\ln 2}\cdot 4\pi r_0^2.
\]

For \(r_0=1\,\mathrm{nm}\), \(B_{1000}=9.93\times 10^{7}\,\mathrm{bit\,s^{-1}}\). Over a dust life at \(a_{\max}=10\,\mathrm{ly}\),

\[
I_{1000}=9.84\times 10^{16}\ \mathrm{bits},
\qquad
\frac{N}{I_{1000}}=1.64\times 10^{87}\ \mathrm{ops/bit}.
\]

This is the exchange rate of an OA-temperature throat: the interior performs \(\sim 10^{87}\) Margolus–Levitin ops for each bit that thermal photons can carry out.

**Smith 1B with the entire slice energy pushed through the throat in time \(t_{\mathrm{dust}}\).** Average power \(P=E/t_{\mathrm{dust}}\) implies an equivalent blackbody temperature \(\sim 1.4\times 10^{19}\,\mathrm{K}\) on a \(1\,\mathrm{nm}\) throat, ten orders above the \(10^{9}\,\mathrm{K}\) limit of Smith’s derivation. The formal quotient at \(a_{\max}=10\,\mathrm{ly}\) is \(6.0\times 10^{38}\) ops/bit and \(I=2.7\times 10^{65}\) bits. It is an extrapolation, not a bound he claimed. It is recorded so the holographic ratio and the \(1000\,\mathrm{K}\) ratio are not the only two numbers on the table.

The achievable exchange rate for a throat that stays at a material temperature is the \(1000\,\mathrm{K}\) figure. The geometric ceiling, if the throat can be operated at the Bekenstein density, is \((3\ln 2/(2\pi))(a_{\max}/r_0)\) ops per bit. Between them, every honest operating point of this cosmology returns a short message from a long computation.

### 4.3 Find 75: the certificate is the message

Cognisynth’s operational incompleteness (thread 7059, 30 Jan 2026), as sharpened in the 24 Feb reply: an observer class \(O\) is a system with a finite channel, a finite memory, and a lifetime energy budget. Two theories are operationally indistinguishable for \(O\) when separating them to error \(\varepsilon\) costs more than

\[
I_O=\int_0^{\mathrm{Life}(O)}\mathrm{Bandwidth}(O)\,dt
\qquad\text{bits}
\]

and more than \(E_{\mathrm{budget}}(O)\). Three failure modes are named: no short explanation inside \(O\)’s language, a short explanation whose verification exceeds the budget, and a projection onto the interface that already saturates the channel. Drashner’s reply calls the first mode “brute force incomprehensibility” and adds a qualitative “Quality X” that might be incomprehensible even at small bit length. Cognisynth’s answer keeps the criterion operational: a new cognitive faculty matters to \(O\) exactly when it lowers \(O\)’s discrimination cost under the budget. The oracle is a case where those two costs split cleanly.

Let the interior run \(N\) Margolus–Levitin ops and the throat emit at most \(I_{\mathrm{out}}\) bits before pinch-off. A replay of the interior is an explanation of size on the order of the transcript, up to \(N\) bits of trace. For \(a_{\max}=10\,\mathrm{ly}\), \(N\sim 10^{104}\). No observer in the S0–S3 table has a lifetime integral of that order. The S3 prose storage is \(1.64\times 10^{45}\) bits, and the S3 surface rate \(5.12\times 10^{40}\,\mathrm{bit\,s^{-1}}\) would need \(\sim 10^{56}\) years to ingest \(10^{104}\) bits. The explanation does not fit in the observer, and it does not fit through the throat either: at \(1000\,\mathrm{K}\) the \(1\,\mathrm{nm}\) throat passes \(\sim 10^{17}\) bits over the whole dust life.

What can fit is a certificate \(w\) with \(|w|\le I_{\mathrm{out}}\). The observer’s task is then a check, not a replay.

- If the question is in \(\mathrm{NP}\), or in any class with non-interactive proofs whose witnesses are shorter than \(I_{\mathrm{out}}\) and whose verifier runs inside \(O\)’s op and energy budget, the throat is wide enough and the check is the rational use of the oracle. An S0 budget of \(10^{18}\,\mathrm{s^{-1}}\) over a \(10^{10}\,\mathrm{s}\) life is \(10^{28}\) ops, which checks a polynomial verifier on a witness of \(10^{16}\) bits several times over, provided the verifier is not worse than linear in the witness. The interior spent \(\sim 10^{87}\) ops per delivered bit and the observer spends \(\mathrm{poly}(|w|)\). That ratio is Find 75’s verification inequality, with the two sides evaluated:

  \[
  S_{\mathrm{explain}}\sim N
  \gg I_O
  \ge |w|
  \sim S_{\mathrm{verify}}.
  \]

- If the shortest verifiable certificate is longer than \(I_{\mathrm{out}}\), the interior may compute the answer and the throat still cannot deliver a checkable object. Extra interior ops do not help. The exchange rate says when this happens: a result whose shortest proof exceeds \(I_{\mathrm{out}}(r_0,T_{\mathrm{th}},t_{\mathrm{open}})\) is operationally indistinguishable from an undischarged claim, for every observer on the outer side.

- A one-shot message is a non-interactive certificate. Shamir’s theorem that \(\mathrm{IP}=\mathrm{PSPACE}\) uses interaction. A throat that pinches off after a single transmission does not give the outer observer a polynomial-round interactive proof. It gives whatever can be written in \(I_{\mathrm{out}}\) bits and checked later: NP witnesses, and non-interactive proofs when the observer holds the setup those proofs require. It does not give the outer observer the Deutsch-CTC ability from Section 2. The interior is a large ordinary computer in a closed cosmology. The wormhole is a bandwidth limit. Chronology protection on the outer network is a separate constraint and does not turn the baby universe into a CTC register.

The article’s failure modes line up with the same cut. A message that is a witness for the question that was asked is verifiable. A message that is gibberish, or a witness for a different question, or a payload whose distinguishing test exceeds \(I_O\), is exactly an object the outer observer cannot separate from noise or from a hostile theory inside the budget. Operational incompleteness does not say the oracle’s computation failed. It says the outer observer’s discrimination failed, and the exchange rate is the numerical size of that gap: \(10^{25}\) ops per bit at the holographic throat, \(10^{87}\) ops per bit at a \(1000\,\mathrm{K}\) throat, for a \(10\,\mathrm{ly}\) curvature radius and a \(1\,\mathrm{nm}\) mouth, over one dust lifetime.

