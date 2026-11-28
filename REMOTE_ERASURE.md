# Remote Bit Erasure and Phonon Logic as Thermodynamic Bounds (Find 3 & Find 2)

This document solves the third part of `START.md`:
> *Then take find 43 (consensus latency) and find 3 (remote erasure) and state each as a bound with its units.*

It also resolves the two unfinished Orion's Arm physics debates that govern compute density in solid matter:
1. **Find 3 (`tid=1560` & Jenkins 2015)**: Can a dense cold reversible core bypass local heat-rejection limits by swapping garbage bits into physical carriers, shipping them distance $L$ to a remote hot radiator, erasing them there, and shipping clean $|0\rangle$ bits back?
2. **Find 2 (`eg-article/48507b746e356` & `tid=282`)**: Can a diamondoid phonon switch achieve gain and fan-out at $300\;\text{K}$ up to `5.09911e21 bit/s`, or does phonon-phonon scattering force high-density computronium to run cold and reversible?

---

## 1. The Three-Part Remote-Erasure Computer: Parameters and Units

Model the computer as three coupled subsystems:
1. **Cold Reversible Core** $\mathcal{C}$: volume $V_c\;[\text{m}^3]$, boundary surface $A_c\;[\text{m}^2]$ (for a sphere of radius $R_c$, $A_c / V_c = 3/R_c\;[\text{m}^{-1}]$), temperature $T_c\;[\text{K}]$, maximum local core heat removal $P_{c,\max}\;[\text{W}]$ (if passive blackbody into a shielded cavity, $P_{c,\max} = \sigma_{\text{SB}} A_c T_c^4$).
2. **Bit Conveyor** $\mathcal{K}$: spans radial separation $L\;[\text{m}]$ across gravitational potential rise $\Delta\Phi = \Phi(R_c + L) - \Phi(R_c) \ge 0\;[\text{J}\,\text{kg}^{-1}]$, transporting fresh $|0\rangle$ bits inward at rate $\dot{Z}\;[\text{bit}\,\text{s}^{-1}]$ and high-entropy garbage bits outward at equal steady-state rate $\dot{Z}$.
3. **Remote Eraser / Radiator** $\mathcal{R}$: area $A_r\;[\text{m}^2]$ at radius $R_r = R_c + L$, operating at temperature $T_r \gg T_c\;[\text{K}]$ against background $T_{\text{bg}}\;[\text{K}]$ with power supply $P_r\;[\text{W}]$.

### Core Reversible Execution Parameters (Bennett Pebbling)
Suppose a workload consists of useful logical steps that, if executed irreversibly in space $S_{\text{mem}}\;[\text{bit}]$ and $N$ steps, would erase $1\;\text{bit}$ per step. Using **Bennett's (1989) $k$-ary recursive pebbling** ($k \ge 2$, $N = k^n$):
- Each irreversible macro-segment is compiled into $(2k - 1)^n$ reversible micro-operations, giving dimensionless **pebbling step multiplier**:
  $$\Upsilon_{\text{pebble}}(k, N) = N^{\varepsilon(k)} \quad [1], \qquad \varepsilon(k) = \frac{\ln(2k - 1)}{\ln k} - 1 \quad (\varepsilon(2) = \log_2 3 - 1 \approx 0.5850;\; \varepsilon(k) \to 0\text{ as } k \to \infty)$$
  at workspace expansion $S_{\text{rev}} = (k - 1)\log_k(N)\, S_{\text{mem}} + O(S_{\text{mem}})\;[\text{bit}]$.
- Every intermediate ancilla bit is reversibly uncomputed back to $|0\rangle$ inside $\mathcal{C}$ via bijective CNOT/Toffoli/Fredkin gates, consuming **zero** external $|0\rangle$ bits!
- Let $\gamma_{\text{irr}}\;[\text{bit}\,\text{op}^{-1}]$ be the **residual zero-bit consumption per useful op**:
  $$\gamma_{\text{irr}} = \gamma_{\text{out}} + \Upsilon_{\text{pebble}}(k, N)\,\gamma_{\text{ecc}}(T_c) \quad [\text{bit}\,\text{op}^{-1}]$$
  where $\gamma_{\text{out}}$ is external input/output overwrite per useful op (for pure search/simulation, $\gamma_{\text{out}} = |y|/N \ll 1$) and $\gamma_{\text{ecc}}(T_c)$ is fault-tolerant quantum/thermal syndrome bits extracted per physical gate. At core useful throughput $\dot{O}\;[\text{op}\,\text{s}^{-1}]$, required zero-bit flux is $\dot{Z} = \gamma_{\text{irr}} \dot{O}\;[\text{bit}\,\text{s}^{-1}]$, swapped into outgoing carriers via reversible 3-CNOT swap $(0, g) \mapsto (g, 0)$ (`tid=1560` #30) with zero logical entropy generation.
- Let $E_{\text{rev}}(\tau_{\text{sw}})\;[\text{J}\,\text{gate}^{-1}]$ be physical non-adiabatic leakage per reversible micro-op at switching time $\tau_{\text{sw}}$ ($E_{\text{rev}} \approx E_{\text{sig}} \frac{\tau_{\text{rel}}}{\tau_{\text{sw}}}$).

---

## 2. The Coupled Remote-Erasure Bound (with Units)

### Theorem 1 (Three-Bottleneck Bound on Useful Computation Rate and Volumetric Density)
For any stationary three-part remote-erasure computer $(\mathcal{C}, \mathcal{K}, \mathcal{R})$, the sustained useful computation rate $\dot{O}\;[\text{op}\,\text{s}^{-1}]$ and volumetric compute density $\mathcal{D}_O \equiv \dot{O} / V_c\;[\text{op}\,\text{m}^{-3}\,\text{s}^{-1}]$ satisfy:
$$\dot{O} \le \min\!\left(\dot{O}_{\text{ML}},\; \frac{\Phi_{0,\max} \, A_c}{\gamma_{\text{irr}}},\; \frac{P_{c,\max}}{\Upsilon_{\text{pebble}} E_{\text{rev}} + \gamma_{\text{irr}} E_{\text{port}}},\; \frac{\dot{Z}_{\text{remote}}(A_r, P_r, T_r)}{\gamma_{\text{irr}}}\right) \quad [\text{op}\,\text{s}^{-1}]$$
and dividing by $V_c$ (with geometric surface-to-volume ratio $A_c / V_c = 3/R_c$ for a spherical core):
$$\mathcal{D}_O(R_c, L) \le \min\!\left(\frac{2 \rho_c c^2}{\Upsilon_{\text{pebble}} h},\; \frac{3\,\Phi_{0,\max}}{\gamma_{\text{irr}} R_c},\; \frac{P_{c,\max} / V_c}{\Upsilon_{\text{pebble}} E_{\text{rev}} + \gamma_{\text{irr}} E_{\text{port}}(L)},\; \frac{\sigma_{\text{SB}} A_r (T_r^4 - T_{\text{bg}}^4)}{\gamma_{\text{irr}} V_c k_B T_r \ln 2}\right) \quad [\text{op}\,\text{m}^{-3}\,\text{s}^{-1}]$$
where:
1. **$\Phi_{0,\max}\;[\text{bit}\,\text{m}^{-2}\,\text{s}^{-1}]$ is the core surface zero-bit flux limit**,
2. **$P_{c,\text{net}} = P_{c,\max} - P_{c0}\;[\text{W}]$ is the core's net cooling headroom** after subtracting fixed radiative backwarming $P_{c0} = \sigma_{\text{SB}} A_c F_{cr}(T_r^4 - T_c^4) + \sigma_{\text{SB}} A_c (1 - F_{cr})(T_{\text{bg}}^4 - T_c^4)$ (note that an unshielded $4\pi$ concentric hot radiator shell has view factor $F_{cr} = 1$ at *every* standoff $L$, requiring multi-layer reflective shields or a low-view-factor ring!),
3. **$E_{\text{port}}(L)\;[\text{J}\,\text{bit}^{-1}]$ is the parasitic heat deposited *at the cold core* per swapped bit** (including both mechanical exchange losses and sensible carrier enthalpy $\mu_{\text{bit}} \int_{T_c}^{T_{\text{in}}} c_p(T)\,dT$ if returning carriers arrive at $T_{\text{in}} > T_c$), and
4. **$\dot{Z}_{\text{remote}} = \min\!\left(\frac{P_r}{k_B T_r \ln 2},\, \frac{\sigma_{\text{SB}}^{1/4}}{k_B \ln 2} A_r^{1/4} P_r^{3/4}\right)\;[\text{bit}\,\text{s}^{-1}]$** is the remote radiator's Landauer erasure rate.

---

## 3. Resolving the `tid=1560` Paradox: Ballistic Mass Conveyors vs. Wave Channels

The four-page debate in `tid=1560` deadlocked because `Bear` and `Tachyon` analyzed massless radiation/conduction channels while Bob Jenkins analyzed degenerate solid-state mass pellets — and both sides made subtle physics errors in their own regimes. Evaluating $\Phi_{0,\max}$ and $E_{\text{port}}$ for both transport modes settles the question completely:

### Case A: Massless Wave / Photon Bit-Swap Channel Across Vacuum
Suppose the core exports garbage bits as electromagnetic waves of power $P_{\text{wave}}\;[\text{W}]$ across $A_c$ and imports ground-state modes at $T_{\text{in}} \ll T_c$. By Smith's radiation-entropy bound (Eq. 7, cited by `Tachyon` in `tid=1560` #29):
$$\Phi_{0,\text{wave}} = \frac{\dot{Z}}{A_c} \le \frac{4 \sigma_{\text{SB}}^{1/4}}{3 k_B \ln 2}\left(\frac{P_{\text{wave}}}{A_c}\right)^{3/4} \quad [\text{bit}\,\text{m}^{-2}\,\text{s}^{-1}].$$
If the core generates or thermalizes even fraction $\eta_{\text{emit}}$ of $P_{\text{wave}}$ at $T_c$, $P_{\text{wave}} \le \sigma_{\text{SB}} A_c T_c^4$ limits $\Phi_{0,\text{wave}} \le \frac{4}{3} \frac{\sigma_{\text{SB}} T_c^3}{k_B \ln 2}$ — **at most a factor of $\frac{4}{3}$ above ordinary blackbody Landauer erasure right at the core's own surface**! Thus **photons across vacuum cannot bypass the core's surface-area bottleneck** without heating the core boundary to the effective radiation temperature $T_{\text{eff}} = (P_{\text{wave}}/(\sigma_{\text{SB}} A_c))^{1/4}$.

*(Correction to `Tachyon` posts #29 & #34: Getchell also claimed that reversible swap `(x, y) -> (x, x XOR y)` inside the core costs $k_B T \ln 2$ per gate and that slowing a reversible algorithm by $N^b$ conserves total energy. Both are false: bijective CNOT gates have $\Delta S_{\text{logical}} = 0$, and adiabatic switching over $\tau_{\text{sw}}$ reduces energy dissipated per gate as $E_{\text{rev}} \propto \tau_{\text{rel}}/\tau_{\text{sw}} \to 0$.)*

### Case B: Ballistic Solid-State Mass Conveyor (Pellets / Tapes / Orbital Rings)
Suppose bits are encoded in degenerate internal states (nuclear spins or $^{12}\text{C}/^{13}\text{C}$ sites whose Hamiltonian levels are degenerate, $\Delta E_{\text{bit}} = 0$, so internal bit entropy does **not** radiate thermally in flight!) of cold solid pellets at $T_{\text{pellet}} \le T_c$, with mass-per-bit $\mu_{\text{bit}}\;[\text{kg}\,\text{bit}^{-1}]$, solid density $\rho_s\;[\text{kg}\,\text{m}^{-3}]$, core-boundary areal aperture fraction $f_{\text{pack}} \in (0, \frac{1}{2}]$, injection/capture speed $v\;[\text{m}\,\text{s}^{-1}]$, and core catch/launch mechanical loss fraction $\eta_{\text{kin}} \in [0, 1]$:

1. **Surface Zero-Bit Flux**:
   $$\Phi_{0,\text{pellet}} = \frac{f_{\text{pack}} \rho_s v}{2 \mu_{\text{bit}}} \quad [\text{bit}\,\text{m}^{-2}\,\text{s}^{-1}]$$
   **independent of $T_c$**! At $T_c = 0.5\;\text{K}$, blackbody radiation exports only $7.41 \times 10^{11}\;\text{bit}\,\text{m}^{-2}\,\text{s}^{-1}$, whereas memory-diamond pellets ($\rho_s / \mu_{\text{bit}} = 4.88 \times 10^{27}\;\text{bit}\,\text{m}^{-3}$) drifting across $f_{\text{pack}} = 0.1$ of $A_c$ at a gentle $v = 1\;\text{m}\,\text{s}^{-1}$ export **$2.44 \times 10^{26}\;\text{bit}\,\text{m}^{-2}\,\text{s}^{-1}$ — a $3.29 \times 10^{14}\times$ advantage over radiative cooling!**
2. **Core Catch/Launch Heating & The Escape-Velocity Trap**:
   Each bit arriving at relative speed $v$ across potential drop $\Delta\Phi(L)$ carries mechanical energy $E_{\text{mech}} = \mu_{\text{bit}}\left(\frac{1}{2}v^2 + \Delta\Phi(L)\right)\;[\text{J}\,\text{bit}^{-1}]$. If fraction $\eta_{\text{kin}}$ dissipates into the core during capture+relaunch, the core heat cost per exported bit is:
   $$E_{\text{port}}(L) = \eta_{\text{kin}} \mu_{\text{bit}} \left(\frac{1}{2} v^2 + \Delta\Phi(L)\right) \quad [\text{J}\,\text{bit}^{-1}].$$
   **Break-Even Criterion**: Remote ballistic erasure beats local Landauer erasure at $T_c$ **if and only if**:
   $$\eta_{\text{kin}} \mu_{\text{bit}} \left(\frac{1}{2} v^2 + \Delta\Phi(L)\right) < k_B T_c \ln 2 \quad \Longleftrightarrow \quad v_{\text{eff}} \equiv \sqrt{v^2 + 2\Delta\Phi(L)} < \sqrt{\frac{2 k_B T_c \ln 2}{\eta_{\text{kin}} \mu_{\text{bit}}}} \quad [\text{m}\,\text{s}^{-1}].$$
   **Quantitative Audit of Jenkins (`tid=1560` #25)**:
   - In post #25, Jenkins computed $N_A \cdot 10^3 \cdot k_B (5\;\text{K})\ln 2 = 28{,}816\;\text{J/kg}$ for $1\;\text{bit/nucleon}$ ($\mu_{\text{bit}} = 1.6605 \times 10^{-27}\;\text{kg/bit}$), then mistakenly wrote *"That many joules could accelerate that 1kg to 28801 meters per second"* (using $E = m v$ instead of $E = \frac{1}{2} m v^2$!).
   - The true unrecovered ($\eta_{\text{kin}} = 1$) break-even velocity at $T_c = 5\;\text{K}$ is **$v_{\text{crit}} = \sqrt{2 \times 28{,}816} = \mathbf{240.1\;\text{m}\,\text{s}^{-1}}$** for $1\;\text{bit/nucleon}$, and only **$\mathbf{11.52\;\text{m}\,\text{s}^{-1}}$** for Ultimate Chip memory diamond ($\mu_{\text{bit}} = 7.21 \times 10^{-25}\;\text{kg/bit}$, $66.34\;\text{J/kg}$)!
   - Out of a $1\,M_\odot$ gravity well at solar escape speed ($v_{\text{esc}} = 6.175 \times 10^5\;\text{m/s}$, $\frac{1}{2}v_{\text{esc}}^2 = 1.907 \times 10^{11}\;\text{J/kg}$), mechanical energy exceeds $5\;\text{K}$ Landauer erasure by **$6.62 \times 10^6\times$** (nucleon) and **$2.87 \times 10^9\times$** (memory diamond)! Thus ballistic remote erasure from a self-gravitating body is **catastrophically net-heating** unless:
     1. Momentum-exchange tethers / superconducting mass-drivers / Paul Birch orbital rings achieve regenerative energy recovery $\eta_{\text{kin}} < 3.5 \times 10^{-10}$ (diamondoid) or $< 1.5 \times 10^{-7}$ (nucleon), **OR**
     2. The core is arranged as a **rotationally/orbitally supported microgravity swarm or torus** (Jenkins's `dense.html`) where docking velocity at $\mathcal{C}$ is $v_{\text{dock}} \lesssim 1\;\text{m/s}$ and radial transfer uses exterior elastic gravitational/magnetic relays!
3. **Distance Law: In-Flight Carrier Mass vs. Radiator Separation $L$**:
   By Little's Law, sustaining useful op density $\mathcal{D}_O$ in core volume $V_c$ across radiator distance $L$ at mean radial carrier speed $\bar{v}_r$ locks up in-flight carrier mass:
   $$M_{\text{conveyor}}(L) = \frac{2 \gamma_{\text{irr}} V_c \mu_{\text{bit}} L}{\bar{v}_r}\,\mathcal{D}_O \quad [\text{kg}] \quad \Longrightarrow \quad \mathcal{D}_O(L) \le \frac{M_{\text{conv,max}} \, \bar{v}_r}{2 \gamma_{\text{irr}} \mu_{\text{bit}} V_c \, L} \propto L^{-1} \quad [\text{op}\,\text{m}^{-3}\,\text{s}^{-1}].$$
   Meanwhile, placing a thin remote radiator sphere of area $A_r = 4\pi (R_c + L)^2$ at distance $L$ scales the remote erasure cap as $\dot{Z}_{\text{remote}} \propto (R_c + L)^2 T_r^3$ (or $(R_c + L)^{1/2} P_r^{3/4}$ at fixed power $P_r$).
   **Why a Jupiter/Matrioshka Brain Has Nested Shells**:
   - At tiny $L \to 0$, $A_r \approx A_c$ starves radiator area ($\mathcal{D}_O \propto R_c^{-1}$).
   - As $L$ grows ($R_r = R_c + L \gg R_c$), radiator area grows as $L^2$ until $P_r$ saturates at $\dot{Z}_{\text{remote}} \propto L^{1/2} P_r^{3/4}$.
   - Beyond crossover distance $L^*$, **both** gravitational Climb $\Delta\Phi(L)$ and Little's-Law carrier mass $M_{\text{conveyor}} \propto L$ penalize $\mathcal{D}_O \propto L^{-1}$ (plus consensus latency $2L/c$ if memory is carried!). Balancing $A_r(L)$ against $M_{\text{conveyor}}(L)$ and $\Delta\Phi(L)$ forces optimal megastructures into **compact cold reversible inner cores surrounded at modest standoff $L^*$ by thin, high-area hot radiator/eraser shells** — the exact thermodynamic reason behind concentric Matrioshka/Micronode shells!

---

## 4. Find 2 Resolved: Why a 300 K Diamond Phonon Gate Must Run Cold

The Ultimate Chip (`eg-article/48507b746e356`) stipulates room-temperature ($T = 300\;\text{K}$) phonon logic in $^{12}\text{C}/^{13}\text{C}$ diamondoid at $5.09911 \times 10^{21}\;\text{bit/s}$ and $100\;\text{W}$ in $0.1\;\text{cm}^3$. Beyond the radiative temperature contradiction proved in `TABLE_S0_S3.md` ($100\;\text{W}$ across $1\;\text{cm}^2$ forces $T_{\text{rad}} = 2049\;\text{K}$, while $300\;\text{K}$ radiates only $0.046\text{–}0.11\;\text{W}$), solid-state phonon transport at $300\;\text{K}$ hits three quantitative barriers:

1. **Thermal-Bath Acoustic Capacity Ceiling ($3.48 \times 10^{22}\;\text{bit/s}$ vs. `8.77e23 bit/s`)**:
   Smith's acoustic blackbody formula (`8.77e23 bit/s` for $100\;\text{W}$ across $q A = 2\;\text{cm}^2$) assumes a **zero-temperature receiver ($T_b = 0\;\text{K}$, $T_1 = 15.88\;\text{K}$)**. When the modes already carry a thermal background at $T_b = 300\;\text{K}$, setting $T_1 = (T_b^4 + P_{\text{sig}}/(A \sigma_{\text{ac}}))^{1/4}$ gives maximum broadband entropy rate:
   $$C_{\text{ac}}(T_b) = \frac{4 A \sigma_{\text{ac}}}{3 k_B \ln 2}\left(T_1^3 - T_b^3\right) \le \frac{P_{\text{sig}}}{k_B T_b \ln 2} \quad [\text{bit}\,\text{s}^{-1}]$$
   by concavity ($d\dot{S}/dP = 1/T$). At $T_b = 300\;\text{K}$ and $P_{\text{sig}} = 100\;\text{W}$, **$C_{\text{ac}}(300\;\text{K}) \le 3.483 \times 10^{22}\;\text{bit/s}$** — $25.2\times$ below `8.77e23 bit/s`! Reaching `8.77e23 bit/s` against a $300\;\text{K}$ acoustic bath requires **$\ge 2.52\;\text{kW}$** of excess signal power, whereas cooling to $T_b = 1\;\text{K}$ recovers the full $8.77 \times 10^{23}\;\text{bit/s}$ at $100\;\text{W}$.
2. **Three-Phonon Umklapp Attenuation**:
   In diamond ($\Theta_D \approx 2230\;\text{K}$, volumetric heat capacity $c_V(300\;\text{K}) = 1.79 \times 10^6\;\text{J}\,\text{m}^{-3}\,\text{K}^{-1}$, Debye group velocity $\bar{v}_g \approx 1.35 \times 10^4\;\text{m/s}$, $\kappa(300\;\text{K}) \approx 2200\text{–}3300\;\text{W}\,\text{m}^{-1}\,\text{K}^{-1}$), the kinetic relation $\ell_{\text{ph}} = \frac{3\kappa}{c_V \bar{v}_g}$ gives a $300\;\text{K}$ thermal-phonon mean free path of **$\ell_{\text{ph}}(300\;\text{K}) \approx 270\text{–}410\;\text{nm}$** and lifetime **$\tau_{\text{ph}} \approx 20\text{–}30\;\text{ps}$**! Any coherent wave-interference or ballistic reversible phonon gate loses phase and amplitude to the thermal bath every $\sim 300\;\text{nm}$, converting signal energy directly into waste heat.
2. **Isotopic Memory vs. Waveguide Scattering Conflict**:
   Storing $4.88 \times 10^{21}\;\text{bits/cm}^3$ as $^{13}\text{C}$ substitutions in $^{12}\text{C}$ diamond ($2.76\%$ atomic defect fraction, mass-variance parameter $\Gamma_{\text{iso}} \approx 1.9 \times 10^{-4}$) induces Klemens Rayleigh scattering $\tau_{\text{iso}}^{-1}(\omega) = \frac{V_{\text{atom}} \Gamma_{\text{iso}}}{4\pi v_s^3}\omega^4$. At $f = 5\;\text{THz}$, $\ell_{\text{iso}}$ drops to sub-micrometer scales even at $0\;\text{K}$ unless **static isotopic memory regions are spatially segregated from isotopically pure $^{12}\text{C}$ phononic-crystal waveguides** (or operated at $\lesssim 10\text{–}100\;\text{GHz}$, where $\omega^{-4}$ makes $\ell_{\text{iso}} > 1\;\text{m}$!).
3. **Thermal Noise vs. Nonlinear Gain Threshold**:
   At $T = 300\;\text{K}$, a $100\;\text{GHz}$ mode contains $n_{\text{BE}} = (e^{h f / k_B T} - 1)^{-1} \approx 62$ thermal noise phonons ($5.8$ at $1\;\text{THz}$). Restoring logic levels with gate error probability $p_{\text{err}} \le e^{-E_{\text{sig}}/k_B T} \le 10^{-20}$ via lattice anharmonicity ($\gamma_G \approx 1.1$) requires switching threshold $E_{\text{sig}} \ge 46 k_B T \approx 1.9 \times 10^{-19}\;\text{J}$. In irreversible mode, $5.1 \times 10^{21}\;\text{gates/s}$ would dissipate **$\ge 970\;\text{W}$** ($10\times$ over budget).
4. **The Cryogenic Escape ($T \le 4\;\text{K}$)**:
   Cooling the diamond lattice to $T = 1\text{–}4\;\text{K}$ freezes out three-phonon Umklapp scattering exponentially as $e^{-\Theta_D / (3T)} \sim e^{-186} \approx 10^{-81}$! In isotopically purified $^{12}\text{C}$ waveguides at $f = 10\text{–}100\;\text{GHz}$ and $T = 1\;\text{K}$:
   - Ballistic phonon mean free path exceeds **centimeters to kilometers** (boundary-limited);
   - Thermal noise occupancy drops to $n_{\text{BE}}(100\;\text{GHz}, 1\;\text{K}) = 8.2 \times 10^{-3}$;
   - Adiabatic / resonant reversible gates ($Q_{\text{gate}} \sim 10^5\text{–}10^6$, comparable to superconducting/nanomechanical resonators and Merkle–Drexler's $1\;\text{K}$ cavity driver in `tid=282`) achieve $E_{\text{rev}} \sim 10^{-27}\;\text{J/op}$, enabling **$10^{27}\;\text{reversible ops/s}$ in $1\;\text{W}$** when coupled with Bennett pebbling ($\gamma_{\text{irr}} \ll 10^{-6}$) and remote bit erasure!
