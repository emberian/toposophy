# Reversible scaling from first principles: gate law, compression, coherence, and the regime map

The four derivations follow. All quantities are in SI units. Every number marked "fiducial" depends on a parameter choice, and the formulas show how it moves when the parameter does. I had no local shell in this session, so all the numbers below were worked by hand.

## 0. Main results

1. **Your $E_{\text{rev}} = 10^{-27}\,$J can be derived, but it isn't a constant.** For constant-$Q$ resonant gates, the floor energy per operation, measured at the radiator, is $\varepsilon_{\text{floor}} \simeq 2\pi u\,k_BT_{\text{rad}}/(\eta_{II}Q_h)$. With $u=40$, $Q_h=10^7$, $T_{\text{rad}}\approx T_{\text{CMB}}$ and $\eta_{II}=1$, this gives $1.0\times10^{-27}\,$J. It scales with $T_{\text{rad}}/Q_h$. Cooling the core does not lower it directly.
2. **For raw throughput, $\alpha = 1$ exactly at every mass,** in both the device-limited and the power-limited case. Power and device count both scale as $M$. Every departure from linearity comes from geometry, through $R$.
3. **With radiator fins, $T_{\text{rad}}$ does not depend on $M$ ($\gamma = 0$).** It is pinned near $T_{\text{CMB}}$ whenever $\varpi\sigma_A < \sigma_{SB}T_{\text{CMB}}^4$. Only fin-less compact bodies get $\gamma = 1/12$ (solid) or $5/12$ (degenerate).
4. **A deadline set by the dynamical time can never bind.** $\Xi_{\text{dyn}} = 2\sqrt{3/8\pi}\,\sqrt{R_s/R} < 1$ for every object that isn't a black hole. The deadline that actually bites is internal state turnover. That gives $\dot O_{\text{coh}} \le \Xi_{\max}c\,I/(2R)$, which reduces to the Margolus–Levitin bound when storage reaches the Bekenstein limit.
5. **Coherent throughput has an absolute ceiling, $\kappa c^3/(4\zeta G m_{\text{dev}})$, and it does not grow with mass.** Only neutron-star matter reaches it. Below $10^{36}\,$kg, **coherent throughput is not monotonic in $M$: it peaks near $M_{\text{TOV}}$.**

---

## 1. The reversible gate law, completed

### 1.1 Corrections to the starting formulas

- **The Carnot factor is wrong.** Erasing one bit at $T_c$ and pumping it to $T_{\text{rad}}$ rejects heat $Q_h = Q_c\,T_{\text{rad}}/T_c = k_BT_{\text{rad}}\ln 2$, because the reversible-refrigerator COP is $T_c/(T_{\text{rad}}-T_c)$. The expression $\frac{T_{\text{rad}}}{\eta_C}k_B\ln2$ with $\eta_C = 1-T_c/T_{\text{rad}}$ overcounts by $T_{\text{rad}}/(T_{\text{rad}}-T_c)$. It also blows up as $T_c\to T_{\text{rad}}$, where no pumping is needed at all.
  - Correct general form: any core dissipation $\varepsilon_c$ costs $\Pi\,\varepsilon_c$ at the radiator (and at the supply), where
  $$\Pi(T_c,T_{\text{rad}}) = 1 + \frac{T_{\text{rad}}/T_c - 1}{\eta_{II}}\quad (T_c<T_{\text{rad}}),\qquad \Pi = 1\ (T_c \ge T_{\text{rad}})$$
  and $\eta_{II}\le1$ is the second-law efficiency of the refrigerator.
  - **Consequence:** the total cost of syndrome erasure is $k_BT_{\text{rad}}\ln2/\eta_{II}$ per bit, whatever $T_c$ is. Entropy has to leave at $T_{\text{rad}}$. Cooling the core helps only by lowering $\Gamma$ or $\xi$, or by raising $Q$.
- **The syndrome entropy formula is exact,** but only for an error model where an error, given that one occurs, is uniform over $d$ types: $H = H_2(p) + p\log_2 d$. Two additions:
  - Fault-tolerant extraction is itself noisy and repeated, so multiply by $\nu_{FT}\ge1$.
  - Each operation exposes $g \ge 1$ degrees of freedom: the gate plus its share of idle memory.
- **$\dot O = \sqrt{PN/\xi}$ is correct only in the device-starved corner,** where $P$ is core-side power. Referred to the radiator, it becomes $\sqrt{PN/(\Pi\xi)}$.
- **A third floor is missing, and it is usually the dominant one:** frequency-independent (hysteretic) loss. See §1.2.

### 1.2 Energy per operation

Measured at the radiator:

$$\boxed{\varepsilon(\tau) = \Pi\Big[\underbrace{\frac{\xi}{\tau}}_{\text{viscous}} + \underbrace{\frac{2\pi E_{\text{sig}}}{Q_h}}_{\varepsilon_h,\ \text{hysteretic}} + \underbrace{g\,\nu_{FT}\,k_BT_c\,\Gamma\tau\,\ln\!\frac{e\,d}{\Gamma\tau}}_{\text{syndrome erasure}} + \underbrace{\beta\,k_BT_c\ln2}_{\text{logical erasure}}\Big]}$$

- $\Gamma = \Gamma_{\text{th}}+\Gamma_0$ [s⁻¹]. $\Gamma_{\text{th}} = \nu_0 e^{-E_b/k_BT_c}$ is Kramers activation. $\Gamma_0$ covers tunnelling, spontaneous emission, and radiation.
- The syndrome term comes from $k_BT_c\ln2\cdot[H_2(p)+p\log_2 d]$ with $p=\Gamma\tau\ll1$, since $H_2(p)\ln2 \simeq p\ln(e/p)$.
- **Signal energy is bounded below by retention:** $E_{\text{sig}} \ge u\,k_BT_{\text{eff}}$, with $u \approx \ln(\nu_0 t_{\text{hold}}/p_{\text{target}}) \sim 30$–$60$ and $T_{\text{eff}} = \frac{\hbar\Omega}{2k_B}\coth\frac{\hbar\Omega}{2k_BT_c}$. That gives
  $$\varepsilon_h \ge 2\pi u\,k_BT_{\text{eff}}/Q_h \;\Rightarrow\; \Pi\varepsilon_h \to \frac{2\pi u\,k_BT_{\text{rad}}}{\eta_{II}Q_h}\quad(T_c\ll T_{\text{rad}}).$$
- **When to cool:** pumping the core below $T_{\text{rad}}$ is worth it iff $\eta_{II}(T_c,T_{\text{rad}})\,Q_h(T_c) > Q_h(T_{\text{rad}})$.
- **The $\beta$ term caps the reversibility gain at $\min[Q_h/(2\pi u),\,1/\beta]/\ln 2$.** At the fiducial $\varepsilon_h$, a mind that irreversibly commits more than about 1 bit per $3\times10^4$ operations is dominated by Landauer erasure.

### 1.3 Viscous and resonant gates are one law with different $Q(\omega)$

A gate stores $E_{\text{sig}}$ in a resonance and switches once per half-period, so $\tau = \pi/\omega$. Its loss per operation is $\pi E_{\text{sig}}/Q(\omega)$.

| Loss mechanism | $Q(\omega)$ | Energy per op | How the law reads |
|---|---|---|---|
| Viscous (RC, phonon drag, ohmic bath) | $Q = m\omega/\gamma \propto \omega$ | $\frac{\pi^2}{2}\gamma x_0^2/\tau$ | Recovers $\xi/\tau$ with $\xi = \frac{\pi^2}{2}\gamma x_0^2$ |
| Hysteretic (two-level systems, clamping, interface slip) | constant | $\pi E_{\text{sig}}/Q_h$ | Independent of $\tau$, so slowing down stops helping |
| Ballistic (billiard-ball, Fredkin) | $\to\infty$ | 0 | Loss reappears as errors: $\Gamma \sim \lambda_{\text{Lyap}}\times$noise, which goes in the syndrome term |

**Quantum form of $\xi$.** For an ohmic bath (Caldeira–Leggett), friction is $\eta_f = 2\pi\alpha\hbar/q_0^2$. That gives
$$\xi = 2\pi\alpha\,\hbar\,(\Delta q/q_0)^2.$$
For a Josephson gate, $\xi \simeq I_c\Phi_0\tau_J = \Phi_0^2/(2\pi R) = \hbar\,R_Q/R$, with $R_Q = h/4e^2 = 6.45\,$kΩ. So the dissipative action, in units of $\hbar$, is the ratio of the quantum resistance to the damping resistance. When $\xi \lesssim \hbar$, friction is no longer the right model. Loss then shows up as Landau–Zener errors and belongs in $\Gamma$.

### 1.4 The minimum

$\varepsilon_h$ and $\beta$ don't depend on $\tau$, so they don't move the minimizer. Setting $d\varepsilon/d\tau = 0$:

$$\frac{\xi}{\tau^2} = \tilde g\,k_BT_c\Gamma\,\ln\frac{d}{\Gamma\tau},\qquad \tilde g \equiv g\nu_{FT}$$

$$\tau_{\text{opt}} = \sqrt{\frac{\xi}{\tilde g k_BT_c\Gamma L}},\qquad L = -\tfrac12 W_{-1}\!\left(-\frac{2}{A}\right),\quad A = \frac{d^2\,k_BT_c}{\tilde g\,\xi\,\Gamma}$$

**Exact minimum:**
$$\boxed{\varepsilon_{\min} = \Pi\Big[\varepsilon_h + \beta k_BT_c\ln2 + (2L+1)\sqrt{\tilde g\,\xi\,k_BT_c\,\Gamma/L}\Big]}$$

- The figure of merit for the reversible substrate is the dimensionless number $\Theta = \xi\Gamma/k_BT_c$.
- If $\varepsilon_h$ dominates, the bottom is flat: $\varepsilon \le (1+\epsilon)\varepsilon_{\min}$ across $\tau \in [\tau_h, \tau_\Gamma]$, where $\tau_h = \xi/(\epsilon\varepsilon_h)$ and $\tau_\Gamma = \epsilon\varepsilon_h/(\tilde g k_BT_c\Gamma L)$. **Inside that window, $\tau$ costs only mass.** This drives the whole regime map.

**Optimal core temperature** when the syndrome term dominates and $\xi \propto T^a$:
- Minimize $T^{a-1}\Gamma(T)$ with $u = E_b/k_BT_c$.
- For $a<1$: $u^* \simeq \ln\frac{\nu_0}{(1-a)\Gamma_0} + \ln u^*$. That puts $T_c^*$ just above the point where activation hands over to the quantum floor.
- For $a\ge1$, colder is always better until $\varepsilon_h$ or $\Gamma_0$ takes over.

### 1.5 Exact rate law at given $(P,N)$

Throughput is $\dot O = \min(N/\tau,\ P/\varepsilon(\tau))$.
- **Power-limited:** if $N \ge P\tau_{\text{opt}}/\varepsilon_{\min}$, then $\dot O^* = P/\varepsilon_{\min}$ and only $P\tau_{\text{opt}}/\varepsilon_{\min}$ devices are active.
- **Device-limited:** otherwise, set $N\varepsilon(\tau) = P\tau$. Dropping the small error term:
$$\tau^*_N = \frac{N\Pi\varepsilon_h + \sqrt{(N\Pi\varepsilon_h)^2 + 4PN\Pi\xi}}{2P},\qquad \dot O^* = N/\tau^*_N$$
This reduces to $\sqrt{PN/\Pi\xi}$ when $\varepsilon_h\to0$.
- **The device-starved corner exists only above a specific power density** $\varpi_\times = \Pi\varepsilon_h^2/(\xi\,m_{\text{dev}})$ [W kg⁻¹]. It is about **30 W/kg for cryogenic diamond**, roughly brain-like.

### 1.6 Substrate parameters

| | (i) Cryogenic diamondoid (rod/link logic) | (ii) Superconducting AQFP / RQFP / parametric quantron | (iii-L) White-dwarf Coulomb-crystal lattice logic | (iii-S) Nuclear-spin logic in degenerate matter |
|---|---|---|---|---|
| $m_{\text{dev}}$ [kg] | $10^{-21}$–$10^{-20}$ (10⁴–10⁵ atoms, including housing, clock and bus share) | $10^{-18}$ (kinetic-inductance, 3-D) to $10^{-15}$ (planar Nb). Geometric $L\sim\Phi_0/I_c$ sets a ~μm floor | $10^{-24}$–$10^{-22}$ (10²–10⁴ nuclei) | ~$2\times10^{-23}$ (dilute ¹³C or ¹⁷O; ¹²C and ¹⁶O have spin 0) |
| $\xi$ [J·s] | $\xi_{300}\sim10^{-32}$–$10^{-31}$ (Nanosystems class), scaling as $(T/300)^a$ with $a\approx1$–4 | $\hbar R_Q/R_{\text{eff}}(T)$, with $R_{\text{eff}}\propto e^{\Delta/k_BT}$ until non-equilibrium quasiparticles take over. Measured ~10⁻³¹ (zJ at GHz, 4 K) | $\sim m\Omega x^2/Q$, scaling as $\rho^{-1/6}/Q$ | $2\pi\hbar\alpha_K$, with Korringa $\alpha_K = \hbar/(k_B\kappa_K)$, so ~$10^{-44}$ |
| $Q_h$ | $10^5$–$10^8$ (single-crystal diamond resonators exceed 10⁶ at room temperature; sliding interfaces are worse) | $1/\tan\delta$: $10^3$–$10^7$ | **~10²** (electron damping: $Q^{-1}\sim\sqrt{m_e/Am_u}$) | $\omega_J/\Gamma \sim 10^8$ |
| $\Gamma_{\text{th}}$ | $10^{12.5}e^{-E_b/k_BT}$ with $E_b = 0.1$–0.5 eV: zero at 3 K | $\frac{\omega_p}{2\pi}e^{-\Delta U/k_BT}$ with $\Delta U\approx I_c\Phi_0/\pi$: zero | Defect hopping with barrier $\propto Z^2e^2/(4\pi\varepsilon_0 a) \propto \rho^{1/3}$ | Korringa: $T_c/\kappa_K$, $\kappa_K\sim10^{-2}$–$10^2$ s·K |
| $\Gamma_0$ | Radiation: $\dot D\,m_{\text{dev}}/E_{\text{dmg}}$, about $10^{-11}$ s⁻¹ unshielded (0.2 Gy/yr), about $10^{-15}$ behind ≳10⁴ kg m⁻² (self-shielding grows with $M$). ¹⁴C negligible if isotopically pure | Macroscopic quantum tunnelling $\frac{\omega_p}{2\pi}\sqrt{864\pi\Delta U/\hbar\omega_p}\,e^{-7.2\Delta U/\hbar\omega_p}$ (negligible). **Real floor: correlated cosmic-ray quasiparticle bursts**, about 0.1 s⁻¹ cm⁻² chip-wide | Zero-point (pycnonuclear-type) tunnelling, scaling as $\exp(-2.64/\sqrt{\lambda})$ with $\lambda = r_B/a \propto\rho^{1/3}$ | Spontaneous M1 emission (negligible). Speed limit from dipolar coupling: $\tau\ge\pi\hbar/2J$ with $J\propto\rho$, about $3\times10^{-10}$ s at $10^9$ kg m⁻³ |
| Derived $\varepsilon_{\text{floor}}$ | **$1.0\times10^{-27}$ J** ($T_c=T_{\text{rad}}=3$ K, $Q_h=10^7$) | $1.5\times10^{-26}$ ($\tan\delta = 10^{-6}$, $I_c\approx1\,\mu$A) | ~$10^{-22}$ | ~$10^{-29}$ (**speculative**) |
| Near-floor window | $\tau_h\approx10^{-8}$–$10^{-6}$ s, $\tau_\Gamma\gtrsim10^{7}$ s | $\tau_h\approx7\,\mu$s: at GHz it sits ~10⁴ above the floor | — | Pinned at the speed limit |

---

## 2. Self-gravitating compression

### 2.1 Thresholds

For a uniform sphere, $P_c = \frac{3GM^2}{8\pi R^4} = \frac{2\pi}{3}G\rho^2R^2$.

| Threshold | Mass | Note |
|---|---|---|
| FC8 → BC8 at 1.05 TPa | $R = 2.5\times10^7$ m, $M\approx2\times10^{26}$ kg (~1–2×10²⁶ allowing for compression) | Thermodynamic. Ramp compression keeps diamond metastable to ≥2 TPa (Lazicki et al., Nature 2021) |
| BC8 → SC4 at 2.8 TPa | $P\propto M^{2/3}$ at fixed $\rho$, so ~$10^{27}$ kg | |
| Valence metallization | $\rho\sim10^4$ kg m⁻³ | |
| K-shell pressure ionization | $\rho\sim10^7$ kg m⁻³ | |
| Degeneracy-dominated maximum radius | $M_{\text{peak}}\sim Z(\alpha/\alpha_G)^{3/2}m_p/\mu_e^2$, about $10^{27.5\text{–}28.5}$ kg (calibrated to the hydrogen result) | Above it, $R\propto M^{-1/3}$ |
| Neutronization (¹⁶O→¹⁶N at 10.4 MeV, ¹²C→¹²B at 13.4 MeV) | $\rho\approx(2$–$4)\times10^{13}$ kg m⁻³ | Together with pycnonuclear C+C burning, this caps C/O at about 1.3–1.38 $M_\odot$ |
| Chandrasekhar mass | $M_{\text{Ch}} = 5.83M_\odot/\mu_e^2 = 2.9\times10^{30}$ kg | |
| Tolman–Oppenheimer–Volkoff limit | $M_{\text{TOV}}\approx2.2M_\odot\approx4.5\times10^{30}$ kg | Above it, no cold static body exists |

### 2.2 How the computational parameters move with density

- **Device mass is fixed by atom count, so compression does not make devices lighter.** It shrinks their size as $\ell\propto\rho^{-1/3}$, and $R$ shrinks with it.
- **Characteristic frequency:**
  - Covalent solids: $\omega_D\propto v_s n^{1/3}$, with $K\approx K_0+K'P$ and $K'\approx4$. That is about ×1.5–2 at 1 TPa.
  - Degenerate matter: $\Omega_p = \sqrt{n_iZ^2e^2/(\varepsilon_0Am_u)}\propto\rho^{1/2}$. For carbon at $10^9$ kg m⁻³, $\Omega_p = 5\times10^{17}$ s⁻¹ and $\hbar\Omega_p\approx340$ eV.
  - **Lattice logic in degenerate matter runs in the quantum regime ($T\ll\hbar\Omega_p/k_B$), so $\Gamma_0$ dominates.**
- **Barriers:** roughly constant (bond energies) until metallization. In a Coulomb crystal they scale as $\rho^{1/3}$. Melting temperature is $Z^2e^2/(4\pi\varepsilon_0ak_B\cdot175)\approx2\times10^6$ K for carbon at $10^9$, so there is plenty of room to run cold.
- **What breaks:**
  - Electrostatic gating, which is Thomas–Fermi screened.
  - Mechanical $Q$, which falls to about 10² from electron drag.
- **What survives:** mechanical and defect logic (lower $Q$), nuclear spins (Korringa-limited, high $Q$), and pinned flux tubes or superfluid vortices in neutron-star matter (non-volatile bits that dissipate through mutual friction).

### 2.3 When compression helps

- **Coherent objective:** $\dot O_{\text{coh}}\propto M/R$, so compression always helps on latency.
- **It hurts in three ways:**
  1. Substrate $Q$ collapses at metallization, but only for logic that is lattice-mechanical or electronic.
  2. Core heat flux rises as $q = \varpi\rho R/3 \propto M^{1/3}\rho^{2/3}$.
  3. Pycnonuclear burning and neutronization cut lifetimes.
- **The degenerate branch beats an engineered cluster of solid bodies iff $Q_{\text{eff,deg}}\gtrsim10^4$** (fiducial). Lattice logic (~10²) loses. Spin logic (~10⁸) wins by about 10⁵ at 1 $M_\odot$.
- **Raw objective:** compression doesn't change $\alpha$. It only costs.
- **Active orbital support** (rings, engineered swarms) avoids hydrostatic compression entirely.

---

## 3. Objectives and the endogenous deadline

**(a) Raw throughput, $J_a = \dot O$. Result: $\alpha = 1$ exactly.**
- With $P=\varpi M$ and $N\le f_cM/m_{\text{dev}}$, both branches of §1.5 are linear in $M$.
- The device-starved versus power-limited split depends on $\varpi$, not on $M$.
- So for raw throughput there are **no regime transitions in $M$.**

**(b) Causally integrated throughput.**
- State turnover: $\tau_{\text{state}} = I_w/\dot O = k_{\text{mem}}\tau$.
- Coherence ratio: $\Xi = 2R/(c_{\text{sig}}k_{\text{mem}}\tau)\le\Xi_{\max}$, which means $\tau\ge2R/(c_{\text{sig}}\kappa)$ with $\kappa\equiv k_{\text{mem}}\Xi_{\max}$. Devices also have to fit inside $R$. Together:
$$\boxed{\dot O_{\text{coh}} = \min\!\Big(\frac{P}{\varepsilon_{\min}},\ \frac{c_{\text{sig}}\kappa\,f_cM}{2R\,m_{\text{dev}}}\Big)}$$
  As $k_{\text{mem}}\to\infty$, this becomes $\dot O_{\text{coh}}\le\Xi_{\max}c\,I/(2R)$: each bit is rewritten at most once per light crossing.
- **Consistency check:** with Bekenstein storage, $I\le2\pi ER/(\hbar c\ln2)$, the bound becomes $\Xi\pi E/(\hbar\ln2)$. That is Margolus–Levitin up to a factor of $\pi^2/(2\ln2)\approx7$.
- **The dynamical-time deadline is vacuous.** $\Xi_{\text{dyn}} = (2R/c)\sqrt{G\bar\rho} = 2\sqrt{3/8\pi}\sqrt{R_s/R}<1$ for every object that isn't a black hole. Orbiting swarms give $v_{\text{orb}}/2\pi c\ll1$. Gravity grants every bound mind ample time relative to its own body. **Measuring a Jupiter brain against a 0.1 s reflex was wrong. Measuring it against its orbit would never bind. Its own turnover rate is the right yardstick.**
- **GR ceiling.** With $R\ge\zeta R_s$:
$$\dot O_{\text{coh}}\le\frac{\kappa c^3}{4\zeta G\,m_{\text{dev}}}$$
  This does not grow with $M$. $c^3/G = 4.04\times10^{35}$ kg s⁻¹.

---

## 4. Regime map

**Governing equations:**
- $\dot O = \min(N/\tau, P/\varepsilon)$, coherence $\tau\ge2R/(c_{\text{sig}}\kappa)$, power $P\le\varpi M$.
- Radiator: $P = \sigma(T_{\text{rad}}^4-T_{\text{bg}}^4)A$, with $A\le4\pi R^2 + f_rM/\sigma_A$.
- Core export flux: $P\le4\pi R_c^2q_{\max}$. This is technological, not fundamental: ideal pump–radiate–engine cascades refer all cost back to $T_{\text{bg}}$.
- Hydrostatics from §2.

**Two derived quantities:**
- Power-limited clock: $\tau_{\text{mass}} = f_c\varepsilon/(\varpi m_{\text{dev}})$.
- Effective core density: $\rho_{\text{eff}} = \min(\rho_{\text{mat}},\ 6q_{\max}m_{\text{dev}}/(c\kappa\varepsilon))$ [kg m⁻³].

**Fiducial parameters:** diamond, $\varepsilon=10^{-27}$ J, $m_{\text{dev}} = 3.5\times10^{-21}$ kg, $\varpi = 2\times10^{-4}$ W/kg (a stellar-like fusion burn over ~10 Gyr), $\kappa=1$, $c_{\text{sig}} = c$, fins allowed. These give $\tau_{\text{mass}} = 1.4$ ms.

| Regime | Mass range (fiducial) | What binds | $\alpha$ | $\beta$ | $\gamma$ (fins / none) | $\delta$ |
|---|---|---|---|---|---|---|
| **I.** Power-limited compact | $10^{-3}$ kg → $M_1$ | $\varpi M/\varepsilon$. $\dot O = 2\times10^{23}M$ | 1 | 1/3 | 0 / 1/12 | 0 ($\tau = 1.4$ ms) |
| **II.** Coherence-limited solid | $M_1\approx1.4\times10^{20}$ → $M_{\text{peak}}\sim10^{28}$ | Latency × device count. $\dot O = 1.05\times10^{30}M^{2/3}$; steps of $\rho^{1/3}$ at ~2×10²⁶ and ~10²⁷ | 2/3 | 1/3 | 0 / 0 | 1/3 (0.13 s at 10²⁶ kg) |
| **II′.** Engineered cluster of solid bodies | $M_{\text{peak}}$ → | Same, with filling factor: $\rho\to\phi\rho$ | 2/3 | 1/3 | 0 | 1/3 |
| **III-S.** Degenerate spin logic (if realizable) | $M_{\text{peak}}$ → ~1.35 $M_\odot$ | Coherence, with $R\propto M^{-1/3}$ | **4/3** | −1/3 | 0 / 5/12 | −1/3 |
| **III-L.** Degenerate lattice logic | (loses to II′) | Power, with a poor $\varepsilon$ | 1 | −1/3 | 0 | 0 |
| **NS.** Neutron-star matter | $M_{\text{Ch}}$ → $M_{\text{TOV}}$ | **At the GR ceiling**: ~$4\times10^{58}$ ops/s for $m_{\text{dev}} = 10^{-24}$ | ~0 | ~0 | — | ~0 |
| **IV.** Post-TOV ensemble | $4.5\times10^{30}$ → $10^{36}$ | Engineered: nodes spaced by the gravitational-wave inspiral limit ($a\gtrsim7\times10^9$ m for 10 Gyr). Random: collisions, $R^{5/2} = \tfrac32G^{1/2}M^{1/2}r_nt_{\text{life}}$ | 2/3 (eng.) / 4/5 (rand.) | 1/3 / 1/5 | 0 | 1/3 / 1/5 |

**Transition masses:**
- $M_1 = \frac{4\pi\rho_{\text{eff}}}{3f_c}\big(\frac{c_{\text{sig}}\kappa f_c\varepsilon}{2\varpi m_{\text{dev}}}\big)^3$. This scales as $\kappa^3\varepsilon^3/(\varpi m_{\text{dev}})^3$, so it can sit anywhere from about $10^5$ kg (brain-like $\varpi$) to $10^{22}$ kg.
  - With mechanical signalling ($c_{\text{sig}} = v_s$), $M_1\approx3\times10^7$ kg.
- $M_{\text{peak}}$, $M_{\text{Ch}}$ and $M_{\text{TOV}}$ are universal constants of matter.

**Non-monotonicity.** Single neutron-star matter has $M/R\approx2.5\times10^{26}$ kg/m. A GW-limited ensemble only recovers that above about $2\times10^{39}$ kg. **So within $M\le10^{36}$ kg, peak coherent throughput sits at about $M_{\text{TOV}}$.** Mass beyond that is better spent as a federation of minds than as one mind.

---

## 5. Do Orion's Arm's S0–S6 levels match real regime transitions?

- **S0 through S3: no.**
  - Raw throughput is $\propto M$ with no breaks.
  - The only low-mass break, $M_1$, is set by engineering parameters ($\varpi$, $\kappa$, $c_{\text{sig}}$, $Q$) and moves by 15 orders of magnitude. It can't anchor a universal level.
- **S4, S5 and S6 boundaries: by coincidence, yes as structural transitions; no as capability jumps.**
  - OA's hardware scales (planet, Jupiter, star, cluster) line up with $M_{\text{peak}}$ (sign of $dR/dM$ flips, substrate must change), $M_{\text{Ch}}$ and $M_{\text{TOV}}$ (no cold single body), and the onset of ensembles.
  - But those transitions change exponents only between 2/3, 1 and 4/5. Coherent capacity actually peaks at a neutron-star mass and then falls.
  - OA's ladder of levels, each a step up in capacity, is a narrative device. The physics gives a ladder of substrates and geometry with one interior maximum.

## 6. Suggested code changes

1. Replace the `E_rev` constant with `epsilon(tau; substrate, T_c, T_rad)` from §1.2.
2. Solve §1.5 for $\tau^*$.
3. Pin $T_{\text{rad}}$ by the fin criterion.
4. Evaluate $\dot O_{\text{coh}}$ with an $R(M)$ that follows the phase branches in §2.1, taking the best of single body versus engineered cluster at each mass.
5. Make $\varpi$, $\kappa$, $c_{\text{sig}}$ and $q_{\max}$ explicit inputs. They control more of the answer than $M$ does.

## 7. Least-certain inputs, most fragile first

- $Q_h$ for diamond links with sliding interfaces.
- Everything in column (iii), especially Korringa $\kappa_K$ in white-dwarf matter.
- The exact prefactor in $M_{\text{peak}}$.
- $m_{\text{dev}}$ for nuclear-scale devices.

The exponents are robust. The prefactors are not. (•̀ᴗ•́)و
