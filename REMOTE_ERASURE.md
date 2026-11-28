# Remote bit erasure and the shape of a Jupiter brain

A 16-round SHA-256 compression uses 424 useful SSA operations here. At 417 workspace bits the greedy compiler executes 76,228 reversible bit-gate cycles and exports 6,144 intermediate bits. Using the inverse structure of the round gives the same result in 35,618 cycles, with 33 scratch bits and zero intermediate exports. Retiring a 256-bit result still costs 256 carrier bits if its consumer discards it without uncomputation or compression.

At 1 K a clean, externally powered optical beam can carry more entropy than the core's own blackbody emission. Its absorbed power, switching heat, mode count and external plant budget all matter. For the tight SHA workload at 1 mm, the model permits $7.85\times10^{18}$ useful op s⁻¹ m⁻³ at one part per million absorption, compared with $1.96\times10^{17}$ for local thermal erasure. At 1% absorption the beam falls to $7.04\times10^{17}$. The radius that maximizes aggregate throughput also differs substantially from the radius that maximizes throughput per light-crossing time. These are conditional design bounds for the stated components. [Jenkins's original proposal](https://www.orionsarm.com/forum/showthread.php?tid=1560)

## Real programs and reversible space

The append-only SSA graph stores an operand position on each edge, so repeated operands, shared expressions and fan-out survive compilation. Inputs and result ports are separately counted permanent hardware. $B$ includes every live interior bit and a shared scratch bank sized for the widest local lowering. Retired interior storage is physically reused. One clock tick issues one X, CNOT, Toffoli or Fredkin on individual wires. A width-$w$ conveyor swap issues $3w$ individually executable CNOT ticks and consumes $w$ fresh bits. Rotations and shifts select source wires for explicit CNOTs. The model assumes ideal wiring and serial issue. [Circuit compiler and machine](src/dag_pebble.rs)

| Workload | Input bits | Result bits | Useful ops $U$ | Conventional destination bits written |
|---|---:|---:|---:|---:|
| SHA, 4 rounds + feed-forward | 768 | 256 | 112 | 3,584 |
| SHA, 8 rounds + feed-forward | 768 | 256 | 216 | 6,912 |
| SHA, 16 rounds + feed-forward | 768 | 256 | 424 | 13,568 |
| Signed 4×4×4 GEMM | 256 | 512 | 176 | 4,608 |
| Six-variable conditional 3-SAT filter | 3 | 9 | 238 | 343 |

A useful op is one evaluated nonliteral, noninput SSA instruction. The conventional machine overwrites a destination of the instruction's width on each such op. Bit writes, exported rail capacity and Shannon entropy are three different quantities. A deterministic checkpoint can be fully correlated with a retained input. The transport tables charge uncompressed physical widths.

* **SHA.** Inputs are eight chaining words and sixteen big-endian message words. Each round computes the two large sigmas, choose, majority, four binary additions forming $T_1$, one forming $T_2$ and two updating the state. Eight final additions feed the working state back into the original chaining value. The first sixteen $W_t$ are the block itself. The complete 64-round implementation exercises the small sigmas and the expanded schedule and matches the published SHA-256 digest of the padded message `abc`. [FIPS 180-4, §§4–6](https://csrc.nist.gov/files/pubs/fips/180-4/final/docs/fips180-4.pdf)
* **Signed GEMM.** Sixty-four signed 8×8→16 products include the negative multiplier sign digit. Each product is sign-extended to 32 bits before any two terms are added. Each of the sixteen outputs uses a balanced four-product reduction. The VM emits shifted conditional partial products, modulo add/subtract and inverse partial-product generation.
* **SAT.** The three input bits fix variables 4–6. The filter evaluates six signed three-literal clauses for all eight assignments of variables 1–3. A balanced MUX tree returns the first satisfying mask, or the sentinel 255, and a separate success bit. All eight external conditions are checked against direct literal enumeration. The constructor accepts other clause lists and variable counts.

The generic compiler lowers a modular addition into a forward MAJ and backward UMA ripple, restoring the addend and the single borrowed carry. Subtraction reverses the stream. The largest local scratch bank in GEMM is 17 bits. No product, branch predicate or SHA round is a unit-cost VM instruction. The complete budget sweep exercised 2,708 physical streams on pseudorandom inputs, including each distinct allocation quantum for both measured policies. The tests compare the evaluator and VM, check all forward workspace bits, reverse the emitted stream **including the outgoing tape**, and also exercise inversion from dirty bit patterns. [Cuccaro et al., ripple-carry addition](https://arxiv.org/abs/quant-ph/0410184)

**Bennett.** Partition the topological order into $k$ balanced subintervals. A stage computes its values, keeps the wires used beyond its cut, copies results to their ports and reverses interior work. The parent recursively replays child circuits backwards to clear intermediate cuts. Flat compute-copy-uncompute is used when its history fits. Under pressure, the compiler descends to smaller stages and releases expired checkpoints through legal inverse gates or outgoing swaps. It never fetches an exported checkpoint. The familiar $(2k-1)^n$ count applies to equal-state chains of $k^n$ steps. Here the measured costs include the unequal cut widths and the actual gate lowerings. [Bennett, 1989](https://doi.org/10.1137/0218053)

**Greedy.** The last consumer in topological order identifies when a wire's forward reference count reaches zero. The planner counts the gates to rebuild the unique missing ancestor cone, clear the wire and undo that reconstruction. It spends up to 12 gate cycles per exported bit avoided, subject to spare workspace. Under pressure it first tries a cheap legal removal, then exports the expired checkpoint with highest reconstruction cost per released bit. Immediate-dominator subtree size breaks ties. Both policies keep the next forward live cut available. Their $B_{\min}$ is the maximum forward cut plus the new destination and reserved scratch for this order. Additional algebraic rewrites or another order can lower it.

**Round-aware SHA.** With $W_t$ retained, the state round is exactly bijective. Accumulate $T_1$ into the old $h$, add it to $d$, then add $\Sigma_0(a)$ and majority to $h$ and rotate register names. The inverse subtracts those same terms in reverse order. Equivalently, $T_1=a'-T_2$, $d=e'-T_1$ and $h=T_1-\Sigma_1(e)-\mathrm{Ch}-K_t-W_t$. Above 16 rounds, update a 16-word circular schedule in place using $W_t=W_{t-16}+\sigma_0+W_{t-7}+\sigma_1$, then reverse its updates to release the extra 512 scratch bits. The full compression's feed-forward is implemented with the input chaining value retained. Discarding an independent 512-bit source block is an additional system-boundary decision. Its unknown original contents cannot in general be reconstructed from the 256-bit digest.

### Empirical workspace frontiers

The entries below give **gate cycles / exported bits per invocation**. Divide both integers by $U$ in the first table for the exact per-useful-op ratios. For example, the tight greedy SHA16 point is $(417,179.7830,14.4906)$. Space includes scratch and excludes the fixed input/result ports for every scheduler.

| Circuit | $B$ (bits) | Bennett, $k=2$ | Greedy |
|---|---:|---:|---:|
| SHA4 | 385 | 20,598 / 1,728 | 23,612 / 1,216 |
| SHA4 | 2,049 | 90,396 / 0 | 28,204 / 512 |
| SHA4 | 3,713 | 23,142 / 0 | 23,142 / 0 |
| SHA8 | 417 | 40,408 / 3,616 | 41,384 / 2,816 |
| SHA8 | 3,793 | 243,776 / 0 | 52,124 / 1,152 |
| SHA8 | 7,169 | 42,502 / 0 | 42,502 / 0 |
| SHA16 | 417 | 75,004 / 7,360 | 76,228 / 6,144 |
| SHA16 | 7,249 | 683,520 / 0 | 99,956 / 2,432 |
| SHA16 | 14,081 | 81,218 / 0 | 81,218 / 0 |
| GEMM | 177 | 78,380 / 4,528 | 78,080 / 4,096 |
| GEMM | 2,401 | 951,088 / 0 | 128,128 / 0 |
| GEMM | 4,625 | 124,032 / 0 | 124,032 / 0 |
| SAT | 88 | 4,785 / 138 | 2,123 / 178 |
| SAT | 252 | 9,325 / 0 | 2,405 / 85 |
| SAT | 417 | 1,773 / 0 | 1,773 / 0 |

The round-aware 4-, 8- and 16-round points are respectively $(33,10230/112,0)$, $(33,18694/216,0)$ and $(33,35618/424,0)$. Each dominates the generic SHA frontier for that round count under the common I/O contract. The generic trials below expose the cost when the compiler has only SSA operations to work from.

<details>
<summary>Complete measured Pareto frontiers of the two generic schedulers</summary>

Each triple is $(B,\text{gate cycles},\text{exported bits})$ per invocation. Each group shares the denominator $U$ printed above it. The sweep covers every integer $B$ through full history. Budgets between adjacent multiples of the allocation quantum after scratch reservation are equivalent. The front includes every nondominated triple under componentwise minimization of all three costs for the two policies. Individual heuristics can choose a slower trace when given more memory. An installation can always retain an earlier feasible schedule.

**SHA4, $U=112$**

```text
(385, 20598, 1728)  (385, 23612, 1216)  (417, 23932, 1152)  (449, 24480, 1088)
(481, 24632, 992)  (513, 25304, 896)  (545, 25488, 768)  (545, 47170, 448)
(577, 25752, 736)  (577, 90396, 0)  (609, 26264, 672)  (769, 27096, 640)
(801, 27184, 608)  (833, 27728, 576)  (865, 27628, 576)  (897, 28204, 512)
(3713, 23142, 0)
```

**SHA8, $U=216$**

```text
(417, 40408, 3616)  (417, 41384, 2816)  (449, 41644, 2784)  (481, 39840, 3616)
(481, 42084, 2656)  (513, 39808, 3584)  (513, 42948, 2560)  (545, 42916, 2464)
(577, 43244, 2432)  (609, 43432, 2336)  (641, 43844, 2208)  (673, 44284, 2080)
(705, 44736, 2048)  (737, 45084, 1920)  (769, 45252, 1856)  (801, 46104, 1664)
(833, 99820, 1632)  (865, 46520, 1632)  (865, 118876, 960)  (897, 47096, 1568)
(897, 243776, 0)  (961, 47408, 1504)  (993, 48208, 1440)  (1025, 48396, 1408)
(1121, 49328, 1376)  (1153, 49516, 1344)  (1249, 50500, 1312)  (1281, 50948, 1248)
(1377, 51484, 1216)  (1441, 52124, 1152)  (7169, 42502, 0)
```

**SHA16, $U=424$**

```text
(417, 75004, 7360)  (417, 76228, 6144)  (449, 76488, 6112)  (481, 77120, 5984)
(513, 77536, 5888)  (545, 77696, 5792)  (577, 77924, 5632)  (609, 78272, 5568)
(641, 78784, 5440)  (673, 79288, 5248)  (737, 80120, 5056)  (769, 80352, 4928)
(801, 82196, 4480)  (865, 82612, 4448)  (897, 83188, 4384)  (961, 83532, 4288)
(993, 84140, 4224)  (1025, 84328, 4192)  (1057, 85124, 4064)  (1089, 279526, 2400)
(1121, 85732, 4000)  (1121, 279650, 2368)  (1153, 85920, 3968)  (1153, 683520, 0)
(1185, 86436, 3936)  (1249, 87320, 3776)  (1281, 87508, 3744)  (1313, 88024, 3712)
(1377, 88884, 3584)  (1441, 89620, 3488)  (1473, 89772, 3456)  (1505, 89996, 3424)
(1537, 90472, 3360)  (1569, 90788, 3264)  (1697, 91806, 3200)  (1761, 92542, 3104)
(1825, 92794, 3072)  (1857, 93270, 3008)  (1921, 94006, 2912)  (1985, 94262, 2880)
(2017, 94738, 2816)  (2081, 95474, 2720)  (2177, 96156, 2688)  (2241, 96764, 2656)
(2305, 97306, 2560)  (2369, 97750, 2528)  (2529, 98940, 2496)  (2625, 99376, 2464)
(2721, 99956, 2432)  (14081, 81218, 0)
```

**GEMM, $U=176$**

```text
(177, 78080, 4096)  (193, 78924, 4016)  (209, 79640, 3904)  (225, 80488, 3888)
(241, 81208, 3840)  (257, 82052, 3760)  (273, 82768, 3648)  (289, 83616, 3632)
(305, 84336, 3584)  (321, 85180, 3504)  (337, 85896, 3392)  (353, 86744, 3376)
(369, 87464, 3328)  (385, 88308, 3248)  (401, 89024, 3136)  (401, 168388, 2480)
(417, 89872, 3120)  (433, 90592, 3072)  (449, 91436, 2992)  (449, 173112, 2256)
(465, 92152, 2880)  (465, 189008, 2208)  (481, 93000, 2864)  (481, 276204, 1968)
(497, 93720, 2816)  (497, 392540, 544)  (513, 94564, 2736)  (529, 95280, 2624)
(529, 470280, 448)  (545, 96128, 2608)  (561, 96848, 2560)  (577, 97692, 2480)
(593, 98408, 2368)  (609, 99256, 2352)  (609, 951088, 0)  (625, 99976, 2304)
(641, 100820, 2224)  (657, 101536, 2112)  (673, 102384, 2096)  (689, 103104, 2048)
(705, 103948, 1968)  (721, 104664, 1856)  (737, 105512, 1840)  (753, 106232, 1792)
(769, 107076, 1712)  (785, 107792, 1600)  (801, 108640, 1584)  (817, 109360, 1536)
(833, 110204, 1456)  (849, 110920, 1344)  (865, 111768, 1328)  (881, 112488, 1280)
(897, 113332, 1200)  (913, 114048, 1088)  (929, 114896, 1072)  (945, 115616, 1024)
(961, 116460, 944)  (977, 117176, 832)  (993, 118024, 816)  (1009, 118744, 768)
(1025, 119588, 688)  (1041, 120304, 576)  (1057, 121152, 560)  (1073, 121872, 512)
(1089, 122716, 432)  (1105, 123432, 320)  (1121, 124280, 304)  (1137, 125000, 256)
(1153, 125844, 176)  (1169, 126688, 96)  (1185, 127408, 48)  (1201, 128128, 0)
(4625, 124032, 0)
```

**SAT, $U=238$**

```text
(88, 2123, 178)  (88, 4785, 138)  (90, 2121, 177)  (90, 4811, 136)
(91, 2123, 176)  (91, 4799, 136)  (92, 4795, 135)  (93, 5043, 131)
(96, 5099, 129)  (99, 5099, 121)  (102, 5041, 129)  (104, 2125, 167)
(107, 5041, 121)  (115, 4779, 103)  (116, 4779, 102)  (117, 4779, 94)
(119, 4779, 93)  (128, 2141, 166)  (129, 4779, 85)  (138, 2165, 162)
(139, 3917, 85)  (140, 3917, 77)  (141, 3917, 76)  (147, 2301, 152)
(148, 2405, 85)  (149, 3917, 68)  (150, 3917, 67)  (157, 3917, 59)
(159, 9325, 0)  (417, 1773, 0)
```

</details>

### Finite-purity intake

For a two-level carrier prepared at $T_r$, $p=(1+\exp(\Delta E/k_BT_r))^{-1}$. The example sets $\Delta E=12k_BT_r$ at 300 K, giving $p=6.1442\times10^{-6}$. The energy splitting applies during preparation. Transport assumes the state can subsequently be isolated. For three independent incoming rails $(a,b,c)$, the reversible map performs $b\mathrel{\oplus}=a$, $c\mathrel{\oplus}=a$, $a\mathrel{\oplus}=bc$. The first rail now contains majority, and the other two carry the syndrome. All eight input patterns have distinct outputs. The pair of syndrome rails departs with the used data rail. A microscopic inverse takes all three back. Trying to erase the syndrome in the core would add a heat load.

This costs **three incoming and three outgoing physical bits, three scrub gates and one logical swap** per useful clean bit. Its residual error is $p_3=3p^2-2p^3=1.1325\times10^{-10}$. The entropy imported on an individual clean rail is $H_2(p_3)$ bits. With $N$ independent scrubbed intakes, the probability of any bad intake is $1-(1-p_3)^N$. At planetary rates even this example requires an application-level error budget or further coding. The tables report nominal operation issue rates. Uncompressed pellet resets are budgeted at $k_BT_r\ln2$ for each of the three raw bits. Joint compression of the syndromes could reduce reset work.

## Three entropy-export channels

Let $o$ be useful op s⁻¹ m⁻³, $g$ the issued gate cycles per useful op and $z$ the retired logical bits per useful op, including the selected I/O policy. The density figures retire each result at physical width and retain inputs. They charge three additional swap cycles per retired output bit. For scrubbed pellets, the physical traffic is $3zo$ and the gate count includes another $3z$ cycles/op. The uncompressed SAT result consequently reserves nine bits even when its distribution has much less entropy.

### Core thermal emission

A black surface of area $A$ at $T_c$ radiates $P=\sigma A T_c^4$ to empty space. Its outgoing entropy rate is $4P/(3T_c)$. The corresponding maximum multimode entropy flux in bits is $4\sigma A T_c^3/(3k_B\ln2)$. An ordinary isothermal local eraser dumping heat to that surface can instead retire $P/(k_BT_c\ln2)$ equiprobable bits/s. The factor $4/3$ compares these two specific mechanisms at the same temperature and area. The thermal column uses the local isothermal eraser. Finite background reduces available heat rejection to $\sigma A(T_c^4-T_{bg}^4)$. At 1 K the scenario requires a shielded cold view and a sink below 1 K.

### Closed mechanical loop and open ejection

For mass per bit $\mu$, solid density $\rho_s$, radial speed $v$ and total assigned conduit area $A_v$, counterstreams support $\dot N\le \rho_s v A_v/(2\mu)$. Equivalently, holding a round trip across $L$ requires at least $2\mu\dot N L/v$ kg in flight. The factor two accounts for the two streams. In the open microgravity comparison the installation continuously takes in fresh carriers and ejects spent ones at $\mu\dot N$ kg/s. The source pays their initial preparation and kinetic energy. This channel needs a material supply for as long as it runs.

In a gravitational field an open departure from radius $r$ to infinity costs $\mu v_{esc}^2/2=GM\mu/r$ per ejected bit even with a lossless launcher. At the compact reference radius $5.05\times10^7$ m and Jupiter mass this is about $1.81\times10^{-15}$ J per memory-diamond bit. The location of the drive determines where power dissipates. A 5 K Landauer budget of 28.8 kJ per kg of nucleon-bit carriers corresponds to 240 m/s via $mv^2/2$. Memory-diamond encoding gives 11.5 m/s. The microgravity column assumes an external, negligible potential rise and does not apply to permanently ejecting matter from the compact planet.

A counterstreaming loop transfers gravitational work between equal rising and falling mass fluxes. With potential rise $\Delta\Phi$ and recovered fraction $\eta$, its irrecoverable mechanical cost per physical bit is $(1-\eta)\mu\Delta\Phi$. Comparing that term with erasing entropy $k_Bs_{bit}$ at $T_r$ gives exactly

$$1-\eta < \frac{s_{bit}k_BT_r}{\mu\Delta\Phi}.$$

Here $s_{bit}=\ln2$ for an equiprobable binary bit. For a climb from the reference surface to infinity at 300 K the maximum loss fraction is about $1.58\times10^{-6}$, or $5.27\times10^{-9}$ if the comparison is cold 1 K Landauer heat. The former inequality compares warm energy costs only. The tables put guide losses at the warm end and charge a separate cold docking loss of $0.01\mu v^2/2$ per raw bit. Any fraction of guide loss deposited cold must also pay the refrigerator multiplier. Returning pellets are assumed precooled with ideal enthalpy recuperation. A finite residual sensible heat adds $\mu\int_{T_c}^{T_{in}}c_p(T)dT$ per returning bit.

### Externally powered, cold-modulated beam

For vacuum pure loss with spatial/polarization mode $m$, transmission $t_m(\nu)$ and input occupancy $n_m(\nu)$, the unassisted classical capacity is

$$
C=\max_{n\geq0}\sum_m\int d\nu\,g_2(t_m n_m),\quad
\sum_m\int d\nu\, h\nu n_m\le P_{beam},\quad
g_2(x)=(1+x)\log_2(1+x)-x\log_2 x .
$$

Here $\nu$ is in Hz. With angular frequency the measure is $d\omega/(2\pi)$ and photon energy is $\hbar\omega$. The maximum follows by choosing $t_m n_m=[\exp(h\nu/(t_m\Theta))-1]^{-1}$ with common energy multiplier $\Theta$ fixed by total input power. For $M$ degenerate narrowband modes this reduces to $Dg_2(tP_{beam}/(Dh\nu_0))$ with $D=M\Delta\nu$. The code also optimizes power across arbitrary frequency bins. In a broadband hemispherical vacuum aperture with both polarizations, integrating the Planck occupation gives $P=\sigma A T_{eff}^4$ and $C=4(\sigma A)^{1/4}P^{3/4}/(3k_B\ln2)$. Here $T_{eff}$ describes the optimal distribution over modes. The external plant supplies their energy. Neither expression contains the core temperature. A finite receiver solid angle, thermal noise, scattering, filtering or a restricted alphabet can reduce the rate. [Caves & Drummond, 1994](https://doi.org/10.1103/RevModPhys.66.481) · [Giovannetti et al., 2004](https://doi.org/10.1103/PhysRevLett.92.027902)

For an incident beam of power $P$, cold absorption deposits $\alpha P$. Writing bits at rate $\dot Z$ adds $E_{mod}\dot Z$ at the modulator. Removing that heat electrically costs $(T_r-T_c)/(\eta_C T_c)$ times the cold load left after passive rejection. At 1 K, 300 K and $\eta_C=0.2$, this is **1,495 W of electricity per cold watt**. Absorption alone thus draws $0.001495P$, $0.1495P$ or $14.95P$ of additional electrical power at the three tested losses when the cold load is fully pumped. The hot radiator rejects the lifted heat **and** refrigerator work. A remote absorber adds $(1-\alpha)P$ to that radiator. The tabulated beam exits to space. The generator is outside the core and its idealized electrical cost is $P$. Absorption is a system parameter over the complete optical path. Coating measurements support ppm-scale examples, with different results for different coatings, wavelengths and interfaces. [Steinlechner et al., crystalline coating absorption](https://arxiv.org/abs/1412.3627)

The default beam uses binary phase modulation. With received occupancy $n$, opposite coherent states have overlap $e^{-2n}$. Their equal-prior Holevo information is $H_2((1-e^{-2n})/2)$ bits per temporal slot. The model enforces both this alphabet ceiling and the broadband aperture ceiling. Approaching the phase-alphabet rate needs long codes and collective decoding. A phase flip controlled by a garbage bit leaves that bit in the core. An **exact** unitary swap of two orthogonal logical values into two overlapping coherent states with a fixed final core state is impossible by inner-product preservation. Thus the phase-beam table is an upper bound for a coded transducer with vanishing error. Its overhead beyond the specified imprint energy remains open. The VM's exact logical swap has an optical counterpart using an externally prepared single photon in two orthogonal rails. The selectable single-photon model permits at most $(1-\alpha)\min(D/2,P/(h\nu))$ delivered bits/s with loss after the swap. The unrestricted Gaussian option gives the narrowband bosonic ceiling.

## From a compiled circuit to useful ops per cubic metre

All powers, areas and bit rates below are normalized by **gross installed volume** $V$, which includes the conduits. Set $a_c=A_c/V$, $a_r=A_r/V$ and $a=\tfrac12 f_{vasc}\min(a_c,1/L)$. Half the available conduits carry data, half carry cooling power. The inequality $2aL\le f_{vasc}$ accounts for their physical volume. In the slab comparison $a_c=a_r=1/L$. Mechanical inbound and outbound streams each get half the data area. The optical figures assume an external launch and collection system with the stated accepted mode count, negligible distributed guide absorption beyond the specified total, and an outward radiative sink.

| Design quantity | Value used |
|---|---:|
| $T_c,T_r,T_{bg}$ and Carnot efficiency fraction | 1 K, 300 K, 0 K, 0.2 |
| Plant power per installed volume in slab | 1 W/m³ |
| Vascular fraction and cold heat transport per allocated area | 0.10, $10^3$ W/m² |
| Storage density and serial gate time | $4.88\times10^{27}$ bit/m³, 1 ns |
| Adiabatic coefficient $\xi_{ad}$ | $10^{-36}$ J s per gate |
| Pellet density, speed and mass per physical bit | 3,520 kg/m³, 1 m/s, $7.21\times10^{-25}$ kg/bit |
| Regenerative recovery and cold docking loss fraction | 0.999999, 0.01 |
| Optical carrier, bandwidth and accepted modes per aperture area | 1.55 µm, $10^{11}$ Hz, $10^{11}$ modes/m² including polarization |
| Cold imprint cost | $10^{-24}$ J/bit |

For one engine with $I$ persistent I/O bits and $B$ workspace bits, the clock bound is $o\le (1-f_{vasc})D_{bit}/[(I+B)g\tau]$. Its cold gate heat per useful op is $e_g=g\xi_{ad}/\tau$. In this example it is $10^{-27}$ J per issued gate. Slower switching trades throughput for reduced heat per gate. Device leakage, finite gate fidelity and power-distribution losses can impose additional bounds. [Frank, *Physical Limits of Computing*](https://cise.ufl.edu/research/revcomp/physlim/plpaper.html)

For a trial $o$, let $Q$ be total cold heat including logic, docking, absorption and imprint as applicable. Cold-sky rejection is $Q_s=\tfrac12 a_c\sigma(T_c^4-T_{bg}^4)$, lifted heat is $Q_p=\max(0,Q-Q_s)$, and $h=(T_r-T_c)/(\eta_C T_c)$. The solver enforces the following budgets simultaneously.

$$
Q\le a J_{cool},\qquad
W_{direct}+P_{beam}+hQ_p\le W_{plant},\qquad
Q_{warm}+(1+h)Q_p+\beta P_{beam}\le a_r\sigma(T_r^4-T_{bg}^4).
$$

$W_{direct}$ supplies gate switching and the chosen channel's imprint, local reset, remote raw resets, docking or mechanical drive. $Q_{warm}$ includes remote pellet preparation and warm guide losses. Open ejection also pays for kinetic energy carried away. The beam has $\beta=0$ when it escapes and $\beta=1-\alpha$ at a shared hot absorber. Ordinary thermal erasure additionally requires $zo k_BT_c\ln2\le Q_s$. For the beam, the solver finds the largest incident power still allowed by the three budgets and checks $zo\le C(P)$. A monotone search gives $o^*(L,f_{vasc},B)$ and the minimum required beam power at that rate. Thus the same watt cannot be independently allocated to beam generation, logic and refrigeration. The result is a steady-state bound with resources pipelined across $L$.

### Distance curves

All entries are useful op s⁻¹ m⁻³. The six columns compare thermal local erasure, open pellets in microgravity, regenerative pellets in the reference body's gravity well, and the three cold beam absorption fractions. Each row uses the same program, $B$, plant, cold-side transport allowance and hot emitting area. The reference exterior potential is $GM L/[R(R+L)]$. Inputs are retained and the entire result port is retired on each call.

**SHA16, tight greedy, $B=417$ bits**

| $L$ (m) | Thermal | Open mass | Loop | Beam $10^{-6}$ | Beam $10^{-4}$ | Beam $10^{-2}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.001 | 1.96e17 | 7.69e18 | 7.69e18 | 7.85e18 | 7.05e18 | 7.04e17 |
| 0.01 | 1.96e16 | 7.69e18 | 7.69e18 | 6.35e18 | 5.69e18 | 5.76e17 |
| 0.1 | 1.96e15 | 7.66e18 | 7.66e18 | 5.00e18 | 4.49e18 | 4.70e17 |
| 1 | 1.96e14 | 7.66e18 | 7.66e18 | 3.54e18 | 3.20e18 | 3.65e17 |
| 10 | 1.96e13 | 7.66e18 | 7.66e18 | 1.84e18 | 1.70e18 | 2.57e17 |
| 100 | 1.96e12 | 7.66e18 | 7.66e18 | 3.31e17 | 3.30e17 | 1.42e17 |
| 1000 | 1.96e11 | 3.52e18 | 3.52e18 | 3.31e16 | 3.31e16 | 2.94e16 |
| 10000 | 1.96e10 | 3.52e17 | 3.52e17 | 3.31e15 | 3.31e15 | 2.94e15 |
| 100000 | 1.96e9 | 3.52e16 | 3.51e16 | 3.31e14 | 3.31e14 | 2.94e14 |
| 1e+06 | 1.96e8 | 3.52e15 | 3.47e15 | 3.31e13 | 3.31e13 | 2.94e13 |
| 1e+07 | 1.96e7 | 3.52e14 | 3.19e14 | 3.31e12 | 3.31e12 | 2.94e12 |
| 1e+08 | 1.96e6 | 3.52e13 | 2.48e13 | 3.31e11 | 3.31e11 | 2.94e11 |

<details>
<summary>SHA16, clean, 33 workspace bits</summary>

| $L$ (m) | Thermal | Open mass | Loop | Beam $10^{-6}$ | Beam $10^{-4}$ | Beam $10^{-2}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.001 | 4.91e18 | 1.92e20 | 1.92e20 | 1.92e20 | 1.73e20 | 1.76e19 |
| 0.01 | 4.91e17 | 1.88e20 | 1.88e20 | 1.56e20 | 1.40e20 | 1.44e19 |
| 0.1 | 4.91e16 | 1.87e20 | 1.87e20 | 1.23e20 | 1.11e20 | 1.17e19 |
| 1 | 4.91e15 | 1.87e20 | 1.87e20 | 8.79e19 | 7.93e19 | 9.10e18 |
| 10 | 4.91e14 | 1.87e20 | 1.87e20 | 4.58e19 | 4.25e19 | 6.43e18 |
| 100 | 4.91e13 | 1.87e20 | 1.87e20 | 8.27e18 | 8.25e18 | 3.55e18 |
| 1000 | 4.91e12 | 8.60e19 | 8.60e19 | 8.28e17 | 8.28e17 | 7.36e17 |
| 10000 | 4.91e11 | 8.60e18 | 8.60e18 | 8.28e16 | 8.28e16 | 7.36e16 |
| 100000 | 4.91e10 | 8.60e17 | 8.59e17 | 8.28e15 | 8.28e15 | 7.36e15 |
| 1e+06 | 4.91e9 | 8.60e16 | 8.50e16 | 8.28e14 | 8.28e14 | 7.36e14 |
| 1e+07 | 4.91e8 | 8.60e15 | 7.81e15 | 8.28e13 | 8.28e13 | 7.36e13 |
| 1e+08 | 4.91e7 | 8.60e14 | 6.11e14 | 8.28e12 | 8.28e12 | 7.36e12 |

</details>

<details>
<summary>signed GEMM, tight, 177 workspace bits</summary>

| $L$ (m) | Thermal | Open mass | Loop | Beam $10^{-6}$ | Beam $10^{-4}$ | Beam $10^{-2}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.001 | 1.13e17 | 4.43e18 | 4.43e18 | 4.52e18 | 4.06e18 | 4.06e17 |
| 0.01 | 1.13e16 | 4.43e18 | 4.43e18 | 3.66e18 | 3.28e18 | 3.32e17 |
| 0.1 | 1.13e15 | 4.41e18 | 4.41e18 | 2.88e18 | 2.58e18 | 2.71e17 |
| 1 | 1.13e14 | 4.41e18 | 4.41e18 | 2.04e18 | 1.84e18 | 2.10e17 |
| 10 | 1.13e13 | 4.41e18 | 4.41e18 | 1.06e18 | 9.82e17 | 1.48e17 |
| 100 | 1.13e12 | 4.41e18 | 4.41e18 | 1.91e17 | 1.90e17 | 8.19e16 |
| 1000 | 1.13e11 | 2.03e18 | 2.03e18 | 1.91e16 | 1.91e16 | 1.70e16 |
| 10000 | 1.13e10 | 2.03e17 | 2.03e17 | 1.91e15 | 1.91e15 | 1.70e15 |
| 100000 | 1.13e9 | 2.03e16 | 2.02e16 | 1.91e14 | 1.91e14 | 1.70e14 |
| 1e+06 | 1.13e8 | 2.03e15 | 2.00e15 | 1.91e13 | 1.91e13 | 1.70e13 |
| 1e+07 | 1.13e7 | 2.03e14 | 1.84e14 | 1.91e12 | 1.91e12 | 1.70e12 |
| 1e+08 | 1.13e6 | 2.03e13 | 1.43e13 | 1.91e11 | 1.91e11 | 1.70e11 |

</details>

<details>
<summary>signed GEMM, clean, 4,625 workspace bits</summary>

| $L$ (m) | Thermal | Open mass | Loop | Beam $10^{-6}$ | Beam $10^{-4}$ | Beam $10^{-2}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.001 | 1.02e18 | 3.98e19 | 3.98e19 | 3.93e19 | 3.54e19 | 3.64e18 |
| 0.01 | 1.02e17 | 3.83e19 | 3.84e19 | 3.20e19 | 2.88e19 | 2.98e18 |
| 0.1 | 1.02e16 | 3.82e19 | 3.82e19 | 2.54e19 | 2.28e19 | 2.43e18 |
| 1 | 1.02e15 | 3.82e19 | 3.82e19 | 1.81e19 | 1.64e19 | 1.89e18 |
| 10 | 1.02e14 | 3.82e19 | 3.82e19 | 9.48e18 | 8.79e18 | 1.33e18 |
| 100 | 1.02e13 | 3.82e19 | 3.82e19 | 1.72e18 | 1.71e18 | 7.37e17 |
| 1000 | 1.02e12 | 1.75e19 | 1.75e19 | 1.72e17 | 1.72e17 | 1.53e17 |
| 10000 | 1.02e11 | 1.75e18 | 1.75e18 | 1.72e16 | 1.72e16 | 1.53e16 |
| 100000 | 1.02e10 | 1.75e17 | 1.75e17 | 1.72e15 | 1.72e15 | 1.53e15 |
| 1e+06 | 1.02e9 | 1.75e16 | 1.73e16 | 1.72e14 | 1.72e14 | 1.53e14 |
| 1e+07 | 1.02e8 | 1.75e15 | 1.60e15 | 1.72e13 | 1.72e13 | 1.53e13 |
| 1e+08 | 1.02e7 | 1.75e14 | 1.25e14 | 1.72e12 | 1.72e12 | 1.53e12 |

</details>

<details>
<summary>branching SAT, tight, 88 workspace bits</summary>

| $L$ (m) | Thermal | Open mass | Loop | Beam $10^{-6}$ | Beam $10^{-4}$ | Beam $10^{-2}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.001 | 3.77e18 | 1.48e20 | 1.48e20 | 1.51e20 | 1.35e20 | 1.35e19 |
| 0.01 | 3.77e17 | 1.48e20 | 1.48e20 | 1.22e20 | 1.09e20 | 1.11e19 |
| 0.1 | 3.77e16 | 1.47e20 | 1.47e20 | 9.60e19 | 8.62e19 | 9.02e18 |
| 1 | 3.77e15 | 1.47e20 | 1.47e20 | 6.81e19 | 6.14e19 | 7.00e18 |
| 10 | 3.77e14 | 1.47e20 | 1.47e20 | 3.53e19 | 3.27e19 | 4.95e18 |
| 100 | 3.77e13 | 1.47e20 | 1.47e20 | 6.35e18 | 6.34e18 | 2.73e18 |
| 1000 | 3.77e12 | 6.76e19 | 6.76e19 | 6.36e17 | 6.36e17 | 5.65e17 |
| 10000 | 3.77e11 | 6.76e18 | 6.76e18 | 6.36e16 | 6.36e16 | 5.65e16 |
| 100000 | 3.77e10 | 6.76e17 | 6.75e17 | 6.36e15 | 6.36e15 | 5.65e15 |
| 1e+06 | 3.77e9 | 6.76e16 | 6.68e16 | 6.36e14 | 6.36e14 | 5.65e14 |
| 1e+07 | 3.77e8 | 6.76e15 | 6.12e15 | 6.36e13 | 6.36e13 | 5.65e13 |
| 1e+08 | 3.77e7 | 6.76e14 | 4.77e14 | 6.36e12 | 6.36e12 | 5.65e12 |

</details>

<details>
<summary>branching SAT, clean, 417 workspace bits</summary>

| $L$ (m) | Thermal | Open mass | Loop | Beam $10^{-6}$ | Beam $10^{-4}$ | Beam $10^{-2}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.001 | 7.83e19 | 3.07e21 | 3.07e21 | 3.04e21 | 2.74e21 | 2.80e20 |
| 0.01 | 7.83e18 | 2.97e21 | 2.97e21 | 2.47e21 | 2.22e21 | 2.29e20 |
| 0.1 | 7.83e17 | 2.96e21 | 2.96e21 | 1.96e21 | 1.76e21 | 1.87e20 |
| 1 | 7.83e16 | 2.96e21 | 2.96e21 | 1.40e21 | 1.26e21 | 1.45e20 |
| 10 | 7.83e15 | 2.96e21 | 2.96e21 | 7.30e20 | 6.77e20 | 1.03e20 |
| 100 | 7.83e14 | 2.96e21 | 2.96e21 | 1.32e20 | 1.32e20 | 5.67e19 |
| 1000 | 7.83e13 | 1.36e21 | 1.36e21 | 1.32e19 | 1.32e19 | 1.17e19 |
| 10000 | 7.83e12 | 1.36e20 | 1.36e20 | 1.32e18 | 1.32e18 | 1.17e18 |
| 100000 | 7.83e11 | 1.36e19 | 1.36e19 | 1.32e17 | 1.32e17 | 1.17e17 |
| 1e+06 | 7.83e10 | 1.36e18 | 1.34e18 | 1.32e16 | 1.32e16 | 1.17e16 |
| 1e+07 | 7.83e9 | 1.36e17 | 1.24e17 | 1.32e15 | 1.32e15 | 1.17e15 |
| 1e+08 | 7.83e8 | 1.36e16 | 9.68e15 | 1.32e14 | 1.32e14 | 1.17e14 |

</details>

At short distances the pellet computation can draw on nearly the entire plant for remote resets. Increasing $L$ first exhausts the hot radiating area and then makes potential recovery more expensive. The restricted optical alphabet saturates at one bit per temporal slot, producing the long-distance $1/L$ branch. Eventually the area-limited local thermal column is proportional to $1/L$ as well. A low-absorption beam can outperform the local thermal surface at every tabulated separation while losing to the mechanical loop over most of the range. A model comparing only blackbody fluxes misses that ordering.

At $L=10^4$ m the accepted optical mode count increases with vascular fraction. The loop at this distance is already hot-radiator limited. Replacing the generic round schedule saves both carrier bandwidth and cold gate heat in every column.

| SHA16 schedule | $B$ | $f_{vasc}$ | Thermal op s⁻¹ m⁻³ | Loop op s⁻¹ m⁻³ | Beam $10^{-4}$ op s⁻¹ m⁻³ |
|---|---:|---:|---:|---:|---:|
| Tight | 417 | 0.02 | 1.963e10 | 3.517e17 | 6.625e14 |
| Tight | 417 | 0.10 | 1.963e10 | 3.517e17 | 3.313e15 |
| Tight | 417 | 0.40 | 1.963e10 | 3.517e17 | 1.325e16 |
| Round-aware | 33 | 0.02 | 4.907e11 | 8.598e18 | 1.656e16 |
| Round-aware | 33 | 0.10 | 4.907e11 | 8.598e18 | 8.281e16 |
| Round-aware | 33 | 0.40 | 4.907e11 | 8.598e18 | 3.313e17 |

## Jupiter-mass geometry

Hold total mass at $1.9\times10^{27}$ kg and plant power at $M/(3520\;\mathrm{kg\,m^{-3}})\times1\;\mathrm{W\,m^{-3}}$. Installed material has gross density 3,520 kg/m³. A radiator plus support envelope at $R+1{,}000$ m costs 5 kg per square metre of enclosing sphere. Half the envelope radiates hot to space, with the other half providing cold-sky openings. Hot-to-cold backwarming is assumed suppressed. Concentric opaque hot shells with unit inward view factor would violate this assumption.

* **Solid.** The near-solid compute sphere has a fixed radius from the mass equation. Distributed plumbing uses the same $f_{vasc}$ as every other shape. The mean radial transport distance through uniform material is $R/4$ before the external gap.
* **Shell.** The inner radius satisfies $4\pi(R^3-r_i^3)/3=V$. Placing all compute mass near the outside shortens both the conduit and the potential climb, while increasing the outer radiator area and its mass cost.
* **Eight-layer porous body.** Divide the enclosing volume into eight equal-volume radial bins, put equal installed mass at the outer side of each, and run the conduits through the intervening voids. Inner shells share the same outer emitting area. Thermalization on an inner opaque surface alone does not reject energy to space.

For uniform useful throughput per installed volume, the required conduit volume scales with mass-weighted path length $\bar L$. Write $F(r)=M(<r)/M_c$ for enclosed compute mass fraction. Averaging the climb over all departure radii gives $\overline{\Delta\Phi}=GM_c[\int_0^R F(r)^2dr/r^2+1/R-1/(R+L_{gap})]$. This includes the field in empty gaps and gives $GM_c/(5R)$ inside a uniform sphere. The solver integrates within the shells, scans radius on logarithmic radius and remaining-radius grids, and refines each objective near its best sampled radius. Open microgravity ejection is excluded from the self-gravitating steady-state comparison. The model compares thermal, regenerative and all three external-beam channels at each candidate radius.

Each row compares the best aggregate design with the best latency-weighted design for that family. All displayed winners use the regenerative loop. The schedules are round-aware SHA16 and the full-history GEMM and SAT circuits. Radii refer to compute material. Light time includes the 1 km radiator gap.

| Workload | Family | Aggregate-best $R$ (m) | Maximum op/s | Latency-best $R$ (m) | Diameter time there (s) | op/s there | Maximum op/s² |
|---|---|---:|---:|---:|---:|---:|---:|
| SHA16 | Solid | 5.05e7 | 1.23e39 | 5.05e7 | 0.337 | 1.23e39 | 3.64e39 |
| SHA16 | Shell | 5.49e12 | 1.04e44 | 1.37e10 | 91.2 | 1.01e44 | 1.11e42 |
| SHA16 | Eight layers | 6.92e8 | 2.57e41 | 6.92e8 | 4.62 | 2.57e41 | 5.57e40 |
| GEMM | Solid | 5.05e7 | 2.51e38 | 5.05e7 | 0.337 | 2.51e38 | 7.45e38 |
| GEMM | Shell | 5.49e12 | 2.12e43 | 1.37e10 | 91.2 | 2.06e43 | 2.26e41 |
| GEMM | Eight layers | 6.96e8 | 5.30e40 | 6.96e8 | 4.64 | 5.30e40 | 1.14e40 |
| SAT | Solid | 5.05e7 | 1.94e40 | 5.05e7 | 0.337 | 1.94e40 | 5.77e40 |
| SAT | Shell | 5.49e12 | 1.65e45 | 1.37e10 | 91.2 | 1.60e45 | 1.75e43 |
| SAT | Eight layers | 6.94e8 | 4.09e42 | 6.94e8 | 4.63 | 4.09e42 | 8.83e41 |

For clean 16-round SHA, moving from the compact sphere to the latency-optimized shell shortens the average path to the radiator from 12,628 km to 1.115 km. The shell's outer diameter still takes 91.2 s to cross. Expanding it to the aggregate optimum buys only about 2.7% more throughput and raises that time to about 10.2 hours. Under these assumptions a **single thin shell wins both objectives at different radii**. Eight internal layers beat the compact sphere but pay for long shared routes. A shorter permissible light-crossing time, lossy long guides, different mirror absorption or another radiator mass per area can change the comparison. The large-radius aggregate winner has a compute layer only a few micrometres thick. Its tabulated rate assumes the specified scaffold, distributed power supply, heat exchangers, orbital support and regenerative guides can be realized at the allocated mass. The optimization covers transport and heat budgets. It supplies no structural stability proof.

### Reproducing or changing the curves

On the build host, from the crate root, the following writes the full integer scheduler curves and frontiers, all twelve distance decades for tight/clean circuits, and both geometry objectives. The report is a normal library consumer.

```sh
cargo build --release --lib
rustc --edition=2021 -O - --extern toposophy=target/release/libtoposophy.rlib \
  -L dependency=target/release/deps -o target/design-tables <<'RS'
fn main() -> std::io::Result<()> {
    toposophy::conveyor::write_design_tables(std::io::stdout().lock())
}
RS
target/design-tables > target/design.tsv
```

For a different installation, construct a `Job` from `Compiler::scheduler(...).measure(B)`, set the port and retired-bit counts, and call `Design::point` with a `Path` and `Channel`. `distance_curve` returns the six-channel decade table. `Body::optimize` returns separate aggregate-rate and latency-weighted optima. `BeamEncoding` selects binary coherent phase, unrestricted narrowband modulation, or an orthogonal external single-photon carrier. The legacy uniform-chain VM and the original dimensioned ballistic and acoustic functions remain available. [DAG API](src/dag_pebble.rs) · [Transport and geometry API](src/conveyor.rs)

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
