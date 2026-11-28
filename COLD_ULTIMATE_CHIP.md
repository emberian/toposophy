# A cold diamond interconnect for the Ultimate Chip

A 2.5 THz longitudinal packet crosses an atomistic diamond fork at 1 K and reaches both outputs. The first cold trajectory sends an estimated 37% and 44% of its incident extensional-mode power into the two arms. A separate bulk calculation finds a much better long-distance carrier in the slow transverse branch along [110]. Using it in this fork would require a mode converter or a transverse transducer. These are distinct engineering requirements in Find 2. [Original design question](sources/47-claude-orions-arm.md) · [Ultimate Chip audit](TABLE_S0_S3.md)

## What the force constants predict

The bulk reference uses the published almaBTE diamond second- and third-order force constants, a two-atom primitive cell and a mass of 12 u on both sites. The archive supplies a 6 × 6 × 6 primitive supercell and a sixth-neighbour triplet cutoff. The unit cell has a cubic lattice parameter of 3.53226 Å. FC2 is in eV/Å² and FC3 in eV/Å³. The FC3 translation vectors in this archive are in nm. Its four equal, strong FC2 neighbours locate the second carbon at Cartesian (+a/4,+a/4,+a/4). The importer translates the POSCAR basis representative by one primitive vector to match the force-constant indexing. It checks the four equal bond lengths, triplet uniqueness and permutation symmetry. The archive checksum is pinned in the importer. [almaBTE material archive](https://almabte.bitbucket.io/database/) · [Force preparation](simulations/phonon/forces.py)

For the device potentials, LAMMPS minimizes the energy of cubic diamond as a function of lattice constant. Symmetry-related positive and negative 0.01 Å displacements in 2 × 2 × 2 conventional cells give the FC2 and FC3 forces. The empirical bulk modulus comes from the curvature of the energy minimum. An independent cubic elastic estimate uses the [100] longitudinal and [110] in-plane transverse sound speeds. The hydrostatic mode Grüneisen parameter is $-\partial\ln f/\partial\ln V$ at fixed reduced wavevector, evaluated by contracting FC3 with the equilibrium positions. Site symmetry eliminates an internal relaxation under hydrostatic dilation. [Elastic checks](simulations/phonon/elastic.py) · [Erhart and Albe](https://doi.org/10.1103/PhysRevB.71.035211)

| Force model | $a$ (Å) | $\rho$ (kg/m³) | $B_{\rm el}$ (GPa) | $[100]$ $v_{\rm TA}$ / $v_{\rm LA}$ (km/s) | $\Gamma$ optic (THz) | $\kappa_{300\,\mathrm K}$ nat. / $1\,\mathrm{ppm}$ (W m⁻¹ K⁻¹) |
|---|---:|---:|---:|---:|---:|---:|
| DFT (`almaBTE`, $32^3$) | 3.53226 | 3617.1 | 459.8 | 12.58 / 17.34 | 39.19 | 1954 / 2482 |
| Erhart–Albe ($24^3$) | 3.56572 | 3516.2 | 446.3 | 13.50 / 17.59 | 50.89 | 2638 / 2989 |
| Tersoff-89 ($24^3$) | 3.56563 | 3516.5 | 425.9 | 13.51 / 17.48 | 47.03 | 1927 / 2132 |
| Measured reference | 3.567 | 3515 | 443 | 12.82 / 17.52 | 39.93 | ~2200 / ~3300 |

The acoustic reference values follow from the measured cubic stiffnesses and density. The optical reference is the diamond Raman line near 1332 cm⁻¹. The conductivity measurements describe macroscopic specimens. Momentum-conserving normal scattering contributes to a single-mode RTA linewidth even when a collective phonon current can persist. Comparing RTA with measured conductivity tests both the force model and the transport approximation. Erhart–Albe gives the closer bulk modulus and room-temperature transport of the two device models. Its optical spectrum is substantially too stiff. [Elastic moduli](https://doi.org/10.1103/PhysRev.105.116) · [Isotope measurements](https://doi.org/10.1103/PhysRevLett.68.2806) · [Ward et al., iterative diamond transport](https://doi.org/10.1103/PhysRevB.80.125203)

### Linewidth convention and resolution

The stored $g$ is the phono3py half-width in cyclic THz. With $f$ in Hz and $g$ converted to Hz, the spectral FWHM is $2g$, the energy lifetime is $\tau_E=1/(4\pi g)$, the bulk mean free path is $|v_g|\tau_E$, and the lifetime-limited quality factor is $Q=2\pi f\tau_E=f/(2g)$. Pure dephasing, rough walls, transducers and contacts introduce device-specific losses. For isotope fraction $c$, the mass variance is $c(1-c)[\Delta m/(12+c\Delta m)]^2$, with $\Delta m=1.00335483507$ u. The isotope width adds to the three-phonon width. The three compositions share the mass-12 host dispersion. The change of the virtual-crystal frequency for natural abundance would be about 0.046%. [phono3py output conventions](https://phonopy.github.io/phono3py/input-output-files.html) · [Rust quantities and sampled modes](src/phonon_gate.rs)

Regular-grid calculations use phono3py triplets, tetrahedron integration, isotope self-energy and the RTA tensor. For DFT, a regular-grid FFT evaluates the same sparse cubic matrix element before handing it to phono3py. A small-grid check compares the full triplet strength array with its native implementation. All nonzero FC3 images also fit uniquely in a 4³ primitive supercell, while FC2 retains its original range. The reindexing explicitly checks each shortest vector. Along [110] at $\mathbf q=(0.25,0.25,0)2\pi/a$, changing 24³ to 32³ shifts the LA spontaneous half-width from 0.000337 to 0.000351 THz. The 300 K slow TA half-width changes from 0.000503 to 0.000502 THz. [Bulk calculation](simulations/phonon/transport.py) · [Fourier contraction](simulations/phonon/archive_rta.py)

A uniform mesh that resolves room-temperature transport can miss most of a near-origin decay surface. At $(0.0625,0.0625,0)2\pi/a$ the native 32³ tetrahedra give $1.07\times10^{-10}$ THz for the fast TA spontaneous half-width. Local refinement gives $4.20\times10^{-9}$ THz. For the low-frequency results, nested cubes replace the centre of the preceding quadrature grid, retaining the outer Brillouin zone for absorption. The calculation diagonalizes the FC2 Fourier transform at both daughter wavevectors and contracts the same FC3 in the cell-periodic eigenvector convention. Six linear-energy tetrahedra partition each cube, with the remaining integrand averaged over vertices. It integrates each allowed energy surface directly. No frequency smearing or fitted small-$q$ exponent enters. The matched-carrier calculations additionally refine the thermally occupied daughter around Γ, using exchange symmetry for the two absorption terms. Optical quantities in the uniform-grid files retain the eigenvector's longitudinal weight, which matters as polarizations mix near a zone boundary. [Nested integration](simulations/phonon/fine.py) · [Carrier comparison](simulations/phonon/carrier.py)

The following [110] acoustic examples use 32 cells per side of each nested patch. Frequencies differ across each triplet because the wavevector is fixed. The half-widths are cyclic THz. A dash denotes the numerical floor.

| $f_{TA1}$ / $f_{TA2}$ / $f_{LA}$ (THz) | $g_{TA1}(0)$ | $g_{TA2}(0)$ | $g_{LA}(0)$ | $g_{TA1}(1\,\mathrm K)$ | $g_{TA1}(300\,\mathrm K)$ |
|---|---:|---:|---:|---:|---:|
| 0.05097 / 0.05619 / 0.08100 | — | 7.68e−18 | 8.62e−16 | 3.89e−16 | 2.16e−7 |
| 0.7134 / 0.7866 / 1.1336 | — | 4.16e−12 | 4.61e−10 | 5.77e−15 | 4.94e−6 |
| 2.8447 / 3.1428 / 4.5077 | — | 4.20e−9 | 4.63e−7 | 4.63e−16 | 2.84e−5 |

The 81.0 GHz LA mode has a 92 s spontaneous energy lifetime in the ideal pure host. For the 50.97 GHz TA1 mode at 1 K, the three-phonon-only lifetime is about 205 s. At 300 K its intrinsic path falls to about 4.2 mm. Reducing the finest patch from 32 to 20 cells per side changes the low-$q$ LA spontaneous width by 2.9% and the 1 K TA1 width by 1.5%. At 2.845 THz the ultra-enriched [110] TA1 path is about 83 m at 1 K, while LA at the same wavevector reaches roughly 3 mm. Boundaries would dominate such a transverse route in a small real device. The full tables include all seven requested temperatures and the separate isotope component. [Linewidth and convergence data](simulations/phonon/results/linewidths.json)

An unweighted two-daughter density of states separates a closed decay surface from a small cubic matrix element. At 50.97 GHz, rounding of the archived FC2 gives an apparent collinear energy excess $2f(q/2)-f(q)=-1.05$ MHz for slow TA. Enforcing the acoustic sum rule by correcting the on-site FC2 changes the excess to **+40.8 kHz**. On the 32-cell patches, the integrated slow-TA decay surface then vanishes, while the fast TA and LA phase spaces are $6.33\times10^{-8}$ and $3.21\times10^{-7}$ THz⁻¹ per primitive reciprocal cell. At 2.845 THz the slow-TA collinear excess is already +7.13 GHz before the correction. Downward acoustic curvature makes the equal collinear daughters more energetic than their parent. This check includes noncollinear daughter wavevectors in the phase-space integral. [Kinematic calculation](simulations/phonon/kinematics.py)

At zero temperature the surviving term is $1+n_1+n_2=1$ on $f=f_1+f_2$. At small [110] wavevectors, LA has both two-transverse and mixed longitudinal–transverse decay channels. The fast transverse branch also has an allowed decay. The slow TA residual at the smallest wavevector is smaller than the LA width by more than eight orders of magnitude and varies strongly in relative terms with refinement. A numerical zero provides no finite pure-crystal lifetime and no global selection-rule proof. The Rust interface reports an unresolved lifetime there. At 1 K, thermally assisted channels can still exceed the spontaneous rate at tens of GHz. Acoustic down-conversion and its strong polarization dependence have a long history. [Tamura, spontaneous LA decay](https://doi.org/10.1103/PhysRevB.31.2574)

## An atomistic fork with a control port

The device is a free-surface [100] carbon wire, approximately 57 nm long, 2.1 nm wide and 0.53 nm thick, with 10,836 atoms after cutting an axial slit. The left end is the signal port. Upper and lower arms read out the split, and a local longitudinal force in the upper arm supplies an independently timed control packet. The anharmonic many-body potential acts throughout the fork. The ends are clamped. Four Langevin layers per end give progressively stronger damping toward the clamps. The interior follows NVE dynamics with a 1 fs step. Each bath has a relaxed structure, classical Maxwell velocities and 1.5 ps of initial thermostating. A 1 K classical bath tests coherent driven motion in a low-noise background. Quantum occupations and spontaneous decay come from the separate lattice calculation. [LAMMPS device](simulations/phonon/device.py) · [Boundary thermostat](https://docs.lammps.org/fix_langevin.html)

The 2.5 THz bursts have Gaussian amplitude envelopes with $\sigma_t=0.25$ ps. For each control amplitude the incremental signal is the trajectory with both drives minus the control-only trajectory from the same initial state and Langevin noise. The corresponding control-off signal uses signal-only minus undriven. This subtraction removes linear feedthrough from the pump. The control work is $\int N_C F_C(t)\bar v_C(t)\,dt$, with both net and background-subtracted work retained. Two input planes separate backward from forward extensional waves. A straight-wire control measures the apparent reflection floor. Output impedance is estimated from linear mass density and measured modal phase speed. The finite-band extensional power estimate, all-polarization energy crossing the cuts, and transverse velocity power answer different questions. Full trajectories remain outside the repository. [Packet analysis](simulations/phonon/scattering.py) · [Compact measurements](simulations/phonon/results/switch.json)

| Bath $T$ (K) | Seed | Prep | $R_{\rm in}$ | $T_{\rm hi}$ / $T_{\rm lo}$ (off) | Port SNR (dB) | Control (eV/Å) | Coherent pump work (J) | Port gains (dB) | Routing $\Delta$ (dB) | Threshold latency (ps) |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 29477 | thermal | 0.0145 | 0.374 / 0.442 | 16.1 / 14.5 | 0 | 0 | +0.00 / +0.00 | +0.00 | — |
| 1 | 29477 | thermal | 0.0145 | 0.374 / 0.442 | 16.1 / 14.5 | 0.25 | 7.144e-19 | +1.34 / +0.50 | +0.85 | — |
| 1 | 29477 | thermal | 0.0145 | 0.374 / 0.442 | 16.1 / 14.5 | 1 | 1.156e-17 | +1.08 / -1.43 | +2.51 | — |
| 1 | 29477 | thermal | 0.0145 | 0.374 / 0.442 | 16.1 / 14.5 | 1.5 | 2.647e-17 | -1.58 / +0.38 | -1.96 | — |
| 1 | 73111 | thermal | 0.0145 | 0.374 / 0.444 | 17.1 / 13.3 | 0 | 0 | +0.00 / +0.00 | +0.00 | — |
| 1 | 73111 | thermal | 0.0145 | 0.374 / 0.444 | 17.1 / 13.3 | 1 | 1.156e-17 | +2.55 / +2.85 | -0.30 | — |
| 300 | 29477 | thermal | 0.2900 | 1.093 / 0.387 | -7.3 / -8.1 | 0 | 0 | +0.00 / +0.00 | +0.00 | — |
| 300 | 29477 | thermal | 0.2900 | 1.093 / 0.387 | -7.3 / -8.1 | 0.25 | 5.717e-19 | +0.20 / +0.94 | -0.73 | — |
| 300 | 29477 | thermal | 0.2900 | 1.093 / 0.387 | -7.3 / -8.1 | 1 | 1.003e-17 | -2.99 / -1.15 | -1.84 | — |
| 300 | 73111 | thermal | 0.0168 | 0.317 / 0.406 | -9.7 / -6.6 | 0 | 0 | +0.00 / +0.00 | +0.00 | — |
| 300 | 73111 | thermal | 0.0168 | 0.317 / 0.406 | -9.7 / -6.6 | 1 | 1.143e-17 | +0.43 / -0.59 | +1.02 | — |
| 1 | 52739 | quenched | 0.0193 | 0.336 / 0.457 | 16.2 / 19.3 | 0 | 0 | +0.00 / +0.00 | +0.00 | — |
| 1 | 52739 | quenched | 0.0193 | 0.336 / 0.457 | 16.2 / 19.3 | 1 | 1.176e-17 | +0.25 / -0.13 | +0.38 | — |
| 1 | 52739 | quenched | 0.0193 | 0.336 / 0.457 | 16.2 / 19.3 | 1.5 | 2.673e-17 | -0.50 / -0.45 | -0.06 | — |

## From one carrier to 0.1 cubic centimetres

The specified $1\,\mathrm{cm}\times1\,\mathrm{cm}\times1\,\mathrm{mm}$ slab has volume $10^{-7}$ m³. At the canon density of 3520 kg/m³, it weighs 0.352 g and contains $1.77\times10^{22}$ carbon atoms. For a specified carrier, ideal three-dimensional half-wave cells give $N_{\rm cell}=V/(\lambda/2)^3$. The phase wavelength is $2\pi/|\mathbf q|$. The approximation $v_g/f$ is accurate on a linear acoustic branch and breaks down near a zone edge. The half-wave-cell calculation reserves no room for leads, control transducers, memory, refrigeration or structural support. Individual cells become only a few lattice spacings wide at the high-frequency end. A practical gate density requires a switch footprint and a layout.

For a **1 cm route, 1 K, one ppm of carbon-13, and a design band capped at 5 THz**, the highest tested carrier is 5.0 THz slow TA along [110]. At the actual MD drive frequency, 2.5 THz slow TA gives considerably more routing margin. The comparison holds the frequency fixed while allowing the wavevectors to differ. The acoustic bulk modes and the fork's extensional mode have different polarizations, boundaries and velocities.

| Bulk [110] carrier | $v_g$ (km/s) | $\lambda$ (nm) | Half-wave sites per chip | $\ell$ at 1 K, one ppm | $\ell$ at 1 K, natural | $\ell$ at 300 K, one ppm |
|---|---:|---:|---:|---:|---:|---:|
| 2.5 THz slow TA | 11.32 | 4.551 | $8.49\times10^{18}$ | 138 m | 12.7 mm | 37.0 µm |
| 2.5 THz LA | 18.02 | 7.237 | $2.11\times10^{18}$ | 59.2 mm | 15.1 mm | 13.1 µm |
| 5.0 THz slow TA | 11.05 | 2.258 | $6.95\times10^{19}$ | 8.09 m | 0.745 mm | 9.86 µm |

At 0.713 THz, the [110] slow TA wavelength is 16.0 nm and the same chip fits $1.96\times10^{17}$ half-wave cells. At 50.97 GHz it fits about $7.1\times10^{13}$. Extending the search beyond the device band changes the mathematical optimum. Among the sampled [100], [110] and [111] points on 32³, the shortest passing wavelength is 0.544 nm for a 15.45 THz [111] transverse mode, with an estimated 13.6 mm bulk path. The formal pitch is then 0.272 nm, for roughly $5.0\times10^{21}$ cells. A 0.272 nm half-wave cell cannot accommodate the demonstrated multiport structure. The density-maximizing grid point has no demonstrated gate interpretation. [Chip calculation](simulations/phonon/results/chip.json)

The Bose occupation at 2.5 THz falls from 2.03 at 300 K to about $8\times10^{-53}$ at 1 K. A criterion of fewer than 0.01 thermal quanta per mode requires $T<hf/[k_B\ln(101)]$, about 26 K at 2.5 THz and 0.53 K at 50.97 GHz. The latter carrier still has about 0.095 thermal quanta at 1 K. The chip-level temperature therefore depends on the chosen signal and error budget.

A 300 K face of area 1 cm² can radiate 0.0459 W as an ideal blackbody. Rejecting 100 W from that face gives 2049 K, while a 300 K radiator for 100 W needs at least 0.218 m². Thus the canon geometry can use an external heat sink, but the canon's blackbody derivation cannot use that face at 300 K. Cooling suppresses thermal occupation and opens low-noise acoustic routes. The path length depends strongly on branch, frequency, purity and direction. A room-temperature conductivity averaged over the Brillouin zone cannot fix the loss of a selected mode. [Original chip derivation](TABLE_S0_S3.md) · [Prior bulk estimate](REMOTE_ERASURE.md)

For a centimetre of the 2.5 THz LA route, the calculated fraction of coherent packet energy removed by the three-phonon channel alone, $1-\exp[-4\pi g_3 L/v_g]$, is 0.155, 0.156 and 0.156 at 0.1, 1 and 4 K. Spontaneous down-conversion persists through the coldest case. For slow TA at the same frequency the corresponding 32-cell patch estimates are $4.3\times10^{-13}$, $4.4\times10^{-8}$ and $7.7\times10^{-5}$. The 0.1 K TA residual is sensitive to quadrature and sets no reliable precision on the heat load. Isotope scattering redirects energy elastically. Energy that has left a selected mode only becomes cold-stage heat to the extent that it thermalizes there.

If a receiver thermalizes a fraction $\eta$ of a pulse of work $E$ at $T_c$, the per-pulse cold load is $Q_c=\eta E$. An ideal refrigerator rejecting to $T_h$ consumes $W_{\min}=Q_c(T_h/T_c-1)$ and rejects $Q_h=Q_cT_h/T_c$. For a 300 K sink the work multipliers at 0.1, 1 and 4 K are 2999, 299 and 74. One watt of heat at the 1 K stage therefore requires at least 299 W of refrigerator work. Port losses, unrecovered control energy, clock power and parasitic loads all draw from that budget. The trajectories provide an open-device pulse balance. They do not measure a receiver's adiabatic recovery fraction.

## Cold-stage budgets across S1–S6

Using the quenched $1\,\mathrm K$, $1.0\,\mathrm{eV/\AA}$ coherent control work $W_{\rm pump} = 1.176e-17\,\mathrm J$ (seed `52739`) as an unrecovered upper-bound cold pulse load against ideal Carnot lift $T_h / 1\,\mathrm K$ (and comparing $4.2\,\mathrm K$ superconducting AQFP at $10^{-20}\,\mathrm J$):

| Level | Hot radiator $P_h$ (W) | Radiator $T_h$ (K) | Ideal $1\,\mathrm K$ cold budget $P_h/T_h$ (W) | Unrecovered MD pump pulses/s | Ideal $4.2\,\mathrm K$ AQFP gates/s ($10\,\mathrm{zJ}$) |
|---|---:|---:|---:|---:|---:|
| S1 | 172.2 | 300 | 5.741e-01 | 4.883e+16 | 2.411e+20 |
| S2 | 1e+08 | 585.56 | 1.708e+05 | 1.452e+22 | 7.173e+25 |
| S3 | 2.85e+18 | 1000 | 2.850e+15 | 2.424e+32 | 1.197e+36 |
| S4a | 3.49e+21 | 1000 | 3.490e+18 | 2.968e+35 | 1.466e+39 |
| S4b | 1e+24 | 300 | 3.333e+21 | 2.835e+38 | 1.400e+42 |
| S5 | 3.828e+26 | 50 | 7.656e+24 | 6.512e+41 | 3.216e+45 |
| S6a | 2.72e+29 | 10 | 2.720e+28 | 2.313e+45 | 1.142e+49 |
| S6b | 1e+31 | 5.8756e+06 | 1.702e+24 | 1.448e+41 | 7.148e+44 |

An electronic adiabatic switch can return charge to a power clock. In the slow-ramp limit, resistive loss scales as $(RC/t_{\rm ramp})CV^2$, with a latency and leakage cost. A superconducting AQFP gate has a measured dissipation of roughly $10^{-20}$ J at 5 GHz. At 4.2 K an ideal refrigerator rejecting to 300 K multiplies that cold load by about 71 for total heat rejection. These alternatives supply a circuit mechanism for level restoration and energy accounting. Logical reversibility still requires an appropriate gate set and treatment of ancillas, clock losses and eventual bit erasure. The corresponding diamond quantities are the energy recovered by an actual receiver and the control energy for a repeatable cascadable transition. [Measured AQFP dissipation](https://doi.org/10.1063/1.4790276)

## Reproduction

Run in a scratch directory on a Linux simulation host. Copy the Python and LAMMPS inputs from this directory into it. Use the package versions in the materials file. A user-space MPICH 5.0.2 library supplies the wheel's `libmpi.so.12`. The commands below assume that the Python environment is active and that the user entered a memory-limited shell with `systemd-run --user --scope -p MemoryMax=16G bash`. They run in the foreground. The HDF5 tensors, restart files and per-step output stay in the scratch directory. [Inputs](simulations/phonon/) · [Versions, force models and checksums](simulations/phonon/results/materials.json)

```sh
export OMP_NUM_THREADS=2 RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
uv pip install --target local-libs mpich==5.0.2
export LD_LIBRARY_PATH="$PWD/local-libs/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
for model in dft ea t89; do python forces.py "$model"; done
python elastic.py
python kinematics.py
for model in ea t89; do
    for mesh in 12 24; do python transport.py "$model" "$mesh" --full; done
done
python transport.py dft 12 --full
for mesh in 24 32; do python transport.py dft "$mesh" --fft; done
python transport.py dft 32 --scan --fft
for mesh in 8 24 32; do python archive_rta.py "$mesh"; done
for mesh in 12 20 32; do
    python refinement.py "$mesh" 0.00111607143 0.0078125 0.015625 0.03125 0.0625 0.125
done
python refinement.py 20 --axis 100 0.015625 0.0625
for mesh in 20 32; do python carrier.py "$mesh"; done
for temp in 1 300; do
    python pulses.py straight "$temp" 29477
    python pulses.py fork "$temp" 29477
    python device.py fork "$temp" 29477 --model ea --control 0 --signal -0.04
    python pulses.py fork "$temp" 73111 --ledger
done
python pulses.py fork 1 29477 --controls 1.5
python quench.py
python pulses.py fork 1 52739 --ledger --phase-cycle --jobs 3 --controls 0 1 1.5
python scattering.py
python chip.py
python publish_results.py
python embed.py compact "$PROJECT/src/phonon_gate.rs"
```

Set `PROJECT` to the source checkout for the last command. The four small JSON files in `compact/` correspond to the published results. The embed command also works directly against the committed `simulations/phonon/results/` directory. Run `cargo test --lib` in the checkout to exercise the typed data and the existing library. In Rust, select a row from `phonon_gate::MODES` and call `mode.transport(temperature, Carbon::OnePpm)` for dimensioned lifetime, mean free path, FWHM and quality factor. Exact numerical floors and unsampled temperatures are explicit in the return value.
