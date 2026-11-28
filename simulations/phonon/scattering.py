"""Recover packet transmission, reflections and control work from paired MD traces."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.ndimage import gaussian_filter1d
from scipy.signal import hilbert
from scipy.signal.windows import tukey
from scipy.spatial import cKDTree

from device import CONTROL_PS, END_PS, SIGMA_PS, DRIVE_THz

EV = 1.602176634e-19
PORT = {
    "s": 1,
    "c": 4,
    "i": 7,
    "j": 10,
    "hi": 13,
    "lo": 16,
    "hi2": 19,
    "lo2": 22,
    "neck1": 25,
    "neck2": 28,
}
FS = 1 / 0.005
NFFT = 8192
FREQ = np.fft.rfftfreq(NFFT, 1 / FS)
BAND = (FREQ >= 1.6) & (FREQ <= 3.4)
CARRIER = np.argmin(abs(FREQ - DRIVE_THz))


def trace(shape, temp, seed, s, c, model):
    path = Path(f"device-runs/{model}-{shape}-{temp}-{seed}-s{s:g}-c{c:g}")
    data = np.loadtxt(str(path) + ".dat")
    assert len(data) == round(END_PS * FS) + 1
    count = np.loadtxt(str(path) + ".counts", dtype=int)
    energy = Path(str(path) + ".energy")
    return data, count, np.loadtxt(energy) if energy.exists() else None


def spectrum(time, signal, window):
    sel = (time >= window[0]) & (time <= window[1])
    weights = np.zeros_like(time)
    weights[sel] = tukey(sel.sum(), 0.4)
    return np.fft.rfft(weights * signal, n=NFFT)


def power(amplitude, band=BAND):
    return np.sum(abs(amplitude[band]) ** 2)


def db(x):
    return float(10 * np.log10(x))


def phase_speed(a, first, second):
    # Four conventional cells between probe stations; phase stays below pi.
    phase = -np.angle(second[CARRIER] / first[CARRIER])
    return 2 * np.pi * DRIVE_THz * 1e12 * (4 * a * 1e-10) / phase


def work(time, vel, force, natoms):
    # Force per atom times that group's centre-of-mass velocity in metal units.
    return EV * natoms * cumulative_trapezoid(vel * force, time, initial=0)


def routing_window(time, signal, off, work_j, overall_db):
    # Demodulate both outputs. Limit the threshold measurement to times with
    # at least quarter-peak off-state power in BOTH arms.
    demod = np.exp(-2j * np.pi * DRIVE_THz * time)
    ports = [PORT["hi"], PORT["lo"]]

    def envelope(data):
        return np.stack(
            [abs(gaussian_filter1d(data[:, j] * demod, 0.20 * FS)) ** 2 for j in ports]
        )

    on, reference = envelope(signal), envelope(off)
    active = (time >= 2.13) & (time <= 4.32)
    for ref in reference:
        active &= ref >= 0.25 * max(ref[(time >= 2.13) & (time <= 4.32)])
    if abs(overall_db) < 3 or not active.any():
        return None
    ids = np.flatnonzero(active)
    change = 10 * np.log10(
        on[0, ids] * reference[1, ids] / (on[1, ids] * reference[0, ids])
    )
    above = np.sign(overall_db) * change >= 3
    edges = np.diff(np.r_[False, above, False].astype(int))
    starts, ends = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)
    if not len(starts):
        return None
    best = np.argmax(ends - starts)
    onset = time[ids[starts[best]]]
    duration = (ends[best] - starts[best]) / FS
    return {
        "demodulation_sigma_ps": 0.20,
        "threshold_onset_ps": float(onset),
        "latency_from_control_center_ps": float(onset - CONTROL_PS),
        "duration_above_threshold_ps": float(duration),
        "work_times_latency_J_s": float(work_j * (onset - CONTROL_PS) * 1e-12),
    }


def bonds(path):
    atoms = np.loadtxt(path, skiprows=9)
    pairs = cKDTree(atoms[:, 1:4]).query_pairs(1.9, output_type="ndarray")
    ids = atoms[:, 0].astype(int)
    return set(map(tuple, ids[pairs]))


def analyze(temp, seed, controls, model, a):
    base, counts, e0 = trace("fork", temp, seed, 0, 0, model)
    off, _, _ = trace("fork", temp, seed, 0.04, 0, model)
    off_linear = off - base
    t = off[:, 0] * 0.001
    incident = (0.78, 2.30)
    outgoing = (2.13, 4.32)
    reflection = (2.55, 4.58)
    get = lambda data, port, window, xyz=0: spectrum(
        t, data[:, PORT[port] + xyz], window
    )
    i = get(off_linear, "i", incident)
    j = get(off_linear, "j", incident)
    # Directed waves using both input planes and the measured transfer phase.
    # Regularize only outside the passband (small phase separation near DC).
    transfer = np.exp(1j * np.angle(j / i))
    denom = transfer.conj() - transfer
    denom = np.where(abs(denom) > 1e-5, denom, 1e-5)
    backwards = lambda v1, v2: (v2 - transfer * v1) / denom
    reflect = backwards(
        get(off_linear, "i", reflection), get(off_linear, "j", reflection)
    )
    r = power(reflect) / power(i)
    v_in = phase_speed(a, i, j)
    optional_ref = Path(f"device-runs/{model}-straight-{temp}-{seed}-s0-c0.dat")
    null_r = None
    if optional_ref.exists():
        straight = (
            trace("straight", temp, seed, 0.04, 0, model)[0]
            - trace("straight", temp, seed, 0, 0, model)[0]
        )
        null = backwards(get(straight, "i", reflection), get(straight, "j", reflection))
        null_r = power(null) / power(get(straight, "i", incident))
    # Nominal atom counts per complete conventional axial repeat. The incident
    # wire has 72, the slit y=(2.51,3.49)a removes three atomic planes.
    from ase.build import bulk

    pos = bulk("C", "diamond", a=1, cubic=True).repeat((1, 6, 2)).positions
    pos = pos[pos[:, 2] < 1.49]
    rail_counts = [(pos[:, 1] > 3.49).sum(), (pos[:, 1] < 2.51).sum()]
    off_amp = [get(off_linear, k, outgoing) for k in ["hi", "lo"]]
    vout = [
        phase_speed(a, amp, get(off_linear, k, outgoing))
        for amp, k in zip(off_amp, ["hi2", "lo2"])
    ]
    impedance = np.array(rail_counts) / len(pos) * np.array(vout) / v_in
    port_t = impedance * np.array([power(p) for p in off_amp]) / power(i)
    even_harmonic = None
    neg_file = Path(f"device-runs/{model}-fork-{temp}-{seed}-s-0.04-c0.dat")
    if neg_file.exists():
        neg = trace("fork", temp, seed, -0.04, 0, model)[0]
        even = (off + neg) / 2 - base
        odd = (off - neg) / 2
        band2 = (FREQ > 4.25) & (FREQ < 5.75)
        even_harmonic = [
            db(power(get(even, k, outgoing), band2) / power(get(odd, k, outgoing)))
            for k in ["hi", "lo"]
        ]
    snr = [
        db(power(amp) / power(get(base, k, outgoing)))
        for amp, k in zip(off_amp, ["hi", "lo"])
    ]
    quiet_frame = Path(f"device-runs/{model}-fork-{temp}-{seed}-s0-c0.final")
    quiet_bonds = bonds(quiet_frame) if quiet_frame.exists() else None
    results = []
    for c in controls:
        both, _, e_both = trace("fork", temp, seed, 0.04, c, model)
        con, _, e_con = trace("fork", temp, seed, 0, c, model)
        sig = both - con
        amp = [get(sig, k, outgoing) for k in ["hi", "lo"]]
        gains = np.array([power(x) / power(y) for x, y in zip(amp, off_amp)])
        phase = np.angle([x[CARRIER] / y[CARRIER] for x, y in zip(amp, off_amp)])
        split_phase = np.angle(amp[0][CARRIER] / amp[1][CARRIER])
        wc = work(t, con[:, 4] - base[:, 4], con[:, -1], counts[2])[-1]
        wnet = work(t, con[:, 4], con[:, -1], counts[2])[-1]
        pump_envelope = 0.5 * np.real(
            hilbert(con[:, -1]) * np.conj(hilbert(con[:, 4] - base[:, 4]))
        )
        if c:
            peak = int(np.argmax(pump_envelope))
            half = pump_envelope[peak] / 2
            left = peak
            right = peak
            while left > 0 and pump_envelope[left - 1] >= half:
                left -= 1
            while right + 1 < len(t) and pump_envelope[right + 1] >= half:
                right += 1
            width = float(t[right] - t[left])
        else:
            width = 0.0
        neck_prompt = power(get(sig, "neck1", (2.0, 3.7)))
        neck_tail = power(get(sig, "neck1", (4.1, 5.8)))
        harmonic = []
        transverse = []
        for output, x in zip(["hi", "lo"], amp):
            band2 = (FREQ > 4.25) & (FREQ < 5.75)
            harmonic.append(db(power(x, band2) / power(x)))
            transverse.append(
                sum(power(get(sig, output, outgoing, k)) for k in [1, 2]) / power(x)
            )
        neck = con[:, 32] - con[:, 31]
        neck0 = base[:, 32] - base[:, 31]
        strain = max(abs(((neck - neck0) / np.mean(neck0))[(t > 1.2) & (t < 3.3)]))
        d = {
            "control_eV_A": c,
            "net_control_work_J": wnet,
            "coherent_control_work_J": wc,
            "pulse_energy_fwhm_ps": width,
            "pulse_action_J_s": wc * width * 1e-12,
            "port_gain_dB": [db(x) for x in gains],
            "routing_change_dB": db(gains[0] / gains[1]),
            "phase_shift_rad": phase.tolist(),
            "upper_minus_lower_phase_rad": float(split_phase),
            "upper_to_lower_amplitude": float(abs(amp[0][CARRIER] / amp[1][CARRIER])),
            "second_harmonic_dBc": harmonic,
            "transverse_to_axial_velocity_power": transverse,
            "peak_neck_strain": strain,
            "late_to_prompt_neck_power": neck_tail / neck_prompt,
            "drive_envelope_fwhm_ps": 2 * np.sqrt(np.log(2)) * SIGMA_PS,
        }
        d["routing_window"] = routing_window(
            t, sig, off_linear, wc, d["routing_change_dB"]
        )
        if e_both is not None:
            # Each column is the paired change in PE+KE+heat exported to the
            # port bath. The input control volume also contains the signal source.
            te = e_both[:, 0] * 0.001
            en = (e_both[:, 1:] - e_con[:, 1:]).reshape(-1, 3, 3).sum(axis=-1) * EV
            en -= en[0].copy()
            ws = work(t, both[:, 1], both[:, -2], counts[1])
            en[:, 0] = np.interp(te, t, ws) - en[:, 0]
            ix = lambda time, grid=te: np.argmin(abs(grid - time))
            neg_energy = Path(
                f"device-runs/{model}-fork-{temp}-{seed}-s-0.04-c{c:g}.energy"
            )
            if neg_energy.exists():
                opposite, _, e_neg = trace("fork", temp, seed, -0.04, c, model)
                e_pair = ((e_both[:, 1:] + e_neg[:, 1:]) / 2 - e_con[:, 1:]).reshape(
                    -1, 3, 3
                ).sum(axis=-1) * EV
                e_pair -= e_pair[0].copy()
                wn = work(t, opposite[:, 1], opposite[:, -2], counts[1])
                e_pair[:, 0] = np.interp(te, t, (ws + wn) / 2) - e_pair[:, 0]
                d["polarity_averaged_crossing_J"] = {
                    str(tm): e_pair[ix(tm)].tolist() for tm in (2.3, 4.3, 4.7, 5.1)
                }
                odd_power = [
                    power(get((both - opposite) / 2, k, outgoing))
                    / power(get(odd, k, outgoing))
                    for k in ["hi", "lo"]
                ]
                d["odd_routing_change_dB"] = db(odd_power[0] / odd_power[1])
            if c:
                cp = (e_con[:, 1:] - e0[:, 1:]).reshape(-1, 3, 3).sum(axis=-1) * EV
                cp -= cp[0].copy()
                # Pump is between cuts. All three exterior volumes accumulate
                # packet energy or export it to their respective heat baths.
                wcumulative = work(t, con[:, 4], con[:, -1], counts[2])
                mid = np.interp(te, t, wcumulative) - cp.sum(axis=1)
                peak_region = np.flatnonzero((te > 1.9) & (te < 3.3))
                peak = peak_region[np.argmax(mid[peak_region])]
                exit_points = np.flatnonzero(
                    (np.arange(len(te)) > peak) & (mid < mid[peak] / np.e)
                )
                d["control_energy_peak_ps"] = float(te[peak])
                d["control_first_e_fold_ps"] = (
                    None
                    if not len(exit_points)
                    else float(te[exit_points[0]] - te[peak])
                )
                d["control_residual_to_work"] = {
                    str(tm): float(mid[ix(tm)] / wnet) for tm in (3.5, 4.7, 5.5)
                }
                d["control_exterior_energy_J"] = cp[ix(5.5)].tolist()
            d["crossing_energy_J"] = {
                str(tm): en[ix(tm)].tolist() for tm in (2.3, 4.3, 4.7, 5.1)
            }
        if quiet_bonds is not None:
            final = bonds(
                Path(f"device-runs/{model}-fork-{temp}-{seed}-s0-c{c:g}.final")
            )
            d["control_only_final_bonds_vs_quiet"] = {
                "formed": len(final - quiet_bonds),
                "lost": len(quiet_bonds - final),
            }
        results.append(d)
    return {
        "temperature_K": temp,
        "seed": seed,
        "atoms": int(counts[0]),
        "carrier_THz": DRIVE_THz,
        "incident_window_ps": incident,
        "output_window_ps": outgoing,
        "reflected_window_ps": reflection,
        "phase_velocity_m_s": [v_in, *vout],
        "input_return_power": r,
        "coherent_to_bath_bandpower_dB": snr,
        "straight_return_power": null_r,
        "even_second_harmonic_dBc": even_harmonic,
        "linear_port_power": port_t.tolist(),
        "linear_insertion_loss_dB": -db(port_t.sum()),
        "trials": results,
    }


if __name__ == "__main__":
    import h5py

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model", default="ea")
    args = p.parse_args()
    with h5py.File(args.model + ".h5") as f:
        a = f["cell"][0, 0]
    rows = [
        analyze(t, seed, controls, args.model, a)
        for t in (1, 300)
        for seed, controls in [
            (29477, [0, 0.25, 1, 1.5] if t == 1 else [0, 0.25, 1]),
            (73111, [0, 1]),
        ]
    ]
    rows.append(analyze(1, 52739, [0, 1, 1.5], args.model, a))
    Path("results/switch.json").write_text(
        json.dumps(rows, indent=2, allow_nan=False) + "\n"
    )
