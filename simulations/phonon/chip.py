"""Map resolved transport and measured drive work to a conditional cold-stage budget."""

import json
from pathlib import Path

import numpy as np

from transport import C13, variance

RESULTS = Path("results")
A = 3.53225814375e-10
V = 1e-7
H = 6.62607015e-34
KB = 1.380649e-23
MIX = variance(1e-6) / variance(C13)


def evaluate(point, b, tidx):
    f = point["frequency_THz"][b] * 1e12
    v = point["speed_m_s"][b]
    g = point["gamma3_THz"][tidx][b] * 1e12
    gi = point["gamma_iso_nat_THz"][b] * 1e12 * MIX
    length = v / (4 * np.pi * (g + gi))
    qmag = np.linalg.norm(list(map(int, point["axis"]))) * point["k"]
    wave = A / qmag
    return {
        "axis": point["axis"],
        "k": point["k"],
        "band": b,
        "frequency_Hz": f,
        "speed_m_s": v,
        "wavelength_m": wave,
        "vg_over_f_m": v / f,
        "geometric_sites": V / (wave / 2) ** 3,
        "mfp_m": length,
        "energy_Q": f / (2 * (g + gi)),
        "gamma3_Hz": g,
        "gamma_iso_Hz": gi,
        "inelastic_fraction_one_cm": -np.expm1(-0.01 * 4 * np.pi * g / v),
    }


if __name__ == "__main__":
    scan = json.loads((RESULTS / "dft-32-scan.json").read_text())
    grid = [evaluate(p, b, 2) for p in scan["points"] for b in range(3)]
    best = max(
        (r for r in grid if r["mfp_m"] >= 0.01), key=lambda r: r["geometric_sites"]
    )
    carriers = [
        json.loads(path.read_text()) for path in RESULTS.glob("carrier-dft-*-32.json")
    ]
    matched = []
    for p in carriers:
        assert p["thermal_patch"]
        for b in [0, 2]:
            if min(abs(p["frequency_THz"][b] - f) for f in (2.5, 5)) < 1e-6:
                matched.append(
                    {
                        "temperatures_K": p["temperatures_K"],
                        "samples": [
                            evaluate(p, b, i) for i in range(len(p["temperatures_K"]))
                        ],
                    }
                )
    experiments = json.loads((RESULTS / "switch.json").read_text())
    cold = next(
        e for e in experiments if e["temperature_K"] == 1 and e["seed"] == 52739
    )
    pump = next(r for r in cold["trials"] if r["control_eV_A"] == 1)[
        "coherent_control_work_J"
    ]
    # S1 uses its 25-cm, 300 K external blackbody. Other budgets follow TABLE_S0_S3.
    hierarchy = {}
    for level, power, hot in [
        ("S1", 172.24, 300.0),
        ("S2", 1e8, 585.56),
        ("S3", 2.8502e18, 1000.0),
        ("S4a", 3.49e21, 1000.0),
        ("S4b", 1e24, 300.0),
        ("S5", 3.828e26, 50.0),
        ("S6a", 2.72e29, 10.0),
        ("S6b", 1e31, 5.8756e6),
    ]:
        hierarchy[level] = {
            "hot_power_W": power,
            "radiator_K": hot,
            "cold_power_W": power / hot,
            "fully_dumped_pulses_per_s": power / (hot * pump),
            "AQFP_elements_per_s_at_10_zJ_4p2K": power * 4.2 / (hot * 1e-20),
        }
    result = {
        "cell_volume_m3": V,
        "chip_mass_kg": V * 3520,
        "carbon_atoms": V * 3520 / (12 * 1.6605390666e-27),
        "densest_sample_clearing_cm": best,
        "matched_carriers": matched,
        "reference_pump_work_J": pump,
        "reference_pump_seed": cold["seed"],
        "hierarchy": hierarchy,
    }
    (RESULTS / "chip.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
