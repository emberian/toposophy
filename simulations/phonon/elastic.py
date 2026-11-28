"""Diamond elastic/optic checks independent of a conductivity fit."""

import json
from pathlib import Path

import h5py
import numpy as np

from forces import load
from transport import harmonic, hydro_derivative, rounded


def properties(model):
    p = load(model)
    a = (4 * p.primitive.volume) ** (1 / 3)
    rho = 24 * 1.66053906660e-27 / (p.primitive.volume * 1e-30)
    k = 0.002
    qs = np.array(
        [
            [0, 0, 0],
            p.primitive.cell @ [1, 0, 0] * k / a,
            p.primitive.cell @ [1, 1, 0] * k / a,
        ]
    )
    h = harmonic(p)
    ref = h.run_qpoints(qs, with_group_velocities=True)
    f = ref.frequencies.copy()
    v100 = np.linalg.norm(ref.group_velocities[1, :3], axis=1) * 100
    # Use phase velocity along the specified wave normal for Christoffel eigenvalues.
    v110 = f[2, 0] * 1e12 * a * 1e-10 / (np.sqrt(2) * k)
    c11 = rho * (f[1, 2] * 1e12 * a * 1e-10 / k) ** 2 * 1e-9
    c12 = c11 - 2 * rho * v110**2 * 1e-9
    volume_derivative = hydro_derivative(p)
    ep = 1e-5
    h.force_constants = p.fc2 + ep * volume_derivative
    plus = h.run_qpoints(qs).frequencies.copy()
    h.force_constants = p.fc2 - ep * volume_derivative
    minus = h.run_qpoints(qs).frequencies.copy()
    with h5py.File(model + ".h5") as fc:
        eos = fc.attrs.get("bulk_gpa")
    return {
        "lattice_A": a,
        "density_kg_m3": rho,
        "optic_Gamma_THz": f[0, -1],
        "speed_100_m_s": rounded(v100),
        "bulk_elastic_GPa": (c11 + 2 * c12) / 3,
        "bulk_eos_GPa": eos,
        "gruneisen_100": rounded((minus - plus)[1] / (2 * ep * f[1])),
        "gruneisen_Gamma_optic": (minus - plus)[0, -1] / (2 * ep * f[0, -1]),
    }


if __name__ == "__main__":
    Path("results").mkdir(exist_ok=True)
    Path("results/elastic.json").write_text(
        json.dumps(
            {m: properties(m) for m in ["dft", "ea", "t89"]}, indent=2, allow_nan=False
        )
        + "\n"
    )
