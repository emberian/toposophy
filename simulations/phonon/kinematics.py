"""Unweighted two-acoustic-phonon phase space, including a translation-sum-rule check."""

import json
from pathlib import Path

import numpy as np

from fine import coefficients, eigensystem, tetra_weights, transform
from forces import load
from transport import harmonic, rounded


def phase_space(k, n, enforce_asr):
    p = load("dft")
    if enforce_asr:
        fc = p.fc2.copy()
        for i, site in enumerate(p.primitive.p2s_map):
            fc[i, site] -= fc[i].sum(axis=0)
        p.fc2 = fc
    a = (4 * p.primitive.volume) ** (1 / 3)
    q = p.primitive.cell @ [1, 1, 0] * k / a
    h = harmonic(p)
    f0, half = h.run_qpoints([q, q / 2]).frequencies[:, :3]
    fc2, _ = coefficients(p, q, np.ones((6, 1), complex))
    # Full BZ, then progressively finer central cubes as in the linewidth calculation.
    levels = max(1, int(np.ceil(np.log2(0.5 / max(abs(q))))) - 1)
    dos = np.zeros((3, 3, 3))
    for level in range(levels + 1):
        radius = 0.5 * 0.5**level
        ax = np.linspace(-radius, radius, n + 1)
        shell = np.ones((n,) * 3)
        if level < levels:
            shell[n // 4 : 3 * n // 4, n // 4 : 3 * n // 4, n // 4 : 3 * n // 4] = 0
        f1, _ = eigensystem(transform(fc2, ax, np.zeros(3)))
        f2, _ = eigensystem(transform(fc2, ax, -q, sign=-1))
        grid = np.stack(np.meshgrid(ax, ax, ax, indexing="ij"), -1)
        origin = np.linalg.norm(grid, axis=-1) < 1e-12
        image = np.linalg.norm(grid + q, axis=-1) < 1e-12
        f1[origin, :3], f2[origin, :3] = 0, f0
        f2[image, :3], f1[image, :3] = 0, f0
        for b in range(3):
            for j in range(3):
                for m in range(3):
                    w = tetra_weights(f1[..., j] + f2[..., m], f0[b], shell)
                    dos[b, j, m] += np.sum(w) * (2 * radius / n) ** 3
    return {
        "k": k,
        "mesh_per_patch": n,
        "onsite_sum_rule": enforce_asr,
        "frequency_THz": rounded(f0),
        "collinear_equal_daughter_excess_THz": rounded(2 * half - f0),
        "two_phonon_DOS_per_THz": rounded(dos),
    }


if __name__ == "__main__":
    results = [
        phase_space(k, n, asr)
        for k in (0.00111607143, 0.0625)
        for n in (16, 32)
        for asr in (False, True)
    ]
    Path("results/kinematics.json").write_text(
        json.dumps(results, separators=(",", ":")) + "\n"
    )
