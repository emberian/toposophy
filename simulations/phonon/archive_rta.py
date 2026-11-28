"""Full-mesh DFT RTA using phono3py with a regular-grid FFT of the sparse IFC3.

Only the Interaction.run reciprocal-space contraction is replaced. The triplets,
tetrahedron delta functions, Bose factors, isotope self-energy and tensor RTA
sum are phono3py's. Compare the replacement to native matrix elements first.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.fft import ifftn

from fine import coefficients
from forces import load
from transport import C13, compact_archive, rounded, variance


class ArchiveVertex:
    def __init__(self, original, calculation, n):
        self.original = original
        self.pp = calculation.phph_interaction
        self.n = n
        calculation.run_phonon_solver()
        phonons = self.pp.phonons
        self.freq = phonons.frequencies
        self.addr = calculation.grid.addresses
        q = self.addr / n
        phase = np.exp(2j * np.pi * q @ original.primitive.scaled_positions.T)
        self.pol = phonons.eigenvectors * phase.repeat(3, axis=1)[:, :, None]

    def evaluate(self, g_zero=None):
        triplets = self.pp.get_triplets_at_q()[0]
        gp = triplets[0, 0]
        n = self.n
        _, c = coefficients(self.original, self.addr[gp] / n, self.pol[gp])
        field = np.zeros((n, n, n, 6, 6, 6), complex)
        for key, m in c.items():
            field[tuple(np.array(key) % n)] += m
        field = ifftn(field, axes=(0, 1, 2), norm="forward", overwrite_x=True)
        ids = triplets[:, 1]
        blocks = field[tuple((self.addr[ids] % n).T)]
        out = np.einsum(
            "tji,tajk,tkl->tail",
            self.pol[ids],
            blocks,
            self.pol[triplets[:, 2]],
            optimize=True,
        )
        f, g, h = self.freq[gp], self.freq[ids], self.freq[triplets[:, 2]]
        norm = f[None, :, None, None] * g[:, None, :, None] * h[:, None, None, :]
        cut = self.pp.cutoff_frequency
        ok = (
            (f[None, :, None, None] > cut)
            & (g[:, None, :, None] > cut)
            & (h[:, None, None, :] > cut)
        )
        values = np.divide(abs(out) ** 2, norm, where=ok, out=np.zeros_like(norm))
        self.pp.set_interaction_strength(
            np.ascontiguousarray(values * self.pp.unit_conversion_factor), g_zero
        )


def calculate(n):
    orig = load("dft")
    p = compact_archive(orig)
    p.mesh_numbers = [n] * 3
    p.init_phph_interaction()
    av = ArchiveVertex(orig, p, n)
    pp = p.phph_interaction
    pp.set_grid_point(int(p.grid.grg2bzg[1]))
    # On large meshes check in a separate, small native job (--mesh 8).
    if n <= 12:
        pp.run()
        native = pp.interaction_strength.copy()
        av.evaluate()
        discrepancy = abs(native - pp.interaction_strength)
        assert discrepancy.max() < max(1e-23, native.max() * 1e-7), (
            discrepancy.max(),
            native.max(),
        )
    pp.run = av.evaluate
    p.run_thermal_conductivity(
        temperatures=[300], is_full_pp=True, mass_variances=[variance(C13)] * 2
    )
    t = p.thermal_conductivity
    ref = t.gamma_isotope.copy()
    kappas = {}
    for c in [C13, 1e-6, 0]:
        t.gamma_isotope[:] = ref * variance(c) / variance(C13)
        t.solve()
        kappas[str(c)] = rounded(t.kappa[0, 0, :3])
    result = {"model": "dft", "mesh": n, "kappa_W_mK": kappas}
    Path("results").mkdir(exist_ok=True)
    Path(f"results/kappa-dft-{n}.json").write_text(json.dumps(result) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=int)
    calculate(parser.parse_args().mesh)
