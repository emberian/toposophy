"""phono3py tetrahedron transport at fixed mass-12 reference dispersion."""

import argparse
import json
from pathlib import Path

import numpy as np
from phono3py import Phono3py
from phonopy import Phonopy

from forces import load

TEMPS = [0, 0.5, 1, 4, 15.88, 77, 300]
C13 = 0.011
DMASS = 1.00335483507


def variance(c):
    return c * (1 - c) * (DMASS / (12 + c * DMASS)) ** 2


def harmonic(p):
    h = Phonopy(p.unitcell, p.supercell_matrix, primitive_matrix=p.primitive_matrix)
    h.force_constants = p.fc2
    return h


def wavevectors(p, n, scan=False):
    a = (4 * p.primitive.volume) ** (1 / 3)
    for direction in [(1, 0, 0), (1, 1, 0), (1, 1, 1)]:
        axis = np.array(direction)
        end = {"100": 1, "110": 0.75, "111": 0.5}["".join(map(str, direction))]
        samples = (
            range(1, int(end * n / 2) + 1)
            if scan
            else sorted({1, 2, n // 8, n // 4, 3 * n // 8, n // 2 - 1})
        )
        for j in samples:
            frac = p.primitive.cell @ axis / a * (2 * j / n)
            yield "".join(map(str, direction)), 2 * j / n, frac


def hydro_derivative(p):
    # d FC2 / d ln V for homogeneous dilation. The internal displacement
    # under hydrostatic strain vanishes by site symmetry in diamond.
    vecs, multi = p.primitive.get_smallest_vectors()
    dfc = []
    for i, tensor in enumerate(p.fc3):
        dr = [
            vecs[start : start + count].mean(axis=0) @ p.primitive.cell
            for count, start in multi[:, i]
        ]
        dfc.append(np.einsum("jkabd,kd->jab", tensor, dr) / 3)
    return np.array(dfc)


def rounded(array):
    return np.vectorize(lambda x: float(f"{x:.9g}"))(array).tolist()


def compact_archive(p):
    """Reindex the six-shell FC3 into a smaller, image-equivalent supercell."""
    n = 4
    small = Phono3py(
        p.unitcell,
        [n] * 3,
        phonon_supercell_matrix=p.supercell_matrix,
        primitive_matrix=p.primitive_matrix,
    )
    pc = p.primitive
    orig, multi = pc.get_smallest_vectors()
    dest, smulti = small.primitive.get_smallest_vectors()
    sites = np.array([pc.p2p_map[s] for s in pc.s2p_map])
    atom_count = len(small.supercell)
    fc3 = np.zeros((2, atom_count, atom_count, 3, 3, 3))
    for i in range(2):
        j, k = np.where(p.fc3_nonzero_indices[i])
        r = orig[multi[:, i, 1]]
        basis = p.unitcell.scaled_positions[sites] - p.unitcell.scaled_positions[i]
        idx = (np.rint(r - basis).astype(int) % n) @ [1, n, n * n] + sites * n**3
        for active in (j, k):
            assert (multi[active, i, 0] == 1).all() and (
                smulti[idx[active], i, 0] == 1
            ).all()
            assert np.allclose(r[active], dest[smulti[idx[active], i, 1]])
        assert len(np.unique(idx[j] * atom_count + idx[k])) == len(j)
        fc3[i, idx[j], idx[k]] = p.fc3[i, j, k]
    small.fc2 = p.fc2
    small.fc3 = fc3
    small.fc3_nonzero_indices = np.any(fc3 != 0, axis=(3, 4, 5)).astype("byte")
    return small


def calculate(model, n, full, fft=False, scan=False):
    p = load(model)
    points = list(wavevectors(p, n, scan))
    qp = [v for _, _, v in points]
    h = harmonic(p)
    modes = h.run_qpoints(qp, with_group_velocities=True, with_eigenvectors=True)
    f = modes.frequencies.copy()
    dfc = hydro_derivative(p)
    eps = 1e-5
    h.force_constants = p.fc2 + eps * dfc
    plus = h.run_qpoints(qp).frequencies.copy()
    h.force_constants = p.fc2 - eps * dfc
    minus = h.run_qpoints(qp).frequencies.copy()
    gr = -(plus - minus) / (2 * eps * f)
    original = p
    if model == "dft":
        p = compact_archive(p)
    p.mesh_numbers = [n] * 3
    p.init_phph_interaction()
    if fft:
        from archive_rta import ArchiveVertex

        assert model == "dft"
        p.phph_interaction.run = ArchiveVertex(original, p, n).evaluate
    lookup = {tuple(addr % n): i for i, addr in enumerate(p.grid.addresses)}
    ids = [lookup[tuple(np.rint(v * n).astype(int) % n)] for v in qp]
    # The selected q-points can be symmetry-equivalent. Run their actual
    # grid indices separately for band-resolved data in this orientation.
    p.run_thermal_conductivity(
        is_full_pp=fft,
        temperatures=TEMPS,
        mass_variances=[variance(C13)] * 2,
        grid_points=list(dict.fromkeys(ids)),
    )
    t = p.thermal_conductivity
    idmap = {q: i for i, q in enumerate(t.grid_points)}
    rows = []
    for j, (direction, k, _) in enumerate(points):
        idx = idmap[ids[j]]
        assert np.allclose(t.frequencies[idx], f[j], atol=5e-5)
        axis = np.array(list(map(int, direction)), float)
        axis /= np.linalg.norm(axis)
        pol = modes.eigenvectors[j].reshape(2, 3, 6)
        longitudinal = np.sum(abs(np.einsum("i,kib->kb", axis, pol)) ** 2, axis=0)
        rows.append(
            {
                "axis": direction,
                "k": k,
                "frequency_THz": rounded(f[j]),
                "speed_m_s": rounded(
                    np.linalg.norm(modes.group_velocities[j], axis=1) * 100
                ),
                "longitudinal_weight": rounded(longitudinal),
                "gruneisen": rounded(gr[j]),
                "gamma3_THz": rounded(t.gamma[0, :, idx, :]),
                "gamma_iso_nat_THz": rounded(t.gamma_isotope[0, idx]),
            }
        )
    data = {"model": model, "mesh": n, "temperatures_K": TEMPS, "points": rows}
    if full:
        p.run_thermal_conductivity(
            is_full_pp=fft, temperatures=[300], mass_variances=[variance(C13)] * 2
        )
        t = p.thermal_conductivity
        ref = t.gamma_isotope.copy()
        kappa = {}
        for c in (C13, 1e-6, 0):
            t.gamma_isotope[:] = ref * (variance(c) / variance(C13))
            t.solve()
            kappa[str(c)] = rounded(t.kappa[0, 0, :3])
        data["kappa_W_mK"] = kappa
    Path("results").mkdir(exist_ok=True)
    Path(f"results/{model}-{n}{'-scan' if scan else ''}.json").write_text(
        json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("model")
    cli.add_argument("mesh", type=int)
    cli.add_argument("--full", action="store_true")
    cli.add_argument("--fft", action="store_true")
    cli.add_argument("--scan", action="store_true")
    a = cli.parse_args()
    calculate(a.model, a.mesh, a.full, a.fft, a.scan)
