"""Nested tetrahedra for arbitrary parent q, using the archive FC2/FC3.

Successive reciprocal cubes replace their parent's central cells. This samples
both the tiny spontaneous-decay surface and thermally occupied outer shells.
The uniform-mesh phono3py RTA calculation is an independent normalization check.
"""

import argparse
import json
from itertools import permutations
from pathlib import Path

import numpy as np
from phono3py.phonon3.imag_self_energy import ImagSelfEnergy
from phonopy.physical_units import get_physical_units

from forces import load
from transport import C13, TEMPS, harmonic, rounded, variance


def coefficients(p, parent, polarization):
    """Periodic-gauge Fourier coefficients, with q0+q1+q2=0 exactly."""
    pc = p.primitive
    vectors, mult = pc.get_smallest_vectors()
    sites = np.array([pc.p2p_map[s] for s in pc.s2p_map])
    second, third = {}, {}
    for i in range(2):
        shift = pc.scaled_positions[sites] - pc.scaled_positions[i]
        trans = []
        for j, (count, start) in enumerate(mult[:, i]):
            r = np.rint(vectors[start : start + count] - shift[j]).astype(int)
            assert np.allclose(vectors[start : start + count], r + shift[j], atol=1e-7)
            trans.append(r)
            for rr in r:
                block = second.setdefault(tuple(rr), np.zeros((6, 6)))
                block[3 * i : 3 * i + 3, 3 * sites[j] : 3 * sites[j] + 3] += p.fc2[
                    i, j
                ] / (12 * count)
        for j, k in zip(*np.where(np.any(p.fc3[i], axis=(2, 3, 4)))):
            # Ties in a shortest vector can require three-leg averaging.
            # All nonzero archive FC3 terms must have unique representatives.
            assert len(trans[j]) == len(trans[k]) == 1
            rj, rk = trans[j][0], trans[k][0]
            tensor = np.einsum(
                "ia,ijk->ajk", polarization[3 * i : 3 * i + 3], p.fc3[i, j, k]
            )
            tensor *= np.exp(-2j * np.pi * parent @ rk) / 12**1.5
            key = tuple(rj - rk)
            block = third.setdefault(
                key, np.zeros((polarization.shape[1], 6, 6), complex)
            )
            block[
                :, 3 * sites[j] : 3 * sites[j] + 3, 3 * sites[k] : 3 * sites[k] + 3
            ] += tensor
    return second, third


def transform(coeff, axis, offset, sign=1):
    # Contract three 1-D Fourier bases on a regular patch. No interpolation
    # of frequencies or eigenvectors between different patches is required.
    keys = np.array(list(coeff))
    low, high = keys.min(0), keys.max(0)
    shape = tuple(high - low + 1)
    tail = next(iter(coeff.values())).shape
    tensor = np.zeros(shape + tail, complex)
    tensor[tuple((keys - low).T)] = list(coeff.values())
    for d in range(3):
        r = np.arange(low[d], high[d] + 1)
        phase = np.exp(2j * np.pi * (axis[:, None] * sign + offset[d]) * r)
        tensor = np.tensordot(phase, tensor, axes=([1], [d]))
        tensor = np.moveaxis(tensor, 0, d)
    return tensor


def eigensystem(matrix):
    vals, vec = np.linalg.eigh((matrix + matrix.conj().swapaxes(-1, -2)) / 2)
    return np.sqrt(np.maximum(vals, 0)) * get_physical_units().DefaultToTHz, vec


def bose(f, temperature):
    if temperature == 0:
        return np.zeros_like(f)
    return 1 / np.expm1(np.clip(47.9924307 * f / temperature, 1e-9, 700))


def tetra_weights(energy, target, shell):
    """Accumulate vertex weights with piecewise-linear energy and mass lumping.

    Six equal tetrahedra per cube; integrate the delta-function DOS exactly
    for linear energy, average the slowly varying integrand at its vertices.
    """
    if target <= energy.min() or target >= energy.max():
        return 0.0
    n = energy.shape[0] - 1
    weights = np.zeros_like(energy)
    for order in permutations(range(3)):
        offsets = [np.zeros(3, int)]
        for d in order:
            next_offset = offsets[-1].copy()
            next_offset[d] += 1
            offsets.append(next_offset)
        slices = [tuple(slice(i, i + n) for i in off) for off in offsets]
        en = np.sort([energy[s] for s in slices], axis=0)
        a, b, c, d = en
        inv = lambda v: np.divide(1.0, v, out=np.zeros_like(v), where=v > 1e-14)
        span = inv(d - a)
        x = target
        # Normalized quadratic B-spline with knots at the vertex energies.
        l = (x - a) * inv(b - a)
        r = (d - x) * inv(d - c)
        w = np.where(
            (a < x) & (x < b),
            l * (x - a) * inv(c - a),
            np.where(
                (b <= x) & (x < c),
                ((x - a) * (c - x) * inv(c - a) + (d - x) * (x - b) * inv(d - b))
                * inv(c - b),
                np.where((c <= x) & (x < d), r * (d - x) * inv(d - b), 0.0),
            ),
        )
        w *= span * shell * (3 / (6 * 4))
        for s in slices:
            weights[s] += w
    return weights


def run(
    n,
    k,
    axis_name,
    model,
    temperatures=TEMPS,
    output_prefix="fine",
    thermal_patch=False,
):
    if n % 4:
        raise ValueError("nested cubes require n divisible by four")
    p = load(model)
    p.mesh_numbers = [4] * 3
    p.init_phph_interaction()
    units = (
        p.phph_interaction.unit_conversion_factor
        * 4**3
        * ImagSelfEnergy(p.phph_interaction).unit_conversion_factor
    )
    pc = p.primitive
    direction = np.array(list(map(int, axis_name)))
    a = (4 * pc.volume) ** (1 / 3)
    parent = pc.cell @ direction / a * k
    h = harmonic(p)
    q = h.run_qpoints([parent], with_group_velocities=True, with_eigenvectors=True)
    f0 = q.frequencies[0, :3]
    # Phonopy's eigenvectors include the basis-position phase.
    phase = np.repeat(np.exp(2j * np.pi * (pc.scaled_positions @ parent)), 3)
    pol = q.eigenvectors[0, :, :3] * phase[:, None]
    fc2, fc3 = coefficients(p, parent, pol)
    q0mat = transform(fc2, np.array([0.0]), parent)[0, 0, 0]
    residual = np.linalg.norm(
        q0mat @ pol - pol * (f0 / get_physical_units().DefaultToTHz) ** 2
    )
    assert residual < 1e-8, residual
    levels = max(1, int(np.ceil(np.log2(0.5 / max(abs(parent))))) - 1)
    if thermal_patch:
        thermal_k = min(t for t in temperatures if t > 0) / (47.99243 * 50)
        levels = max(levels, int(np.ceil(np.log2(0.5 / (4 * thermal_k)))))
    gamma = np.zeros((len(temperatures), 3))
    decay = np.zeros((3, 3, 3))
    iso = np.zeros(3)
    for level in range(levels + 1):
        radius = 0.5 * (0.5**level)
        axis = np.linspace(-radius, radius, n + 1)
        shell = np.ones((n,) * 3)
        if level < levels:
            shell[n // 4 : 3 * n // 4, n // 4 : 3 * n // 4, n // 4 : 3 * n // 4] = 0
        volume = (2 * radius / n) ** 3
        f1, u1 = eigensystem(transform(fc2, axis, np.zeros(3)))
        f2, u2 = eigensystem(transform(fc2, axis, -parent, sign=-1))
        grid = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), -1)
        f1[np.linalg.norm(grid, axis=-1) < 1e-10, :3] = 0
        f2[np.linalg.norm(grid + parent, axis=-1) < 1e-10, :3] = 0
        if level == 0:
            print("harmonic and vertex normalization", n, k, f0, residual, flush=True)
        cubic = transform(fc3, axis, np.zeros(3))
        modes = np.einsum("...ji,...ajk,...kl->...ail", u1, cubic, u2, optimize=True)
        strength = abs(modes) ** 2
        del modes, cubic
        pop1 = np.array([bose(f1, t) for t in temperatures])
        pop2 = np.array([bose(f2, t) for t in temperatures])
        for b, f in enumerate(f0):
            balance1 = pop1 - np.array([bose(f1 + f, t) for t in temperatures])
            balance2 = pop2 - np.array([bose(f2 + f, t) for t in temperatures])
            for j in range(6):
                # Tamura site overlap. Each basis contributes incoherently.
                overlap = 0.0
                for site in range(2):
                    sl = slice(3 * site, 3 * site + 3)
                    overlap += abs(u1[..., sl, j] @ pol[sl, b].conj()) ** 2
                iw = tetra_weights(f1[..., j], f, shell)
                iso[b] += (
                    np.sum(overlap * iw) * volume * np.pi / 4 * f * f * variance(C13)
                )
                for m in range(6):
                    wdec = (
                        tetra_weights(f1[..., j] + f2[..., m], f, shell)
                        if max(j, m) < 3
                        else 0
                    )
                    # Exchanging q1,q2 gives the other absorption term. Use both
                    # signs explicitly because the nested grids differ after a shift.
                    wpos = tetra_weights(f2[..., m] - f1[..., j], f, shell)
                    wneg = (
                        0
                        if thermal_patch
                        else tetra_weights(f1[..., j] - f2[..., m], f, shell)
                    )
                    ok = (f1[..., j] > 1e-4) & (f2[..., m] > 1e-4)
                    s = np.divide(
                        strength[..., b, j, m],
                        f * f1[..., j] * f2[..., m],
                        where=ok,
                        out=np.zeros_like(f1[..., j]),
                    ) * (units * volume)
                    # Exclude the translational Gamma modes in all legs.
                    nj, nm = pop1[..., j], pop2[..., m]
                    if max(j, m) < 3:
                        decay[b, j, m] += np.sum(s * wdec)
                    gamma[:, b] += np.sum(
                        s
                        * (
                            (1 + nj + nm) * wdec
                            + (2 if thermal_patch else 1) * balance1[..., j] * wpos
                            + balance2[..., m] * wneg
                        ),
                        axis=(1, 2, 3),
                    )
    data = {
        "model": model,
        "axis": axis_name,
        "k": k,
        "mesh_per_patch": n,
        "levels": levels + 1,
        "thermal_patch": thermal_patch,
        "temperatures_K": temperatures,
        "frequency_THz": rounded(f0),
        "speed_m_s": rounded(np.linalg.norm(q.group_velocities[0, :3], axis=1) * 100),
        "gamma3_THz": rounded(gamma),
        "decay_channels_THz": rounded(decay),
        "gamma_iso_nat_THz": rounded(iso),
    }
    Path("results").mkdir(exist_ok=True)
    Path(f"results/{output_prefix}-{model}-{axis_name}-{k:g}-{n}.json").write_text(
        json.dumps(data, separators=(",", ":")) + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=int)
    parser.add_argument(
        "k",
        type=float,
        help="Cartesian wavevector in units of 2 pi/a along the requested axis",
    )
    parser.add_argument("--axis", default="110", choices=["110", "100"])
    parser.add_argument("--model", default="dft")
    args = parser.parse_args()
    run(args.mesh, args.k, args.axis, args.model)
