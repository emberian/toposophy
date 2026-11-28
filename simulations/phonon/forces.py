"""Prepare compact diamond FC tensors. Large arrays stay in the run directory."""

import argparse
import hashlib
import tarfile
from pathlib import Path
from urllib.request import urlretrieve

import h5py
import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.calculators.lammpslib import LAMMPSlib
from lammps import __file__ as lammps_module
from phono3py import Phono3py
from phonopy.interface.vasp import read_vasp
from phonopy.structure.atoms import PhonopyAtoms
from scipy.optimize import minimize_scalar

ARCHIVE = "https://almabte.bitbucket.io/database/C_diamond.tar.xz"
DIGEST = "7add072c86e9aa12c42fe94a36afc6c5ce19baf02384fbb1cde1d7595bc76629"
POTENTIAL = {"ea": "SiC_Erhart-Albe.tersoff", "t89": "SiC_1989.tersoff"}


def potential(name):
    return Path(lammps_module).parent / "share/lammps/potentials" / POTENTIAL[name]


def write(model, p, bulk_modulus=None):
    with h5py.File(model + ".h5", "w") as out:
        out["cell"] = p.unitcell.cell
        out["positions"] = p.unitcell.scaled_positions
        out["supercell"] = p.supercell_matrix
        out["primitive"] = p.primitive_matrix
        out.create_dataset("fc2", data=p.fc2, compression="gzip")
        out.create_dataset("fc3", data=p.fc3, compression="gzip")
        if bulk_modulus is not None:
            out.attrs["bulk_gpa"] = bulk_modulus


def load(model):
    with h5py.File(model + ".h5") as f:
        pos = f["positions"][:]
        cell = PhonopyAtoms(
            cell=f["cell"][:],
            scaled_positions=pos,
            symbols=["C"] * len(pos),
            masses=[12.0] * len(pos),
        )
        p = Phono3py(cell, f["supercell"][:], primitive_matrix=f["primitive"][:])
        p.fc2, p.fc3 = f["fc2"][:], f["fc3"][:]
        p.fc3_nonzero_indices = np.any(p.fc3 != 0, axis=(3, 4, 5)).astype("byte")
    return p


def archive_forces():
    archive = Path("C_diamond.tar.xz")
    if not archive.exists():
        urlretrieve(ARCHIVE, archive)
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == DIGEST
    with tarfile.open(archive) as tar:
        tar.extractall(filter="data")
    base = Path("C_diamond")
    cell = read_vasp(base / "POSCAR")
    # The archive IFCs index the four nearest neighbours of site 1 using
    # (0,0,0), (-a/2,-a/2,0), (-a/2,0,-a/2), (0,-a/2,-a/2).
    # Their shared basis site is (+a/4,+a/4,+a/4), one lattice vector
    # from the POSCAR representative. Keep the archive's site ordering.
    pos = cell.scaled_positions.copy()
    pos[1, 1] += 1
    cell.scaled_positions = pos
    cell.masses = [12, 12]
    p = Phono3py(cell, [6] * 3, primitive_matrix=np.eye(3))
    n = len(p.supercell)
    # Standard FORCE_CONSTANTS file, site major, x fastest.
    with (base / "FORCE_CONSTANTS").open() as f:
        assert int(next(f)) == n
        fc = np.fromstring(f.read(), sep=" ").reshape(n, n, 11)
    assert np.array_equal(fc[:, :, 1], np.tile(np.arange(1, n + 1), (n, 1)))
    p.fc2 = fc[p.primitive.p2s_map, :, 2:].reshape(2, n, 3, 3).copy()
    for site in range(2):
        strong = np.where(np.linalg.norm(p.fc2[site], axis=(1, 2)) > 8)[0]
        delta = (
            p.supercell.scaled_positions[strong]
            - p.supercell.scaled_positions[p.primitive.p2s_map[site]]
        )
        radii = np.linalg.norm((delta - np.rint(delta)) @ p.supercell.cell, axis=1)
        assert np.allclose(sorted(radii), [0] + [1.52953] * 4, atol=0.002)
    with (base / "FORCE_CONSTANTS_3RD").open() as f:
        count = int(next(f))
        entries = np.fromstring(f.read(), sep=" ").reshape(count, 118)
    fc3 = np.zeros((2, n, n, 3, 3, 3))
    inserted = set()
    inverse = np.linalg.inv(cell.cell)
    for row in entries:
        i, j, k = row[7:10].astype(int) - 1
        frac = row[1:7].reshape(2, 3) * 10 @ inverse  # archive uses nm
        assert np.allclose(frac, np.rint(frac), atol=1e-7)
        jj, kk = (np.rint(frac).astype(int) % 6) @ [1, 6, 36] + np.array([j, k]) * 216
        key = (i, jj, kk)
        assert key not in inserted
        inserted.add(key)
        tensor = row[10:].reshape(27, 4)
        assert np.array_equal(
            tensor[:, :3].astype(int) - 1, np.indices((3, 3, 3)).reshape(3, -1).T
        )
        fc3[key] = tensor[:, 3].reshape(3, 3, 3)
    assert np.max(abs(fc3 - fc3.transpose(0, 2, 1, 3, 5, 4))) < 1e-7
    p.fc3 = fc3
    write("dft", p)


def empirical(name):
    calc = LAMMPSlib(
        lmpcmds=["pair_style tersoff", f"pair_coeff * * {potential(name)} C"],
        atom_types={"C": 1},
        keep_alive=True,
    )

    def energy(a):
        atoms = bulk("C", "diamond", a=a, cubic=True)
        atoms.calc = calc
        return atoms.get_potential_energy()

    a = minimize_scalar(
        energy, bounds=(3.45, 3.68), method="bounded", options={"xatol": 1e-10}
    ).x
    da = 0.001
    k = (
        (energy(a + da) - 2 * energy(a) + energy(a - da))
        / da**2
        / (9 * a)
        * 160.2176634
    )
    atoms = bulk("C", "diamond", a=a, cubic=True)
    unit = PhonopyAtoms(
        cell=atoms.cell,
        scaled_positions=atoms.get_scaled_positions(),
        symbols=atoms.get_chemical_symbols(),
        masses=[12] * len(atoms),
    )
    p = Phono3py(unit, [2] * 3, primitive_matrix="F")
    p.generate_displacements(distance=0.01, is_plusminus=True)
    forces = []
    for s in p.supercells_with_displacements:
        atoms = Atoms("C" + str(len(s)), positions=s.positions, cell=s.cell, pbc=True)
        atoms.calc = calc
        forces.append(atoms.get_forces())
    p.forces = np.array(forces)
    p.produce_fc2(fc_calculator="traditional", symmetrize_fc2=True)
    p.produce_fc3(fc_calculator="traditional", symmetrize_fc3r=True)
    write(name, p, k)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["dft", *POTENTIAL])
    model = parser.parse_args().model
    archive_forces() if model == "dft" else empirical(model)
