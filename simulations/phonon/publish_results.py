"""Collect the numerical tables. The archive includes no bulk IFCs or trajectories."""

import hashlib
import json
from importlib.metadata import version
from pathlib import Path

import numpy as np
from lammps import lammps
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from forces import DIGEST, POTENTIAL, potential


def read(path):
    return json.loads(Path(path).read_text())


def save(path, obj):
    Path(path).write_text(
        json.dumps(obj, separators=(",", ":"), allow_nan=False) + "\n"
    )


def preparation(temp, seed):
    lmp = lammps(cmdargs=["-screen", "none", "-log", "none"])
    lmp.commands_string(f"""units metal
    atom_style atomic
    read_restart device-runs/ea-fork-{temp}-{seed}.restart
    pair_style tersoff
    pair_coeff * * {potential("ea")} C
    compute cc all coord/atom cutoff 1.9
    compute mean all reduce ave c_cc
    thermo_style custom step temp c_mean
    run 0""")
    atoms = lmp.get_natoms()
    coordination = lmp.numpy.extract_compute("cc", 1, 1)[:atoms].copy()
    xyz=lmp.numpy.extract_atom("x")[:atoms].copy()
    a=read("results/elastic.json")["ea"]["lattice_A"]
    lead=xyz[(xyz[:,0]>105*a)&(xyz[:,0]<150*a)]
    edges=cKDTree(lead).query_pairs(1.9,output_type="ndarray")
    graph=coo_matrix((np.ones(len(edges)),edges.T),shape=(len(lead),len(lead)))
    _,labels=connected_components(graph,directed=False)
    result = {
        "output_connected_component_sizes":sorted(np.bincount(labels).tolist(),reverse=True),
        "bath_K": temp,
        "seed": seed,
        "atoms": atoms,
        "launch_temperature_K": lmp.get_thermo("temp"),
        "under_four_neighbors": int(np.sum(coordination < 4)),
    }
    lmp.close()
    return result


if __name__ == "__main__":
    root = Path("results")
    out = Path("compact")
    out.mkdir(exist_ok=True)
    metadata = {
        "versions": {
            name: version(name)
            for name in (
                "phono3py",
                "phonopy",
                "symfc",
                "spglib",
                "ase",
                "lammps",
                "numpy",
                "scipy",
                "h5py",
            )
        },
        "archive_sha256": DIGEST,
        "empirical_files": {
            name: {
                "file": filename,
                "sha256": hashlib.sha256(potential(name).read_bytes()).hexdigest(),
            }
            for name, filename in POTENTIAL.items()
        },
        "elastic": read(root / "elastic.json"),
    }
    metadata["fork_preparation"] = [
        preparation(t, seed) for t in (1, 300) for seed in (29477, 73111)
    ]
    metadata["fork_preparation"].append(preparation(1, 52739))
    metadata["quenched_surface"] = read("device-runs/ea-fork-1-52739.preparation.json")
    kappa = {}
    uniform = []
    for m in ("dft", "ea", "t89"):
        kappa[m] = {}
        for n in [12, 24, 32] if m == "dft" else [12, 24]:
            data = read(root / f"{m}-{n}.json")
            if "kappa_W_mK" in data:
                kappa[m][str(n)] = data.pop("kappa_W_mK")
            uniform.append(data)
    for n in (8, 24, 32):
        kappa["dft"][str(n)] = read(root / f"kappa-dft-{n}.json")["kappa_W_mK"]
    metadata["kappa_300K_W_mK"] = kappa
    save(out / "materials.json", metadata)
    scan = read(root / "dft-32-scan.json")
    scan["axis_scan"] = True
    uniform.append(scan)
    fine = [
        read(p)
        for p in sorted(root.glob("fine-*.json"))
        if not p.name.endswith("-8.json")
    ]
    carrier = [read(p) for p in sorted(root.glob("carrier-*.json"))]
    save(
        out / "linewidths.json",
        {
            "convention": "gamma3_THz and gamma_iso_nat_THz are cyclic HWHM; tau_s = 1/(4*pi*1e12*gamma_total_THz)",
            "ordering": "frequency order within acoustic/optic triplets; longitudinal_weight is squared projection on propagation axis",
            "q": "Cartesian q = k * axis * 2*pi/a; extended-zone samples retained",
            "concentrations": [0, 1e-6, 0.011],
            "host_mass_u": 12,
            "delta_isotope_mass_u": 1.00335483507,
            "kinematics": read(root / "kinematics.json"),
            "uniform": uniform,
            "nested": fine,
            "matched_carriers": carrier,
        },
    )
    for name in ["switch", "chip"]:
        save(out / (name + ".json"), read(root / (name + ".json")))
    assert sum(p.stat().st_size for p in out.glob("*.json")) < 500000
