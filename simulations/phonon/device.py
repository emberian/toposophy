"""Time-domain scattering from a free-surface [100] diamond fork.

Run 'prepare' once per topology, bath and seed, then launch the paired pulses.
Lengths in the input deck are Angstrom, time is ps and forces are eV/Angstrom.
"""

import argparse
from pathlib import Path

import h5py
from lammps import lammps

from forces import potential

DRIVE_THz = 2.5
DT_PS = 0.001
CONTROL_PS = 2.20
SIGMA_PS = 0.25
END_PS = 5.8


def simulate(shape, temp, seed, control, signal, model, ledger=False):
    work = Path("device-runs")
    work.mkdir(exist_ok=True)
    prefix = work / f"{model}-{shape}-{temp}-{seed}"
    with h5py.File(model + ".h5") as data:
        a = data["cell"][0, 0]
    lmp = lammps(cmdargs=["-log", "none", "-screen", "none"])
    run = lmp.commands_string
    run("units metal\natom_style atomic\nboundary f f f\natom_modify map array")
    restart = str(prefix) + ".restart"
    if control is None:
        run(f"""lattice diamond {a}
        region box block -3 163 -4 10 -4 6
        create_box 1 box
        region wire block 0 159.99 0 5.99 0 1.49
        create_atoms 1 region wire
        mass 1 12""")
        if shape == "fork":
            run("""region slit block 84 INF 2.51 3.49 INF INF
            delete_atoms region slit""")
    else:
        run("read_restart " + restart)
    run(f"""pair_style tersoff
    pair_coeff * * {potential(model)} C
    neighbor 0.6 bin
    neigh_modify every 1 delay 0 check yes
    timestep {DT_PS}""")
    if control is None:
        lmp.file(str(Path(__file__).with_name("relax.lmp")))
        run(f"""velocity mobile create {temp} {seed} mom yes rot yes dist gaussian
            fix n mobile nve
            fix bath mobile langevin {temp} {temp} 0.1 {seed + 1} zero yes
            run 1500
            write_restart {restart}""")
        lmp.close()
        return

    # Restore the conventional-cell spacing for region coordinates.
    run(f"""lattice diamond {a}
    reset_timestep 0
    fix clamp ends setforce 0 0 0
    fix n mobile nve""")
    # Stepped Langevin damping increases towards both clamped ends.
    baths = {"input": [], "upper": [], "lower": []}
    for i, damp in enumerate([0.035, 0.07, 0.14, 0.28]):
        for side in [0, 1]:
            lo, hi = (
                (i * 4, (i + 1) * 4) if side == 0 else (160 - (i + 1) * 4, 160 - i * 4)
            )
            tag = f"b{i}{side}"
            if not ledger:
                run(f"""region {tag} block {lo - 0.02} {hi - 0.021} INF INF INF INF
                group {tag} region {tag}
                fix {tag} {tag} langevin {temp} {temp} {damp} {seed + 10 + 2 * i + side}""")
                continue
            sides = (
                [("input", "INF", "INF")]
                if side == 0
                else [("lower", "INF", "2.9999"), ("upper", "3", "INF")]
            )
            for rail, yl, yh in sides:
                group = tag + rail
                run(f"""region {group} block {lo - 0.02} {hi - 0.021} {yl} {yh} INF INF
                group {group} region {group}
                fix {group} {group} langevin {temp} {temp} {damp} {seed + 10 + 2 * i + side + 50 * (rail == "upper")} tally yes""")
                baths[rail].append("f_" + group)
    regions = {
        "s": (22, 23, -10, 20),
        "c": (94, 95, 3.5, 10),
        "i": (44, 45, -10, 20),
        "j": (48, 49, -10, 20),
        "hi": (106, 107, 3.50, 10),
        "lo": (106, 107, -10, 2.50),
        "hi2": (110, 111, 3.50, 10),
        "lo2": (110, 111, -10, 2.50),
        "neck1": (85, 86, 3.50, 10),
        "neck2": (90, 91, 3.50, 10),
    }
    for name, (x1, x2, y1, y2) in regions.items():
        run(
            f"region r{name} block {x1 - 0.13} {x2 - 0.13} {y1} {y2} INF INF\ngroup g{name} region r{name}"
        )
    for name, amp, t0 in [("s", signal, 0.95), ("c", control, CONTROL_PS)]:
        run(f"""variable force{name} equal {amp}*exp(-0.5*((time-{t0})/{SIGMA_PS})^2)*cos(2*PI*{DRIVE_THz}*(time-{t0}))
        fix drive{name} g{name} addforce v_force{name} 0.0 0.0""")
    fields = []
    for name in regions:
        for axis in "xyz":
            field = name + axis
            run(f"variable {field} equal vcm(g{name},{axis})")
            fields.append("v_" + field)
    for name in ("neck1", "neck2"):
        run(f"variable pos{name} equal xcm(g{name},x)")
        fields.append("v_pos" + name)
    path = f"{prefix}-s{signal:g}-c{control:g}"
    run(
        f"fix obs all ave/time 5 1 5 {' '.join(fields)} v_forces v_forcec file {path}.dat"
    )
    Path(path + ".counts").write_text(
        " ".join(
            str(
                int(lmp.get_natoms())
                if n == "all"
                else int(lmp.eval("count(g" + n + ")"))
            )
            for n in ["all", *regions]
        )
        + "\n"
    )
    # Energy beyond each fixed material cut, including all polarizations.
    # PE/atom apportions each many-body contribution among its participants.
    if ledger:
        run("compute atomPE all pe/atom\ncompute atomKE all ke/atom")
        balance = []
        for rail, region in [
            ("input", "INF 44 INF INF"),
            ("upper", "106 INF 3 INF"),
            ("lower", "106 INF INF 2.9999"),
        ]:
            run(f"""region cut{rail} block {region} INF INF
            group cut{rail} region cut{rail}
            compute en{rail} cut{rail} reduce sum c_atomPE c_atomKE
            variable bath{rail} equal {"+".join(baths[rail])}""")
            balance.extend([f"c_en{rail}[1]", f"c_en{rail}[2]", f"v_bath{rail}"])
        run(
            f"fix ledger all ave/time 10 1 10 {' '.join(balance)} file {path}.energy format ' %.15g'"
        )
    run(f"run {round(END_PS / DT_PS)}")
    if seed == 52739:
        lmp.command(f"write_dump all custom {path}.final id x y z modify sort id")
    lmp.close()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("shape", choices=["fork", "straight"])
    cli.add_argument("temp", type=int)
    cli.add_argument("seed", type=int)
    cli.add_argument("--control", type=float)
    cli.add_argument("--signal", type=float, default=0.04)
    cli.add_argument("--model", default="ea")
    cli.add_argument("--ledger", action="store_true")
    args = cli.parse_args()
    simulate(
        args.shape,
        args.temp,
        args.seed,
        args.control,
        args.signal,
        args.model,
        args.ledger,
    )
