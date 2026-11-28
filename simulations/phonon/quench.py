"""Prepare a symmetry-broken, surface-relaxed cold fork from a warm configuration."""

import json
from pathlib import Path

from lammps import lammps

from forces import potential

SEED = 52739

if __name__ == "__main__":
    base = Path("device-runs") / f"ea-fork-1-{SEED}"
    lmp = lammps(cmdargs=["-screen", "none", "-log", str(base) + ".relax.log"])
    lmp.commands_string(f"""units metal
    atom_style atomic
    read_restart device-runs/ea-fork-300-29477.restart
    pair_style tersoff
    pair_coeff * * {potential("ea")} C
    neighbor 0.6 bin
    neigh_modify delay 0 every 1 check yes
    velocity all set 0 0 0
    fix clamp ends setforce 0 0 0
    timestep 0.001
    min_style fire
    min_modify norm max
    thermo 500
    thermo_style custom step temp pe fmax
    minimize 0.0 0.00001 20000 40000""")
    max_force = lmp.get_thermo("fmax")
    print("relaxed max force eV/A", max_force, flush=True)
    lmp.commands_string(f"""velocity mobile create 1 {SEED} mom yes rot yes dist gaussian
    fix n mobile nve
    fix bath mobile langevin 1 1 0.1 {SEED + 1} zero yes
    run 1500
    unfix bath
    velocity mobile scale 1.0
    run 0
    write_restart {base}.restart""")
    Path(str(base) + ".preparation.json").write_text(
        json.dumps(
            {
                "max_force_eV_A": max_force,
                "launch_temperature_K": lmp.get_thermo("temp"),
                "mobile_temperature_K": 1.0,
            }
        )
        + "\n"
    )
    lmp.close()
