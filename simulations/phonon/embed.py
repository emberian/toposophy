"""Embed the primary DFT grid and the measured pump trials in the Rust library."""

import argparse
import json
from pathlib import Path


def num(v):
    literal = f"{v:.10g}"
    return literal if any(s in literal for s in (".", "e")) else literal + ".0"


def export(results, dest):
    bundle = json.loads((results / "linewidths.json").read_text())
    uniform = next(row for row in bundle["uniform"] if row.get("axis_scan"))
    points = {}
    for p in uniform["points"]:
        if p["k"] <= {"100": 1, "110": 0.75, "111": 0.5}[p["axis"]]:
            points[p["axis"], p["k"]] = p
    for point in bundle["nested"] + bundle["matched_carriers"]:
        if point["mesh_per_patch"] != 32:
            continue
        if 0.1 in point["temperatures_K"]:
            skip = point["temperatures_K"].index(0.1)
            point["gamma3_THz"].pop(skip)
        key = point["axis"], point["k"]
        # Prefer refined acoustic rates at a duplicated q and retain optics.
        if key not in points:
            points[key] = point
            continue
        row = points[key]
        for name in ("frequency_THz", "speed_m_s", "gamma_iso_nat_THz"):
            row[name][:3] = point[name]
        for i, g in enumerate(point["gamma3_THz"]):
            row["gamma3_THz"][i][:3] = g

    lines = ["#[rustfmt::skip]", "pub static MODES: &[Mode] = &["]
    for (axis, k), p in sorted(points.items()):
        names = ["Ta1", "Ta2", "La"]
        if len(p["frequency_THz"]) > 3:
            weights = p["longitudinal_weight"][3:]
            lo = max(range(3), key=weights.__getitem__)
            ti = iter(["To1", "To2"])
            names.extend("Lo" if i == lo else next(ti) for i in range(3))
        for b, name in enumerate(names):
            gamma = [row[b] for row in p["gamma3_THz"]]
            unresolved = gamma[0] < max(p["gamma3_THz"][0][2] * 1e-8, 1e-30)
            args = [
                f"[{', '.join(axis)}]",
                num(k),
                "Branch::" + name,
                num(p["frequency_THz"][b]),
                num(p["speed_m_s"][b]),
                "[" + ", ".join(map(num, gamma)) + "]",
                num(p["gamma_iso_nat_THz"][b]),
                str(unresolved).lower(),
            ]
            lines.append("    mode(" + ", ".join(args) + "),")
    lines.extend(
        ["];", "", "#[rustfmt::skip]", "pub static DRIVE_TRIALS: &[DriveTrial] = &["]
    )
    for exp in json.loads((results / "switch.json").read_text()):
        for r in exp["trials"]:
            if not r["control_eV_A"]:
                continue
            window = r["routing_window"]
            latency = (
                "None"
                if window is None
                else "Some(Qty::new("
                + num(window["latency_from_control_center_ps"] * 1e-12)
                + ", Dim::SECOND))"
            )
            phases = ", ".join(map(num, r["phase_shift_rad"]))
            lines.append(
                "    DriveTrial { "
                + ", ".join(
                    [
                        f"temperature: Qty::new({num(exp['temperature_K'])}, Dim::KELVIN)",
                        f"seed: {exp['seed']}",
                        f"carrier: Qty::new({num(exp['carrier_THz'] * 1e12)}, HZ)",
                        f"control_work: Qty::new({num(r['coherent_control_work_J'])}, Dim::ENERGY)",
                        f"work_envelope_fwhm: Qty::new({num(r['pulse_energy_fwhm_ps'] * 1e-12)}, Dim::SECOND)",
                        f"pump_force_per_atom: Qty::new({num(r['control_eV_A'] * 1.602176634e-9)}, Dim::int(1,1,-2,0,0,0))",
                        "port_power_gain_db: ["
                        + ", ".join(map(num, r["port_gain_dB"]))
                        + "]",
                        f"threshold_latency: {latency}",
                        f"routing_change_db: {num(r['routing_change_dB'])}",
                        f"port_phase_changes_rad: [{phases}]",
                    ]
                )
                + " },"
            )
    lines.extend(
        ["];", "", "#[rustfmt::skip]", "pub static FORKS: &[ForkResponse] = &["]
    )
    for e in json.loads((results / "switch.json").read_text()):
        off = e["trials"][0]
        even = e["even_second_harmonic_dBc"]
        harmonic = (
            "None" if even is None else "Some([" + ", ".join(map(num, even)) + "])"
        )
        lines.append(
            "    ForkResponse { "
            + ", ".join(
                [
                    f"temperature: Qty::new({num(e['temperature_K'])}, Dim::KELVIN)",
                    f"seed: {e['seed']}",
                    f"incident_phase_speed: Qty::new({num(e['phase_velocity_m_s'][0])}, Dim::VELOCITY)",
                    f"reflected_power_fraction: {num(e['input_return_power'])}",
                    "transmitted_power_fractions: ["
                    + ", ".join(map(num, e["linear_port_power"]))
                    + "]",
                    f"upper_minus_lower_phase_rad: {num(off['upper_minus_lower_phase_rad'])}",
                    f"upper_to_lower_amplitude: {num(off['upper_to_lower_amplitude'])}",
                    f"even_harmonic_dbc: {harmonic}",
                ]
            )
            + " },"
        )
    lines.append("];")
    lines.extend(["", "#[rustfmt::skip]", "pub static PHASE_SPACE: &[DecayPhaseSpace] = &["])
    for sample in bundle["kinematics"]:
        if sample["mesh_per_patch"]!=32 or not sample["onsite_sum_rule"]:
            continue
        densities=[sum(map(sum,pairs))*1e-12 for pairs in sample["two_phonon_DOS_per_THz"]]
        excess=[v*1e12 for v in sample["collinear_equal_daughter_excess_THz"]]
        lines.append("    DecayPhaseSpace { k: "+num(sample["k"])+", densities: ["+
            ", ".join("Qty::new("+num(v)+", Dim::SECOND)" for v in densities)+"], equal_daughter_excess: ["+
            ", ".join("Qty::new("+num(v)+", HZ)" for v in excess)+"] },")
    lines.append("];")
    begin = "// BEGIN MEASURED TABLES\n"
    end = "// END MEASURED TABLES"
    src = dest.read_text()
    dest.write_text(
        src.split(begin)[0] + begin + "\n".join(lines) + "\n" + end + src.split(end)[1]
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("rust_module", type=Path)
    a = p.parse_args()
    export(a.results, a.rust_module)
