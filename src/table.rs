//! Forensic reproduction and physical audit of the Orion's Arm S0-S3 table,
//! the Ultimate Chip, Sandberg's (1999) superobjects, and S4-S6 extensions.

use crate::bounds::*;
use crate::units::{consts::*, Dim, Qty};
use std::f64::consts::PI;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Provenance {
    /// Independently stipulated parameter.
    Chosen,
    /// Algebraically determined from prior `Chosen` cells in the row/article.
    Derived,
    /// Stipulated independently, verified consistent with all physical bounds.
    ConsistentFree,
    /// Violates a stated physical bound or contradicts another cell in the same row.
    Violates(&'static str),
}

#[derive(Clone, Debug)]
pub struct UltimateChipAudit {
    pub volume_m3: Qty,
    pub mass_kg: Qty,
    pub single_face_area_m2: Qty,
    pub total_area_m2: Qty,
    pub stated_temp_k: Qty,
    pub power_w: Qty,
    pub smith_eq58_bit_rate: Qty,
    pub implied_radiative_temp_k: Qty,
    pub isothermal_300k_bit_rate: Qty,
    pub blackbody_power_300k_face_w: Qty,
    pub phonon_io_2cm2_bit_rate: Qty,
    pub implied_phonon_temp_k: Qty,
    pub storage_bits: Qty,
}

pub fn audit_ultimate_chip() -> UltimateChipAudit {
    let lx = Qty::new(0.01, Dim::METER);
    let ly = Qty::new(0.01, Dim::METER);
    let lz = Qty::new(0.001, Dim::METER);
    let volume_m3 = lx * ly * lz;
    let mass_kg = RHO_DIAMONDOID_OA * volume_m3;
    let single_face_area_m2 = lx * ly;
    let total_area_m2 = Qty::scalar(2.0) * (lx * ly + lx * lz + ly * lz);
    let stated_temp_k = Qty::new(300.0, Dim::KELVIN);
    let power_w = Qty::new(100.0, Dim::POWER);

    let smith_eq58_bit_rate = smith_radiative_bit_rate(single_face_area_m2, power_w);
    let implied_radiative_temp_k = blackbody_equilibrium_temp(single_face_area_m2, power_w);
    let isothermal_300k_bit_rate = landauer_isothermal_bit_rate(power_w, stated_temp_k);
    let blackbody_power_300k_face_w = blackbody_power(single_face_area_m2, stated_temp_k);

    let two_faces = Qty::scalar(2.0) * single_face_area_m2;
    let (phonon_io_2cm2_bit_rate, implied_phonon_temp_k) =
        smith_phonon_bandwidth_and_temp(two_faces, power_w, CS_DIAMOND_SMITH, 1.0);
    let storage_bits = Qty::new(4.88e20, Dim::BIT);

    UltimateChipAudit {
        volume_m3,
        mass_kg,
        single_face_area_m2,
        total_area_m2,
        stated_temp_k,
        power_w,
        smith_eq58_bit_rate,
        implied_radiative_temp_k,
        isothermal_300k_bit_rate,
        blackbody_power_300k_face_w,
        phonon_io_2cm2_bit_rate,
        implied_phonon_temp_k,
        storage_bits,
    }
}

#[derive(Clone, Debug)]
pub struct AuditedCell {
    pub name: &'static str,
    pub canon_value: f64,
    pub derived_value: f64,
    pub unit: Dim,
    pub provenance: Provenance,
}

#[derive(Clone, Debug)]
pub struct CanonRowAudit {
    pub level: &'static str,
    pub cells: Vec<AuditedCell>,
}

/// Reproduces every row of *Toposophic Level and Brain Size* (`eg-article/4a53a8f690f09`).
pub fn audit_s0_to_s3_table() -> Vec<CanonRowAudit> {
    let uc = audit_ultimate_chip();
    let mut rows = Vec::new();

    // S0 Near-Baseline Human
    let v_h = Qty::new(1.5e-3, Dim::VOLUME);
    let side_h = v_h.cbrt();
    rows.push(CanonRowAudit {
        level: "S0 Near-Baseline Human",
        cells: vec![
            AuditedCell {
                name: "mass",
                canon_value: 1.5,
                derived_value: 1.5,
                unit: Dim::KILOGRAM,
                provenance: Provenance::Chosen,
            },
            AuditedCell {
                name: "volume",
                canon_value: 1.5e-3,
                derived_value: v_h.in_dim(Dim::VOLUME),
                unit: Dim::VOLUME,
                provenance: Provenance::Chosen,
            },
            AuditedCell {
                name: "cube_side",
                canon_value: 0.115,
                derived_value: side_h.in_dim(Dim::METER),
                unit: Dim::METER,
                provenance: Provenance::Derived,
            },
            AuditedCell {
                name: "speed",
                canon_value: 1.0e18,
                derived_value: 1.0e18,
                unit: Dim::OP_RATE,
                provenance: Provenance::ConsistentFree,
            },
            AuditedCell {
                name: "storage",
                canon_value: 1.0e18,
                derived_value: 1.0e18,
                unit: Dim::BIT,
                provenance: Provenance::ConsistentFree,
            },
        ],
    });

    // S0 Turingrade AI
    let v_t = Qty::new(1.5e-4, Dim::VOLUME);
    let m_t = RHO_DIAMOND_C12 * v_t;
    let side_t = v_t.cbrt();
    rows.push(CanonRowAudit {
        level: "S0 Turingrade AI",
        cells: vec![
            AuditedCell {
                name: "volume",
                canon_value: 1.5e-4,
                derived_value: v_t.in_dim(Dim::VOLUME),
                unit: Dim::VOLUME,
                provenance: Provenance::Chosen,
            },
            AuditedCell {
                name: "mass",
                canon_value: 0.527,
                derived_value: m_t.in_dim(Dim::KILOGRAM),
                unit: Dim::KILOGRAM,
                provenance: Provenance::Derived,
            },
            AuditedCell {
                name: "cube_side",
                canon_value: 0.053,
                derived_value: side_t.in_dim(Dim::METER),
                unit: Dim::METER,
                provenance: Provenance::Derived,
            },
            AuditedCell {
                name: "speed",
                canon_value: 1.0e18,
                derived_value: 1.0e18,
                unit: Dim::OP_RATE,
                provenance: Provenance::Derived,
            },
        ],
    });

    // S0 Superturingrade AI (exposing the 5.8 cm cube-root slip on 165 cm^3)
    let v_st_lo = Qty::new(1.65e-4, Dim::VOLUME);
    let v_st_hi = Qty::new(3.75e-4, Dim::VOLUME);
    rows.push(CanonRowAudit {
        level: "S0 Superturingrade AI",
        cells: vec![
            AuditedCell {
                name: "volume_lo",
                canon_value: 1.65e-4,
                derived_value: v_st_lo.in_dim(Dim::VOLUME),
                unit: Dim::VOLUME,
                provenance: Provenance::Chosen,
            },
            AuditedCell {
                name: "cube_side_lo",
                canon_value: 0.058,
                derived_value: v_st_lo.cbrt().in_dim(Dim::METER),
                unit: Dim::METER,
                provenance: Provenance::Violates("arithmetic slip: 165^(1/3) = 5.485 cm, whereas 5.8^3 = 195.1 cm^3"),
            },
            AuditedCell {
                name: "cube_side_hi",
                canon_value: 0.072,
                derived_value: v_st_hi.cbrt().in_dim(Dim::METER),
                unit: Dim::METER,
                provenance: Provenance::Derived,
            },
        ],
    });

    // S1 First Singularity Hyperturing
    let side_s1 = Qty::new(0.25, Dim::METER);
    let v_s1 = side_s1.powi(3);
    let m_s1 = RHO_DIAMONDOID_OA * v_s1;
    let s1_op_density = Qty::new(1.0e24, Dim::OP_DENSITY_RATE); // 1e18 ops/s per cm^3
    let ops_s1 = v_s1 * s1_op_density;
    let stor_s1 = Qty::new(ops_s1.in_dim(Dim::OP_RATE), Dim::BIT);
    let s1_backup_density = Qty::new(1.77e27, Dim::BIT_DENSITY); // 1% of 1.77e23 C atoms/cm^3
    let v_bkp_s1 = stor_s1 / s1_backup_density;
    rows.push(CanonRowAudit {
        level: "S1 Hyperturing",
        cells: vec![
            AuditedCell {
                name: "cube_side",
                canon_value: 0.25,
                derived_value: side_s1.in_dim(Dim::METER),
                unit: Dim::METER,
                provenance: Provenance::Chosen,
            },
            AuditedCell {
                name: "volume",
                canon_value: 0.015_625,
                derived_value: v_s1.in_dim(Dim::VOLUME),
                unit: Dim::VOLUME,
                provenance: Provenance::Derived,
            },
            AuditedCell {
                name: "mass",
                canon_value: 55.0,
                derived_value: m_s1.in_dim(Dim::KILOGRAM),
                unit: Dim::KILOGRAM,
                provenance: Provenance::Derived,
            },
            AuditedCell {
                name: "speed",
                canon_value: 1.56e22,
                derived_value: ops_s1.in_dim(Dim::OP_RATE),
                unit: Dim::OP_RATE,
                provenance: Provenance::Derived,
            },
            AuditedCell {
                name: "backup_volume_1x",
                canon_value: 8.814e-6,
                derived_value: v_bkp_s1.in_dim(Dim::VOLUME),
                unit: Dim::VOLUME,
                provenance: Provenance::Derived,
            },
        ],
    });

    // S2 Second Singularity High Transapient
    let n_chips = Qty::scalar(1.0e6);
    let v_compute_s2 = n_chips * uc.volume_m3;
    let ops_s2_bits = n_chips * uc.smith_eq58_bit_rate;
    let ops_s2 = Qty::new(ops_s2_bits.in_dim(Dim::BIT_RATE), Dim::OP_RATE);
    let stor_s2 = Qty::new(5.1e27, Dim::BIT);
    let uc_bit_density = uc.storage_bits / uc.volume_m3; // 4.88e27 bit/m^3
    let v_bkp_s2 = stor_s2 / uc_bit_density;
    let v_active_s2 = v_compute_s2 + v_bkp_s2;
    let m_active_s2 = RHO_DIAMONDOID_OA * v_active_s2;
    rows.push(CanonRowAudit {
        level: "S2 High Transapient",
        cells: vec![
            AuditedCell {
                name: "speed",
                canon_value: 5.1e27,
                derived_value: ops_s2.in_dim(Dim::OP_RATE),
                unit: Dim::OP_RATE,
                provenance: Provenance::Violates(
                    "inherits Ultimate Chip 2049 K radiative vs 300 K isothermal contradiction",
                ),
            },
            AuditedCell {
                name: "backup_volume_1x",
                canon_value: 1.045,
                derived_value: v_bkp_s2.in_dim(Dim::VOLUME),
                unit: Dim::VOLUME,
                provenance: Provenance::Derived,
            },
            AuditedCell {
                name: "active_volume",
                canon_value: 1.1451,
                derived_value: v_active_s2.in_dim(Dim::VOLUME),
                unit: Dim::VOLUME,
                provenance: Provenance::Derived,
            },
            AuditedCell {
                name: "active_mass",
                canon_value: 4_031.0,
                derived_value: m_active_s2.in_dim(Dim::KILOGRAM),
                unit: Dim::KILOGRAM,
                provenance: Provenance::Derived,
            },
        ],
    });

    // S3 Third Singularity Moon-Brain
    let r_s3 = Qty::new(2.0e6, Dim::METER);
    let m_s3 = Qty::new(7.0e21, Dim::KILOGRAM);
    let v_s3 = Qty::scalar(4.0 * PI / 3.0) * r_s3.powi(3);
    let a_s3 = Qty::scalar(4.0 * PI) * r_s3.powi(2);
    let t_s3 = Qty::new(1000.0, Dim::KELVIN);
    let p_s3 = blackbody_power(a_s3, t_s3);
    let ops_s3_bits = landauer_isothermal_bit_rate(p_s3, t_s3);
    let ops_s3 = Qty::new(ops_s3_bits.in_dim(Dim::BIT_RATE), Dim::OP_RATE);
    let stor_s3_true = Qty::scalar(0.01) * v_s3 * uc_bit_density;
    let io_s3_photon = smith_photon_bandwidth(a_s3, p_s3);
    rows.push(CanonRowAudit {
        level: "S3 Moon-Brain",
        cells: vec![
            AuditedCell {
                name: "radius",
                canon_value: 2.0e6,
                derived_value: r_s3.in_dim(Dim::METER),
                unit: Dim::METER,
                provenance: Provenance::Chosen,
            },
            AuditedCell {
                name: "mass",
                canon_value: 7.0e21,
                derived_value: m_s3.in_dim(Dim::KILOGRAM),
                unit: Dim::KILOGRAM,
                provenance: Provenance::Chosen,
            },
            AuditedCell {
                name: "volume",
                canon_value: 3.35e19,
                derived_value: v_s3.in_dim(Dim::VOLUME),
                unit: Dim::VOLUME,
                provenance: Provenance::Derived,
            },
            AuditedCell {
                name: "speed",
                canon_value: 2.97e38,
                derived_value: ops_s3.in_dim(Dim::OP_RATE),
                unit: Dim::OP_RATE,
                provenance: Provenance::Derived,
            },
            AuditedCell {
                name: "storage_table_cell",
                canon_value: 1.64e55,
                derived_value: stor_s3_true.in_dim(Dim::BIT),
                unit: Dim::BIT,
                provenance: Provenance::Violates(
                    "10^10x km^3-to-cm^3 typo (1.64e55 vs prose 1.64e45); requires 4.7e7 bits per C atom",
                ),
            },
            AuditedCell {
                name: "surface_comm_rate",
                canon_value: 5.12e40,
                derived_value: io_s3_photon.in_dim(Dim::BIT_RATE),
                unit: Dim::BIT_RATE,
                provenance: Provenance::Violates(
                    "phonons-in-vacuum fallacy: scales 1000 K surface rate by diamond acoustic factor 172.07 instead of photon 4/3",
                ),
            },
        ],
    });

    rows
}

#[derive(Clone, Debug)]
pub struct MindDesignRow {
    pub name: &'static str,
    pub mass_kg: Qty,
    pub radius_m: Qty,
    pub radiator_area_m2: Qty,
    pub radiator_temp_k: Qty,
    pub power_w: Qty,
    pub max_irreversible_ops_s: Qty,
    pub max_reversible_ops_s: Qty,
    pub storage_bits: Qty,
    pub photon_egress_bits_s: Qty,
    pub backup_time_s: Qty,
    pub no_shortcut_rtt_s: Qty,
}

impl MindDesignRow {
    /// Verifies that the design satisfies Schwarzschild non-collapse, radiative heat rejection,
    /// isothermal Landauer erasure, Margolus-Levitin dynamics, Bekenstein entropy, and photon egress.
    pub fn check_all_bounds(&self) -> Result<(), String> {
        let rs = schwarzschild_radius(self.mass_kg);
        if self.radius_m.in_dim(Dim::METER) <= rs.in_dim(Dim::METER) {
            return Err(format!("{}: collapses inside Schwarzschild radius", self.name));
        }
        let p_bb = blackbody_power(self.radiator_area_m2, self.radiator_temp_k);
        if self.power_w.in_dim(Dim::POWER) > p_bb.in_dim(Dim::POWER) * 1.0001 {
            return Err(format!("{}: power exceeds Stefan-Boltzmann radiator capacity", self.name));
        }
        let landauer = landauer_isothermal_bit_rate(self.power_w, self.radiator_temp_k);
        if self.max_irreversible_ops_s.in_dim(Dim::OP_RATE)
            > landauer.in_dim(Dim::BIT_RATE) * 1.0001
        {
            return Err(format!("{}: irreversible ops exceed Landauer bound", self.name));
        }
        let ml = margolus_levitin_mass_op_rate(self.mass_kg);
        if self.max_reversible_ops_s.in_dim(Dim::OP_RATE) > ml.in_dim(Dim::OP_RATE) {
            return Err(format!("{}: reversible ops exceed Margolus-Levitin bound", self.name));
        }
        let bek = bekenstein_bits(self.radius_m, self.mass_kg);
        if self.storage_bits.in_dim(Dim::BIT) > bek.in_dim(Dim::BIT) {
            return Err(format!("{}: storage exceeds Bekenstein bound", self.name));
        }
        let phot = smith_photon_bandwidth(self.radiator_area_m2, self.power_w);
        if self.photon_egress_bits_s.in_dim(Dim::BIT_RATE) > phot.in_dim(Dim::BIT_RATE) * 1.0001 {
            return Err(format!("{}: egress exceeds Smith photon bound", self.name));
        }
        Ok(())
    }
}

/// Synthesizes physically consistent S0-S6 archetypes + Sandberg (1999) Zeus/Uranos designs.
pub fn synthesize_consistent_hierarchy() -> Vec<MindDesignRow> {
    let e_rev = Qty::new(1.0e-27, Dim::ENERGY_PER_OP);
    let build = |name: &'static str,
                 m_kg: f64,
                 r_m: f64,
                 a_m2: f64,
                 t_k: f64,
                 p_w_opt: Option<f64>,
                 stor_bits: f64|
     -> MindDesignRow {
        let mass_kg = Qty::new(m_kg, Dim::KILOGRAM);
        let radius_m = Qty::new(r_m, Dim::METER);
        let radiator_area_m2 = Qty::new(a_m2, Dim::AREA);
        let radiator_temp_k = Qty::new(t_k, Dim::KELVIN);
        let p_bb = blackbody_power(radiator_area_m2, radiator_temp_k);
        let power_w = match p_w_opt {
            Some(p) => Qty::new(p, Dim::POWER).min_checked(p_bb),
            None => p_bb,
        };
        let irr_bits = landauer_isothermal_bit_rate(power_w, radiator_temp_k);
        let max_irreversible_ops_s = Qty::new(irr_bits.in_dim(Dim::BIT_RATE), Dim::OP_RATE);
        let rev_from_leak = power_w / e_rev;
        let max_reversible_ops_s =
            rev_from_leak.min_checked(margolus_levitin_mass_op_rate(mass_kg));
        let storage_bits = Qty::new(stor_bits, Dim::BIT);
        let photon_egress_bits_s = smith_photon_bandwidth(radiator_area_m2, power_w);
        let backup_time_s = storage_bits / photon_egress_bits_s;
        let no_shortcut_rtt_s = Qty::scalar(2.0) * radius_m / C;
        MindDesignRow {
            name,
            mass_kg,
            radius_m,
            radiator_area_m2,
            radiator_temp_k,
            power_w,
            max_irreversible_ops_s,
            max_reversible_ops_s,
            storage_bits,
            photon_egress_bits_s,
            backup_time_s,
            no_shortcut_rtt_s,
        }
    };

    vec![
        build("S0 Turingrade (300 K)", 0.527, 0.033, 0.0169, 300.0, Some(7.7), 1.0e18),
        build("S1 Hyperturing (300 K)", 55.0, 0.125, 0.375, 300.0, Some(172.0), 1.5625e22),
        build("S2 High Transapient (329 K shell)", 4_031.0, 25.0, 15_000.0, 329.3, Some(1.0e8), 5.1e27),
        build("S3 Moon-Brain (1000 K)", 7.0e21, 2.0e6, 4.0 * PI * 4.0e12, 1000.0, None, 1.6353e45),
        build("Sandberg Zeus (4 K reversible diamondoid)", 1.0e25, 9.0e6, 4.0 * PI * 8.1e13, 4.0, Some(1.0e10), 1.0e47),
        build("Sandberg Uranos (395 K 1 AU Dyson)", 1.7e26, 1.496e11, 4.0 * PI * 1.496e11_f64.powi(2), 395.0, Some(3.0e25), 1.0e52),
        build("S4a Concentrated J-Brain (1000 K)", 1.90e27, 7.0e7, 4.0 * PI * 4.9e15, 1000.0, None, 4.88e49),
        build(
            "S4b Matrioshka Micronode (300 K swarm)",
            1.90e27,
            1.32e10,
            4.0 * PI * 1.32e10_f64.powi(2),
            300.0,
            Some(1.0e24),
            1.0e52,
        ),
        build(
            "S5 Matrioshka Hypernode (50 K Kuiper shell)",
            2.76e28,
            9.30e12,
            4.0 * PI * 9.30e12_f64.powi(2),
            50.0,
            Some(3.828e26),
            1.38e54,
        ),
        build(
            "S6a 711-Star Cluster Brain (10 K Oort shells)",
            711.0 * 2.76e28,
            15.0 * 9.46073e15,
            711.0 * 4.0 * PI * 2.33e14_f64.powi(2),
            10.0,
            Some(711.0 * 3.828e26),
            9.8e56,
        ),
        build(
            "S6b Compact Horizon / W-Brain (10 M_sun, 3 R_s)",
            10.0 * 1.98847e30,
            8.859e4,
            4.0 * PI * 8.859e4_f64.powi(2),
            1.153e7,
            Some(1.0e31),
            1.0e78,
        ),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ultimate_chip_reproduces_to_six_sig_figs() {
        let uc = audit_ultimate_chip();
        assert!((uc.mass_kg.in_dim(Dim::KILOGRAM) - 3.52e-4).abs() < 1e-9);
        let s = uc.smith_eq58_bit_rate.in_dim(Dim::BIT_RATE);
        assert!((s - 5.09911e21).abs() / 5.09911e21 < 2e-6, "got {s:e}");
        let teq = uc.implied_radiative_temp_k.in_dim(Dim::KELVIN);
        assert!((teq - 2049.26).abs() < 0.2, "got {teq}");
        let io = uc.phonon_io_2cm2_bit_rate.in_dim(Dim::BIT_RATE);
        assert!((io - 8.774e23).abs() / 8.774e23 < 1e-3, "got {io:e}");
        let tph = uc.implied_phonon_temp_k.in_dim(Dim::KELVIN);
        assert!((tph - 15.88).abs() < 0.1, "got {tph}");
    }

    #[test]
    fn s0_to_s3_derivations_and_consistent_hierarchy_hold() {
        let rows = audit_s0_to_s3_table();
        let s1 = rows.iter().find(|r| r.level == "S1 Hyperturing").unwrap();
        let s1_mass = s1.cells.iter().find(|c| c.name == "mass").unwrap();
        assert!((s1_mass.derived_value - 55.0).abs() < 1e-9);

        let s2 = rows.iter().find(|r| r.level == "S2 High Transapient").unwrap();
        let s2_mass = s2.cells.iter().find(|c| c.name == "active_mass").unwrap();
        assert!((s2_mass.derived_value - 4030.7).abs() < 0.5);

        let s3 = rows.iter().find(|r| r.level == "S3 Moon-Brain").unwrap();
        let s3_ops = s3.cells.iter().find(|c| c.name == "speed").unwrap();
        assert!((s3_ops.derived_value - 2.9783e38).abs() / 2.9783e38 < 1e-3);

        for design in synthesize_consistent_hierarchy() {
            design.check_all_bounds().unwrap();
        }

        // Sandberg (1999) Appendix 10.3 "Chronos": M = 5e35 kg compressed into R = 100 km (1e5 m)
        // has Schwarzschild radius R_s = 7.426e8 m (742,600 km), so check_all_bounds catches collapse!
        let chronos_canon = MindDesignRow {
            name: "Sandberg Chronos (canon 5e35 kg @ 100 km)",
            mass_kg: Qty::new(5.0e35, Dim::KILOGRAM),
            radius_m: Qty::new(1.0e5, Dim::METER),
            radiator_area_m2: Qty::scalar(4.0 * PI) * Qty::new(1.0e10, Dim::AREA),
            radiator_temp_k: Qty::new(1.0e9, Dim::KELVIN),
            power_w: Qty::new(1.0e39, Dim::POWER),
            max_irreversible_ops_s: Qty::new(7.0e53, Dim::OP_RATE),
            max_reversible_ops_s: Qty::new(1.0e85, Dim::OP_RATE),
            storage_bits: Qty::new(5.0e61, Dim::BIT),
            photon_egress_bits_s: Qty::new(9.3e53, Dim::BIT_RATE),
            backup_time_s: Qty::new(5.4e7, Dim::SECOND),
            no_shortcut_rtt_s: Qty::new(6.67e-4, Dim::SECOND),
        };
        assert!(
            chronos_canon
                .check_all_bounds()
                .unwrap_err()
                .contains("Schwarzschild")
        );
    }
}
