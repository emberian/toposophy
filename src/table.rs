//! Forensic reproduction and physical audit of the Orion's Arm S0-S3 table,
//! the Ultimate Chip, Sandberg's (1999) superobjects, and S4-S6 extensions.

use crate::bounds::*;
use crate::eos::{SubstrateEos, FC8_LIMIT_PA};
use crate::frontier::{Design, Scenario};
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

/// Public values are SI. display_scale converts the printed unit to SI.
#[derive(Clone, Debug)]
pub struct AuditedCell {
    pub name: &'static str,
    pub canon_value: f64,
    pub derived_value: f64,
    pub unit: Dim,
    pub provenance: Provenance,
    display_unit: &'static str,
    display_scale: f64,
    has_canon: bool,
}

#[derive(Clone, Debug)]
pub struct CanonRowAudit {
    pub level: &'static str,
    pub cells: Vec<AuditedCell>,
}

type Unit = (&'static str, f64, Dim);
const COUNT: Unit = ("", 1., Dim::UNITLESS);
const PERCENT: Unit = ("%", 0.01, Dim::UNITLESS);
const CM: Unit = ("cm", 0.01, Dim::METER);
const MM: Unit = ("mm", 0.001, Dim::METER);
const M: Unit = ("m", 1., Dim::METER);
const KM: Unit = ("km", 1e3, Dim::METER);
const CM3: Unit = ("cm³", 1e-6, Dim::VOLUME);
const MM3: Unit = ("mm³", 1e-9, Dim::VOLUME);
const M3: Unit = ("m³", 1., Dim::VOLUME);
const M2: Unit = ("m²", 1., Dim::AREA);
const KG: Unit = ("kg", 1., Dim::KILOGRAM);
const GRAM: Unit = ("g", 1e-3, Dim::KILOGRAM);
const RHO: Unit = ("kg/m³", 1., Dim::DENSITY);
const W: Unit = ("W", 1., Dim::POWER);
const K: Unit = ("K", 1., Dim::KELVIN);
const BITS: Unit = ("bit", 1., Dim::BIT);
const OPS: Unit = ("op/s", 1., Dim::OP_RATE);
const BPS: Unit = ("bit/s", 1., Dim::BIT_RATE);
const BCC: Unit = ("bit/cm³", 1e6, Dim::BIT_DENSITY);
const GPA: Unit = ("GPa", 1e9, Dim::PRESSURE);
const SEC: Unit = ("s", 1., Dim::SECOND);
const YEAR: f64 = 31557600.;
const YR: Unit = ("yr", YEAR, Dim::SECOND);

impl CanonRowAudit {
    fn new(level: &'static str) -> Self {
        Self {
            level,
            cells: Vec::new(),
        }
    }
    /// Arguments use the indicated display unit for direct comparison to the source.
    fn cell(
        &mut self,
        name: &'static str,
        u: Unit,
        v: f64,
        canon: Option<f64>,
        provenance: Provenance,
    ) {
        self.cells.push(AuditedCell {
            name,
            unit: u.2,
            canon_value: canon.unwrap_or(v) * u.1,
            derived_value: v * u.1,
            provenance,
            display_unit: u.0,
            display_scale: u.1,
            has_canon: canon.is_some(),
        });
    }
    fn given(&mut self, n: &'static str, u: Unit, v: f64) {
        self.cell(n, u, v, Some(v), Provenance::Chosen)
    }
    fn calc(&mut self, n: &'static str, u: Unit, v: f64) {
        self.cell(n, u, v, None, Provenance::Derived)
    }
    fn compared(&mut self, n: &'static str, u: Unit, v: f64, canon: f64) {
        self.cell(n, u, v, Some(canon), Provenance::Derived)
    }
    fn discrepancy(&mut self, n: &'static str, u: Unit, v: f64, canon: f64, why: &'static str) {
        self.cell(n, u, v, Some(canon), Provenance::Violates(why))
    }
    pub fn markdown(&self) -> String {
        use std::fmt::Write;
        fn number(x: f64) -> String {
            if x == 0. {
                return "0".into();
            }
            let e = x.abs().log10().floor() as i32;
            if !(-3..6).contains(&e) {
                return format!("{x:.5e}");
            }
            let decimals = (5 - e).max(0) as usize;
            let s = format!("{x:.decimals$}");
            if s.contains('.') {
                s.trim_end_matches('0').trim_end_matches('.').into()
            } else {
                s
            }
        }
        let mut out = format!("### {}\n\n| Quantity | Source | Reconstruction | Unit | Basis |\n|---|---:|---:|---|---|\n",self.level);
        for c in &self.cells {
            let source = if c.has_canon {
                number(c.canon_value / c.display_scale)
            } else {
                "—".into()
            };
            let basis = match c.provenance {
                Provenance::Chosen => "stipulated",
                Provenance::Derived => "derived",
                Provenance::ConsistentFree => "free",
                Provenance::Violates(reason) => reason,
            };
            writeln!(
                out,
                "| {} | {} | {} | {} | {} |",
                c.name.replace('_', " "),
                source,
                number(c.derived_value / c.display_scale),
                c.display_unit,
                basis
            )
            .unwrap();
        }
        out
    }
}

fn area(r: f64) -> f64 {
    4. * PI * r * r
}
fn volume(r: f64) -> f64 {
    area(r) * r / 3.
}
fn erase_j(t: f64) -> f64 {
    landauer_energy_per_bit(Qty::new(t, Dim::KELVIN)).val
}
fn pressure(rho: f64, r: f64) -> f64 {
    uniform_sphere_central_pressure(Qty::new(rho, Dim::DENSITY), Qty::new(r, Dim::METER)).val
}
fn bek(m: f64, r: f64) -> f64 {
    bekenstein_bits(Qty::new(r, Dim::METER), Qty::new(m, Dim::KILOGRAM)).val
}
fn rs(m: f64) -> f64 {
    schwarzschild_radius(Qty::new(m, Dim::KILOGRAM)).val
}
const CARBON_ATOM: f64 = 12. * ATOMIC_MASS_UNIT.val;

pub fn audit_bounds() -> CanonRowAudit {
    let mut a = CanonRowAudit::new("Physical coefficients");
    a.calc(
        "carbon_sites_per_cm3",
        ("atoms/cm³", 1e6, Dim::UNITLESS.div_dim(Dim::VOLUME)),
        3515e-6 / CARBON_ATOM,
    );
    let energy = Qty::new(C.val.powi(2), Dim::ENERGY);
    a.calc(
        "long_chain",
        ("op/s/kg", 1., Dim::OP_RATE.div_dim(Dim::KILOGRAM)),
        margolus_levitin_chain_rate(energy).val,
    );
    a.calc(
        "two_state_gate",
        ("op/s/kg", 1., Dim::OP_RATE.div_dim(Dim::KILOGRAM)),
        margolus_levitin_two_state_rate(energy).val,
    );
    a.calc(
        "Bekenstein_coefficient",
        (
            "bit/(m kg)",
            1.,
            Dim::BIT.div_dim(Dim::METER).div_dim(Dim::KILOGRAM),
        ),
        bek(1., 1.),
    );
    a.calc(
        "Smith_at_unit_area_and_power",
        BPS,
        smith_radiative_bit_rate(Qty::new(1., Dim::AREA), Qty::new(1., Dim::POWER)).val,
    );
    a.calc(
        "uniform_radius_at_bulk_modulus",
        KM,
        (443e9 / pressure(3515., 1.)).sqrt() / 1e3,
    );
    a
}

pub fn chip_cells() -> CanonRowAudit {
    let u = audit_ultimate_chip();
    let mut a = CanonRowAudit::new("Ultimate Chip");
    a.given("face_side", CM, 1.);
    a.given("thickness", MM, 1.);
    a.given("material_density", RHO, RHO_DIAMONDOID_OA.val);
    a.calc("volume", CM3, u.volume_m3.val * 1e6);
    a.calc("one_face", M2, u.single_face_area_m2.val);
    a.calc("total_area", M2, u.total_area_m2.val);
    a.compared("mass", GRAM, u.mass_kg.val * 1e3, 0.352);
    a.calc("carbon_atoms", COUNT, u.mass_kg.val / CARBON_ATOM);
    a.given("power", W, u.power_w.val);
    a.given("bath", K, u.stated_temp_k.val);
    a.calc(
        "volumetric_load",
        ("W/m³", 1., Dim::POWER.div_dim(Dim::VOLUME)),
        u.power_w.val / u.volume_m3.val,
    );
    a.compared(
        "Smith_radiative_rate",
        BPS,
        u.smith_eq58_bit_rate.val,
        5.09911e21,
    );
    a.discrepancy(
        "one_face_equilibrium",
        K,
        u.implied_radiative_temp_k.val,
        300.,
        "different thermal boundary",
    );
    a.calc("one_face_at_bath", W, u.blackbody_power_300k_face_w.val);
    a.calc(
        "all_faces_at_bath",
        W,
        blackbody_power(u.total_area_m2, u.stated_temp_k).val,
    );
    a.calc(
        "conductive_erasure_ceiling",
        BPS,
        u.isothermal_300k_bit_rate.val,
    );
    a.calc(
        "conductive_to_radiative_rate",
        COUNT,
        u.isothermal_300k_bit_rate.val / u.smith_eq58_bit_rate.val,
    );
    a.given("storage", BITS, u.storage_bits.val);
    a.calc(
        "storage_density",
        BCC,
        u.storage_bits.val / u.volume_m3.val * 1e-6,
    );
    a.calc(
        "carbon_atoms_per_bit",
        COUNT,
        u.mass_kg.val / CARBON_ATOM / u.storage_bits.val,
    );
    a.calc(
        "Bekenstein_enclosing_half_diagonal",
        BITS,
        bek(u.mass_kg.val, (2e-4_f64 + 1e-6).sqrt() / 2.),
    );
    a.compared(
        "phonon_channel",
        BPS,
        u.phonon_io_2cm2_bit_rate.val,
        8.77e23,
    );
    a.discrepancy(
        "phonon_equilibrium",
        K,
        u.implied_phonon_temp_k.val,
        300.,
        "saturated acoustic channel",
    );
    a.calc(
        "phonon_flux_at_bath",
        W,
        u.power_w.val * (300. / u.implied_phonon_temp_k.val).powi(4),
    );
    a
}

pub fn audit_s0_to_s3_table() -> Vec<CanonRowAudit> {
    let u = audit_ultimate_chip();
    let bit_density = u.storage_bits.val / u.volume_m3.val;
    let mut rows = Vec::new();
    let baseline = 1e18;
    for human in [true, false] {
        let mut a = CanonRowAudit::new(if human {
            "S0 Near-Baseline Human"
        } else {
            "S0 Turingrade AI"
        });
        let v: f64 = if human { 1500. } else { 150. };
        a.given("volume", CM3, v);
        if human {
            a.given("mass", KG, 1.5);
            a.calc("bulk_density", RHO, 1.5 / (v * 1e-6));
        } else {
            a.compared("mass", GRAM, v * RHO_DIAMOND_C12.val * 1e-3, 527.);
            a.calc(
                "mass_with_OA_density",
                GRAM,
                v * RHO_DIAMONDOID_OA.val * 1e-3,
            );
            a.given("maintenance_mass_fraction", PERCENT, 75.);
        }
        a.compared("cube_side", CM, v.cbrt(), if human { 11.5 } else { 5.3 });
        for (n, unit) in [("speed", OPS), ("storage", BITS)] {
            a.cell(
                n,
                unit,
                baseline,
                Some(baseline),
                if human {
                    Provenance::ConsistentFree
                } else {
                    Provenance::Derived
                },
            );
        }
        a.given("triplicate_backup_side", MM, 3.);
        a.calc("triplicate_backup_volume", MM3, 3_f64.powi(3));
        let density = 3. * baseline / 0.027;
        a.calc("backup_density", BCC, density);
        a.calc(
            "carbon_atoms_per_backup_bit",
            COUNT,
            3515e-6 / CARBON_ATOM / density,
        );
        a.given("packaged_backup", CM3, 1.);
        if human {
            a.calc(
                "erasure_ceiling_at_20_W_and_310_K",
                BPS,
                20. / erase_j(310.),
            );
            a.calc("erasure_headroom", COUNT, 20. / erase_j(310.) / baseline);
        }
        rows.push(a);
    }
    let mut a = CanonRowAudit::new("S0 Superturingrade AI");
    for (lo, v, factor) in [(true, 165_f64, 1.1_f64), (false, 375., 100.)] {
        a.given(if lo { "volume_lo" } else { "volume_hi" }, CM3, v);
        a.compared(
            if lo { "mass_lo" } else { "mass_hi" },
            GRAM,
            3.52 * v,
            if lo { 580. } else { 1300. },
        );
        if lo {
            a.discrepancy("cube_side_lo", CM, v.cbrt(), 5.8, "cube root slip");
        } else {
            a.compared("cube_side_hi", CM, v.cbrt(), 7.2);
        }
        a.given(
            if lo { "speed_lo" } else { "speed_hi" },
            OPS,
            factor * baseline,
        );
        a.calc(
            if lo { "storage_lo" } else { "storage_hi" },
            BITS,
            factor * baseline,
        );
        a.compared(
            if lo {
                "backup_side_lo"
            } else {
                "backup_side_hi"
            },
            MM,
            3. * factor.cbrt(),
            if lo { 3.1 } else { 14.4 },
        );
        a.given(
            if lo {
                "packaged_volume_lo"
            } else {
                "packaged_volume_hi"
            },
            CM3,
            if lo { 1. } else { 125. },
        );
    }
    a.calc("volume_factor_lo", COUNT, 165. / 150.);
    a.calc("volume_factor_hi", COUNT, 375. / 150.);
    a.calc("maximum_packaged_side", CM, 125_f64.cbrt());
    a.calc(
        "high_cube_area",
        ("cm²", 1e-4, Dim::AREA),
        6. * 375_f64.cbrt().powi(2),
    );
    a.calc("volume_of_printed_low_side", CM3, 5.8_f64.powi(3));
    a.calc(
        "high_side_from_rounded_low_backup",
        MM,
        3.1 * 100_f64.cbrt(),
    );
    a.calc(
        "high_end_minimum_300_K_erasure_power",
        W,
        100. * baseline * erase_j(300.),
    );
    a.calc(
        "high_end_cube_300_K_blackbody",
        W,
        6. * 375_f64.cbrt().powi(2) * 1e-4 * sigma_sb().val * 300_f64.powi(4),
    );
    rows.push(a);

    let mut a = CanonRowAudit::new("S1 Hyperturing");
    let side: f64 = 25.;
    let v = side.powi(3);
    let rate = v * baseline;
    a.given("cube_side", CM, side);
    a.compared("volume", CM3, v, 15625.);
    a.compared("mass", KG, v * 3.52e-3, 55.);
    a.compared("speed", OPS, rate, 1.56e22);
    a.compared("storage", BITS, rate, 1.56e22);
    a.calc("ratio_to_baseline", COUNT, rate / baseline);
    a.calc("biological_equivalent_mass", KG, v * 3.52e-3 * 1.25);
    a.calc("biological_equivalent_volume", CM3, 4. * v);
    a.calc("minimum_erasure_power_at_300_K", W, rate * erase_j(300.));
    let skin = 6. * (side * 0.01).powi(2);
    a.calc("surface_area", M2, skin);
    a.calc(
        "blackbody_at_300_K",
        W,
        sigma_sb().val * skin * 300_f64.powi(4),
    );
    // Two printed cells determine the inferred density; using unrounded working storage here is circular.
    let backup: f64 = 8814e-3;
    let density = 1.56e22 / backup;
    a.given("backup_volume_1x", CM3, backup);
    a.calc("backup_density", BCC, density);
    a.calc(
        "fraction_of_carbon_sites",
        PERCENT,
        100. * density * CARBON_ATOM / (3520e-6),
    );
    a.compared("backup_side_single", CM, backup.cbrt(), 2.07);
    a.compared("backup_side_triple", CM, (3. * backup).cbrt(), 3.);
    a.given("sub_S1_processor", CM3, 1.);
    let sub = 1e3 * baseline / density;
    a.compared("sub_S1_backup_volume", MM3, sub, 0.6);
    a.compared("sub_S1_backup_side", MM, sub.cbrt(), 0.85);
    a.calc("side_of_rounded_sub_S1_volume", MM, 0.6_f64.cbrt());
    rows.push(a);

    let mut a = CanonRowAudit::new("S2 High Transapient");
    let chips = 1e6;
    let v_compute = chips * u.volume_m3.val;
    let storage = 5.1e27;
    let v_backup = storage / bit_density;
    let support: f64 = 50.;
    let skin = 6. * support.powi(2);
    let power = chips * u.power_w.val;
    a.given("chips", COUNT, chips);
    a.given("support_side", M, support);
    a.calc("compute_volume", CM3, v_compute * 1e6);
    a.calc("power", W, power);
    a.calc("support_area", M2, skin);
    a.calc(
        "support_temperature",
        K,
        (power / (sigma_sb().val * skin)).powf(0.25),
    );
    a.calc("conductive_ceiling_at_300_K", BPS, power / erase_j(300.));
    a.compared("speed", OPS, chips * u.smith_eq58_bit_rate.val, storage);
    a.compared("storage", BITS, storage, storage);
    a.calc("on_chip_storage", BITS, chips * u.storage_bits.val);
    a.compared("backup_volume_1x", M3, v_backup, 1.045);
    a.compared("backup_side_single", M, v_backup.cbrt(), 1.015);
    a.compared("backup_side_triple", M, (3. * v_backup).cbrt(), 1.46);
    a.compared("active_volume", CM3, (v_compute + v_backup) * 1e6, 1145100.);
    a.compared("active_mass", KG, (v_compute + v_backup) * 3520., 4031.);
    let n = (1.56e22 / u.storage_bits.val).ceil();
    a.compared("sub_S2_S1_whole_chips", COUNT, n, 32.);
    a.calc(
        "whole_chips_for_unrounded_S1_storage",
        COUNT,
        (rate / u.storage_bits.val).ceil(),
    );
    let memory = n * u.volume_m3.val;
    a.compared("sub_S2_S1_volume", MM3, memory * 1e9, 3200.);
    a.compared("sub_S2_S1_side", CM, memory.cbrt() * 100., 1.5);
    a.compared(
        "sub_S2_S1_triplicate_side",
        CM,
        (3. * memory).cbrt() * 100.,
        2.15,
    );
    let mem = baseline / bit_density * 1e9;
    let comp = baseline / u.smith_eq58_bit_rate.val * u.volume_m3.val * 1e9;
    a.calc("sub_S2_S0_memory", MM3, mem);
    a.calc("sub_S2_S0_fractional_compute", MM3, comp);
    a.compared("sub_S2_S0_additive_volume", MM3, mem + comp, 0.215);
    a.compared("sub_S2_S0_side", MM, (mem + comp).cbrt(), 0.6);
    a.compared(
        "sub_S2_S0_triplicate_side",
        MM,
        (3. * (mem + comp)).cbrt(),
        0.85,
    );
    a.calc(
        "triplicate_side_from_printed_volume",
        MM,
        (3. * 0.215_f64).cbrt(),
    );
    rows.push(a);

    let mut a = CanonRowAudit::new("S3 Moon-Brain");
    let r = 2e6;
    let mass = 7e21;
    let rho = mass / volume(r);
    let power = sigma_sb().val * area(r) * 1000_f64.powi(4);
    let ops = power / erase_j(1000.);
    let bits = 0.01 * volume(r) * bit_density;
    let egress = ops * 4. / 3.;
    a.given("radius", KM, r / 1e3);
    a.given("mass", KG, mass);
    a.calc("surface_area", M2, area(r));
    a.calc("light_diameter", SEC, 2. * r / C.val);
    a.compared(
        "volume",
        ("km³", 1e9, Dim::VOLUME),
        volume(r) / 1e9,
        3.35e10,
    );
    a.calc("mean_density", RHO, rho);
    a.calc("diamond_volume_fraction", PERCENT, 100. * rho / 3520.);
    a.calc(
        "Schwarzschild_radius",
        ("µm", 1e-6, Dim::METER),
        rs(mass) * 1e6,
    );
    a.calc(
        "uniform_central_pressure",
        ("MPa", 1e6, Dim::PRESSURE),
        pressure(rho, r) / 1e6,
    );
    a.calc("blackbody_power_at_1000_K", W, power);
    a.compared("speed", OPS, ops, 2.97e38);
    a.calc("memory_volume", CM3, 0.01 * volume(r) * 1e6);
    a.discrepancy(
        "storage_table_cell",
        BITS,
        bits,
        1.64e55,
        "conflicts with prose and atomic encoding",
    );
    a.compared("backup_data_storage", BITS, bits, 1.64e45);
    a.calc("table_to_prose_ratio", COUNT, 1.64e55 / 1.64e45);
    a.calc("carbon_atoms", COUNT, mass / CARBON_ATOM);
    a.calc(
        "printed_bits_per_atom",
        COUNT,
        1.64e55 / (mass / CARBON_ATOM),
    );
    a.calc("Bekenstein", BITS, bek(mass, r));
    let factor = u.phonon_io_2cm2_bit_rate.val / u.smith_eq58_bit_rate.val;
    a.calc("chip_acoustic_multiplier", COUNT, factor);
    a.calc("rate_using_chip_multiplier", BPS, ops * factor);
    a.discrepancy(
        "surface_comm_rate",
        BPS,
        egress,
        5.12e40,
        "vacuum photon ceiling",
    );
    a.calc(
        "backup_at_printed_rate",
        ("h", 3600., Dim::SECOND),
        1.64e45 / 5.12e40 / 3600.,
    );
    let days = ("days", 86400., Dim::SECOND);
    a.calc("backup_reconstructed", days, bits / egress / 86400.);
    a.calc(
        "backup_rounded_prose_storage",
        days,
        1.64e45 / egress / 86400.,
    );
    let required = min_photon_power_for_bit_rate(
        Qty::new(area(r), Dim::AREA),
        Qty::new(5.12e40, Dim::BIT_RATE),
    )
    .val;
    a.calc("power_for_printed_vacuum_rate", W, required);
    a.calc(
        "temperature_for_printed_vacuum_rate",
        K,
        (required / (sigma_sb().val * area(r))).powf(0.25),
    );
    rows.push(a);
    rows
}

pub fn audit_sandberg() -> Vec<CanonRowAudit> {
    let carbon = SubstrateEos::ColdCarbon;
    let mut a = CanonRowAudit::new("Sandberg · Zeus");
    let (m, r) = (1e25, 9e6);
    let rho = m / volume(r);
    let solid = carbon.at_mass(m, FC8_LIMIT_PA, 1.).unwrap();
    // Shoot on the persistent volume filling fraction as well as central pressure.
    let (mut lo, mut hi) = (0.5, 1.);
    for _ in 0..26 {
        let f = 0.5 * (lo + hi);
        if carbon.at_mass(m, FC8_LIMIT_PA, f).unwrap().radius_m > r {
            lo = f
        } else {
            hi = f
        }
    }
    let f = 0.5 * (lo + hi);
    let filled = carbon.at_mass(m, FC8_LIMIT_PA, f).unwrap();
    a.given("radius", KM, r / 1e3);
    a.given("mass", KG, m);
    a.calc("mean_density", RHO, rho);
    a.calc("uniform_central_pressure", GPA, pressure(rho, r) / 1e9);
    a.calc("solid_TOV_radius", KM, solid.radius_m / 1e3);
    a.calc("solid_TOV_pressure", GPA, solid.central_pressure_pa / 1e9);
    a.calc("fitted_volume_fraction", PERCENT, 100. * f);
    a.calc("fitted_TOV_radius", KM, filled.radius_m / 1e3);
    a.calc("fitted_TOV_pressure", GPA, filled.central_pressure_pa / 1e9);
    a.calc("light_diameter", SEC, 2. * r / C.val);
    let ratio = 0.01 * (4. / 3. * r) * 1e-14 * 100. / (2. * 2.7e-11);
    a.compared("wiring_to_node_volume", COUNT, ratio, 2200.);
    a.calc(
        "cortex_thickness",
        M,
        r * (1. - (ratio / (ratio + 1.)).cbrt()),
    );
    let p = sigma_sb().val * area(r) * (4_f64.powi(4) - 3_f64.powi(4));
    a.compared("net_radiation_into_3_K", W, p, 1e10);
    a.compared("erasure_at_rounded_power", BPS, 1e10 / erase_j(4.), 2.6e32);
    a.given("all_processing_upper_estimate", OPS, 1e49);
    a.given("all_storage_upper_estimate", BITS, 1e47);
    let mut b = CanonRowAudit::new("Sandberg · Uranos");
    let m = 1.7e26;
    let r = AU.val;
    let p = 3e25;
    b.given("mass", KG, m);
    b.given("radius", ("AU", AU.val, Dim::METER), 1.);
    b.given("work_power", W, p);
    b.given("collector_temperature", K, 395.);
    b.compared("isothermal_erasures", BPS, p / erase_j(395.), 7.9e45);
    b.calc(
        "area_for_work_heat_at_395_K",
        M2,
        p / (sigma_sb().val * 395_f64.powi(4)),
    );
    b.calc(
        "full_shell_temperature_at_work_power",
        K,
        (p / (area(r) * sigma_sb().val)).powf(0.25),
    );
    b.given("processing_estimate", OPS, 1e51);
    b.given("storage_estimate", BITS, 1e52);
    b.calc("light_diameter", SEC, 2. * r / C.val);
    b.compared(
        "random_surface_chord_delay",
        SEC,
        4. * r / (3. * C.val),
        660.,
    );
    let mut c = CanonRowAudit::new("Sandberg · Chronos");
    let m = 0.5e36;
    let r = 1e5;
    c.given("core_mass", KG, m);
    c.given("radius", KM, r / 1e3);
    c.given("target_density", RHO, 1e20);
    c.calc(
        "mass_in_solar_units",
        ("solar masses", M_SUN.val, Dim::KILOGRAM),
        m / M_SUN.val,
    );
    c.calc("Schwarzschild_radius", KM, rs(m) / 1e3);
    c.calc("horizon_to_radius", COUNT, rs(m) / r);
    c.calc("extremal_Kerr_coordinate_radius", KM, rs(m) / 2e3);
    c.calc(
        "Newtonian_circular_speed_over_c",
        COUNT,
        (G.val * m / r).sqrt() / C.val,
    );
    c.given("assumed_temperature", K, 1e9);
    c.given("estimated_luminosity", W, 1e39);
    c.given("quoted_erasures", BPS, 7e53);
    c.given("quoted_gates", OPS, 1e85);
    c.given("quoted_memory", BITS, 5e61);
    vec![a, b, c]
}

pub fn audit_hypernode() -> CanonRowAudit {
    let mut a = CanonRowAudit::new("Find 7 · Matrioshka Hypernode");
    let chip = audit_ultimate_chip();
    let heavy = 2.76e28;
    let comp = 2e28;
    let fuel = 1.9e30;
    let l = L_SUN.val;
    let draw = comp / chip.mass_kg.val * chip.power_w.val;
    let n = 5.43e18 * 1e6;
    let energy = fuel * C.val.powi(2);
    a.given("building_material", KG, heavy);
    a.given("processor_mass", KG, comp);
    a.given("fuel", KG, fuel);
    a.calc(
        "heavy_mass_fraction_of_sun",
        PERCENT,
        100. * heavy / M_SUN.val,
    );
    a.calc(
        "chips_from_all_building_material",
        COUNT,
        heavy / chip.mass_kg.val,
    );
    a.calc("modosophont_population_rate", OPS, 2.77e28 * 1e18);
    a.calc("S1_population_rate", OPS, 1.78e24 * 1.56e22);
    a.calc("S2_population_rate", OPS, 5.43e18 * 5.1e27);
    a.calc("S2_population_chip_count", COUNT, n);
    a.calc("S2_population_chip_mass", KG, n * chip.mass_kg.val);
    a.calc(
        "fraction_of_building_mass_in_those_chips",
        COUNT,
        n * chip.mass_kg.val / heavy,
    );
    a.calc("S2_population_chip_power", W, n * chip.power_w.val);
    a.calc("S2_power_in_solar_units", COUNT, n * chip.power_w.val / l);
    a.calc("all_processor_chips", COUNT, comp / chip.mass_kg.val);
    a.calc("all_chip_power", W, draw);
    a.calc("all_chip_solar_luminosities", COUNT, draw / l);
    a.calc("fuel_rest_energy", ("J", 1., Dim::ENERGY), energy);
    a.cell(
        "all_chip_lifetime",
        YR,
        energy / draw / YEAR,
        Some(954000.),
        Provenance::Violates("earlier rounded estimate"),
    );
    a.calc("one_sun_conversion_lifetime", YR, energy / l / YEAR);
    a.calc("one_sun_fusion_lifetime", YR, 0.007 * energy / l / YEAR);
    a.discrepancy(
        "one_sun_specific_power",
        ("nW/kg", 1e-9, Dim::POWER.div_dim(Dim::KILOGRAM)),
        1e9 * l / comp,
        19.,
        "earlier audit unit error",
    );
    a.calc(
        "one_sun_power_per_chip",
        ("µW", 1e-6, Dim::POWER),
        1e6 * l * chip.mass_kg.val / comp,
    );
    a
}

#[derive(Clone, Debug)]
pub struct MindDesignRow {
    pub name: &'static str,
    pub mass_kg: Qty,
    pub radius_m: Qty,
    pub radiator_area_m2: Qty,
    /// Static proper temperature. Luminosity and rates below are at infinity.
    pub radiator_temp_k: Qty,
    pub background_infinity_k: Qty,
    pub power_w: Qty,
    pub max_irreversible_ops_s: Qty,
    /// Optimized useful rate for the mass anchors; quantum ceiling for the illustrative ISCO shell.
    pub max_reversible_ops_s: Qty,
    pub storage_bits: Qty,
    pub photon_egress_bits_s: Qty,
    pub backup_time_s: Qty,
    /// One-way diameter crossing, also the center-to-surface-to-center round trip.
    pub no_shortcut_rtt_s: Qty,
}

impl MindDesignRow {
    pub fn check_all_bounds(&self) -> Result<(), String> {
        let m = self.mass_kg.in_dim(Dim::KILOGRAM);
        let r = self.radius_m.in_dim(Dim::METER);
        let s = SchwarzschildSurface::new(m, r).ok_or("inside Schwarzschild radius")?;
        let p = self.power_w.in_dim(Dim::POWER);
        let t = self.radiator_temp_k.in_dim(Dim::KELVIN);
        let a = self.radiator_area_m2.in_dim(Dim::AREA);
        let equivalent =
            |x: f64, y: f64| x.is_finite() && y.is_finite() && x > 0. && (x / y - 1.).abs() < 1e-8;
        let sky = self.background_infinity_k.in_dim(Dim::KELVIN);
        if !(a > 0. && sky >= 0. && t > sky / s.lapse)
            || !equivalent(p, s.power_infinity(a, t, sky))
        {
            return Err("radiator equilibrium mismatch".into());
        }
        let irr = s.erasures_per_infinity_second(p, t);
        for (value, limit, label) in [
            (
                self.max_irreversible_ops_s.in_dim(Dim::OP_RATE),
                irr,
                "Landauer",
            ),
            (
                self.max_reversible_ops_s.in_dim(Dim::OP_RATE),
                s.lapse * margolus_levitin_two_state_rate(self.mass_kg * C.powi(2)).val,
                "Lloyd",
            ),
            (self.storage_bits.in_dim(Dim::BIT), bek(m, r), "Bekenstein"),
            (
                self.photon_egress_bits_s.in_dim(Dim::BIT_RATE),
                net_photon_rate(s, a, t, sky),
                "photon bandwidth",
            ),
        ] {
            if !(value >= 0. && value <= limit * (1. + 1e-10)) {
                return Err(label.into());
            }
        }
        if !equivalent(
            self.backup_time_s.in_dim(Dim::SECOND),
            self.storage_bits.val / self.photon_egress_bits_s.val,
        ) || !equivalent(self.no_shortcut_rtt_s.in_dim(Dim::SECOND), 2. * r / C.val)
        {
            return Err("timing mismatch".into());
        }
        Ok(())
    }
}

fn net_photon_rate(s: SchwarzschildSurface, area: f64, t: f64, sky: f64) -> f64 {
    let bath = sky / s.lapse;
    4. / 3.
        * s.lapse
        * s.escape
        * sigma_sb().val
        * area
        * (t - bath)
        * (t * t + t * bath + bath * bath)
        / (KB.val * std::f64::consts::LN_2)
}

pub struct MassAnchor {
    pub label: &'static str,
    pub aggregate: Design,
    pub integrated: Design,
    pub coherent: Design,
}

/// For S4–S6 these are comparison budgets, including the S5/S6 fuel reservoir.
pub fn frontier_mass_anchors() -> Vec<MassAnchor> {
    let hyper = 1.9e30 + 2.76e28;
    [
        ("S0 Turingrade", 0.52725),
        ("S1", 55.),
        ("S2 active mass", 4030.69),
        ("S3", 7e21),
        ("S4 Jupiter mass", 1.898e27),
        ("S5 hypernode", hyper),
        ("S6 cluster", 711. * hyper),
    ]
    .into_iter()
    .map(|(label, m)| {
        let [aggregate, integrated, coherent] = Scenario::default().optimize_all(m).unwrap();
        MassAnchor {
            label,
            aggregate,
            integrated,
            coherent,
        }
    })
    .collect()
}

pub fn frontier_comparison_markdown(anchors: &[MassAnchor]) -> String {
    use std::fmt::Write;
    let mut text=String::from("| Comparison budget | Total kg | Aggregate op/s | Pipelined op/s | Coherent op/s | Integrated light limit (layers/s) | Coherent turnover limit (layers/s) |\n|---|---:|---:|---:|---:|---:|---:|\n");
    for a in anchors {
        writeln!(
            text,
            "| {} | {:.2e} | {:.2e} | {:.2e} | {:.2e} | {:.2e} | {:.2e} |",
            a.label,
            a.integrated.mass_kg,
            a.aggregate.useful_ops_s,
            a.integrated.useful_ops_s,
            a.coherent.useful_ops_s,
            a.integrated.serial_depth_hz,
            a.coherent.global_layer_ceiling_hz()
        )
        .unwrap();
    }
    text
}

/// Historical hierarchy entry point, now projecting the integrated optima at the comparison masses.
pub fn synthesize_consistent_hierarchy() -> Vec<MindDesignRow> {
    let mut rows: Vec<_> = frontier_mass_anchors()
        .into_iter()
        .map(|a| {
            let d = a.integrated;
            let s = SchwarzschildSurface::new(d.mass_kg, d.radius_m).unwrap();
            let irr = s.erasures_per_infinity_second(d.power_infinity_w, d.local_radiator_k);
            let phot = net_photon_rate(s, d.area_m2, d.local_radiator_k, crate::frontier::CMB);
            MindDesignRow {
                name: a.label,
                mass_kg: Qty::new(d.mass_kg, Dim::KILOGRAM),
                radius_m: Qty::new(d.radius_m, Dim::METER),
                radiator_area_m2: Qty::new(d.area_m2, Dim::AREA),
                radiator_temp_k: Qty::new(d.local_radiator_k, Dim::KELVIN),
                background_infinity_k: Qty::new(crate::frontier::CMB, Dim::KELVIN),
                power_w: Qty::new(d.power_infinity_w, Dim::POWER),
                max_irreversible_ops_s: Qty::new(irr, Dim::OP_RATE),
                max_reversible_ops_s: Qty::new(d.useful_ops_s, Dim::OP_RATE),
                storage_bits: Qty::new(d.memory_bits, Dim::BIT),
                photon_egress_bits_s: Qty::new(phot, Dim::BIT_RATE),
                backup_time_s: Qty::new(d.memory_bits / phot, Dim::SECOND),
                no_shortcut_rtt_s: Qty::new(2. * d.radius_m / C.val, Dim::SECOND),
            }
        })
        .collect();
    rows.push(isco_radiator());
    rows
}

pub fn isco_radiator() -> MindDesignRow {
    let mass = Qty::scalar(10.) * M_SUN;
    let r = 3. * rs(mass.val);
    let p = 1e31;
    let s = SchwarzschildSurface::new(mass.val, r).unwrap();
    let t = s.local_temperature(area(r), p, 0.);
    let irr = s.erasures_per_infinity_second(p, t);
    let storage = 1e78; // illustrative entropy budget, no baryonic memory claim
    let egress = 4. / 3. * irr;
    MindDesignRow {
        name: "S6b static radiator at Schwarzschild ISCO",
        mass_kg: mass,
        radius_m: Qty::new(r, Dim::METER),
        radiator_area_m2: Qty::new(area(r), Dim::AREA),
        radiator_temp_k: Qty::new(t, Dim::KELVIN),
        background_infinity_k: Qty::new(0., Dim::KELVIN),
        power_w: Qty::new(p, Dim::POWER),
        max_irreversible_ops_s: Qty::new(irr, Dim::OP_RATE),
        max_reversible_ops_s: Qty::scalar(s.lapse)
            * margolus_levitin_two_state_rate(mass * C.powi(2)),
        storage_bits: Qty::new(storage, Dim::BIT),
        photon_egress_bits_s: Qty::new(egress, Dim::BIT_RATE),
        backup_time_s: Qty::new(storage / egress, Dim::SECOND),
        no_shortcut_rtt_s: Qty::new(2. * r / C.val, Dim::SECOND),
    }
}

pub fn audit_isco() -> CanonRowAudit {
    let d = isco_radiator();
    let mut a = CanonRowAudit::new("S6b · static ISCO radiator");
    let m = d.mass_kg.val;
    let r = d.radius_m.val;
    let s = SchwarzschildSurface::new(m, r).unwrap();
    a.given("mass", KG, m);
    a.calc("Schwarzschild_radius", M, rs(m));
    a.calc("photon_sphere", M, 1.5 * rs(m));
    a.calc("ISCO", M, r);
    a.calc("areal_surface", M2, area(r));
    a.calc("lapse", COUNT, s.lapse);
    a.calc("outward_escape_fraction", COUNT, s.escape);
    a.given("luminosity_at_infinity", W, d.power_w.val);
    a.calc("local_net_power", W, d.power_w.val / s.lapse.powi(2));
    a.calc(
        "flat_space_temperature",
        K,
        (d.power_w.val / (sigma_sb().val * area(r))).powf(0.25),
    );
    a.calc("local_temperature", K, d.radiator_temp_k.val);
    a.calc(
        "Tolman_temperature_at_infinity",
        K,
        d.radiator_temp_k.val * s.lapse,
    );
    a.calc(
        "erasures_per_proper_second",
        BPS,
        d.max_irreversible_ops_s.val / s.lapse,
    );
    a.calc(
        "erasures_per_infinity_second",
        BPS,
        d.max_irreversible_ops_s.val,
    );
    a.calc("photon_egress_at_infinity", BPS, d.photon_egress_bits_s.val);
    a.calc(
        "flat_diameter_time_lower_bound",
        SEC,
        d.no_shortcut_rtt_s.val,
    );
    a.calc(
        "rest_energy_gate_ceiling_at_infinity",
        OPS,
        d.max_reversible_ops_s.val,
    );
    a.calc("formal_Bekenstein_at_shell", BITS, bek(m, r));
    a.calc("horizon_entropy", BITS, bek(m, rs(m)));
    a
}

pub fn numerical_tables() -> Vec<CanonRowAudit> {
    let mut tables = vec![audit_bounds(), chip_cells()];
    tables.extend(audit_s0_to_s3_table());
    tables.extend(audit_sandberg());
    tables.extend([audit_isco(), audit_hypernode()]);
    tables
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn every_published_cell() {
        let doc = include_str!("../TABLE_S0_S3.md");
        let blocks = numerical_tables();
        assert_eq!(
            doc.matches("| Quantity | Source | Reconstruction | Unit | Basis |")
                .count(),
            blocks.len()
        );
        for row in blocks {
            let rendered = row.markdown();
            let header = rendered.lines().next().unwrap();
            let actual = doc
                .split_once(header)
                .unwrap()
                .1
                .trim_start()
                .lines()
                .take_while(|l| l.starts_with('|'))
                .collect::<Vec<_>>()
                .join("\n");
            assert!(
                actual == rendered.split_once("\n\n").unwrap().1.trim_end(),
                "{} differs from the published table",
                row.level
            );
            for c in row.cells {
                assert!(c.derived_value.is_finite(), "{}", c.name);
            }
        }
    }
    #[test]
    fn optimized_anchor_cells() {
        let anchors = frontier_mass_anchors();
        assert!(include_str!("../TABLE_S0_S3.md").contains(&frontier_comparison_markdown(&anchors)));
        for d in synthesize_consistent_hierarchy() {
            d.check_all_bounds().unwrap();
        }
    }
    #[test]
    fn isco_balance_rejects_both_directions() {
        let d = isco_radiator();
        d.check_all_bounds().unwrap();
        for scale in [0.99, 1.01, f64::NAN] {
            let mut bad = d.clone();
            bad.power_w = Qty::scalar(scale) * d.power_w;
            assert!(bad.check_all_bounds().is_err());
            let mut bad = d.clone();
            bad.radiator_area_m2 = Qty::scalar(scale) * d.radiator_area_m2;
            assert!(bad.check_all_bounds().is_err());
            let mut bad = d.clone();
            bad.radiator_temp_k = Qty::scalar(scale) * d.radiator_temp_k;
            assert!(bad.check_all_bounds().is_err());
        }
    }
}
