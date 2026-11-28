#!/usr/bin/env python3
"""Empirical spatial locality, bisection, and causal-cone latency analysis of the
complete 165,122-neuron adult male Drosophila CNS connectome (MaleCNS v1.0).

Dataset citation:
  Berg et al. (2026), "Sexual dimorphism in the complete Drosophila male central
  nervous system connectome", Cell, doi:10.1016/j.cell.2026.08.015.

Anatomical coordinate provenance (adult Drosophila brain + ventral nerve cord in um):
  - Ito et al. (2014), Neuron 81(4):755-765 (standard insect brain neuropil nomenclature & scale)
  - Court et al. (2020), Neuron 107(6):1071-1091 (VNC neuromere geometry T1, T2, T3, ANm & neck connective)
  - Schlegel et al. (2024), Nature 634:139-152 & Berg et al. (2026) MaleCNS v1.0 annotations
    (soma_neuromeres, sides, superclasses, classes, subclasses, entry_nerves, exit_nerves).

Graph orientation note (manifest.json):
  In derived/{indptr,indices,counts}.npy, CSR rows are POSTSYNAPTIC targets and column
  indices are PRESYNAPTIC sources. We transpose once to obtain the forward causal CSR
  graph (presynaptic -> postsynaptic) before running Dijkstra shortest-path propagation.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import optimize, sparse
from scipy.sparse import csgraph


# 19 bilateral/midline anatomical compartments in adult Drosophila CNS coordinates (um):
# x: mediolateral (- = Left, + = Right), y: dorsoventral, z: rostrocaudal neuraxis
# (0 = central brain, -140 = gnathal/SEZ, -140..-540 = 400 um cervical connective,
#  -650 = T1, -950 = T2, -1200 = T3, -1500 = abdominal ANm).
COMPARTMENTS: list[dict[str, Any]] = [
    {"id": "OL_L",  "region": "Optic Lobe",      "zone": "brain", "side": "L", "xyz_um": [-220.0,   0.0,     0.0], "r_local_um": 35.0},
    {"id": "OL_R",  "region": "Optic Lobe",      "zone": "brain", "side": "R", "xyz_um": [ 220.0,   0.0,     0.0], "r_local_um": 35.0},
    {"id": "CB_L",  "region": "Protocerebrum",   "zone": "brain", "side": "L", "xyz_um": [ -80.0,   0.0,     0.0], "r_local_um": 50.0},
    {"id": "CB_R",  "region": "Protocerebrum",   "zone": "brain", "side": "R", "xyz_um": [  80.0,   0.0,     0.0], "r_local_um": 50.0},
    {"id": "MB_L",  "region": "Mushroom Body",   "zone": "brain", "side": "L", "xyz_um": [ -95.0,  35.0,    30.0], "r_local_um": 40.0},
    {"id": "MB_R",  "region": "Mushroom Body",   "zone": "brain", "side": "R", "xyz_um": [  95.0,  35.0,    30.0], "r_local_um": 40.0},
    {"id": "CX",    "region": "Central Complex", "zone": "brain", "side": "M", "xyz_um": [   0.0,  15.0,    10.0], "r_local_um": 35.0},
    {"id": "AL_L",  "region": "Antennal Lobe",   "zone": "brain", "side": "L", "xyz_um": [ -65.0, -25.0,   -45.0], "r_local_um": 35.0},
    {"id": "AL_R",  "region": "Antennal Lobe",   "zone": "brain", "side": "R", "xyz_um": [  65.0, -25.0,   -45.0], "r_local_um": 35.0},
    {"id": "SEZ_L", "region": "Gnathal SEZ",     "zone": "brain", "side": "L", "xyz_um": [ -35.0,   0.0,  -140.0], "r_local_um": 35.0},
    {"id": "SEZ_R", "region": "Gnathal SEZ",     "zone": "brain", "side": "R", "xyz_um": [  35.0,   0.0,  -140.0], "r_local_um": 35.0},
    {"id": "T1_L",  "region": "VNC Prothorax",   "zone": "vnc",   "side": "L", "xyz_um": [ -55.0,   0.0,  -650.0], "r_local_um": 45.0},
    {"id": "T1_R",  "region": "VNC Prothorax",   "zone": "vnc",   "side": "R", "xyz_um": [  55.0,   0.0,  -650.0], "r_local_um": 45.0},
    {"id": "T2_L",  "region": "VNC Mesothorax",  "zone": "vnc",   "side": "L", "xyz_um": [ -65.0,   0.0,  -950.0], "r_local_um": 50.0},
    {"id": "T2_R",  "region": "VNC Mesothorax",  "zone": "vnc",   "zone_sub": "wing", "side": "R", "xyz_um": [  65.0,   0.0,  -950.0], "r_local_um": 50.0},
    {"id": "T3_L",  "region": "VNC Metathorax",  "zone": "vnc",   "side": "L", "xyz_um": [ -55.0,   0.0, -1200.0], "r_local_um": 45.0},
    {"id": "T3_R",  "region": "VNC Metathorax",  "zone": "vnc",   "side": "R", "xyz_um": [  55.0,   0.0, -1200.0], "r_local_um": 45.0},
    {"id": "ANm_L", "region": "VNC Abdominal",   "zone": "vnc",   "side": "L", "xyz_um": [ -35.0,   0.0, -1500.0], "r_local_um": 40.0},
    {"id": "ANm_R", "region": "VNC Abdominal",   "zone": "vnc",   "side": "R", "xyz_um": [  35.0,   0.0, -1500.0], "r_local_um": 40.0},
]

COMP_INDEX = {c["id"]: idx for idx, c in enumerate(COMPARTMENTS)}
NECK_BRAIN_PORT_UM = np.array([0.0, 0.0, -140.0], dtype=np.float64)
NECK_VNC_PORT_UM = np.array([0.0, 0.0, -540.0], dtype=np.float64)
CERVICAL_CONNECTIVE_LEN_UM = 400.0


def resolve_side(sides: np.ndarray, soma_sides: np.ndarray, root_sides: np.ndarray, body_ids: np.ndarray) -> np.ndarray:
    """Resolves each neuron's hemisphere to 'L' or 'R' using author annotations,
    with deterministic parity tie-breaking only for the 0.6% midline/unassigned rows."""
    n = len(sides)
    out = np.empty(n, dtype="<U1")
    for i in range(n):
        s = sides[i]
        if s in ("L", "R"):
            out[i] = s
            continue
        ss = soma_sides[i]
        if ss in ("L", "R"):
            out[i] = ss
            continue
        rs = root_sides[i]
        if rs in ("L", "R"):
            out[i] = rs
            continue
        out[i] = "L" if (int(body_ids[i]) & 1) == 0 else "R"
    return out


def assign_compartments(neurons: Any) -> np.ndarray:
    """Maps all 165,122 curated MaleCNS neurons into the 19 anatomical compartments."""
    sc = neurons["superclasses"]
    cl = neurons["classes"]
    sub = neurons["subclasses"]
    sn = neurons["soma_neuromeres"]
    en = neurons["entry_nerves"]
    ex = neurons["exit_nerves"]
    body_ids = neurons["body_ids"]
    lr = resolve_side(neurons["sides"], neurons["soma_sides"], neurons["root_sides"], body_ids)

    n = len(sc)
    comp = np.empty(n, dtype=np.int32)

    t1_nerves = {"ProLN", "ProAN", "ProCN", "DProN", "VProN", "PrN"}
    t2_nerves = {"MesoLN", "ADMN", "PDMN", "PDMNa", "PDMNp", "MesoAN"}
    t3_nerves = {"MetaLN", "DMetaN"}
    ab_nerves = {"AbN1", "AbN2", "AbN3", "AbN4", "AbNT"}
    sez_nerves = {"MxLbN", "PhN", "aPhN", "NCC", "CvN"}
    sez_neuromeres = {"LB", "MX", "MD", "GNG", "TC"}
    mb_classes = {"Kenyon_Cell", "MBON", "DAN"}
    al_classes = {"ALPN", "ALLN", "ALIN", "ALON", "olfactory", "hygrosensory", "thermosensory"}
    ol_super = {"ol_intrinsic", "ol_sensory", "visual_projection", "visual_projection_tbc"}
    vnc_super = {
        "vnc_intrinsic", "vnc_sensory", "vnc_sensory_tbc", "vnc_motor",
        "vnc_efferent", "vnc_endocrine", "vnc_tbc", "ascending_neuron",
        "sensory_ascending", "sensory_ascending_tbc", "efferent_ascending",
    }

    for i in range(n):
        s_i = str(sc[i])
        c_i = str(cl[i])
        sub_i = str(sub[i])
        sn_i = str(sn[i])
        en_i = str(en[i])
        ex_i = str(ex[i]).split(",")[0]
        side_i = str(lr[i])

        # 1. Central Complex (midline executive hub)
        if c_i == "CX":
            comp[i] = COMP_INDEX["CX"]
            continue

        # 2. Mushroom Body (associative learning lobes)
        if c_i in mb_classes:
            comp[i] = COMP_INDEX[f"MB_{side_i}"]
            continue

        # 3. Optic Lobes (retinotopic visual columns & visual projection neurons)
        if s_i in ol_super or c_i in ("visual", "ol_bilateral"):
            comp[i] = COMP_INDEX[f"OL_{side_i}"]
            continue

        # 4. Explicit VNC neuromere from soma_neuromeres
        if sn_i == "T1":
            comp[i] = COMP_INDEX[f"T1_{side_i}"]
            continue
        if sn_i == "T2":
            comp[i] = COMP_INDEX[f"T2_{side_i}"]
            continue
        if sn_i == "T3":
            comp[i] = COMP_INDEX[f"T3_{side_i}"]
            continue
        if sn_i.startswith("A") and len(sn_i) >= 2 and sn_i[1:].isdigit():
            comp[i] = COMP_INDEX[f"ANm_{side_i}"]
            continue

        # 5. Peripheral / VNC nerve & motor/sensory subclass routing
        nerve = en_i if en_i else ex_i
        if nerve in t1_nerves or sub_i in ("fl", "nm", "neck"):
            comp[i] = COMP_INDEX[f"T1_{side_i}"]
            continue
        if nerve in t2_nerves or sub_i in ("ml", "wm", "wing", "wing bristle", "notum"):
            comp[i] = COMP_INDEX[f"T2_{side_i}"]
            continue
        if nerve in t3_nerves or sub_i in ("hl", "hm", "haltere"):
            comp[i] = COMP_INDEX[f"T3_{side_i}"]
            continue
        if nerve in ab_nerves or sub_i in ("ad", "abdomen"):
            comp[i] = COMP_INDEX[f"ANm_{side_i}"]
            continue

        # 6. Antennal Lobe / Deutocerebrum
        if sn_i == "DC" or nerve == "AN" or c_i in al_classes:
            comp[i] = COMP_INDEX[f"AL_{side_i}"]
            continue

        # 7. Gnathal / Subesophageal Zone (SEZ)
        if (
            sn_i in sez_neuromeres
            or nerve in sez_nerves
            or c_i == "SEZPN"
            or s_i in ("cb_motor", "cb_efferent", "ENS")
            or sub_i in ("pm", "labellar bristle", "pharyngeal sensillum")
        ):
            comp[i] = COMP_INDEX[f"SEZ_{side_i}"]
            continue

        # 8. Remaining VNC superclasses without explicit nerve/soma neuromere default to T2 (thoracic core)
        if s_i in vnc_super:
            comp[i] = COMP_INDEX[f"T2_{side_i}"]
            continue

        # 9. Protocerebrum / Central Brain intrinsic, visual centrifugal, dorsal descending, endocrine
        comp[i] = COMP_INDEX[f"CB_{side_i}"]

    return comp


def build_distance_matrices() -> tuple[np.ndarray, np.ndarray]:
    """Returns (euclidean_dist_um[19,19], anatomical_tract_dist_um[19,19]).
    Brain <-> VNC axons must traverse the 400 um cervical connective rather than empty air."""
    m = len(COMPARTMENTS)
    xyz = np.array([c["xyz_um"] for c in COMPARTMENTS], dtype=np.float64)
    r_loc = np.array([c["r_local_um"] for c in COMPARTMENTS], dtype=np.float64)
    zones = [c["zone"] for c in COMPARTMENTS]

    euclid = np.zeros((m, m), dtype=np.float64)
    tract = np.zeros((m, m), dtype=np.float64)
    for i in range(m):
        for j in range(m):
            if i == j:
                # Mean chord inside local compartment microcircuit ball (36/35 * r_local, or columnar scale)
                euclid[i, j] = r_loc[i]
                tract[i, j] = r_loc[i]
            else:
                d_e = float(np.linalg.norm(xyz[i] - xyz[j]))
                euclid[i, j] = d_e
                if zones[i] == zones[j]:
                    tract[i, j] = d_e
                elif zones[i] == "brain" and zones[j] == "vnc":
                    tract[i, j] = (
                        float(np.linalg.norm(xyz[i] - NECK_BRAIN_PORT_UM))
                        + CERVICAL_CONNECTIVE_LEN_UM
                        + float(np.linalg.norm(NECK_VNC_PORT_UM - xyz[j]))
                    )
                else:
                    tract[i, j] = (
                        float(np.linalg.norm(xyz[i] - NECK_VNC_PORT_UM))
                        + CERVICAL_CONNECTIVE_LEN_UM
                        + float(np.linalg.norm(NECK_BRAIN_PORT_UM - xyz[j]))
                    )
    return euclid, tract


def fit_locality_models(
    tract_um: np.ndarray,
    syn_mat: np.ndarray,
    comp_counts: np.ndarray,
) -> dict[str, Any]:
    """Fits synapse-per-neuron-pair density K(d) = S_ab / (N_a * N_b) across all 19x19 compartment pairs
    against: (1) power-law C * d^(-beta), (2) single exponential A * exp(-d / d0), and
    (3) two-component local + long-range tract mixture A1 * exp(-d / d_loc) + A2 * exp(-d / d_tract)."""
    m = len(comp_counts)
    d_list = []
    k_list = []
    w_list = []
    for i in range(m):
        for j in range(m):
            pairs = float(comp_counts[i]) * float(comp_counts[j]) if i != j else float(comp_counts[i]) * float(max(comp_counts[i] - 1, 1))
            s_ij = float(syn_mat[i, j])
            if pairs > 0 and s_ij > 0:
                d_list.append(tract_um[i, j])
                k_list.append(s_ij / pairs)
                w_list.append(s_ij)

    d_arr = np.array(d_list, dtype=np.float64)
    k_arr = np.array(k_list, dtype=np.float64)
    log_d = np.log(d_arr)
    log_k = np.log(k_arr)
    n_obs = len(log_k)
    ss_tot = float(np.sum((log_k - np.mean(log_k)) ** 2))

    # 1. Power-law fit in log-space: log K = a - beta * log d
    slope, intercept = np.polyfit(log_d, log_k, 1)
    beta_pl = float(-slope)
    pred_pl = intercept + slope * log_d
    rss_pl = float(np.sum((log_k - pred_pl) ** 2))
    r2_pl = 1.0 - rss_pl / ss_tot
    aic_pl = n_obs * math.log(rss_pl / n_obs) + 2 * 2

    # 2. Single exponential fit in log-space: log K = a - d / d0
    slope_exp, intercept_exp = np.polyfit(d_arr, log_k, 1)
    d0_um = float(-1.0 / slope_exp) if slope_exp < 0 else float("inf")
    pred_exp = intercept_exp + slope_exp * d_arr
    rss_exp = float(np.sum((log_k - pred_exp) ** 2))
    r2_exp = 1.0 - rss_exp / ss_tot
    aic_exp = n_obs * math.log(rss_exp / n_obs) + 2 * 2

    # 3. Two-component mixture in log-space: log(A1 * exp(-d / d1) + A2 * exp(-d / d2))
    def mix_resid(params: np.ndarray) -> np.ndarray:
        log_a1, d1, log_a2, d2 = params
        val = np.exp(log_a1 - d_arr / d1) + np.exp(log_a2 - d_arr / d2)
        return np.log(np.maximum(val, 1e-300)) - log_k

    p0 = np.array([math.log(max(np.max(k_arr), 1e-6)), 65.0, math.log(max(np.median(k_arr), 1e-9)), 650.0])
    bounds = ([-30.0, 10.0, -30.0, 150.0], [10.0, 250.0, 10.0, 5000.0])
    res_mix = optimize.least_squares(mix_resid, p0, bounds=bounds, max_nfev=4000)
    rss_mix = float(np.sum(res_mix.fun ** 2))
    r2_mix = 1.0 - rss_mix / ss_tot
    aic_mix = n_obs * math.log(rss_mix / n_obs) + 2 * 4
    log_a1, d1_mix, log_a2, d2_mix = [float(x) for x in res_mix.x]

    # Also fit power-law on binned synapse-weighted radial shell density
    return {
        "num_nonzero_compartment_pairs": n_obs,
        "power_law": {
            "beta": round(beta_pl, 4),
            "scale_c": float(math.exp(intercept)),
            "log_r2": round(r2_pl, 4),
            "log_rmse": round(math.sqrt(rss_pl / n_obs), 4),
            "aic": round(aic_pl, 2),
        },
        "exponential": {
            "d0_um": round(d0_um, 2),
            "scale_a": float(math.exp(intercept_exp)),
            "log_r2": round(r2_exp, 4),
            "log_rmse": round(math.sqrt(rss_exp / n_obs), 4),
            "aic": round(aic_exp, 2),
        },
        "two_component_mixture": {
            "a_local": float(math.exp(log_a1)),
            "d_local_um": round(d1_mix, 2),
            "a_tract": float(math.exp(log_a2)),
            "d_tract_um": round(d2_mix, 2),
            "log_r2": round(r2_mix, 4),
            "log_rmse": round(math.sqrt(rss_mix / n_obs), 4),
            "aic": round(aic_mix, 2),
        },
    }


def quantiles_clean(arr: np.ndarray, qs: tuple[float, ...] = (0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.99)) -> dict[str, Any]:
    finite = arr[np.isfinite(arr)]
    if len(finite) == 0:
        return {"reachable_count": 0, "total_count": int(len(arr))}
    out: dict[str, Any] = {
        "reachable_count": int(len(finite)),
        "total_count": int(len(arr)),
        "reachable_fraction": round(float(len(finite)) / float(len(arr)), 5),
        "min_ms": round(float(np.min(finite)), 4),
        "mean_ms": round(float(np.mean(finite)), 4),
        "max_ms": round(float(np.max(finite)), 4),
    }
    vals = np.quantile(finite, qs)
    for q, v in zip(qs, vals):
        out[f"p{int(round(q * 100)):02d}_ms"] = round(float(v), 4)
    return out


def build_latency_csr(
    fwd_csr: sparse.csr_matrix,
    comp: np.ndarray,
    tract_um: np.ndarray,
    v_axon_m_s: float,
    tau_syn_ms: float,
    min_synapses: int,
) -> tuple[sparse.csr_matrix, sparse.csr_matrix]:
    """Builds CSR graph with physical edge delay (ms) = tau_syn_ms + d_tract_um / (v_axon_m_s * 1000)
    and unit-weight CSR for hop counts, retaining edges with synapse count >= min_synapses."""
    # fwd_csr has data = synapse counts, rows = pre, indices = post
    if min_synapses > 1:
        mask = fwd_csr.data >= min_synapses
        row_counts = np.diff(fwd_csr.indptr)
        pre_idx = np.repeat(np.arange(fwd_csr.shape[0], dtype=np.int32), row_counts)[mask]
        post_idx = fwd_csr.indices[mask]
        syn = fwd_csr.data[mask]
        filtered = sparse.csr_matrix((syn, (pre_idx, post_idx)), shape=fwd_csr.shape)
    else:
        filtered = fwd_csr
        row_counts = np.diff(filtered.indptr)
        pre_idx = np.repeat(np.arange(filtered.shape[0], dtype=np.int32), row_counts)
        post_idx = filtered.indices

    v_um_per_ms = v_axon_m_s * 1000.0
    d_edges = tract_um[comp[pre_idx], comp[post_idx]]
    delay_ms = tau_syn_ms + d_edges / v_um_per_ms
    lat_csr = sparse.csr_matrix((delay_ms.astype(np.float64), filtered.indices, filtered.indptr), shape=filtered.shape)
    hop_csr = sparse.csr_matrix((np.ones(len(delay_ms), dtype=np.float64), filtered.indices, filtered.indptr), shape=filtered.shape)
    return lat_csr, hop_csr


def evaluate_causal_latencies(
    fwd_csr: sparse.csr_matrix,
    comp: np.ndarray,
    tract_um: np.ndarray,
    populations: dict[str, np.ndarray],
    v_axon_m_s: float,
    tau_syn_ms: float,
    min_synapses: int,
    seed_indices: np.ndarray,
) -> dict[str, Any]:
    lat_csr, hop_csr = build_latency_csr(fwd_csr, comp, tract_um, v_axon_m_s, tau_syn_ms, min_synapses)

    # 1. Multi-source earliest arrival from major sensory populations
    source_groups = {
        "all_sensory": populations["afferent"],
        "visual_sensory": populations["visual_sensory"],
        "haltere_sensory": populations["haltere_sensory"],
        "olfactory_sensory": populations["olfactory_sensory"],
        "leg_proprioceptive": populations["leg_proprioceptive"],
        "cx_executive": populations["cx"],
        "mbon_executive": populations["mbon"],
    }
    target_groups = {
        "all_efferent": populations["efferent"],
        "wing_motor": populations["wing_motor"],
        "haltere_motor": populations["haltere_motor"],
        "leg_motor": populations["leg_motor"],
        "neck_motor": populations["neck_motor"],
        "cx": populations["cx"],
        "kenyon_cell": populations["kenyon_cell"],
        "mbon": populations["mbon"],
        "dan": populations["dan"],
        "descending": populations["descending"],
        "ascending": populations["ascending"],
        "full_cns": np.arange(fwd_csr.shape[0], dtype=np.int32),
    }

    pathways: dict[str, Any] = {}
    hop_from_all_sensory = csgraph.dijkstra(hop_csr, directed=True, indices=populations["afferent"], min_only=True)
    for s_name, s_idx in source_groups.items():
        if len(s_idx) == 0:
            continue
        dist_ms = csgraph.dijkstra(lat_csr, directed=True, indices=s_idx, min_only=True)
        sub_out: dict[str, Any] = {}
        for t_name, t_idx in target_groups.items():
            if len(t_idx) == 0:
                continue
            sub_out[t_name] = quantiles_clean(dist_ms[t_idx])
        pathways[s_name] = sub_out

    # Hop counts from sensory afferents to targets
    hops_summary: dict[str, Any] = {}
    for t_name, t_idx in target_groups.items():
        h_vals = hop_from_all_sensory[t_idx]
        fin = h_vals[np.isfinite(h_vals)]
        if len(fin) > 0:
            hops_summary[t_name] = {
                "min_hops": int(round(float(np.min(fin)))),
                "median_hops": float(np.median(fin)),
                "p90_hops": float(np.quantile(fin, 0.90)),
                "mean_hops": round(float(np.mean(fin)), 3),
            }

    # 2. Single-neuron causal cone expansion T_cone(q) across stratified CNS seeds (GIL-free Cython chunks)
    chunks = [arr for arr in np.array_split(seed_indices, min(12, max(1, len(seed_indices)))) if len(arr) > 0]
    with ThreadPoolExecutor(max_workers=len(chunks)) as pool:
        d_parts = list(
            pool.map(
                lambda ch: csgraph.dijkstra(lat_csr, directed=True, indices=ch, min_only=False),
                chunks,
            )
        )
    d_mat = np.vstack(d_parts)
    cone_p50 = []
    cone_p90 = []
    cone_p99 = []
    cone_reach_frac = []
    for row in range(d_mat.shape[0]):
        row_d = d_mat[row]
        fin = row_d[np.isfinite(row_d)]
        # Exclude isolated peripheral sink/source rows with < 1000 reachable targets
        if len(fin) >= 1000:
            cone_reach_frac.append(len(fin) / float(d_mat.shape[1]))
            q50, q90, q99 = np.quantile(fin, [0.50, 0.90, 0.99])
            cone_p50.append(float(q50))
            cone_p90.append(float(q90))
            cone_p99.append(float(q99))

    # Pairwise RTT among the internal recurrent core seeds (CX, MB, CB, OL, VNC intrinsics)
    sub_mat = d_mat[:, seed_indices]
    rtt_mat = sub_mat + sub_mat.T
    upper = np.triu_indices(len(seed_indices), k=1)
    rtt_vals = rtt_mat[upper]
    rtt_fin = rtt_vals[np.isfinite(rtt_vals)]

    # Antipodal head-to-tail RTT: OL seeds <-> T3/ANm VNC seeds
    ol_mask = np.isin(comp[seed_indices], [COMP_INDEX["OL_L"], COMP_INDEX["OL_R"]])
    caudal_mask = np.isin(
        comp[seed_indices],
        [COMP_INDEX["T3_L"], COMP_INDEX["T3_R"], COMP_INDEX["ANm_L"], COMP_INDEX["ANm_R"]],
    )
    antipodal_rtts = rtt_mat[np.ix_(ol_mask, caudal_mask)].ravel()
    antipodal_fin = antipodal_rtts[np.isfinite(antipodal_rtts)]

    # Executive loop RTT: sensory -> CX -> motor + proprioceptive return -> CX
    sens_to_cx_med = pathways["all_sensory"]["cx"]["p50_ms"]
    cx_to_mot_med = pathways["cx_executive"]["all_efferent"]["p50_ms"]
    prop_to_cx_med = pathways["leg_proprioceptive"]["cx"]["p50_ms"]

    return {
        "v_axon_m_s": v_axon_m_s,
        "tau_syn_ms": tau_syn_ms,
        "min_synapses": min_synapses,
        "retained_edges": int(lat_csr.nnz),
        "hops_from_sensory": hops_summary,
        "multi_source_pathways": pathways,
        "single_neuron_causal_cone": {
            "active_seeds": len(cone_p50),
            "mean_reachable_fraction": round(float(np.mean(cone_reach_frac)), 4) if cone_reach_frac else 0.0,
            "t_cone_50pct_median_ms": round(float(np.median(cone_p50)), 4) if cone_p50 else None,
            "t_cone_50pct_p90_ms": round(float(np.quantile(cone_p50, 0.90)), 4) if cone_p50 else None,
            "t_cone_90pct_median_ms": round(float(np.median(cone_p90)), 4) if cone_p90 else None,
            "t_cone_90pct_p90_ms": round(float(np.quantile(cone_p90, 0.90)), 4) if cone_p90 else None,
            "t_cone_99pct_median_ms": round(float(np.median(cone_p99)), 4) if cone_p99 else None,
            "t_cone_99pct_p90_ms": round(float(np.quantile(cone_p99, 0.90)), 4) if cone_p99 else None,
        },
        "round_trip_latencies": {
            "core_pairwise_rtt": quantiles_clean(rtt_fin),
            "head_tail_ol_to_caudal_vnc_rtt": quantiles_clean(antipodal_fin),
            "executive_sensorimotor_loop_ms": round(float(sens_to_cx_med + cx_to_mot_med), 4),
            "proprioceptive_cx_motor_closed_loop_ms": round(float(prop_to_cx_med + cx_to_mot_med), 4),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze MaleCNS v1.0 spatial locality and causal cones.")
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=Path(os.environ.get("MALECNS_DATA_DIR", "data/malecns/derived")),
        help="Directory containing indptr.npy, indices.npy, counts.npy, neurons.npz",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).resolve().parent / "malecns_summary.json",
        help="Output compact JSON summary path",
    )
    args = parser.parse_args()
    t0 = time.time()

    indptr = np.load(args.data_dir / "indptr.npy", mmap_mode="r")
    indices = np.load(args.data_dir / "indices.npy", mmap_mode="r")
    counts = np.load(args.data_dir / "counts.npy", mmap_mode="r")
    neurons = np.load(args.data_dir / "neurons.npz", allow_pickle=False)

    n_neurons = int(len(indptr) - 1)
    n_edges = int(len(counts))
    total_synapses = int(np.sum(counts, dtype=np.uint64))

    # Build postsynaptic CSR and transpose once to forward causal CSR (pre -> post)
    post_pre_csr = sparse.csr_matrix((counts, indices, indptr), shape=(n_neurons, n_neurons))
    fwd_csr = post_pre_csr.T.tocsr()

    comp = assign_compartments(neurons)
    m = len(COMPARTMENTS)
    comp_neuron_counts = np.bincount(comp, minlength=m).astype(np.int64)
    euclid_um, tract_um = build_distance_matrices()

    # Exact 19x19 compartment synapse & edge matrices across all 25,563,197 directed edges
    row_deg = np.diff(fwd_csr.indptr)
    pre_all = np.repeat(np.arange(n_neurons, dtype=np.int32), row_deg)
    post_all = fwd_csr.indices
    syn_all = fwd_csr.data.astype(np.int64)

    pair_code = comp[pre_all] * m + comp[post_all]
    syn_mat = np.bincount(pair_code, weights=syn_all, minlength=m * m).reshape((m, m)).astype(np.int64)
    edge_mat = np.bincount(pair_code, minlength=m * m).reshape((m, m)).astype(np.int64)

    # Spatial locality & bisection statistics
    intra_comp_syn = int(np.trace(syn_mat))
    zones = np.array([c["zone"] for c in COMPARTMENTS])
    sides_comp = np.array([c["side"] for c in COMPARTMENTS])
    brain_mask_c = zones == "brain"
    vnc_mask_c = zones == "vnc"

    brain_internal_syn = int(np.sum(syn_mat[np.ix_(brain_mask_c, brain_mask_c)]))
    vnc_internal_syn = int(np.sum(syn_mat[np.ix_(vnc_mask_c, vnc_mask_c)]))
    brain_to_vnc_syn = int(np.sum(syn_mat[np.ix_(brain_mask_c, vnc_mask_c)]))
    vnc_to_brain_syn = int(np.sum(syn_mat[np.ix_(vnc_mask_c, brain_mask_c)]))
    neck_bisection_syn = brain_to_vnc_syn + vnc_to_brain_syn

    left_c = sides_comp == "L"
    right_c = sides_comp == "R"
    commissural_lr_syn = int(np.sum(syn_mat[np.ix_(left_c, right_c)]) + np.sum(syn_mat[np.ix_(right_c, left_c)]))

    # Distance histogram across all 124,025,046 synapses
    bin_edges_um = [0.0, 45.0, 100.0, 200.0, 350.0, 600.0, 1000.0, 1500.0, 2500.0]
    d_pair_flat = tract_um.ravel()
    s_pair_flat = syn_mat.ravel()
    e_pair_flat = edge_mat.ravel()
    hist_bins = []
    for b_lo, b_hi in zip(bin_edges_um[:-1], bin_edges_um[1:]):
        in_bin = (d_pair_flat > b_lo) & (d_pair_flat <= b_hi)
        s_b = int(np.sum(s_pair_flat[in_bin]))
        e_b = int(np.sum(e_pair_flat[in_bin]))
        hist_bins.append({
            "d_min_um": b_lo,
            "d_max_um": b_hi,
            "synapses": s_b,
            "synapse_fraction": round(s_b / float(total_synapses), 6),
            "edges": e_b,
        })

    mean_syn_tract_um = float(np.sum(syn_mat * tract_um) / float(total_synapses))
    mean_syn_euclid_um = float(np.sum(syn_mat * euclid_um) / float(total_synapses))
    locality_fits = fit_locality_models(tract_um, syn_mat, comp_neuron_counts)

    # Identify functional populations matching manifest.json & anatomical subclasses
    sc = neurons["superclasses"].astype("U")
    cl = neurons["classes"].astype("U")
    sub = neurons["subclasses"].astype("U")

    afferent_mask = (np.char.find(sc, "_sensory") >= 0) | np.char.startswith(sc, "sensory_")
    efferent_mask = (
        (np.char.find(sc, "_motor") >= 0)
        | (np.char.find(sc, "_efferent") >= 0)
        | np.char.startswith(sc, "efferent_")
    )
    populations = {
        "afferent": np.flatnonzero(afferent_mask).astype(np.int32),
        "efferent": np.flatnonzero(efferent_mask).astype(np.int32),
        "visual_sensory": np.flatnonzero(sc == "ol_sensory").astype(np.int32),
        "haltere_sensory": np.flatnonzero(afferent_mask & (sub == "haltere")).astype(np.int32),
        "olfactory_sensory": np.flatnonzero(afferent_mask & (cl == "olfactory")).astype(np.int32),
        "leg_proprioceptive": np.flatnonzero(
            afferent_mask & np.isin(sub, ["chordotonal organ", "campaniform sensilla", "hair plate"])
        ).astype(np.int32),
        "wing_motor": np.flatnonzero(efferent_mask & (sub == "wm")).astype(np.int32),
        "haltere_motor": np.flatnonzero(efferent_mask & (sub == "hm")).astype(np.int32),
        "leg_motor": np.flatnonzero(efferent_mask & np.isin(sub, ["fl", "ml", "hl"])).astype(np.int32),
        "neck_motor": np.flatnonzero(efferent_mask & (sub == "nm")).astype(np.int32),
        "cx": np.flatnonzero(cl == "CX").astype(np.int32),
        "kenyon_cell": np.flatnonzero(cl == "Kenyon_Cell").astype(np.int32),
        "mbon": np.flatnonzero(cl == "MBON").astype(np.int32),
        "dan": np.flatnonzero(cl == "DAN").astype(np.int32),
        "descending": np.flatnonzero(sc == "descending_neuron").astype(np.int32),
        "ascending": np.flatnonzero(sc == "ascending_neuron").astype(np.int32),
    }

    # Deterministic stratified sample of 380 seeds (20 per compartment) for single-neuron causal cones & RTT
    rng = np.random.default_rng(20261128)
    seed_list = []
    for c_idx in range(m):
        c_nodes = np.flatnonzero(comp == c_idx)
        # Prefer neurons with both incoming and outgoing edges so RTT reflects recurrent CNS fabric
        out_deg = np.diff(fwd_csr.indptr)[c_nodes]
        in_deg = np.diff(post_pre_csr.indptr)[c_nodes]
        recurrent = c_nodes[(out_deg >= 2) & (in_deg >= 2)]
        pool = recurrent if len(recurrent) >= 20 else c_nodes
        take = min(20, len(pool))
        chosen = np.sort(rng.choice(pool, size=take, replace=False))
        seed_list.append(chosen)
    seed_indices = np.concatenate(seed_list).astype(np.int32)

    # Evaluate baseline biophysical parameters + physiological threshold w >= 5 + fast/slow sensitivity band
    runs = {
        "baseline_all_edges": evaluate_causal_latencies(
            fwd_csr, comp, tract_um, populations, 0.5, 0.8, 1, seed_indices
        ),
        "baseline_reliable_w5": evaluate_causal_latencies(
            fwd_csr, comp, tract_um, populations, 0.5, 0.8, 5, seed_indices
        ),
        "fast_band_w5": evaluate_causal_latencies(
            fwd_csr, comp, tract_um, populations, 1.0, 0.5, 5, seed_indices
        ),
        "slow_band_w5": evaluate_causal_latencies(
            fwd_csr, comp, tract_um, populations, 0.2, 1.5, 5, seed_indices
        ),
        "fast_band_all_edges": evaluate_causal_latencies(
            fwd_csr, comp, tract_um, populations, 1.0, 0.5, 1, seed_indices
        ),
    }

    # Behavioral clocks & empirical Causal Disunity numbers Xi_fly
    wingbeat_period_ms = 4.8  # ~208 Hz adult Drosophila flight wingbeat
    haltere_escape_ms = 8.0   # 5-12 ms haltere/giant-fiber reflex band
    visual_saccade_ms = 40.0  # 30-50 ms body saccade decision clock
    olfactory_learn_ms = 250.0

    w5 = runs["baseline_reliable_w5"]
    w1 = runs["baseline_all_edges"]
    rtt_core_p90_w5 = w5["round_trip_latencies"]["core_pairwise_rtt"]["p90_ms"]
    rtt_head_tail_med_w5 = w5["round_trip_latencies"]["head_tail_ol_to_caudal_vnc_rtt"]["p50_ms"]
    rtt_core_p90_w1 = w1["round_trip_latencies"]["core_pairwise_rtt"]["p90_ms"]
    rtt_head_tail_med_w1 = w1["round_trip_latencies"]["head_tail_ol_to_caudal_vnc_rtt"]["p50_ms"]

    summary = {
        "dataset": {
            "name": "MaleCNS v1.0",
            "doi": "10.1016/j.cell.2026.08.015",
            "neurons": n_neurons,
            "directed_edges": n_edges,
            "total_synapses": total_synapses,
            "bounding_neuraxis_span_um": 1720.0,
            "effective_3d_equivalent_radius_um": 380.0,
        },
        "populations": {k: int(len(v)) for k, v in populations.items()},
        "executive_bottleneck": {
            "neck_neurons_total": int(
                len(populations["descending"])
                + len(populations["ascending"])
                + int(np.sum(np.isin(sc, ["sensory_ascending", "sensory_ascending_tbc", "sensory_descending", "efferent_ascending", "efferent_descending"])))
            ),
            "descending_neurons": int(len(populations["descending"])),
            "ascending_neurons": int(len(populations["ascending"])),
            "cx_plus_mbon_plus_dan": int(len(populations["cx"]) + len(populations["mbon"]) + len(populations["dan"])),
            "executive_fraction_of_cns": round(
                float(len(populations["cx"]) + len(populations["mbon"]) + len(populations["descending"])) / float(n_neurons),
                6,
            ),
        },
        "compartments": [
            {
                "index": idx,
                "id": c["id"],
                "region": c["region"],
                "zone": c["zone"],
                "side": c["side"],
                "xyz_um": c["xyz_um"],
                "r_local_um": c["r_local_um"],
                "neuron_count": int(comp_neuron_counts[idx]),
            }
            for idx, c in enumerate(COMPARTMENTS)
        ],
        "compartment_euclidean_um": [[round(float(x), 2) for x in row] for row in euclid_um],
        "compartment_tract_um": [[round(float(x), 2) for x in row] for row in tract_um],
        "compartment_synapses": syn_mat.tolist(),
        "compartment_edges": edge_mat.tolist(),
        "spatial_locality": {
            "intra_compartment_synapses": intra_comp_syn,
            "intra_compartment_fraction": round(intra_comp_syn / float(total_synapses), 6),
            "brain_internal_synapses": brain_internal_syn,
            "brain_internal_fraction": round(brain_internal_syn / float(total_synapses), 6),
            "vnc_internal_synapses": vnc_internal_syn,
            "vnc_internal_fraction": round(vnc_internal_syn / float(total_synapses), 6),
            "brain_to_vnc_descending_synapses": brain_to_vnc_syn,
            "vnc_to_brain_ascending_synapses": vnc_to_brain_syn,
            "cervical_neck_bisection_synapses": neck_bisection_syn,
            "cervical_neck_bisection_fraction": round(neck_bisection_syn / float(total_synapses), 6),
            "bilateral_commissural_lr_synapses": commissural_lr_syn,
            "bilateral_commissural_lr_fraction": round(commissural_lr_syn / float(total_synapses), 6),
            "mean_synapse_tract_distance_um": round(mean_syn_tract_um, 3),
            "mean_synapse_euclidean_distance_um": round(mean_syn_euclid_um, 3),
            "distance_histogram": hist_bins,
            "model_fits": locality_fits,
        },
        "latency_runs": runs,
        "behavioral_clocks_and_disunity": {
            "wingbeat_period_ms": wingbeat_period_ms,
            "haltere_escape_reflex_ms": haltere_escape_ms,
            "visual_saccade_decision_ms": visual_saccade_ms,
            "olfactory_consolidation_ms": olfactory_learn_ms,
            "xi_wingbeat_w5_core_p90": round(rtt_core_p90_w5 / wingbeat_period_ms, 4),
            "xi_wingbeat_w5_head_tail_median": round(rtt_head_tail_med_w5 / wingbeat_period_ms, 4),
            "xi_wingbeat_w1_core_p90": round(rtt_core_p90_w1 / wingbeat_period_ms, 4),
            "xi_wingbeat_w1_head_tail_median": round(rtt_head_tail_med_w1 / wingbeat_period_ms, 4),
            "xi_saccade_w5_core_p90": round(rtt_core_p90_w5 / visual_saccade_ms, 4),
        },
        "elapsed_analysis_seconds": round(time.time() - t0, 2),
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {args.out} ({args.out.stat().st_size} bytes) in {summary['elapsed_analysis_seconds']}s")


if __name__ == "__main__":
    main()
