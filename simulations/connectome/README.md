# MaleCNS v1.0 Empirical Connectome Extraction

Reproducible spatial-locality, cervical-connective bisection, and Dijkstra causal-cone analysis over the complete `165,122`-neuron, `25,563,197`-edge, `124,025,046`-synapse adult male *Drosophila* central nervous system connectome (`MaleCNS v1.0`, Berg et al. 2026, *Cell*, `doi:10.1016/j.cell.2026.08.015`).

## Reproducing `malecns_summary.json`

Given a directory containing the canonical memory-mapped NumPy CSR arrays (`indptr.npy`, `indices.npy`, `counts.npy`, `neurons.npz`):

```bash
python3 simulations/connectome/analyze_malecns.py \
  --data-dir /path/to/malecns/derived \
  --out simulations/connectome/malecns_summary.json
```

`src/connectome.rs` embeds and deserializes `malecns_summary.json` directly, verifying neuron/edge/synapse conservation, cervical-connective bisection, two-component locality model fits, and empirical flight-clock Causal Disunity ($\Xi_{\text{wingbeat}} > 1$).
