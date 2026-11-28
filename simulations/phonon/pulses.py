"""Prepare one equilibrated device and run common-noise, paired pulse experiments."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from device import simulate


def run_case(args):
    simulate(*args)
    print(*args, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("shape", choices=["straight", "fork"])
    p.add_argument("temp", type=int)
    p.add_argument("seed", type=int)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--model", default="ea")
    p.add_argument("--ledger", action="store_true")
    p.add_argument("--phase-cycle", action="store_true")
    p.add_argument("--controls", nargs="+", type=float)
    a = p.parse_args()
    restart = Path(f"device-runs/{a.model}-{a.shape}-{a.temp}-{a.seed}.restart")
    if not restart.exists():
        simulate(a.shape, a.temp, a.seed, None, 0, a.model)
    cases = [
        (a.shape, a.temp, a.seed, c, s, a.model, a.ledger)
        for c in a.controls
        or (([0, 1.0] if a.ledger else [0, 0.25, 1.0]) if a.shape == "fork" else [0])
        for s in ([0, 0.04, -0.04] if a.phase_cycle else [0, 0.04])
    ]
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        list(pool.map(run_case, cases))
