"""Compare the bulk branches at a fixed device frequency and test a 5 THz route."""

import argparse

import numpy as np
from scipy.optimize import brentq

from fine import run
from forces import load
from transport import harmonic

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mesh", type=int)
    args = cli.parse_args()
    p = load("dft")
    h = harmonic(p)
    axis = p.primitive.cell @ np.array([1, 1, 0]) / (4 * p.primitive.volume) ** (1 / 3)
    for band, target in [(0, 2.5), (2, 2.5), (0, 5.0)]:
        k = brentq(
            lambda x, branch=band, f=target: (
                h.run_qpoints([axis * x]).frequencies[0, branch] - f
            ),
            0.001,
            0.14,
        )
        run(
            args.mesh,
            k,
            "110",
            "dft",
            [0, 0.1, 0.5, 1, 4, 15.88, 77, 300],
            "carrier",
            thermal_patch=True,
        )
