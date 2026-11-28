"""Refine the same physical parent q at each requested resolution."""

import argparse

from fine import run

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mesh", type=int)
    p.add_argument("--axis", default="110")
    p.add_argument("q", nargs="+", type=float)
    a = p.parse_args()
    for k in a.q:
        run(a.mesh, k, a.axis, "dft")
