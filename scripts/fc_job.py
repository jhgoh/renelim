#!/usr/bin/env python
"""Feldman-Cousins toys for a chunk of grid points (one slurm array task)."""
import argparse
from pathlib import Path

import numpy as np

from renelim.config import load_config
from renelim.stats import Analysis
from renelim.templates import load_templates


def fc_points(scan, window):
    """Grid points whose Asimov 2D dchi2 lies in the window (s > 0)."""
    d = scan["dchi2_2d"]
    idx = np.argwhere((d >= window[0]) & (d <= window[1]))
    return [tuple(map(int, ij)) for ij in idx if scan["sin14"][ij[1]] > 0]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("-c", "--config", default="config.yaml")
    ap.add_argument("-t", "--templates", default="results/templates.npz")
    ap.add_argument("-s", "--scan", default="results/scan.npz")
    ap.add_argument("--task", type=int, required=True)
    ap.add_argument("--ntasks", type=int, required=True)
    ap.add_argument("--ntoys", type=int, default=500)
    ap.add_argument("--window", type=float, nargs=2, help="override fc.window")
    ap.add_argument("-o", "--outdir", default="results/fc")
    args = ap.parse_args()

    cfg = load_config(args.config)
    A = Analysis(load_templates(args.templates), cfg["systematics"]["norm"])
    scan = dict(np.load(args.scan))
    data = (scan["n"], scan["aux"])
    k = cfg["scan"]["candidates"]

    points = fc_points(scan, args.window or cfg["fc"]["window"])[args.task::args.ntasks]
    out = {"idm": [], "isin": [], "d2": [], "dr": []}
    for idm, isin in points:
        dm, s0 = scan["dm41"][idm], scan["sin14"][isin]
        rng = np.random.default_rng([11, idm, isin])
        d2, dr = A.fc_point(data, dm, s0, args.ntoys, rng, k=k)
        out["idm"].append(idm); out["isin"].append(isin)
        out["d2"].append(d2); out["dr"].append(dr)
        print(f"dm41={dm:.4g} s={s0:.4g} asimov={scan['dchi2_2d'][idm, isin]:.2f} "
              f"q90 2d={np.quantile(d2, 0.9):.2f} raster={np.quantile(dr, 0.9):.2f}", flush=True)

    print(f"fits {A.nfit}, failed {A.nfail}", flush=True)
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    np.savez_compressed(f"{args.outdir}/task_{args.task:04d}.npz", nfail=A.nfail, nfit=A.nfit,
                        **{k: np.asarray(v) for k, v in out.items()})
