#!/usr/bin/env python
"""Feldman-Cousins toys for a chunk of grid points (one slurm array task)."""
import argparse
from pathlib import Path

import numpy as np

from renelim import stats
from renelim.config import load_config
from renelim.model import make_models
from renelim.templates import load_templates


def fc_points(scan, lo, hi):
    """Grid points whose Asimov 2D dchi2 lies in [lo, hi]; others are decided
    without toys (below lo: allowed, above hi: excluded)."""
    d = scan["dchi2_2d"]
    idx = np.argwhere((d >= lo) & (d <= hi))
    return [tuple(map(int, ij)) for ij in idx if scan["sin14"][ij[1]] > 0]


ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-c", "--config", default="config.yaml")
ap.add_argument("-t", "--templates", default="results/templates.npz")
ap.add_argument("-s", "--scan", default="results/scan.npz")
ap.add_argument("--task", type=int, required=True)
ap.add_argument("--ntasks", type=int, required=True)
ap.add_argument("--ntoys", type=int, default=300)
ap.add_argument("--lo", type=float, default=0.5)
ap.add_argument("--hi", type=float, default=25.0)
ap.add_argument("-o", "--outdir", default="results/fc")
args = ap.parse_args()

cfg = load_config(args.config)
tpl = load_templates(args.templates)
scan = dict(np.load(args.scan))
stats.set_backend()
models = make_models(tpl, cfg["systematics"]["norm"])

points = fc_points(scan, args.lo, args.hi)[args.task::args.ntasks]
out = {"idm": [], "isin": [], "d2": [], "dr": []}
for idm, isin in points:
    seed = 1000003 * idm + isin
    d2, dr = stats.fc_point(scan["data"], models, idm, tpl["sin14"][isin], args.ntoys, seed)
    out["idm"].append(idm); out["isin"].append(isin)
    out["d2"].append(d2); out["dr"].append(dr)
    print(f"dm41={tpl['dm41'][idm]:.4g} s={tpl['sin14'][isin]:.4g} "
          f"data={scan['dchi2_2d'][idm, isin]:.2f} q90={np.quantile(d2, 0.9):.2f}", flush=True)

print(f"failed fits: {stats.FAILED_FITS['n']}", flush=True)
Path(args.outdir).mkdir(parents=True, exist_ok=True)
np.savez_compressed(f"{args.outdir}/task_{args.task:04d}.npz", nfail=stats.FAILED_FITS["n"],
                    **{k: np.asarray(v) for k, v in out.items()})
