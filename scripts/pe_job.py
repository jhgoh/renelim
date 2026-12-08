#!/usr/bin/env python
"""Null (s = 0) pseudo-experiments for sensitivity bands: dchi2 raster and
2D on the scan grid for each pseudo-experiment (one slurm array task)."""
import argparse
from pathlib import Path

import numpy as np

from renelim.config import load_config
from renelim.stats import Analysis
from renelim.templates import load_templates

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-c", "--config", default="config.yaml")
ap.add_argument("-t", "--templates", default="results/templates.npz")
ap.add_argument("-s", "--scan", default="results/scan.npz")
ap.add_argument("--task", type=int, required=True)
ap.add_argument("--ntasks", type=int, required=True)
ap.add_argument("--npe", type=int, default=1000, help="total over all tasks")
ap.add_argument("-o", "--outdir", default="results/pe")
args = ap.parse_args()

cfg = load_config(args.config)
A = Analysis(load_templates(args.templates), cfg["systematics"]["norm"])
scan = dict(np.load(args.scan))
dm, sin14 = scan["dm41"], scan["sin14"]
k = cfg["scan"]["candidates"]

out = {"ipe": [], "dchi2_2d": [], "dchi2_raster": [], "dm_hat": [], "s_hat": []}
for ipe in range(args.task, args.npe, args.ntasks):
    rng = np.random.default_rng([22, ipe])
    x = A.sample(np.zeros(3), dm[0], 1, rng)[0]  # s = 0: dm41 irrelevant
    r = A.grid(x, dm, sin14, k=k)
    out["ipe"].append(ipe)
    out["dchi2_2d"].append(r["dchi2_2d"].astype(np.float32))
    out["dchi2_raster"].append(r["dchi2_raster"].astype(np.float32))
    out["dm_hat"].append(r["dm_hat"]); out["s_hat"].append(r["s_hat"])
    print(f"pe {ipe}: s_hat={r['s_hat']:.3g} dm_hat={r['dm_hat']:.3g}", flush=True)

print(f"fits {A.nfit}, failed {A.nfail}", flush=True)
Path(args.outdir).mkdir(parents=True, exist_ok=True)
np.savez_compressed(f"{args.outdir}/task_{args.task:04d}.npz", nfail=A.nfail, nfit=A.nfit,
                    **{k: np.asarray(v) for k, v in out.items()})
