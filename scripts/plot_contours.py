#!/usr/bin/env python
"""Collect FC toys and draw templates, critical values and exclusion contours."""
import argparse
import glob

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from renelim.templates import load_templates

WILKS = {"raster": {0.90: 2.706, 0.95: 3.841}, "2d": {0.90: 4.605, 0.95: 5.991}}

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-t", "--templates", default="results/templates.npz")
ap.add_argument("-s", "--scan", default="results/scan.npz")
ap.add_argument("--fc", default="results/fc/task_*.npz")
ap.add_argument("--cl", type=float, default=0.90)
ap.add_argument("-o", "--outdir", default="results")
args = ap.parse_args()

tpl = load_templates(args.templates)
scan = dict(np.load(args.scan))
dm, s = scan["dm41"], scan["sin14"]
ns = s > 0

# ---- FC critical values: NaN where no toys were run
crit = {"2d": np.full(scan["nll"].shape, np.nan), "raster": np.full(scan["nll"].shape, np.nan)}
ntoys, nfail = 0, 0
for f in sorted(glob.glob(args.fc)):
    r = np.load(f)
    nfail += int(r["nfail"])
    for idm, isin, d2, dr in zip(r["idm"], r["isin"], r["d2"], r["dr"]):
        crit["2d"][idm, isin] = np.quantile(d2, args.cl)
        crit["raster"][idm, isin] = np.quantile(dr, args.cl)
        ntoys += len(d2)
nfc = np.isfinite(crit["2d"]).sum()
print(f"FC points: {nfc}, toys: {ntoys}, failed fits: {nfail}")


def margin(dchi2, c):
    """dchi2 - crit; points without toys keep only the sign (far from contour)."""
    z = dchi2 - c
    miss = ~np.isfinite(z)
    z[miss] = np.where(dchi2[miss] > np.nanmax(c), 1.0, -1.0)
    return z


# ---- templates
e = tpl["reco_edges"]
ec = 0.5 * (e[:-1] + e[1:])
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].stairs(tpl["T0"][0], e, label="no sterile")
for i in (5, 15, 25, 39):
    ax[0].stairs(tpl["T0"][0] - tpl["D"][0, i], e, label=f"full, dm41={dm[i]:.2g}")
ax[0].set(xlabel="prompt energy [MeV]", ylabel="events / 0.1 MeV", title="templates (s = 1)")
ax[0].legend(fontsize=7)
for i in (5, 15, 25, 39):
    ax[1].plot(ec, 1 - 0.1 * tpl["D"][0, i] / tpl["T0"][0], label=f"dm41={dm[i]:.2g}")
ax[1].set(xlabel="prompt energy [MeV]", ylabel="ratio to no sterile", title="sin^2 2theta14 = 0.1")
ax[1].legend(fontsize=7)
fig.tight_layout()
fig.savefig(f"{args.outdir}/templates.png", dpi=130)

# ---- critical values
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
S, M = np.meshgrid(s[ns], dm)
for a, key in zip(ax, ("raster", "2d")):
    pc = a.pcolormesh(S, M, crit[key][:, ns], shading="nearest", cmap="viridis")
    fig.colorbar(pc, ax=a, label=f"FC {args.cl:.0%} critical dchi2")
    a.set(xscale="log", yscale="log", xlabel="sin^2 2theta14", title=f"{key} (Wilks {WILKS[key][args.cl]})")
ax[0].set_ylabel("dm41 [eV^2]")
fig.tight_layout()
fig.savefig(f"{args.outdir}/fc_crit.png", dpi=130)

# ---- contours
fig, ax = plt.subplots(figsize=(6.2, 5.4))
lines = [
    ("raster", WILKS["raster"][args.cl], "raster, Wilks", "C0", "--"),
    ("raster", crit["raster"], "raster, FC", "C0", "-"),
    ("2d", WILKS["2d"][args.cl], "2D, Wilks", "C3", "--"),
    ("2d", crit["2d"], "2D, FC", "C3", "-"),
]
for key, c, label, col, ls in lines:
    d = scan["dchi2_raster" if key == "raster" else "dchi2_2d"][:, ns]
    z = d - c if np.isscalar(c) else margin(d, c[:, ns])
    ax.contour(S, M, z, levels=[0.0], colors=col, linestyles=ls)
    ax.plot([], [], color=col, ls=ls, label=label)
ax.set(xscale="log", yscale="log", xlabel=r"$\sin^2 2\theta_{14}$", ylabel=r"$\Delta m^2_{41}$ [eV$^2$]",
       title=f"RENE expected {args.cl:.0%} CL exclusion (Asimov, test inputs)")
ax.text(0.02, 0.02, f"{tpl['T0'][0].sum():.0f} IBD, no background\nnorm 5%, E-scale 1%",
        transform=ax.transAxes, fontsize=8)
ax.legend(loc="upper right", fontsize=8)
fig.tight_layout()
fig.savefig(f"{args.outdir}/contours.png", dpi=130)
print(f"saved {args.outdir}/templates.png, fc_crit.png, contours.png")
