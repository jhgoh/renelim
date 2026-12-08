#!/usr/bin/env python
"""FC critical values, Asimov contours and pseudo-experiment sensitivity bands.

Upper limit at a dm41 point: the s above which every grid point is excluded
(dchi2 > critical value), interpolated in log s between grid points. FC
critical values exist only where toys were run (Asimov 2D dchi2 in the fc
window); elsewhere in the row the nearest computed value is used and the
limits that depend on such a filled value are counted.
"""
import argparse
import glob

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from renelim.templates import load_templates  # noqa: E402

WILKS = {"raster": {0.90: 2.706, 0.95: 3.841}, "2d": {0.90: 4.605, 0.95: 5.991}}


def crit_map(pattern, shape, cl):
    crit = {"2d": np.full(shape, np.nan), "raster": np.full(shape, np.nan)}
    nfail = nfit = ntoys = 0
    for f in sorted(glob.glob(pattern)):
        r = np.load(f)
        nfail += int(r["nfail"]); nfit += int(r["nfit"]) if "nfit" in r else 0
        for i, j, d2, dr in zip(r["idm"], r["isin"], r["d2"], r["dr"]):
            crit["2d"][i, j] = np.quantile(d2, cl)
            crit["raster"][i, j] = np.quantile(dr, cl)
            ntoys += len(d2)
    return crit, dict(nfail=nfail, nfit=nfit, ntoys=ntoys)


def fill_rows(c, fallback):
    """Fill NaNs along s with the nearest computed value in the row."""
    out, filled = c.copy(), ~np.isfinite(c)
    for i, row in enumerate(c):
        ok = np.flatnonzero(np.isfinite(row))
        if ok.size == 0:
            out[i] = fallback
            continue
        near = ok[np.abs(np.arange(row.size)[:, None] - ok[None, :]).argmin(axis=1)]
        out[i] = row[near]
    return out, filled


def limits(dchi2, crit, s, filled=None):
    """Upper limits per dm row. dchi2, crit: (ndm, ns) with s[0] = 0.
    Returns (limit, used_filled); limit = nan if nothing is excluded."""
    z = dchi2 - crit
    lim = np.full(len(z), np.nan)
    used = np.zeros(len(z), bool)
    for i, zi in enumerate(z):
        allowed = np.flatnonzero(zi <= 0)
        if allowed.size == 0:
            lim[i] = 0.0
            continue
        j = allowed[-1]
        if j == len(s) - 1:
            continue
        a, b = zi[j], zi[j + 1]
        x0, x1 = (np.log(s[j]), np.log(s[j + 1])) if j > 0 else (np.log(s[1]) - 3, np.log(s[1]))
        lim[i] = np.exp(x0 + (x1 - x0) * (-a) / (b - a))
        if filled is not None:
            used[i] = filled[i, j] or filled[i, j + 1]
    return lim, used


ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-t", "--templates", default="results/templates.npz")
ap.add_argument("-s", "--scan", default="results/scan.npz")
ap.add_argument("--fc", default="results/fc*/task_*.npz")
ap.add_argument("--pe", default="results/pe/task_*.npz")
ap.add_argument("--v1", default="results/v1", help="first-round results for comparison")
ap.add_argument("--cl", type=float, default=0.90)
ap.add_argument("-o", "--outdir", default="results")
args = ap.parse_args()
cl = args.cl

tpl = load_templates(args.templates)
scan = dict(np.load(args.scan))
dm, s = scan["dm41"], scan["sin14"]
crit, info = crit_map(args.fc, scan["nll"].shape, cl)
print(f"FC points {np.isfinite(crit['2d']).sum()}, toys {info['ntoys']}, "
      f"fits {info['nfit']}, failed {info['nfail']}")
cfill = {k: fill_rows(crit[k], WILKS[k][cl]) for k in crit}

# ---- pseudo-experiments
pe = {"2d": [], "raster": []}
nfail_pe = nfit_pe = 0
for f in sorted(glob.glob(args.pe)):
    r = np.load(f)
    pe["2d"].append(r["dchi2_2d"]); pe["raster"].append(r["dchi2_raster"])
    nfail_pe += int(r["nfail"]); nfit_pe += int(r["nfit"])
pe = {k: np.concatenate(v) for k, v in pe.items()}
npe = len(pe["2d"])
print(f"pseudo-experiments {npe}, fits {nfit_pe}, failed {nfail_pe}")

band, asimov, zero = {}, {}, {}
for key in ("raster", "2d"):
    for method in ("wilks", "fc"):
        c, filled = (WILKS[key][cl], None) if method == "wilks" else cfill[key]
        asimov[key, method] = limits(scan[f"dchi2_{key}"], c * np.ones_like(scan["nll"]), s)[0]
        L, U = zip(*(limits(d, c * np.ones_like(d), s, filled) for d in pe[key]))
        L, U = np.array(L), np.array(U)
        band[key, method] = np.nanquantile(L, [0.0228, 0.1587, 0.5, 0.8413, 0.9772], axis=0)
        # null pseudo-experiments rejecting s = 0 at one or more dm41 points
        c0 = (c * np.ones(len(dm)) if np.isscalar(c) else c[:, 0])
        zero[key, method] = np.mean(np.any(pe[key][:, :, 0] > c0, axis=1))
        print(f"{key} {method}: null pseudo-experiments rejecting s = 0: {zero[key, method]:.1%}")
        if method == "fc":
            print(f"{key} FC: limits using a filled critical value: {U.mean():.2%} "
                  f"(per-dm max {U.mean(axis=0).max():.2%}); no limit below 1: "
                  f"{np.isnan(L).mean():.2%}")

# ---- first-round (40-point grid) results
v1 = None
try:
    sv = dict(np.load(f"{args.v1}/scan.npz"))
    cv, _ = crit_map(f"{args.v1}/fc/task_*.npz", sv["nll"].shape, cl)
    v1 = {"dm": sv["dm41"]}
    for key in ("raster", "2d"):
        v1[key] = limits(sv[f"dchi2_{key}"], fill_rows(cv[key], WILKS[key][cl])[0], sv["sin14"])[0]
except FileNotFoundError:
    pass

# ---- templates
e = tpl["reco_edges"]
ec = 0.5 * (e[:-1] + e[1:])
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].stairs(tpl["T0"][0], e, label="no sterile")
for d in (0.1, 0.5, 2.0, 8.0):
    i = np.argmin(np.abs(np.log(tpl["dm41"] / d)))
    ax[0].stairs(tpl["T0"][0] - tpl["D"][0, i], e, label=f"s=1, dm41={tpl['dm41'][i]:.2g}")
    ax[1].plot(ec, 1 - 0.1 * tpl["D"][0, i] / tpl["T0"][0], label=f"dm41={tpl['dm41'][i]:.2g}")
ax[0].set(xlabel="prompt energy [MeV]", ylabel="events / 0.1 MeV", title="templates")
ax[1].set(xlabel="prompt energy [MeV]", ylabel="ratio to no sterile", title="sin^2 2theta14 = 0.1")
for a in ax:
    a.legend(fontsize=7)
fig.tight_layout()
fig.savefig(f"{args.outdir}/templates.png", dpi=130)

# ---- critical values
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
S, M = np.meshgrid(s[1:], dm)
for a, key in zip(ax, ("raster", "2d")):
    pc = a.pcolormesh(S, M, crit[key][:, 1:], shading="nearest", cmap="viridis")
    fig.colorbar(pc, ax=a, label=f"FC {cl:.0%} critical dchi2")
    a.plot(asimov[key, "fc"], dm, "w-", lw=1)
    a.set(xscale="log", yscale="log", xlabel="sin^2 2theta14",
          title=f"{key} (Wilks {WILKS[key][cl]}); white: Asimov FC limit")
ax[0].set_ylabel("dm41 [eV^2]")
fig.tight_layout()
fig.savefig(f"{args.outdir}/fc_crit.png", dpi=130)

# ---- Asimov contours, with first-round results
fig, ax = plt.subplots(figsize=(6.4, 5.6))
sty = {("raster", "wilks"): ("C0", "--"), ("raster", "fc"): ("C0", "-"),
       ("2d", "wilks"): ("C3", "--"), ("2d", "fc"): ("C3", "-")}
for (key, method), (col, ls) in sty.items():
    ax.plot(asimov[key, method], dm, color=col, ls=ls, label=f"{key}, {method.upper() if method == 'fc' else 'Wilks'}")
if v1 is not None:
    for key, col in (("raster", "C0"), ("2d", "C3")):
        ax.plot(v1[key], v1["dm"], color=col, ls=":", lw=1, label=f"{key}, FC, 40-pt grid (v1)")
ax.set(xscale="log", yscale="log", xlim=(2e-3, 1), xlabel=r"$\sin^2 2\theta_{14}$",
       ylabel=r"$\Delta m^2_{41}$ [eV$^2$]", title=f"Asimov {cl:.0%} CL exclusion (test inputs)")
ax.legend(fontsize=7, loc="upper right")
fig.tight_layout()
fig.savefig(f"{args.outdir}/contours.png", dpi=130)

# ---- sensitivity bands
fig, ax = plt.subplots(1, 2, figsize=(12, 5.6), sharey=True)
for a, key in zip(ax, ("2d", "raster")):
    q = band[key, "fc"]
    a.fill_betweenx(dm, q[0], q[4], color="#f6d55c", label=r"FC $\pm2\sigma$")
    a.fill_betweenx(dm, q[1], q[3], color="#3caea3", label=r"FC $\pm1\sigma$")
    a.plot(q[2], dm, "k-", label="FC median")
    a.plot(asimov[key, "fc"], dm, "r:", label="FC, Asimov")
    a.plot(band[key, "wilks"][2], dm, "k--", lw=1, label="Wilks median")
    a.set(xscale="log", yscale="log", xlim=(2e-3, 1), xlabel=r"$\sin^2 2\theta_{14}$",
          title=f"{key}: {cl:.0%} CL sensitivity, {npe} null pseudo-experiments")
    a.legend(fontsize=8, loc="lower right",
             title=f"s = 0 rejected: FC {zero[key, 'fc']:.0%}, Wilks {zero[key, 'wilks']:.0%}",
             title_fontsize=8)
ax[0].set_ylabel(r"$\Delta m^2_{41}$ [eV$^2$]")
fig.tight_layout()
fig.savefig(f"{args.outdir}/bands.png", dpi=130)

np.savez_compressed(f"{args.outdir}/limits.npz", dm41=dm, cl=cl,
                    **{f"asimov_{k}_{m}": v for (k, m), v in asimov.items()},
                    **{f"band_{k}_{m}": v for (k, m), v in band.items()})
print(f"saved {args.outdir}/templates.png, fc_crit.png, contours.png, bands.png, limits.npz")
