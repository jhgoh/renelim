"""Detector response: true E_nu bins -> prompt-energy bins.

R[r, b] = P(prompt in reco bin r | E_nu in true bin b). Columns are not
renormalised: events leaving the reco range are lost, as in a real
selection window. Two sources (detector.response.type in the config):
  gaussian  analytic, detector.resolution {a, b, c[, gain, offset]}
  matrix    MC matrix from an npz file (keys R, true_edges, reco_edges):
            response.file, or response.matrices[response.use]. Its reco axis may
            be wider than the config window (recommended): the energy scale is
            applied on the full axis, then the window is cut
"""
import os

import numpy as np
from scipy.special import erf

from .physics import E_PROMPT_OFFSET


def gaussian_response(true_edges, reco_edges, res, escale=0.0):
    """Gaussian response at the true-bin centres.

    Prompt mean = (gain * (E_nu - 0.782) + offset) * (1 + escale), gain 1 and
    offset 0 by default; sigma from res {a, b, c} evaluated at the mean.
    """
    ec = 0.5 * (true_edges[:-1] + true_edges[1:])
    ep = ec - E_PROMPT_OFFSET
    mu = (res.get("gain", 1.0) * ep + res.get("offset", 0.0)) * (1.0 + escale)
    mu_pos = np.clip(mu, 1e-6, None)
    sig = np.sqrt(res["a"] ** 2 * mu_pos + res["b"] ** 2 * mu_pos**2 + res["c"] ** 2)
    z = (reco_edges[:, None] - mu[None, :]) / (np.sqrt(2.0) * sig[None, :])
    cdf = 0.5 * (1.0 + erf(z))
    return np.diff(cdf, axis=0)


def load_response_matrix(path, true_edges, reco_edges, atol=1e-6):
    """R and its reco edges from an npz file. The true edges must equal the config
    binning; the reco edges must equal it or contain it as a run of the same bins
    (a wider axis, so that an energy-scale shift takes in events from outside the
    window). Returns R, its reco edges and the row slice of the config window."""
    with np.load(path) as f:
        R, te, re = np.asarray(f["R"], float), f["true_edges"], f["reco_edges"]
    if te.shape != true_edges.shape or not np.allclose(te, true_edges, rtol=0, atol=atol):
        raise ValueError(f"{path}: true_edges differ from the config binning "
                         f"({te.size - 1} bins {te[0]}-{te[-1]} vs "
                         f"{true_edges.size - 1} bins {true_edges[0]}-{true_edges[-1]})")
    if R.shape != (re.size - 1, te.size - 1):
        raise ValueError(f"{path}: R shape {R.shape}, expected {(re.size - 1, te.size - 1)}")
    i = int(np.argmin(np.abs(re - reco_edges[0])))
    rows = slice(i, i + reco_edges.size - 1)
    if i + reco_edges.size > re.size or not np.allclose(re[i:i + reco_edges.size], reco_edges,
                                                        rtol=0, atol=atol):
        raise ValueError(f"{path}: reco_edges ({re.size - 1} bins {re[0]}-{re[-1]}) do not contain "
                         f"the config binning ({reco_edges.size - 1} bins {reco_edges[0]}-{reco_edges[-1]})")
    return R, re, rows


def _extrapolate(edge, inner, k):
    """k rows beyond an edge row: edge * (edge / inner)^j, j = 1..k, ratio capped at 1."""
    with np.errstate(divide="ignore", invalid="ignore"):
        q = np.where(inner > 0, edge / inner, 1.0)
    q = np.clip(q, 0.0, 1.0)
    return edge[None, :] * q[None, :] ** np.arange(1, k + 1)[:, None]


def scale_reco(R, reco_edges, escale):
    """Shift the reco axis of R by E -> E (1 + escale).

    The content of each reco bin is spread uniformly over its scaled image and
    rebinned. Beyond the outermost filled rows (the ends of the reco axis, or empty
    rows of a matrix that stops at the selection window) each column is extrapolated
    log-linearly from its two outermost rows (flat where that would grow), over as
    many bins as the shift needs, so a scaled edge takes in what it would from just
    outside. Nothing is put outside the original filled rows.
    """
    if escale == 0.0:
        return R.copy()
    filled = np.flatnonzero(R.sum(axis=1) > 0)
    if not filled.size:
        return R.copy()
    i0, i1 = filled[0], filled[-1]
    e = reco_edges[i0:i1 + 2]
    w0, w1 = e[1] - e[0], e[-1] - e[-2]
    shift = abs(escale) * max(abs(e[0]), abs(e[-1])) / min(1.0, 1.0 + escale)
    k0, k1 = int(np.ceil(shift / w0)) + 1, int(np.ceil(shift / w1)) + 1
    ext = np.concatenate([e[0] - w0 * np.arange(k0, 0, -1), e, e[-1] + w1 * np.arange(1, k1 + 1)])
    Rp = np.vstack([_extrapolate(R[i0], R[i0 + 1] if i1 > i0 else R[i0], k0)[::-1],
                    R[i0:i1 + 1], _extrapolate(R[i1], R[i1 - 1] if i1 > i0 else R[i1], k1)])
    lo, hi = ext[:-1] * (1 + escale), ext[1:] * (1 + escale)
    a = np.maximum(lo[:, None], reco_edges[None, :-1])
    b = np.minimum(hi[:, None], reco_edges[None, 1:])
    W = np.clip(b - a, 0, None) / (hi - lo)[:, None]   # W[r_ext, r_new]
    out = W.T @ Rp
    out[:i0] = 0.0
    out[i1 + 1:] = 0.0
    return out


def build_response(cfg, true_edges, reco_edges, escale=0.0):
    """Response for cfg["detector"] (type gaussian by default)."""
    det = cfg["detector"]
    rcfg = det.get("response") or {"type": "gaussian"}
    kind = rcfg.get("type", "gaussian")
    if kind == "gaussian":
        return gaussian_response(true_edges, reco_edges, det["resolution"], escale)
    if kind == "matrix":
        f = rcfg.get("file") or rcfg["matrices"][rcfg["use"]]
        path = os.path.join(cfg.get("_base", "."), os.path.expanduser(f))
        R, re, rows = load_response_matrix(path, true_edges, reco_edges)
        return scale_reco(R, re, escale)[rows]   # shift on the full axis, then cut the window
    raise ValueError(f"detector.response.type {kind!r}: gaussian or matrix")
