"""Flux, cross section and bin-integrated oscillation.

The oscillation factor sin^2(k/E), k = 1.267 dm^2[eV^2] L[m], is integrated
analytically inside each true-energy bin, with the smooth envelope
g(E) = flux(E) * xsec(E) taken as linear within the bin. This stays exact
when the oscillation goes through many periods inside one bin.
"""
import numpy as np
from scipy.special import sici

K_OSC = 1.267  # sin^2(K_OSC * dm2[eV^2] * L[m] / E[MeV])
E_PROMPT_OFFSET = 0.782  # E_p = E_nu - (m_n - m_p) + m_e [MeV], recoil ignored


def interp_loglin(x, xp, yp):
    """Log-linear interpolation; zero outside the table range."""
    x = np.asarray(x, dtype=float)
    y = np.exp(np.interp(x, xp, np.log(yp)))
    return np.where((x < xp[0] - 1e-12) | (x > xp[-1] + 1e-12), 0.0, y)


def interp_lin(x, xp, yp):
    x = np.asarray(x, dtype=float)
    y = np.interp(x, xp, yp)
    return np.where((x < xp[0] - 1e-12) | (x > xp[-1] + 1e-12), 0.0, y)


def _anti0(E, k):
    """Antiderivative of sin^2(k/E) dE."""
    t = 2.0 * k / E
    si, _ = sici(t)
    return 0.5 * E * (1.0 - np.cos(t)) - k * si


def _anti1(E, k):
    """Antiderivative of E sin^2(k/E) dE."""
    t = 2.0 * k / E
    _, ci = sici(t)
    return 0.25 * E * E * (1.0 - np.cos(t)) + 0.5 * k * E * np.sin(t) - k * k * ci


def osc_bin_integrals(edges, g_edges, k):
    """Integrals of g(E) sin^2(k/E) over each bin.

    edges: (nb+1,) bin edges [MeV]; g_edges: (nb+1,) envelope at edges,
    linear in between; k: (nk,) array of K_OSC*dm2*L. Returns (nk, nb).
    """
    edges = np.asarray(edges, dtype=float)
    k = np.atleast_1d(np.asarray(k, dtype=float))[:, None]
    e0, e1 = edges[:-1], edges[1:]
    g0, g1 = g_edges[:-1], g_edges[1:]
    beta = (g1 - g0) / (e1 - e0)
    alpha = g0 - beta * e0
    out = np.zeros((k.shape[0], e0.size))
    nz = k[:, 0] > 0
    if np.any(nz):
        kk = k[nz]
        i0 = _anti0(e1, kk) - _anti0(e0, kk)
        i1 = _anti1(e1, kk) - _anti1(e0, kk)
        out[nz] = alpha * i0 + beta * i1
    return out


def envelope_bin_integrals(edges, g_edges):
    """Integrals of the linear envelope over each bin, shape (nb,)."""
    return 0.5 * (g_edges[:-1] + g_edges[1:]) * np.diff(edges)
