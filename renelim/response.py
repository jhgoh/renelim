"""Detector response: true E_nu bins -> prompt-energy bins."""
import numpy as np
from scipy.special import erf

from .physics import E_PROMPT_OFFSET


def gaussian_response(true_edges, reco_edges, res, escale=0.0):
    """R[r, b] = P(prompt in reco bin r | E_nu at true bin b centre).

    Prompt mean = (E_nu - 0.782) * (1 + escale); sigma from res {a, b, c}
    evaluated at the mean. Columns are not renormalised: events leaving the
    reco range are lost, as in a real selection window.
    """
    ec = 0.5 * (true_edges[:-1] + true_edges[1:])
    mu = (ec - E_PROMPT_OFFSET) * (1.0 + escale)
    mu_pos = np.clip(mu, 1e-6, None)
    sig = np.sqrt(res["a"] ** 2 * mu_pos + res["b"] ** 2 * mu_pos**2 + res["c"] ** 2)
    z = (reco_edges[:, None] - mu[None, :]) / (np.sqrt(2.0) * sig[None, :])
    cdf = 0.5 * (1.0 + erf(z))
    return np.diff(cdf, axis=0)
