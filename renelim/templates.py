"""Prompt-energy templates per Delta m^2_41.

Prediction:  N = T0 - s * D(dm41),  s = sin^2(2 theta_14)
  T0      = sum_c K_c R [G_c - sin^2(2 theta_13) O_c(dm31)]
  D(dm41) = sum_c K_c R O_c(dm41)
with G_c the bin-integrated envelope and O_c(dm) the bin-integrated
g(E) sin^2(1.267 dm L/E), averaged over the core-c baseline distribution.
The cos^4(theta_14) factor on the theta_13 term is dropped (O(1e-6) at RENE).
"""
import numpy as np

from .config import load_table, make_edges, make_grid
from .geometry import baseline_distribution
from .physics import (K_OSC, envelope_bin_integrals, interp_lin, interp_loglin,
                      osc_bin_integrals)
from .response import gaussian_response

MEV_TO_J = 1.602176634e-13
XSEC_UNIT = 1e-41  # cm^2


def envelope(cfg, fractions, energies):
    """g(E) = sum_i f_i phi_i(E) * xsec(E), in [1/fission/MeV * 1e-41 cm^2]."""
    base = cfg["_base"]
    ph = cfg["physics"]
    flux = np.zeros_like(energies)
    for iso, frac in fractions.items():
        x, y = load_table(ph["isotope_flux"][iso], base)
        flux += frac * interp_loglin(energies, x, y)
    xs_x, xs_y = load_table(ph["ibd_xsec"], base)
    return flux * interp_lin(energies, xs_x, xs_y)


def core_scale(cfg, reactor, inv_l2):
    """K_c: number of events per unit of bin-integrated g."""
    det = cfg["detector"]
    efiss = sum(f * cfg["physics"]["fission_energy"][iso]
                for iso, f in reactor["fractions"].items())
    fiss_rate = reactor["power"] * 1e9 / (efiss * MEV_TO_J)
    seconds = det["live_days"] * 86400.0
    flux_geom = inv_l2 * 1e-4 / (4.0 * np.pi)  # m^-2 -> cm^-2
    # float(): PyYAML reads "2.1e28" (no sign in exponent) as a string
    return (fiss_rate * seconds * float(det["n_protons"]) * float(det["efficiency"])
            * flux_geom * XSEC_UNIT)


class CoreSpectra:
    """True-energy quantities for one core, independent of the response."""

    def __init__(self, cfg, reactor, true_edges, seed):
        bcfg = cfg["binning"]
        self.name = reactor["name"]
        self.L, self.wL, inv_l2 = baseline_distribution(
            reactor["position"], cfg["core"], cfg["detector"],
            bcfg["baseline_samples"], bcfg["baseline_bin"], seed=seed)
        self.K = core_scale(cfg, reactor, inv_l2)
        self.true_edges = true_edges
        self.g_edges = envelope(cfg, reactor["fractions"], true_edges)
        self.G = envelope_bin_integrals(true_edges, self.g_edges)

    def osc(self, dm2):
        """Baseline-averaged bin integrals of g sin^2(K dm2 L/E), shape (nb,)."""
        k = K_OSC * dm2 * self.L
        return self.wL @ osc_bin_integrals(self.true_edges, self.g_edges, k)


class DeficitTemplates:
    """Cores, response and theta13 reference spectrum; D(dm41) on demand."""

    def __init__(self, cfg):
        bcfg = cfg["binning"]
        self.true_edges = make_edges(bcfg["true_energy"])
        self.reco_edges = make_edges(bcfg["prompt_energy"])
        res = cfg["detector"]["resolution"]
        es = cfg["systematics"]["escale"]
        self.resp = np.stack([gaussian_response(self.true_edges, self.reco_edges, res, e)
                              for e in (0.0, +es, -es)])  # nominal, up, down
        self.cores = [CoreSpectra(cfg, r, self.true_edges, seed=i + 1)
                      for i, r in enumerate(cfg["reactors"])]

    def D(self, dm41):
        """(3, len(dm41), nreco) deficit templates at s = 1."""
        d_true = np.stack([sum(c.K * c.osc(dm) for c in self.cores) for dm in dm41])
        return np.einsum("vrb,mb->vmr", self.resp, d_true)


def build_templates(cfg):
    dm41 = make_grid(cfg["templates"]["dm41"])
    s13 = cfg["physics"]["oscillation"]["sin13"][0]
    dm31 = cfg["physics"]["oscillation"]["dm31"][0]
    dt = DeficitTemplates(cfg)
    cores, resp = dt.cores, dt.resp
    true_edges, reco_edges = dt.true_edges, dt.reco_edges

    t0_true = sum(c.K * (c.G - s13 * c.osc(dm31)) for c in cores)
    T0 = np.einsum("vrb,b->vr", resp, t0_true)
    D = dt.D(dm41)

    return {
        "true_edges": true_edges, "reco_edges": reco_edges,
        "dm41": dm41,
        "T0": T0, "D": D,
        "core_names": np.array([c.name for c in cores]),
        "core_events_true": np.array([c.K * c.G.sum() for c in cores]),
        "core_mean_L": np.array([np.sum(c.L * c.wL) for c in cores]),
    }


class TemplateSet:
    """T0 and D on a log-uniform dm41 grid; D linear in log dm in between."""

    def __init__(self, tpl):
        self.T0 = np.asarray(tpl["T0"], dtype=float)
        self.dm = np.asarray(tpl["dm41"], dtype=float)
        self.D = np.asarray(tpl["D"], dtype=float)  # (3, ndm, nreco)
        self.ldm = np.log(self.dm)
        step = np.diff(self.ldm)
        assert np.allclose(step, step[0], rtol=1e-6), "dm41 grid must be log-uniform"
        self.step = step[0]

    @property
    def dm_range(self):
        return self.dm[0], self.dm[-1]

    def D_at(self, dm):
        """D at one or more dm41 values: (3, nreco) or (3, len(dm), nreco)."""
        x = (np.log(dm) - self.ldm[0]) / self.step
        i = np.clip(np.floor(x).astype(int), 0, len(self.dm) - 2)
        w = np.clip(x - i, 0.0, 1.0)
        return (1 - w)[..., None] * self.D[:, i] + w[..., None] * self.D[:, i + 1]


def save_templates(path, tpl):
    np.savez_compressed(path, **tpl)


def load_templates(path):
    with np.load(path, allow_pickle=False) as f:
        return {k: f[k] for k in f.files}
