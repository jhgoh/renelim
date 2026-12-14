import numpy as np
import pytest
from scipy.integrate import quad

from renelim.config import load_config, make_edges
from renelim.physics import K_OSC, osc_bin_integrals
from renelim.response import build_response, gaussian_response
from renelim.templates import CoreSpectra, build_templates


@pytest.fixture(scope="module")
def cfg():
    return load_config("config.yaml")


@pytest.fixture(scope="module")
def tpl(cfg):
    small = dict(cfg, templates={"dm41": dict(cfg["templates"]["dm41"], n=41)})
    return build_templates(small)


@pytest.mark.parametrize("k", [0.0, 0.5, 5.0, 60.0, 300.0, 3000.0, 2.0e4])
def test_osc_bin_integral_matches_quad(k):
    edges = np.array([2.0, 2.025, 3.0, 3.1, 7.975, 8.0])
    g = np.array([1.0, 0.9, 0.5, 0.45, 0.02, 0.019])
    got = osc_bin_integrals(edges, g, [k])[0]
    for i in range(len(edges) - 1):
        e0, e1 = edges[i], edges[i + 1]
        b = (g[i + 1] - g[i]) / (e1 - e0)
        a = g[i] - b * e0
        ref, _ = quad(lambda e: (a + b * e) * np.sin(k / e) ** 2, e0, e1,
                      limit=20000, epsabs=1e-13, epsrel=1e-11)
        assert got[i] == pytest.approx(ref, rel=1e-7, abs=1e-12)


@pytest.mark.parametrize("dm2", [0.1, 1.0, 10.0])
def test_linear_envelope_is_accurate(cfg, dm2):
    """Linear-in-bin envelope vs exact log-interpolated envelope, near core."""
    from renelim.templates import envelope
    edges = make_edges(cfg["binning"]["true_energy"])
    r = cfg["reactors"][0]
    c = CoreSpectra(cfg, r, edges, seed=1)
    L = np.sum(c.L * c.wL)
    k = K_OSC * dm2 * L
    got = osc_bin_integrals(edges, c.g_edges, [k])[0]
    sel = slice(0, len(got), 17)
    for i in range(len(got))[sel]:
        e0, e1 = edges[i], edges[i + 1]
        f = lambda e: envelope(cfg, r["fractions"], np.array([e]))[0] * np.sin(k / e) ** 2
        ref, _ = quad(f, e0, e1, limit=2000, epsrel=1e-10)
        assert got[i] == pytest.approx(ref, rel=2e-3)


def test_response_columns(cfg):
    b = cfg["binning"]
    te, re = make_edges(b["true_energy"]), make_edges(b["prompt_energy"])
    R = gaussian_response(te, re, cfg["detector"]["resolution"])
    assert np.all(R >= 0)
    col = R.sum(axis=0)
    assert np.all(col <= 1 + 1e-12)
    ec = 0.5 * (te[:-1] + te[1:]) - 0.782
    inside = (ec > re[0] + 1.0) & (ec < re[-1] - 1.0)  # > 6 sigma from window edges
    assert np.allclose(col[inside], 1.0, atol=1e-6)


def test_response_matrix_path(cfg, tmp_path):
    b = cfg["binning"]
    te, re = make_edges(b["true_energy"]), make_edges(b["prompt_energy"])
    res = cfg["detector"]["resolution"]
    R = gaussian_response(te, re, res)
    f = tmp_path / "resp.npz"
    np.savez(f, R=R, true_edges=te, reco_edges=re)
    mcfg = dict(cfg, _base=str(tmp_path),
                detector=dict(cfg["detector"], response={"type": "matrix", "file": "resp.npz"}))
    assert np.array_equal(build_response(mcfg, te, re), R)
    # escale by shifting the reco axis ~ the Gaussian with a shifted mean
    up = build_response(mcfg, te, re, 0.01)
    ref = gaussian_response(te, re, res, 0.01)
    ec = 0.5 * (te[:-1] + te[1:]) - 0.782
    inside = (ec > 2.5) & (ec < 6.0)
    mean = lambda M: (0.5 * (re[:-1] + re[1:])) @ M[:, inside] / M[:, inside].sum(axis=0)
    assert np.allclose(mean(up), mean(ref), atol=2e-3)
    np.savez(f, R=R, true_edges=te, reco_edges=re + 0.05)
    with pytest.raises(ValueError, match="reco_edges"):
        build_response(mcfg, te, re)


def test_full_oscillation_positive(tpl):
    assert np.all(tpl["T0"][0] - tpl["D"][0] > 0)


def test_high_dm_averages_to_half(tpl):
    frac = tpl["D"][0, -1].sum() / tpl["T0"][0].sum()
    assert frac == pytest.approx(0.5, abs=0.01)


def test_model_expected_matches_templates(tpl):
    """pyhf rates equal T0 - s D, also between template grid points."""
    from renelim.stats import Analysis
    A = Analysis(tpl, 0.05)
    for dm in (tpl["dm41"][0], 0.7, tpl["dm41"][20], 9.0):
        D = A.tset.D_at(dm)
        for s in (0.0, 0.1, 1.0):
            assert np.allclose(A.expected([0.0, s, 0.0], dm), tpl["T0"][0] - s * D[0], rtol=1e-10)


def test_template_interpolation_hits_grid(tpl):
    from renelim.templates import TemplateSet
    ts = TemplateSet(tpl)
    for i in (0, 7, 40):
        assert np.allclose(ts.D_at(ts.dm[i]), tpl["D"][:, i], rtol=1e-10)


def test_global_min_not_above_grid_fits(tpl):
    """dm41-profiled minimum is at least as low as Minuit fits on the grid."""
    from renelim.stats import Analysis
    A = Analysis(tpl, 0.05)
    rng = np.random.default_rng(1)
    for s0, dm in ((0.0, 1.0), (0.03, 1.0), (0.3, 0.2)):
        x = A.sample(np.array([0.0, s0, 0.0]), dm, 1, rng)[0]
        F = min(A.fit(x, d)[0] for d in A.tset.dm)
        assert A.global_min(x)[0] <= F + 1e-3


@pytest.mark.parametrize("escale", [0.01, -0.01])
def test_scale_reco_window_edges(cfg, escale):
    """A matrix filled up to both ends of the reco window: the scaled edge bins take
    in what the Gaussian would bring in from outside the window."""
    from renelim.response import scale_reco
    b = cfg["binning"]
    te, re = make_edges(b["true_energy"]), make_edges(b["prompt_energy"])
    res = cfg["detector"]["resolution"]
    R = gaussian_response(te, re, res)
    ec = 0.5 * (te[:-1] + te[1:])
    w = (ec - 1.8) ** 2 * np.exp(-0.75 * ec)   # reactor-like spectrum
    got = scale_reco(R, re, escale) @ w
    ref = gaussian_response(te, re, res, escale) @ w
    assert np.allclose(got[[0, 1, -2, -1]], ref[[0, 1, -2, -1]], rtol=0.02)


def test_wide_reco_matrix(cfg, tmp_path):
    """A matrix on a wider reco axis: the window rows without a shift, and the exact
    Gaussian edge bins with one (events from outside the window come in)."""
    b = cfg["binning"]
    te, re = make_edges(b["true_energy"]), make_edges(b["prompt_energy"])
    wide = np.round(np.arange(re[0] - 0.6, re[-1] + 1.0 + 1e-9, re[1] - re[0]), 10)
    res = cfg["detector"]["resolution"]
    f = tmp_path / "wide.npz"
    np.savez(f, R=gaussian_response(te, wide, res), true_edges=te, reco_edges=wide)
    mcfg = dict(cfg, _base=str(tmp_path),
                detector=dict(cfg["detector"], response={"type": "matrix", "file": "wide.npz"}))
    assert np.allclose(build_response(mcfg, te, re), gaussian_response(te, re, res), rtol=0, atol=1e-12)
    ec = 0.5 * (te[:-1] + te[1:])
    w = (ec - 1.8) ** 2 * np.exp(-0.75 * ec)
    for es in (0.01, -0.01):
        got, ref = build_response(mcfg, te, re, es) @ w, gaussian_response(te, re, res, es) @ w
        assert np.allclose(got[[0, -1]], ref[[0, -1]], rtol=8e-3)   # in-bin uniform spreading
