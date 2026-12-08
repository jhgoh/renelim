"""Baseline distributions from core and detector geometry."""
import numpy as np


def _cylinder_points(rng, radius, length, n):
    """Uniform points in a cylinder along local z; returns (x, y, z, r)."""
    z = rng.uniform(-length / 2, length / 2, n)
    phi = rng.uniform(0, 2 * np.pi, n)
    r = radius * np.sqrt(rng.uniform(0, 1, n))
    return r * np.cos(phi), r * np.sin(phi), z, r


def _rotate_to_axis(x, y, z, axis):
    """Rotate local frame so that local z points along `axis`."""
    a = np.asarray(axis, dtype=float)
    a /= np.linalg.norm(a)
    ez = np.array([0.0, 0.0, 1.0])
    v = np.cross(ez, a)
    c = float(np.dot(ez, a))
    if np.linalg.norm(v) < 1e-12:
        return (x, y, z) if c > 0 else (x, -y, -z)
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    rot = np.eye(3) + vx + vx @ vx / (1 + c)
    p = rot @ np.vstack([x, y, z])
    return p[0], p[1], p[2]


def baseline_distribution(core_pos, core, det, n, bin_width, seed=1):
    """Flux-weighted baseline distribution for one core.

    Each sampled (core point, detector point) pair has weight
    w = P(core point) / L^2. Returns (L_centres [m], weights normalised to 1,
    <1/L^2> [m^-2] averaged over the power profile and detector volume).
    """
    rng = np.random.default_rng(seed)
    cx, cy, cz, cr = _cylinder_points(rng, core["radius"], core["height"], n)
    w = np.ones(n)
    if core.get("axial", "flat") == "cosine":
        w *= np.clip(np.cos(np.pi * cz / core["height"]), 0, None)
    if core.get("radial", "flat") == "quadratic":
        w *= np.clip(1.0 - (cr / core["radius"]) ** 2, 0, None)
    cx, cy, cz = cx + core_pos[0], cy + core_pos[1], cz + core_pos[2]

    shape = det["shape"]
    dx, dy, dz, _ = _cylinder_points(rng, shape["radius"], shape["length"], n)
    dx, dy, dz = _rotate_to_axis(dx, dy, dz, shape["axis"])
    p = det["position"]
    dx, dy, dz = dx + p[0], dy + p[1], dz + p[2]

    L = np.sqrt((cx - dx) ** 2 + (cy - dy) ** 2 + (cz - dz) ** 2)
    wl = w / L**2
    inv_l2 = wl.sum() / w.sum()

    lo = np.floor(L.min() / bin_width) * bin_width
    hi = np.ceil(L.max() / bin_width) * bin_width + bin_width
    edges = np.arange(lo, hi + 0.5 * bin_width, bin_width)
    h, _ = np.histogram(L, bins=edges, weights=wl)
    keep = h > 0
    centres = 0.5 * (edges[:-1] + edges[1:])
    return centres[keep], h[keep] / h.sum(), inv_l2
