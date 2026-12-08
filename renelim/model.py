"""pyhf workspace for one Delta m^2_41.

Samples: "reactor" = T0, "deficit" = -D(dm41) scaled by normfactor "s".
The deficit sample is negative by construction; the total T0 - s D stays
positive for s in [0, 1]. renelim.likelihood evaluates the same likelihood
with D(dm41) as an input; tests/ check that the two agree.
"""
import pyhf

POI = "s"


def _modifiers(up, dn, norm):
    return [
        {"name": "norm", "type": "normsys", "data": {"hi": 1.0 + norm, "lo": 1.0 - norm}},
        {"name": "escale", "type": "histosys",
         "data": {"hi_data": [float(v) for v in up], "lo_data": [float(v) for v in dn]}},
    ]


def make_spec(T0, D, norm):
    """T0, D: (3, nreco) arrays ordered nominal, escale up, escale down."""
    poi = {"name": POI, "type": "normfactor", "data": None}
    return {
        "channels": [{
            "name": "rene",
            "samples": [
                {"name": "reactor", "data": [float(v) for v in T0[0]],
                 "modifiers": _modifiers(T0[1], T0[2], norm)},
                {"name": "deficit", "data": [float(-v) for v in D[0]],
                 "modifiers": [poi] + _modifiers(-D[1], -D[2], norm)},
            ],
        }],
        "parameters": [{"name": POI, "bounds": [[0.0, 1.0]], "inits": [0.0]}],
    }


def make_model(T0, D, norm):
    return pyhf.Model(make_spec(T0, D, norm), poi_name=POI, validate=False)
