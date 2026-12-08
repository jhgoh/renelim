"""pyhf workspaces, one per Delta m^2_41 grid point.

Samples: "reactor" = T0, "deficit" = -D(dm41) scaled by normfactor "s".
The deficit sample is negative by construction; the total T0 - s D stays
positive for s in [0, 1].
"""
import pyhf

POI = "s"


def _modifiers(up, dn, norm):
    return [
        {"name": "norm", "type": "normsys", "data": {"hi": 1.0 + norm, "lo": 1.0 - norm}},
        {"name": "escale", "type": "histosys",
         "data": {"hi_data": [float(v) for v in up], "lo_data": [float(v) for v in dn]}},
    ]


def make_spec(tpl, idm, norm):
    T0, D = tpl["T0"], tpl["D"][:, idm]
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


def make_models(tpl, norm):
    """pyhf models over the dm41 grid, all with the same parameter order."""
    models = [pyhf.Model(make_spec(tpl, i, norm), poi_name=POI, validate=False)
              for i in range(len(tpl["dm41"]))]
    names = models[0].config.par_order
    assert all(m.config.par_order == names for m in models)
    return models
