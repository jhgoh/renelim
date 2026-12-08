#!/usr/bin/env python
"""Build per-dm41 prompt-energy templates from config.yaml."""
import argparse
from pathlib import Path

from renelim.config import load_config
from renelim.templates import build_templates, save_templates

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("-c", "--config", default="config.yaml")
ap.add_argument("-o", "--output", default="results/templates.npz")
args = ap.parse_args()

tpl = build_templates(load_config(args.config))
Path(args.output).parent.mkdir(parents=True, exist_ok=True)
save_templates(args.output, tpl)
print(f"events (reco window): {tpl['T0'][0].sum():.0f}")
for n, e, L in zip(tpl["core_names"], tpl["core_events_true"], tpl["core_mean_L"]):
    print(f"  {n:8s} <L>={L:8.2f} m  events={e:10.0f}")
print(f"saved {args.output}")
