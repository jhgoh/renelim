# RENELim: sterile-neutrino limits for RENE

RENELim computes exclusion contours on ($\sin^2 2\theta_{14}$, $\Delta m^2_{41}$)
from reactor antineutrinos detected via inverse beta decay (IBD) in the RENE
detector at the Hanbit reactors.

> **Redesign in progress.** The previous RooFit/RooStats implementation is kept
> at tag [`roofit-legacy`](../../tree/roofit-legacy).

## Direction

- Binned analysis only. Oscillation is integrated analytically inside each
  true-energy bin, then folded with the detector response.
- Per-$\Delta m^2_{41}$ templates; the prediction is linear in
  $\sin^2 2\theta_{14}$: $N = T_\mathrm{noosc} - \sin^2 2\theta_{14}\, D(\Delta m^2_{41})$.
- Statistical model as HistFactory workspaces (pyhf), Minuit fits.
- 2D Feldman–Cousins (or better); no raster scan.
- Detector response and efficiency from renesim flat IBD MC truth.

## Kept inputs

| File | Contents |
|---|---|
| `config.yaml` | Hanbit 1–6 positions, thermal power, fission fractions; detector placeholders |
| `data/huber.yaml` | Huber flux for U235, Pu239, Pu241 |
| `data/mueller.yaml` | Mueller flux for U235, U238, Pu239, Pu241 |
| `data/ibdxsec.yaml` | IBD cross section |
