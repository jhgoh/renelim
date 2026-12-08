# RENELim: sterile-neutrino limits for RENE

RENELim computes exclusion contours on ($\sin^2 2\theta_{14}$, $\Delta m^2_{41}$)
from reactor antineutrinos detected via inverse beta decay (IBD) in the RENE
detector at the Hanbit reactors.

The previous RooFit/RooStats implementation is kept at tag
[`roofit-legacy`](../../tree/roofit-legacy).

## Method

- **Binned only.** In each true-energy bin the envelope
  $g(E)=\sum_i f_i\phi_i(E)\,\sigma_\mathrm{IBD}(E)$ is taken as linear and
  $\int g(E)\sin^2(1.267\,\Delta m^2 L/E)\,dE$ is computed analytically
  (Si/Ci), so fast oscillation inside a bin is integrated exactly.
- **Baseline.** For every core, points are sampled in the core (power profile)
  and the detector volume; pairs are weighted by $1/L^2$. Each core gets its own
  baseline distribution and $\langle 1/L^2\rangle$.
- **Templates.** The prediction is linear in $s=\sin^2 2\theta_{14}$:
  $N = T_0 - s\,D(\Delta m^2_{41})$, where $T_0$ includes standard $\theta_{13}$
  oscillation and $D$ is the sterile deficit at $s=1$. The
  $\cos^4\theta_{14}$ factor on the $\theta_{13}$ term is dropped (~1e-6 at 23 m).
- **Statistical model.** One pyhf (HistFactory) workspace per
  $\Delta m^2_{41}$ grid point: sample `reactor` ($T_0$) and sample `deficit`
  ($-D$, normfactor `s` in [0, 1]); shared nuisances `norm` (normsys) and
  `escale` (histosys). Fits use Minuit.
- **Test statistic.**
  $\Delta\chi^2(s_0,\Delta m^2_i) = 2\mathrm{NLL}(s_0,\Delta m^2_i)
  - \min_j 2\mathrm{NLL}(\hat s,\Delta m^2_j)$ with nuisances profiled.
  The minimum runs over the whole $\Delta m^2_{41}$ grid (2D) or over the same
  $\Delta m^2_i$ only (raster).
- **Feldman–Cousins.** Profile construction: toys are thrown at the conditional
  MLE of the nuisances for each grid point (auxiliary data resampled). Toys are
  run only where the Asimov $\Delta\chi^2_\mathrm{2D}$ is in [0.5, 25]; points
  below are allowed and points above excluded without toys.

## Layout

```
config.yaml              inputs; values marked PLACEHOLDER are not RENE measurements
data/*.yaml              flux (Huber, Mueller) and IBD cross-section tables
renelim/physics.py       interpolation and analytic bin integrals
renelim/geometry.py      baseline distributions
renelim/response.py      Gaussian prompt-energy response
renelim/templates.py     T0 and D(dm41) templates
renelim/model.py         pyhf workspaces
renelim/stats.py         fits, grid scan, FC toys
scripts/                 command-line steps (below)
tests/                   pytest checks of integrals, response, templates, pyhf model
```

## Running

```bash
python -m venv --system-site-packages ~/.venvs/renelim
~/.venvs/renelim/bin/pip install -e '.[test]'
~/.venvs/renelim/bin/python -m pytest -q tests

P=~/.venvs/renelim/bin/python
$P scripts/make_templates.py           # results/templates.npz
$P scripts/scan.py                     # results/scan.npz (Asimov, s = 0)
mkdir -p results/fc/log
sbatch --array=0-149 scripts/fc_submit.sh 150 500   # FC toys on slurm
$P scripts/plot_contours.py            # results/{templates,fc_crit,contours}.png
```

## Known limitations of the test setup

- No backgrounds; response is Gaussian; detector, efficiency, exposure and
  systematic sizes are placeholders (see `config.yaml`).
- No flux-shape (Huber–Mueller covariance) or MC-statistics nuisances yet.
- The $\Delta m^2_{41}$ grid spacing (40 points over 0.05–10 eV$^2$) is not yet
  checked for convergence.
- Expected sensitivity only (Asimov data at $s=0$).
