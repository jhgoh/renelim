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
- **Statistical model.** A HistFactory model (`renelim/model.py`, pyhf):
  sample `reactor` ($T_0$) and sample `deficit` ($-D$, normfactor `s` in [0, 1]);
  shared nuisances `norm` (normsys) and `escale` (histosys). `renelim/likelihood.py`
  evaluates the same likelihood with $D$ as an input and analytic gradients
  (tests check it against pyhf), so one function serves every $\Delta m^2_{41}$.
  $D$ is stored on a log-uniform grid of 2000 points (0.05–10 eV$^2$) and
  interpolated linearly in $\log\Delta m^2_{41}$; `scripts/check_templates.py`
  gives the interpolation error (max $\Delta\chi^2 \approx 4\times10^{-3}$ at $s=1$).
  Fits use Minuit (iminuit) with these gradients.
- **Test statistic.**
  $\Delta\chi^2(s_0,\Delta m^2) = 2\mathrm{NLL}(s_0,\Delta m^2)
  - \min 2\mathrm{NLL}$ with nuisances profiled. The minimum runs over
  $s$ and continuous $\Delta m^2_{41}$ (2D) or over $s$ at the same
  $\Delta m^2_{41}$ (raster).
- **Minimum over $\Delta m^2_{41}$.** A Gauss–Newton approximation of 2NLL,
  profiled over $s$ and nuisances, is evaluated on all template points; its
  best local minima are refined and fitted with Minuit, then Brent with
  Minuit fits runs over the best basin. A second pass expands around the best
  fit. `scripts/check_globalmin.py` compares with brute-force Minuit fits.
- **Asimov scan.** The $\Delta m^2_{41}$ points are chosen adaptively: an
  interval is split while $\ln s_\mathrm{lim}$ (90% raster) deviates from
  linear by more than `refine_tol`.
- **Feldman–Cousins.** Profile construction: toys are thrown at the conditional
  MLE of the nuisances for each grid point (auxiliary data resampled). Toys are
  run where the Asimov $\Delta\chi^2_\mathrm{2D}$ is in `fc.window`.
- **Sensitivity bands.** Null pseudo-experiments; per pseudo-experiment and
  $\Delta m^2_{41}$, the upper limit with Wilks and FC critical values; band =
  quantiles. FC critical values outside the window are filled with the nearest
  value in $s$, and the fraction of limits depending on them is printed.

## Layout

```
config.yaml              inputs; values marked PLACEHOLDER are not RENE measurements
data/*.yaml              flux (Huber, Mueller) and IBD cross-section tables
renelim/physics.py       interpolation and analytic bin integrals
renelim/geometry.py      baseline distributions
renelim/response.py      Gaussian prompt-energy response
renelim/templates.py     T0 and D(dm41) templates
renelim/model.py         pyhf workspace (reference model)
renelim/likelihood.py    same likelihood with analytic gradients, D(dm41) interpolation
renelim/stats.py         fits, dm41 profiling, Asimov scan, FC toys
scripts/                 command-line steps (below)
tests/                   pytest checks of integrals, response, templates, pyhf model
```

## Running

renelim uses the renesim `ratpac4` environment (`config/conda/ratpac4.yml` in
renesim), shared with reneAT. It needs `pyhf` and `iminuit` in that environment.

```bash
mamba activate /path/to/envs/ratpac4
source /path/to/renelim/setup.sh       # PYTHONPATH
cd /path/to/renelim
python -m pytest -q tests

P=python
$P scripts/make_templates.py           # results/templates.npz (~3 min)
$P scripts/check_templates.py          # D(dm41) interpolation error
$P scripts/scan.py                     # results/scan.npz (Asimov, adaptive dm41)
mkdir -p results/log
sbatch -J fc --array=0-199 scripts/slurm.sh fc_job.py 200 --ntoys 500
sbatch -J pe --array=0-99 scripts/slurm.sh pe_job.py 100 --npe 1000
$P scripts/plot_contours.py            # results/{templates,fc_crit,contours,bands}.png
$P scripts/check_globalmin.py          # optional: dm41 minimum vs brute force
```

## Known limitations of the test setup

- No backgrounds; response is Gaussian; detector, efficiency, exposure and
  systematic sizes are placeholders (see `config.yaml`).
- No flux-shape (Huber–Mueller covariance) or MC-statistics nuisances yet.
- Expected sensitivity only (Asimov data and null pseudo-experiments).
