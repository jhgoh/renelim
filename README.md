# RENELim: RENE 비활성 중성미자 limit

RENELim은 한빛 원자로에서 나온 반중성미자를 RENE 검출기가 역베타붕괴(IBD)로
검출한다고 보고, ($\sin^2 2\theta_{14}$, $\Delta m^2_{41}$) 평면의 exclusion
contour를 계산합니다.

이전 RooFit/RooStats 구현은 태그
[`roofit-legacy`](../../tree/roofit-legacy)에 남아 있습니다.

## 방법

- **Binned 분석만 합니다.** 참 에너지 bin마다 envelope
  $g(E)=\sum_i f_i\phi_i(E)\,\sigma_\mathrm{IBD}(E)$를 선형으로 보고
  $\int g(E)\sin^2(1.267\,\Delta m^2 L/E)\,dE$를 해석적으로(Si/Ci) 계산합니다.
  그래서 bin 안의 빠른 진동도 정확히 적분됩니다.
- **Baseline.** 노심마다 노심 안(출력 분포)과 검출기 부피에서 점을 뽑고,
  쌍마다 $1/L^2$ 가중치를 줍니다. 노심마다 따로 baseline 분포와
  $\langle 1/L^2\rangle$을 가집니다.
- **템플릿.** 예측은 $s=\sin^2 2\theta_{14}$에 대해 선형입니다:
  $N = T_0 - s\,D(\Delta m^2_{41})$. $T_0$에는 표준 $\theta_{13}$ 진동이 들어
  있고, $D$는 $s=1$일 때 비활성 중성미자에 의한 결손입니다. $\theta_{13}$ 항의
  $\cos^4\theta_{14}$ 인자는 뺐습니다(23 m에서 ~1e-6).
- **통계 모델.** HistFactory 모델(`renelim/model.py`, pyhf)입니다.
  sample `reactor`($T_0$)와 sample `deficit`($-D$, normfactor `s` ∈ [0, 1])로
  이루어지고, 공통 nuisance로 `norm`(normsys)과 `escale`(histosys)이 있습니다.
  모델은 필요한 $\Delta m^2_{41}$마다 그때그때 만들고(약 1 ms) 캐시합니다.
  likelihood 값과 fit은 모두 pyhf(numpy 백엔드, Minuit)에서 나옵니다.
  $D$는 log 균등 격자 2000점(0.05–10 eV$^2$)에 저장하고
  $\log\Delta m^2_{41}$에서 선형 보간합니다. 보간 오차는
  `scripts/check_templates.py`로 확인합니다
  ($s=1$에서 최대 $\Delta\chi^2 \approx 4\times10^{-3}$).
- **검정 통계량.**
  $\Delta\chi^2(s_0,\Delta m^2) = 2\mathrm{NLL}(s_0,\Delta m^2)
  - \min 2\mathrm{NLL}$이고, nuisance는 profile합니다. 최솟값은
  $s$와 연속적인 $\Delta m^2_{41}$에 대해(2D), 또는 같은 $\Delta m^2_{41}$에서
  $s$에 대해서만(raster) 구합니다.
- **$\Delta m^2_{41}$에 대한 최솟값.** $s$와 nuisance에 대해 profile한 2NLL의
  Gauss–Newton 근사를 모든 템플릿 점에서 계산합니다. 가장 좋은 국소 최솟값
  몇 개를 다듬어 Minuit으로 fit하고, 가장 좋은 basin에서 Minuit fit으로 Brent
  탐색을 합니다. 두 번째 단계에서는 best fit 주변으로 넓혀 다시 봅니다.
  `scripts/check_globalmin.py`로 brute-force Minuit fit과 비교합니다.
- **Asimov 스캔.** $\Delta m^2_{41}$ 점은 적응적으로 고릅니다.
  $\ln s_\mathrm{lim}$(90% raster)이 선형에서 `refine_tol`보다 크게 벗어나면
  구간을 나눕니다.
- **Feldman–Cousins.** Profile construction을 씁니다. 격자점마다 nuisance의
  조건부 MLE에서 toy를 만듭니다(auxiliary data도 다시 뽑음). Toy는 Asimov
  $\Delta\chi^2_\mathrm{2D}$가 `fc.window` 안에 있는 점에서만 돌립니다.
- **민감도 밴드.** 신호 없는 pseudo-experiment마다, $\Delta m^2_{41}$마다
  Wilks와 FC 임계값으로 상한을 구하고, 밴드는 그 분위수입니다. Window 밖의 FC
  임계값은 $s$ 방향으로 가장 가까운 값으로 채우고, 그 값에 의존한 limit의
  비율을 출력합니다.

## 구성

```
config.yaml              입력값; PLACEHOLDER 표시된 값은 RENE 측정값이 아님
data/*.yaml              flux(Huber, Mueller)와 IBD 단면적 표
renelim/physics.py       보간과 bin 해석 적분
renelim/geometry.py      baseline 분포
renelim/response.py      prompt 에너지 응답: 가우시안 또는 MC 응답 행렬(npz)
renelim/templates.py     T0, D(dm41) 템플릿과 dm41 보간
renelim/model.py         pyhf workspace(기준 모델)
renelim/stats.py         fit, dm41 profiling, Asimov 스캔, FC toy
scripts/                 명령행 단계(아래)
tests/                   적분, 응답, 템플릿, pyhf 모델 pytest
```

## 실행

renelim은 renesim의 `ratpac4` 환경(renesim의 `config/conda/ratpac4.yml`)을
씁니다. reneAT도 같은 환경을 씁니다. 이 환경에 `pyhf`와 `iminuit`이 있어야
합니다.

```bash
mamba activate /path/to/envs/ratpac4
source /path/to/renelim/setup.sh       # PYTHONPATH
cd /path/to/renelim
python -m pytest -q tests

P=python
$P scripts/make_templates.py           # results/templates.npz (~3분)
$P scripts/check_templates.py          # D(dm41) 보간 오차
$P scripts/scan.py                     # results/scan.npz (Asimov, 적응적 dm41)
mkdir -p results/log
sbatch -J fc --array=0-199 scripts/slurm.sh fc_job.py 200 --ntoys 500
sbatch -J pe --array=0-99 scripts/slurm.sh pe_job.py 100 --npe 1000
$P scripts/plot_contours.py            # results/{templates,fc_crit,contours,bands}.png
$P scripts/check_globalmin.py          # 선택: dm41 최솟값을 brute force와 비교
```

## 현재 테스트 설정의 한계

- 배경이 없습니다. 응답은 기본이 가우시안이고, MC 응답 행렬(현재 MC만, 폭은 데이터로 미확인)도 쓸 수 있습니다. 검출기, 효율, exposure, 계통오차 크기는
  placeholder입니다(`config.yaml` 참고).
- Flux 모양(Huber–Mueller 공분산)과 MC 통계 nuisance는 아직 없습니다.
- 기대 민감도만 계산합니다(Asimov data와 신호 없는 pseudo-experiment).
