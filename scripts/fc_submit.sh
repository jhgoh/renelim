#!/bin/bash
# Usage: sbatch --array=0-(N-1) scripts/fc_submit.sh N [ntoys]
#SBATCH --job-name=renelim-fc
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=results/fc/log/%A_%a.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=${RENELIM_PYTHON:-$HOME/.venvs/renelim/bin/python}
exec "$PY" scripts/fc_job.py --task "$SLURM_ARRAY_TASK_ID" --ntasks "$1" --ntoys "${2:-300}"
