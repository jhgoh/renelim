#!/bin/bash
# Usage: sbatch -J NAME --array=0-(N-1) scripts/slurm.sh JOB.py N [args]
#   e.g. sbatch -J fc --array=0-199 scripts/slurm.sh fc_job.py 200 --ntoys 500
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=results/log/%x_%A_%a.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
PY=${RENELIM_PYTHON:-$HOME/.venvs/renelim/bin/python}
JOB=$1; N=$2; shift 2
exec "$PY" "scripts/$JOB" --task "$SLURM_ARRAY_TASK_ID" --ntasks "$N" "$@"
