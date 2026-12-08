# source this file:  source /path/to/renelim/setup.sh
# Puts renelim on PYTHONPATH. Activate the renesim ratpac4 environment first
# (mamba activate /path/to/envs/ratpac4); it needs pyhf and iminuit as well.
_RENELIM=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export PYTHONPATH=$_RENELIM${PYTHONPATH:+:$PYTHONPATH}
export RENELIM_DIR=$_RENELIM
unset _RENELIM
