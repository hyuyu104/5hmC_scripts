# 04SummStats shared environment — source this at the top of every stage that calls OTTERS.
#   source <PROJECT_DIR>/04SummStats/00_setup/env.sh
#
# Sets tool paths, activates the dedicated `otters` conda env, loads PLINK + R,
# and exports the SDPR dynamic-library path + single-thread MKL/OMP settings that
# OTTERS requires (per the OTTERS README example).

export OTTERS_ROOT=<PROJECT_DIR>/04SummStats
export TOOLS=$OTTERS_ROOT/tools
export OTTERS_DIR=$TOOLS/OTTERS
export SDPR_DIR=$TOOLS/SDPR
export PRSCS_DIR=$TOOLS/PRScs

module load anaconda
conda activate otters
module load plink/1.90b6.21
module load r/4.5.0

# SDPR ships precompiled MKL + gsl libs; they must be on LD_LIBRARY_PATH and unchanged.
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$SDPR_DIR/MKL/lib:$SDPR_DIR/gsl/lib

# Pin SDPR / PRS-CS / MKL to a single thread (OTTERS sets --thread per gene-parallelism).
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export OMP_NUM_THREADS=1
