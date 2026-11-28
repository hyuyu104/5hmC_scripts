#!/bin/bash
# Install the OTTERS toolchain on the HPC cluster.  Run once:  sh 01_install_tools.sh
# Idempotent: skips anything already present.
set -euo pipefail

TOOLS=<PROJECT_DIR>/04SummStats/tools
mkdir -p "$TOOLS"; cd "$TOOLS"

# 1. Clone OTTERS + PRS-CS + SDPR (SDPR clone includes its precompiled binary + MKL/gsl).
for repo in daiqile96/OTTERS getian107/PRScs eldronzhou/SDPR; do
  d=$(basename "$repo")
  [ -d "$d" ] || git clone -q "https://github.com/$repo.git"
done

# 2. Dedicated conda env (do NOT mutate the shared iqtl env). Pinned OTTERS deps + htslib
#    (htslib provides bgzip/tabix, which OTTERS uses to extract per-gene regions).
module load anaconda
if ! conda env list | grep -qE '/otters$'; then
  conda create -y -n otters -c conda-forge -c bioconda python=3.9 \
    pandas=1.4.4 scipy=1.7.3 numpy=1.21.5 pysam=0.19.1 htslib
fi

# 3. lassosum + fdrtool in R 4.5.0 (used by the lassosum imputation model).
#    lassosum 0.4.5 pins CXX_STD=CXX11, which fails against the current RcppArmadillo
#    headers ("accu uses auto without trailing return type"). Override the C++11 std flag
#    to C++17 via a private Makevars (does NOT touch the user's ~/.R/Makevars).
module load r/4.5.0
MV="$TOOLS/Makevars_cxx17"
printf 'CXX11STD = -std=gnu++17\nCXX14STD = -std=gnu++17\n' > "$MV"
export R_MAKEVARS_USER="$MV"
Rscript -e '
opts <- "https://cloud.r-project.org";
if(!requireNamespace("remotes",quietly=TRUE)) install.packages("remotes",repos=opts);
if(!requireNamespace("fdrtool",quietly=TRUE)) install.packages("fdrtool",repos=opts);
if(!requireNamespace("lassosum",quietly=TRUE)) remotes::install_github("tshmak/lassosum", upgrade="never");
stopifnot(requireNamespace("lassosum",quietly=TRUE), requireNamespace("fdrtool",quietly=TRUE))'

# 4. Verify the SDPR precompiled binary loads its libraries.
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$TOOLS/SDPR/MKL/lib:$TOOLS/SDPR/gsl/lib
"$TOOLS/SDPR/SDPR" 2>&1 | head -1

echo "DONE. Tools under $TOOLS ; conda env 'otters' ready."
