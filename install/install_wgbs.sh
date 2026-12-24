#!/usr/bin/env bash
# =============================================================================
# install/install_wgbs.sh  --  the WGBS code bank's software (once per server)
# =============================================================================
# Makes a conda environment at $COPILOT_HOME/envs/wgbs (or the folder given as $1) with Bismark, bowtie2, samtools,
# Trim Galore (+ cutadapt), FastQC, R and the R packages (DSS, bsseq, rtracklayer, GenomicRanges, data.table,
# ggplot2, pheatmap). Run the code bank with its tools first on the PATH:
#   export PATH=$COPILOT_HOME/envs/wgbs/bin:$PATH
#   Rscript scripts/run_wgbs.R --config wgbs.yaml
# All open source (Bismark GPL-3, bowtie2 GPL-3, DSS GPL, bsseq Artistic-2.0). About 10 minutes and 3 GB.
#
#   install/install_wgbs.sh                 # -> $COPILOT_HOME/envs/wgbs
#   install/install_wgbs.sh /path/to/env
# =============================================================================
set -euo pipefail
COPILOT_HOME=${COPILOT_HOME:-$HOME/rnaseq-copilot}
ENV=${1:-$COPILOT_HOME/envs/wgbs}
SPECS=(bismark bowtie2 samtools trim-galore fastqc r-base=4.4 bioconductor-dss bioconductor-bsseq bioconductor-genomicranges
       bioconductor-rtracklayer bioconductor-biostrings r-data.table r-yaml r-jsonlite r-optparse r-ggplot2 r-pheatmap)
CHECK='for (p in c("DSS","bsseq","rtracklayer","GenomicRanges","Biostrings","data.table","ggplot2","pheatmap","optparse")) if (!requireNamespace(p, quietly = TRUE)) stop("missing: ", p); cat("ok\n")'
MM=""
for c in micromamba mamba conda; do command -v $c >/dev/null 2>&1 && { MM=$c; break; }; done
if [ -z "$MM" ]; then
  echo "Getting micromamba ..."
  mkdir -p "$COPILOT_HOME/bin"
  curl -sL https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64 -o "$COPILOT_HOME/bin/micromamba"
  chmod +x "$COPILOT_HOME/bin/micromamba"; MM="$COPILOT_HOME/bin/micromamba"
fi
export MAMBA_ROOT_PREFIX=${MAMBA_ROOT_PREFIX:-$COPILOT_HOME/mamba}
echo "Creating $ENV with $MM ..."
"$MM" create -y -p "$ENV" -c conda-forge -c bioconda "${SPECS[@]}"
"$ENV/bin/Rscript" -e "$CHECK"
for t in bismark bowtie2 samtools trim_galore; do "$ENV/bin/$t" --version >/dev/null 2>&1 || { echo "missing tool: $t"; exit 1; }; done
echo "Done. Test it:  PATH=$ENV/bin:\$PATH Rscript tests/run_tests.R"
