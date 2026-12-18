#!/bin/bash
#SBATCH --job-name=rice_pca
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=8G
#SBATCH --partition=cpu
#SBATCH --time=06:00:00
#SBATCH --output=slurm-pca-%j.out
#SBATCH --mail-type=END,FAIL

set -euo pipefail

# Run as:
# sbatch run_pca_from_qc.slurm \
#   /path/to/03_3K_372_GWAS_QC \
#   /path/to/GWAS_QC_mind20

if [[ $# -ne 2 ]]; then
    echo "Usage: sbatch $0 <QC_pfile_prefix> <output_directory>"
    exit 1
fi

QC_PREFIX="$1"
OUT_DIR="$2"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
MEMORY_MB=60000

mkdir -p "$OUT_DIR"

if ! command -v plink2 >/dev/null 2>&1; then
    module load plink/2.0 2>/dev/null || true
fi

if ! command -v plink2 >/dev/null 2>&1; then
    echo "ERROR: plink2 was not found. Load PLINK 2 or activate its Conda environment."
    exit 1
fi

for extension in pgen pvar psam; do
    if [[ ! -f "${QC_PREFIX}.${extension}" ]]; then
        echo "ERROR: missing input file: ${QC_PREFIX}.${extension}"
        exit 1
    fi
done

echo "PLINK version: $(plink2 --version | head -n 1)"
echo "QC input prefix: $QC_PREFIX"
echo "Output directory: $OUT_DIR"

# The QC dataset contains about 2.85 million SNPs. For PCA only, first retain
# SNPs at least 1 kb apart, then remove correlated SNPs in 500-kb windows at
# r-squared > 0.2. PLINK 2 requires a step size of 1 for kilobase windows.
# This does not alter the full QC marker set retained for GWAS.
plink2 \
    --pfile "$QC_PREFIX" \
    --bp-space 1000 \
    --indep-pairwise 500kb 1 0.2 \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/04_PCA_pruning"

if [[ ! -s "$OUT_DIR/04_PCA_pruning.prune.in" ]]; then
    echo "ERROR: LD pruning did not create 04_PCA_pruning.prune.in."
    echo "Review $OUT_DIR/04_PCA_pruning.log."
    exit 1
fi

NUMBER_OF_PCA_SNPS=$(wc -l < "$OUT_DIR/04_PCA_pruning.prune.in")
echo "LD-pruned PCA SNPs: $NUMBER_OF_PCA_SNPS"

plink2 \
    --pfile "$QC_PREFIX" \
    --extract "$OUT_DIR/04_PCA_pruning.prune.in" \
    --pca 10 approx \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/04_3K_372_PCA"

if [[ ! -s "$OUT_DIR/04_3K_372_PCA.eigenvec" ]]; then
    echo "ERROR: PCA did not create 04_3K_372_PCA.eigenvec."
    echo "Review $OUT_DIR/04_3K_372_PCA.log."
    exit 1
fi

echo "PCA completed successfully."
echo "Eigenvectors: $OUT_DIR/04_3K_372_PCA.eigenvec"
echo "Eigenvalues: $OUT_DIR/04_3K_372_PCA.eigenval"
