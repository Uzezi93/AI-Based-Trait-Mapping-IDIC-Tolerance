#!/bin/bash
#SBATCH --job-name=rice_gwas_inputs
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=8G
#SBATCH --partition=cpu
#SBATCH --time=12:00:00
#SBATCH --output=slurm-gwas-inputs-%j.out
#SBATCH --mail-type=END,FAIL

set -euo pipefail

# Resume after the QC and PCA jobs have completed:
# sbatch prepare_gwas_inputs_from_qc.slurm \
#   /path/to/GWAS_QC_mind20/03_3K_372_GWAS_QC \
#   /path/to/GWAS_QC_mind20

if [[ $# -ne 2 ]]; then
    echo "Usage: sbatch $0 <full_QC_pfile_prefix> <output_directory>"
    exit 1
fi

QC_PREFIX="$1"
OUT_DIR="$2"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
MEMORY_MB=60000

if ! command -v plink2 >/dev/null 2>&1; then
    module load plink/2.0 2>/dev/null || true
fi

if ! command -v plink2 >/dev/null 2>&1; then
    echo "ERROR: plink2 was not found. Load PLINK 2 or activate its Conda environment."
    exit 1
fi

for extension in pgen pvar psam; do
    if [[ ! -f "${QC_PREFIX}.${extension}" ]]; then
        echo "ERROR: missing QC file: ${QC_PREFIX}.${extension}"
        exit 1
    fi
done

PCA_LIST="$OUT_DIR/04_PCA_pruning.prune.in"
PCA_SCORES="$OUT_DIR/04_3K_372_PCA.eigenvec"

if [[ ! -s "$PCA_LIST" || ! -s "$PCA_SCORES" ]]; then
    echo "ERROR: completed PCA pruning and eigenvector files are required."
    echo "Run run_pca_from_qc.slurm first."
    exit 1
fi

# Save PC1-PC4 in a compact CSV file for GWAS covariates.
{
    echo "IID,PC1,PC2,PC3,PC4"
    awk 'BEGIN {OFS=","} !/^#/ {print $2,$3,$4,$5,$6}' "$PCA_SCORES"
} > "$OUT_DIR/04_PCA_PC1-PC4.csv"

# Genomic relationship matrix from strict LD-pruned common SNPs.
plink2 \
    --pfile "$QC_PREFIX" \
    --extract "$PCA_LIST" \
    --make-rel square meanimpute \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/04_3K_372_GRM"

# Dense GWAS panel: at most one SNP per 500 bp, followed by removal of only
# very high LD (r-squared > 0.8) within 100-kb windows. These thresholds are
# fixed before association testing and do not depend on phenotype results.
plink2 \
    --pfile "$QC_PREFIX" \
    --bp-space 500 \
    --indep-pairwise 100kb 1 0.8 \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/05_GWAS_pruning"

if [[ ! -s "$OUT_DIR/05_GWAS_pruning.prune.in" ]]; then
    echo "ERROR: no GWAS prune-in file was created."
    echo "Review $OUT_DIR/05_GWAS_pruning.log."
    exit 1
fi

plink2 \
    --pfile "$QC_PREFIX" \
    --extract "$OUT_DIR/05_GWAS_pruning.prune.in" \
    --make-pgen \
    --write-snplist \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/05_3K_372_GWAS_markers"

plink2 \
    --pfile "$OUT_DIR/05_3K_372_GWAS_markers" \
    --make-bed \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/05_3K_372_GWAS_markers_plink1"

FULL_QC_SNPS=$(grep -vc '^#' "${QC_PREFIX}.pvar")
PCA_SNPS=$(wc -l < "$PCA_LIST")
GWAS_SNPS=$(grep -vc '^#' "$OUT_DIR/05_3K_372_GWAS_markers.pvar")
FINAL_SAMPLES=$(grep -vc '^#' "$OUT_DIR/05_3K_372_GWAS_markers.psam")

{
    echo "Final samples: $FINAL_SAMPLES"
    echo "Full QC SNPs: $FULL_QC_SNPS"
    echo "Strict LD-pruned PCA/GRM SNPs: $PCA_SNPS"
    echo "Dense low-redundancy GWAS SNPs: $GWAS_SNPS"
} | tee "$OUT_DIR/06_workflow_summary.txt"

echo "GWAS input preparation completed successfully."
echo "PC covariates: $OUT_DIR/04_PCA_PC1-PC4.csv"
echo "Relationship matrix: $OUT_DIR/04_3K_372_GRM.rel"
echo "PGEN GWAS markers: $OUT_DIR/05_3K_372_GWAS_markers"
echo "PLINK 1 GWAS markers: $OUT_DIR/05_3K_372_GWAS_markers_plink1"
