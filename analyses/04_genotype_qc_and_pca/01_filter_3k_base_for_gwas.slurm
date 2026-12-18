#!/bin/bash
#SBATCH --job-name=rice_snp_qc
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=8G
#SBATCH --partition=cpu
#SBATCH --time=06:00:00
#SBATCH --output=slurm-%j.out
#SBATCH --mail-type=END,FAIL

# Stop if a command fails, an unset variable is used, or a pipeline fails.
set -euo pipefail

# Run as:
# sbatch filter_3k_base_for_gwas.slurm \
#   /path/to/3K_Base_SNP_prefix \
#   /path/to/keep_372.txt \
#   /work/pi_brook_moyers_umb_edu/Haplotype_Analysis_Redo/GWAS_QC
#
# The input prefix is the common path before .bed/.bim/.fam or
# .pgen/.pvar/.psam. The keep file should contain the 372 accession IDs,
# one ID per line or in PLINK FID/IID format.

if [[ $# -ne 3 ]]; then
    echo "Usage: sbatch $0 <input_prefix> <keep_file> <output_directory>"
    exit 1
fi

INPUT_PREFIX="$1"
KEEP_FILE="$2"
OUT_DIR="$3"

THREADS="${SLURM_CPUS_PER_TASK:-8}"
MEMORY_MB=60000

mkdir -p "$OUT_DIR"

# Load PLINK 2 if it is provided as a Unity module. If PLINK 2 is already
# available through PATH or a Conda environment, no module is needed.
if ! command -v plink2 >/dev/null 2>&1; then
    module load plink/2.0 2>/dev/null || true
fi

if ! command -v plink2 >/dev/null 2>&1; then
    echo "ERROR: plink2 was not found. Load the Unity PLINK 2 module or activate your Conda environment."
    exit 1
fi

if [[ ! -f "$KEEP_FILE" ]]; then
    echo "ERROR: accession keep file not found: $KEEP_FILE"
    exit 1
fi

# Detect whether the downloaded 3K dataset is in PLINK 1 binary format
# (.bed/.bim/.fam) or PLINK 2 format (.pgen/.pvar/.psam).
if [[ -f "${INPUT_PREFIX}.bed" && -f "${INPUT_PREFIX}.bim" && -f "${INPUT_PREFIX}.fam" ]]; then
    INPUT_TYPE="--bfile"
elif [[ -f "${INPUT_PREFIX}.pgen" && -f "${INPUT_PREFIX}.pvar" && -f "${INPUT_PREFIX}.psam" ]]; then
    INPUT_TYPE="--pfile"
else
    echo "ERROR: no complete PLINK dataset was found for prefix: $INPUT_PREFIX"
    exit 1
fi

echo "PLINK version: $(plink2 --version | head -n 1)"
echo "Input prefix: $INPUT_PREFIX"
echo "Keep file: $KEEP_FILE"
echo "Output directory: $OUT_DIR"
echo "Threads: $THREADS"

# First subset the full 3K dataset to the study accessions. This produces a
# clean starting file and reports missingness before the study-specific QC.
plink2 \
    "$INPUT_TYPE" "$INPUT_PREFIX" \
    --keep "$KEEP_FILE" \
    --snps-only just-acgt \
    --max-alleles 2 \
    --make-pgen \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/01_3K_372_subset"

plink2 \
    --pfile "$OUT_DIR/01_3K_372_subset" \
    --missing \
    --freq \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/02_3K_372_before_QC"

# Recalculate QC in the 372-accession analysis panel. The downloaded Base set
# was filtered across all 3,024 accessions, so allele frequencies and missing
# rates must be checked again after subsetting.
#
# --mind 0.20 : remove accessions missing more than 20% of genotypes
# --geno 0.10 : remove SNPs missing in more than 10% of accessions
# --maf 0.05  : retain SNPs with minor-allele frequency at least 5%
#
# No Hardy-Weinberg filter is used because this is an inbred, structured rice
# diversity panel. No LD pruning is applied to the GWAS marker set.
plink2 \
    --pfile "$OUT_DIR/01_3K_372_subset" \
    --mind 0.20 \
    --geno 0.10 \
    --maf 0.05 \
    --make-pgen \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/03_3K_372_GWAS_QC"

# Save final QC summaries.
plink2 \
    --pfile "$OUT_DIR/03_3K_372_GWAS_QC" \
    --missing \
    --freq \
    --het \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/03_3K_372_GWAS_QC_summary"

# Make a separate LD-pruned marker set for PCA. The unpruned QC set above is
# retained for association testing.
plink2 \
    --pfile "$OUT_DIR/03_3K_372_GWAS_QC" \
    --bp-space 1000 \
    --indep-pairwise 500kb 1 0.2 \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/04_PCA_pruning"

if [[ ! -s "$OUT_DIR/04_PCA_pruning.prune.in" ]]; then
    echo "ERROR: PCA pruning did not create 04_PCA_pruning.prune.in."
    echo "Review $OUT_DIR/04_PCA_pruning.log for the PLINK error."
    exit 1
fi

plink2 \
    --pfile "$OUT_DIR/03_3K_372_GWAS_QC" \
    --extract "$OUT_DIR/04_PCA_pruning.prune.in" \
    --pca 10 approx \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/04_3K_372_PCA"

if [[ ! -s "$OUT_DIR/04_3K_372_PCA.eigenvec" ]]; then
    echo "ERROR: PCA did not create 04_3K_372_PCA.eigenvec."
    echo "Review $OUT_DIR/04_3K_372_PCA.log for the PLINK error."
    exit 1
fi

# Save the first four PCs in a simple CSV file for downstream GWAS models.
{
    echo "IID,PC1,PC2,PC3,PC4"
    awk 'BEGIN {OFS=","} !/^#/ {print $2,$3,$4,$5,$6}' \
        "$OUT_DIR/04_3K_372_PCA.eigenvec"
} > "$OUT_DIR/04_PCA_PC1-PC4.csv"

# Construct a genomic relationship matrix from the strict LD-pruned marker
# set. Mean imputation is used only for the remaining sporadic missing calls.
plink2 \
    --pfile "$OUT_DIR/03_3K_372_GWAS_QC" \
    --extract "$OUT_DIR/04_PCA_pruning.prune.in" \
    --make-rel square meanimpute \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/04_3K_372_GRM"

# Prepare a denser, low-redundancy set for GWAS. The full 2.85-million-SNP
# QC set is retained unchanged. For association testing, retain at most one
# SNP per 500 bp and remove only very highly correlated markers (r-squared >
# 0.8) in 100-kb windows. This is intentionally much less aggressive than
# the PCA pruning above.
plink2 \
    --pfile "$OUT_DIR/03_3K_372_GWAS_QC" \
    --bp-space 500 \
    --indep-pairwise 100kb 1 0.8 \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/05_GWAS_pruning"

if [[ ! -s "$OUT_DIR/05_GWAS_pruning.prune.in" ]]; then
    echo "ERROR: GWAS pruning did not create 05_GWAS_pruning.prune.in."
    echo "Review $OUT_DIR/05_GWAS_pruning.log."
    exit 1
fi

plink2 \
    --pfile "$OUT_DIR/03_3K_372_GWAS_QC" \
    --extract "$OUT_DIR/05_GWAS_pruning.prune.in" \
    --make-pgen \
    --write-snplist \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/05_3K_372_GWAS_markers"

# Also save PLINK 1 binary files for programs that do not read PGEN files.
plink2 \
    --pfile "$OUT_DIR/05_3K_372_GWAS_markers" \
    --make-bed \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/05_3K_372_GWAS_markers_plink1"

FULL_QC_SNPS=$(grep -vc '^#' "$OUT_DIR/03_3K_372_GWAS_QC.pvar")
PCA_SNPS=$(wc -l < "$OUT_DIR/04_PCA_pruning.prune.in")
GWAS_SNPS=$(grep -vc '^#' "$OUT_DIR/05_3K_372_GWAS_markers.pvar")
FINAL_SAMPLES=$(grep -vc '^#' "$OUT_DIR/05_3K_372_GWAS_markers.psam")

{
    echo "Final samples: $FINAL_SAMPLES"
    echo "Full QC SNPs: $FULL_QC_SNPS"
    echo "Strict LD-pruned PCA/GRM SNPs: $PCA_SNPS"
    echo "Dense low-redundancy GWAS SNPs: $GWAS_SNPS"
} | tee "$OUT_DIR/06_workflow_summary.txt"

echo "QC, PCA, GRM, and GWAS marker preparation completed successfully."
echo "Full QC source set: $OUT_DIR/03_3K_372_GWAS_QC"
echo "PCA eigenvectors: $OUT_DIR/04_3K_372_PCA.eigenvec"
echo "First four PCs: $OUT_DIR/04_PCA_PC1-PC4.csv"
echo "Relationship matrix: $OUT_DIR/04_3K_372_GRM.rel"
echo "Dense GWAS marker set: $OUT_DIR/05_3K_372_GWAS_markers"
echo "Review the .log, .smiss, .vmiss, .afreq, and .het files before GWAS."
