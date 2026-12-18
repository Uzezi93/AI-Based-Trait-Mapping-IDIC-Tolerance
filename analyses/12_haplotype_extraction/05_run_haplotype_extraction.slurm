#!/bin/bash
#SBATCH -J all_methods_haplotypes
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -o slurm-all-methods-haplotypes-%j.out
#SBATCH --mail-type=END,FAIL

# Conda's shell hook reads PS1, which is normally unset in a non-interactive
# SLURM job. Enable nounset only after Conda has initialized.
set -eo pipefail

# Load the software environment used on Unity.
source "$HOME/anaconda3/etc/profile.d/conda.sh"
conda activate myenv
module load bcftools/1.19
set -u

# -----------------------------------------------------------------------------
# User paths
# -----------------------------------------------------------------------------
ROOT="/work/pi_brook_moyers_umb_edu/Haplotype_Analysis_Redo"
WORKFLOW="$ROOT/All_Methods_25kb_Haplotype_Workflow"
OUT="$ROOT/All_Methods_25kb_Functional_Haplotype_Results"

CANDIDATE_CSV="$WORKFLOW/All_methods_unique_genes_within_25kb.csv"
PLINK_PREFIX="$ROOT/base_filtered_v0.7"
ANNOTATION_VCF="$ROOT/NB_bialSNP_pseudo_canonical_ALL.vcf"
KEEP_FILE="$ROOT/keep_372_fid_iid.txt"

# Set this to the installed SnpSift jar before submitting the job, for example:
# export SNPSIFT_JAR="$HOME/snpEff/SnpSift.jar"
SNPSIFT_JAR="${SNPSIFT_JAR:-}"

# Optional tab-delimited file with columns:
# CHROM  POS  REF  ALT  SIFT_SCORE
# Leave blank to produce the SnpEff HIGH/MODERATE dataset without claiming that
# SIFT filtering was performed.
SIFT_TABLE="${SIFT_TABLE:-}"

THREADS="${SLURM_CPUS_PER_TASK:-8}"
MIN_HAPLOTYPE_COUNT=3

mkdir -p "$OUT"/{00_intervals,01_annotation,02_genotypes,03_gene_haplotypes,logs}

for command_name in python3 plink2 bcftools bgzip tabix java; do
    command -v "$command_name" >/dev/null 2>&1 || {
        echo "ERROR: $command_name was not found in PATH." >&2
        exit 1
    }
done

{
    echo "Job ID: ${SLURM_JOB_ID:-not_available}"
    echo "Host: $(hostname)"
    echo "Python: $(python3 --version 2>&1)"
    echo "PLINK: $(plink2 --version 2>&1 | sed -n '1p')"
    echo "bcftools: $(bcftools --version 2>&1 | sed -n '1p')"
    echo "bgzip: $(command -v bgzip)"
    echo "tabix: $(command -v tabix)"
    echo "Java: $(java -version 2>&1 | sed -n '1p')"
} | tee "$OUT/logs/software_versions.txt"

[[ -f "$CANDIDATE_CSV" ]] || { echo "Missing $CANDIDATE_CSV" >&2; exit 1; }
[[ -f "${PLINK_PREFIX}.bed" ]] || { echo "Missing ${PLINK_PREFIX}.bed" >&2; exit 1; }
[[ -f "${PLINK_PREFIX}.bim" ]] || { echo "Missing ${PLINK_PREFIX}.bim" >&2; exit 1; }
[[ -f "${PLINK_PREFIX}.fam" ]] || { echo "Missing ${PLINK_PREFIX}.fam" >&2; exit 1; }
[[ -f "$ANNOTATION_VCF" ]] || { echo "Missing $ANNOTATION_VCF" >&2; exit 1; }
[[ -f "$KEEP_FILE" ]] || { echo "Missing $KEEP_FILE" >&2; exit 1; }
[[ -n "$SNPSIFT_JAR" && -f "$SNPSIFT_JAR" ]] || {
    echo "ERROR: Set SNPSIFT_JAR to the installed SnpSift.jar path." >&2
    exit 1
}

# -----------------------------------------------------------------------------
# 1. Prepare gene intervals
# -----------------------------------------------------------------------------
python3 "$WORKFLOW/make_candidate_intervals.py" \
    --input "$CANDIDATE_CSV" \
    --regions "$OUT/00_intervals/candidate_gene_regions.tsv" \
    --bed "$OUT/00_intervals/candidate_gene_intervals.bed"

cut -f1-3 "$OUT/00_intervals/candidate_gene_regions.tsv" \
    > "$OUT/00_intervals/candidate_gene_regions_bcftools.tsv"

# -----------------------------------------------------------------------------
# 2. Compress and index the SnpEff annotation VCF once
# -----------------------------------------------------------------------------
ANNOTATION_GZ="$OUT/01_annotation/NB_bialSNP_pseudo_canonical_ALL.vcf.gz"
if [[ ! -s "$ANNOTATION_GZ" ]]; then
    bgzip -@ "$THREADS" -c "$ANNOTATION_VCF" > "$ANNOTATION_GZ"
fi
if [[ ! -s "${ANNOTATION_GZ}.tbi" ]]; then
    tabix -f -p vcf "$ANNOTATION_GZ"
fi

# -----------------------------------------------------------------------------
# 3. Extract candidate-gene variants and filter SnpEff impacts with SnpSift
# -----------------------------------------------------------------------------
bcftools view \
    -R "$OUT/00_intervals/candidate_gene_regions_bcftools.tsv" \
    -Oz -o "$OUT/01_annotation/candidate_gene_variants.snpeff.vcf.gz" \
    "$ANNOTATION_GZ"
tabix -f -p vcf "$OUT/01_annotation/candidate_gene_variants.snpeff.vcf.gz"

java -Xmx24g -jar "$SNPSIFT_JAR" filter \
    "(ANN[*].IMPACT = 'HIGH') | (ANN[*].IMPACT = 'MODERATE')" \
    "$OUT/01_annotation/candidate_gene_variants.snpeff.vcf.gz" \
    | bgzip -@ "$THREADS" -c \
    > "$OUT/01_annotation/candidate_gene_HIGH_MODERATE.vcf.gz"
tabix -f -p vcf "$OUT/01_annotation/candidate_gene_HIGH_MODERATE.vcf.gz"

bcftools query \
    -f '%CHROM\t%POS\t%POS\t%CHROM:%POS:%REF:%ALT\n' \
    "$OUT/01_annotation/candidate_gene_HIGH_MODERATE.vcf.gz" \
    | sort -k1,1V -k2,2n -u \
    > "$OUT/01_annotation/HIGH_MODERATE_sites.range"

# -----------------------------------------------------------------------------
# 4. Optional strict SIFT selection
#    HIGH variants are retained. MODERATE missense variants require SIFT < 0.05.
#    The external SIFT table is joined by CHROM, POS, REF, and ALT.
# -----------------------------------------------------------------------------
SELECTED_RANGE="$OUT/01_annotation/HIGH_MODERATE_sites.range"
if [[ -n "$SIFT_TABLE" ]]; then
    [[ -f "$SIFT_TABLE" ]] || { echo "Missing SIFT table: $SIFT_TABLE" >&2; exit 1; }
    python3 "$WORKFLOW/filter_high_and_sift.py" \
        --vcf "$OUT/01_annotation/candidate_gene_HIGH_MODERATE.vcf.gz" \
        --sift "$SIFT_TABLE" \
        --range-output "$OUT/01_annotation/HIGH_plus_deleterious_MODERATE_sites.range" \
        --metadata-output "$OUT/01_annotation/HIGH_plus_deleterious_MODERATE_metadata.tsv"
    SELECTED_RANGE="$OUT/01_annotation/HIGH_plus_deleterious_MODERATE_sites.range"
    SIFT_APPLIED="yes"
else
    echo "NOTE: No SIFT table was supplied. Proceeding with SnpEff HIGH/MODERATE variants."
    echo "Do not state that SIFT < 0.05 was applied to this output."
    SIFT_APPLIED="no"
fi

# -----------------------------------------------------------------------------
# 5. Extract the selected variants for the same 372 accessions
# -----------------------------------------------------------------------------
plink2 \
    --bfile "$PLINK_PREFIX" \
    --keep "$KEEP_FILE" \
    --extract range "$SELECTED_RANGE" \
    --set-missing-var-ids '@:#:$r:$a' \
    --export vcf bgz \
    --threads "$THREADS" \
    --out "$OUT/02_genotypes/functional_variants_372"

tabix -f -p vcf "$OUT/02_genotypes/functional_variants_372.vcf.gz"

# Rice accessions are highly inbred. Convert heterozygous calls to missing.
bcftools +setGT \
    "$OUT/02_genotypes/functional_variants_372.vcf.gz" \
    -Oz -o "$OUT/02_genotypes/functional_variants_372_het_as_missing.vcf.gz" \
    -- -t q -n . -i 'GT="het"'
tabix -f -p vcf "$OUT/02_genotypes/functional_variants_372_het_as_missing.vcf.gz"

# -----------------------------------------------------------------------------
# 6. Create one complete-genotype haplotype table per candidate gene
# -----------------------------------------------------------------------------
while IFS=$'\t' read -r chromosome start end gene; do
    safe_gene=$(printf '%s' "$gene" | tr -c 'A-Za-z0-9._-' '_')
    gene_dir="$OUT/03_gene_haplotypes/$safe_gene"
    mkdir -p "$gene_dir"

    bcftools view \
        -r "${chromosome}:${start}-${end}" \
        -Oz -o "$gene_dir/${safe_gene}.vcf.gz" \
        "$OUT/02_genotypes/functional_variants_372_het_as_missing.vcf.gz"
    tabix -f -p vcf "$gene_dir/${safe_gene}.vcf.gz"

    variant_count=$(bcftools view -H "$gene_dir/${safe_gene}.vcf.gz" | wc -l | tr -d ' ')
    if [[ "$variant_count" -eq 0 ]]; then
        echo -e "$gene\t0\t0\tNo retained functional variants" \
            >> "$OUT/03_gene_haplotypes/gene_haplotype_QC.tsv"
        continue
    fi

    # --mind 0 removes accessions with any missing/heterozygous call in this gene.
    plink2 \
        --vcf "$gene_dir/${safe_gene}.vcf.gz" \
        --mind 0 \
        --export A \
        --threads "$THREADS" \
        --out "$gene_dir/${safe_gene}_complete"

    python3 "$WORKFLOW/assign_haplotypes.py" \
        --raw "$gene_dir/${safe_gene}_complete.raw" \
        --sample-output "$gene_dir/${safe_gene}_sample_haplotypes.csv" \
        --summary-output "$gene_dir/${safe_gene}_haplotype_summary.csv" \
        --minimum-count "$MIN_HAPLOTYPE_COUNT"

    complete_n=$(awk 'END {print NR-1}' "$gene_dir/${safe_gene}_sample_haplotypes.csv")
    echo -e "$gene\t$variant_count\t$complete_n\tCompleted" \
        >> "$OUT/03_gene_haplotypes/gene_haplotype_QC.tsv"
done < "$OUT/00_intervals/candidate_gene_regions.tsv"

{
    echo "Candidate genes: $(wc -l < "$OUT/00_intervals/candidate_gene_regions.tsv")"
    echo "SnpEff HIGH/MODERATE sites: $(wc -l < "$SELECTED_RANGE")"
    echo "Accessions requested: $(wc -l < "$KEEP_FILE")"
    echo "Minimum retained haplotype count: $MIN_HAPLOTYPE_COUNT"
    echo "SIFT filtering applied: $SIFT_APPLIED"
} > "$OUT/workflow_summary.txt"

echo "All-method 25-kb haplotype workflow completed: $OUT"
