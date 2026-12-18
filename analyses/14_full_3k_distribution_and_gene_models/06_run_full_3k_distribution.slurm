#!/bin/bash
#SBATCH -J full3K_hap_dist
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -o slurm-full3K-haplotype-distribution-%j.out
#SBATCH --mail-type=END,FAIL

# Do not enable nounset until after Conda initializes because conda.sh reads PS1.
set -eo pipefail

source "$HOME/anaconda3/etc/profile.d/conda.sh"
conda activate myenv
module load bcftools/1.19
set -u

ROOT="/work/pi_brook_moyers_umb_edu/Haplotype_Analysis_Redo"
WORKFLOW="$ROOT/Full_3K_Haplotype_Distribution_Workflow"
SOURCE_RESULTS="$ROOT/All_Methods_25kb_Functional_Haplotype_Results"
OUT="$ROOT/Full_3K_Haplotype_Distribution_Results"

PLINK_PREFIX="$ROOT/base_filtered_v0.7"
DEFINITIONS="$WORKFLOW/favorable_haplotype_definitions.csv"
SUBPOPULATIONS="$WORKFLOW/3K_subpopulation_metadata.csv"
ALL_REGIONS="$SOURCE_RESULTS/00_intervals/candidate_gene_regions.tsv"
SELECTED_VARIANTS="$SOURCE_RESULTS/01_annotation/HIGH_MODERATE_sites.range"

THREADS="${SLURM_CPUS_PER_TASK:-8}"
MIN_HAPLOTYPE_COUNT=3

mkdir -p "$OUT"/{00_intervals,01_genotypes,02_gene_haplotypes,03_distribution,logs}

for command_name in python3 plink2 bcftools bgzip tabix; do
    command -v "$command_name" >/dev/null 2>&1 || {
        echo "ERROR: $command_name was not found in PATH." >&2
        exit 1
    }
done

for required_file in \
    "$DEFINITIONS" \
    "$SUBPOPULATIONS" \
    "$ALL_REGIONS" \
    "$SELECTED_VARIANTS" \
    "${PLINK_PREFIX}.bed" \
    "${PLINK_PREFIX}.bim" \
    "${PLINK_PREFIX}.fam"; do
    [[ -s "$required_file" ]] || {
        echo "ERROR: Missing required file: $required_file" >&2
        exit 1
    }
done

{
    echo "Job ID: ${SLURM_JOB_ID:-not_available}"
    echo "Host: $(hostname)"
    echo "Python: $(python3 --version 2>&1)"
    echo "PLINK: $(plink2 --version 2>&1 | sed -n '1p')"
    echo "bcftools: $(bcftools --version 2>&1 | sed -n '1p')"
    echo "Full-panel samples in FAM: $(wc -l < "${PLINK_PREFIX}.fam")"
} | tee "$OUT/logs/software_versions.txt"

# Select only the genes represented in the revised favorable-haplotype set.
python3 "$WORKFLOW/select_target_gene_regions.py" \
    --definitions "$DEFINITIONS" \
    --all-regions "$ALL_REGIONS" \
    --output "$OUT/00_intervals/target_gene_regions.tsv"

# Extract the same HIGH/MODERATE-impact sites used for the 372 accessions, but
# keep every accession in the full 3K genotype dataset.
plink2 \
    --bfile "$PLINK_PREFIX" \
    --extract range "$SELECTED_VARIANTS" \
    --set-missing-var-ids '@:#:$r:$a' \
    --export vcf bgz id-paste=iid \
    --threads "$THREADS" \
    --out "$OUT/01_genotypes/functional_variants_full_3K"

tabix -f -p vcf "$OUT/01_genotypes/functional_variants_full_3K.vcf.gz"

# Rice accessions are highly inbred. Treat heterozygous calls as missing.
bcftools +setGT \
    "$OUT/01_genotypes/functional_variants_full_3K.vcf.gz" \
    -Oz -o "$OUT/01_genotypes/functional_variants_full_3K_het_as_missing.vcf.gz" \
    -- -t q -n . -i 'GT="het"'
tabix -f -p vcf "$OUT/01_genotypes/functional_variants_full_3K_het_as_missing.vcf.gz"

QC_FILE="$OUT/02_gene_haplotypes/gene_haplotype_QC.tsv"
echo -e "RAP_ID\tVariant_count\tComplete_accessions\tStatus" > "$QC_FILE"

while IFS=$'\t' read -r chromosome start end gene; do
    safe_gene=$(printf '%s' "$gene" | tr -c 'A-Za-z0-9._-' '_')
    gene_dir="$OUT/02_gene_haplotypes/$safe_gene"
    mkdir -p "$gene_dir"

    bcftools view \
        -r "${chromosome}:${start}-${end}" \
        -Oz -o "$gene_dir/${safe_gene}.vcf.gz" \
        "$OUT/01_genotypes/functional_variants_full_3K_het_as_missing.vcf.gz"
    tabix -f -p vcf "$gene_dir/${safe_gene}.vcf.gz"

    variant_count=$(bcftools view -H "$gene_dir/${safe_gene}.vcf.gz" | wc -l | tr -d ' ')
    if [[ "$variant_count" -eq 0 ]]; then
        echo -e "$gene\t0\t0\tNo retained functional variants" >> "$QC_FILE"
        continue
    fi

    # Complete-case filtering is performed separately for each gene.
    plink2 \
        --vcf "$gene_dir/${safe_gene}.vcf.gz" \
        --mind 0 \
        --export A \
        --threads "$THREADS" \
        --out "$gene_dir/${safe_gene}_complete"

    python3 "$WORKFLOW/assign_full_3k_haplotypes.py" \
        --raw "$gene_dir/${safe_gene}_complete.raw" \
        --definitions "$DEFINITIONS" \
        --rap-id "$gene" \
        --sample-output "$gene_dir/${safe_gene}_sample_haplotypes.csv" \
        --summary-output "$gene_dir/${safe_gene}_haplotype_summary.csv" \
        --minimum-count "$MIN_HAPLOTYPE_COUNT"

    complete_n=$(awk 'END {print NR-1}' "$gene_dir/${safe_gene}_sample_haplotypes.csv")
    echo -e "$gene\t$variant_count\t$complete_n\tCompleted" >> "$QC_FILE"
done < "$OUT/00_intervals/target_gene_regions.tsv"

python3 "$WORKFLOW/summarize_full_3k_distribution.py" \
    --definitions "$DEFINITIONS" \
    --haplotype-root "$OUT/02_gene_haplotypes" \
    --subpopulations "$SUBPOPULATIONS" \
    --output-dir "$OUT/03_distribution" \
    --minimum-favorable-count "$MIN_HAPLOTYPE_COUNT" \
    | tee "$OUT/logs/distribution_summary.log"

{
    echo "Full-panel FAM accessions: $(wc -l < "${PLINK_PREFIX}.fam")"
    echo "Target gene contexts: $(awk 'END {print NR}' "$OUT/00_intervals/target_gene_regions.tsv")"
    echo "Functional variants requested: $(awk 'END {print NR}' "$SELECTED_VARIANTS")"
    echo "Minimum favorable-haplotype count for enrichment testing: $MIN_HAPLOTYPE_COUNT"
    cat "$OUT/03_distribution/workflow_summary.txt"
} > "$OUT/workflow_summary.txt"

tar -czf "$ROOT/Full_3K_Haplotype_Distribution_Results.tar.gz" \
    -C "$ROOT" Full_3K_Haplotype_Distribution_Results

echo "Full 3K haplotype distribution workflow completed: $OUT"
