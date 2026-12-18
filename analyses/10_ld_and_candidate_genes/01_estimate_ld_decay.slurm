#!/bin/bash
#SBATCH --job-name=rice_ld_decay
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=8G
#SBATCH --partition=cpu
#SBATCH --time=12:00:00
#SBATCH --output=slurm-ld-decay-%j.out
#SBATCH --mail-type=END,FAIL

set -euo pipefail

# Estimate one genome-wide LD-decay distance for the complete study panel.
# The input should be the unpruned, quality-filtered 372-accession dataset.
#
# Run as:
# sbatch estimate_panel_ld_decay.slurm \
#   /path/to/GWAS_QC_mind20/03_3K_372_GWAS_QC \
#   /path/to/GWAS_QC_mind20/LD_decay_full_panel

if [[ $# -ne 2 ]]; then
    echo "Usage: sbatch $0 <unpruned QC pfile prefix> <output directory>"
    exit 1
fi

INPUT_PREFIX="$1"
OUT_DIR="$2"
THREADS="${SLURM_CPUS_PER_TASK:-8}"
MEMORY_MB=60000

# Settings fixed before examining the LD curve.
PHYSICAL_SPACING_BP=5000
MAX_PAIR_DISTANCE_KB=1000
DISTANCE_BIN_KB=10
R2_DECAY_THRESHOLD=0.2

mkdir -p "$OUT_DIR"

if ! command -v plink2 >/dev/null 2>&1; then
    module load plink/2.0 2>/dev/null || true
fi

if ! command -v plink2 >/dev/null 2>&1; then
    echo "ERROR: plink2 was not found."
    exit 1
fi

if command -v python3 >/dev/null 2>&1; then
    PYTHON_BIN=$(command -v python3)
elif command -v python >/dev/null 2>&1; then
    PYTHON_BIN=$(command -v python)
else
    module load python 2>/dev/null || true
    PYTHON_BIN=$(command -v python3 || command -v python || true)
fi

if [[ -z "${PYTHON_BIN:-}" ]]; then
    echo "ERROR: Python was not found."
    exit 1
fi

for extension in pgen pvar psam; do
    if [[ ! -f "${INPUT_PREFIX}.${extension}" ]]; then
        echo "ERROR: missing input file: ${INPUT_PREFIX}.${extension}"
        exit 1
    fi
done

echo "Input: $INPUT_PREFIX"
echo "Output: $OUT_DIR"
echo "Physical sampling interval: ${PHYSICAL_SPACING_BP} bp"
echo "Maximum pair distance: ${MAX_PAIR_DISTANCE_KB} kb"
echo "Distance-bin width: ${DISTANCE_BIN_KB} kb"

# Keep at most one SNP every 5 kb to make the pairwise calculation practical.
# This is physical sampling only; no LD pruning is performed.
plink2 \
    --pfile "$INPUT_PREFIX" \
    --bp-space "$PHYSICAL_SPACING_BP" \
    --make-pgen \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/01_LD_physical_sample"

SAMPLED_SNPS=$(grep -vc '^#' "$OUT_DIR/01_LD_physical_sample.pvar")
SAMPLES=$(grep -vc '^#' "$OUT_DIR/01_LD_physical_sample.psam")

echo "Samples retained: $SAMPLES"
echo "Physically sampled SNPs: $SAMPLED_SNPS"

# Calculate unphased dosage r-squared for same-chromosome marker pairs up to
# 1 Mb apart. A zero reporting threshold is required to estimate the complete
# decay curve rather than reporting only strongly correlated pairs.
plink2 \
    --pfile "$OUT_DIR/01_LD_physical_sample" \
    --r2-unphased zs cols=chrom,pos,id \
    --ld-window-kb "$MAX_PAIR_DISTANCE_KB" \
    --ld-window-r2 0 \
    --threads "$THREADS" \
    --memory "$MEMORY_MB" \
    --out "$OUT_DIR/02_LD_pairs"

# PLINK builds use two filename conventions for the same tabular r-squared
# report. Detect either one rather than depending on a particular build date.
if [[ -s "$OUT_DIR/02_LD_pairs.vcor.zst" ]]; then
    LD_ZST="$OUT_DIR/02_LD_pairs.vcor.zst"
elif [[ -s "$OUT_DIR/02_LD_pairs.unphased.vcor2.zst" ]]; then
    LD_ZST="$OUT_DIR/02_LD_pairs.unphased.vcor2.zst"
else
    LD_ZST=""
fi

if [[ -z "$LD_ZST" ]]; then
    echo "ERROR: expected LD output was not created."
    echo "Review $OUT_DIR/02_LD_pairs.log"
    exit 1
fi

LD_TEXT="${LD_ZST%.zst}"

# PLINK can decompress its own Zstandard output, so no separate zstd program
# is required on the cluster.
plink2 --zst-decompress "$LD_ZST" "$LD_TEXT"

# Summarize r-squared in 10-kb distance bins. Column locations are read from
# the header so this remains robust to harmless PLINK output-column changes.
awk -v width="$DISTANCE_BIN_KB" '
BEGIN {OFS="\t"}
NR==1 {
    for (i=1; i<=NF; i++) {
        name=$i
        sub(/^#/, "", name)
        if (name=="POS_A") posa=i
        if (name=="POS_B") posb=i
        if (name=="UNPHASED_R2") r2col=i
    }
    if (!posa || !posb || !r2col) {
        print "ERROR: required POS_A, POS_B, or UNPHASED_R2 column missing" > "/dev/stderr"
        exit 2
    }
    next
}
{
    r2=$r2col
    if (r2=="nan" || r2=="NA" || r2==".") next
    distance=($posb-$posa)/1000
    if (distance < 0) distance=-distance
    bin=int(distance/width)*width
    n[bin]++
    sum[bin]+=r2
    sumsq[bin]+=(r2*r2)
}
END {
    print "distance_bin_start_kb", "distance_midpoint_kb", "n_pairs", "mean_r2", "sd_r2"
    for (bin in n) {
        mean=sum[bin]/n[bin]
        variance=(n[bin] > 1) ? (sumsq[bin]-(sum[bin]^2/n[bin]))/(n[bin]-1) : 0
        if (variance < 0) variance=0
        print bin, bin+(width/2), n[bin], mean, sqrt(variance)
    }
}' "$LD_TEXT" | {
    read -r header
    printf "%s\n" "$header"
    sort -k1,1n
} > "$OUT_DIR/03_LD_decay_binned.tsv"

# Smooth the binned values and estimate the decay distance using only the
# Python standard library. This avoids requiring an R module on Unity.
cat > "$OUT_DIR/summarize_ld_decay.py" <<'PYTHON_SCRIPT'
import csv
import math
import os
import sys

input_file = sys.argv[1]
output_dir = sys.argv[2]
threshold = float(sys.argv[3])
max_distance = float(sys.argv[4])
bandwidth = 50.0

rows = []
with open(input_file, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        x = float(row["distance_midpoint_kb"])
        n = int(row["n_pairs"])
        y = float(row["mean_r2"])
        if n >= 100 and math.isfinite(y):
            rows.append((x, y, n))

if len(rows) < 10:
    raise SystemExit("Too few populated distance bins were available to fit the LD curve.")

# Gaussian-kernel regression gives a stable smooth curve without external
# packages. Pair-count weights prevent sparse edge bins from dominating.
curve = []
start = int(math.ceil(min(x for x, _, _ in rows)))
end = int(math.floor(max(x for x, _, _ in rows)))
for grid_x in range(start, end + 1):
    numerator = 0.0
    denominator = 0.0
    for x, y, n in rows:
        kernel = math.exp(-0.5 * ((grid_x - x) / bandwidth) ** 2)
        weight = math.sqrt(n) * kernel
        numerator += weight * y
        denominator += weight
    if denominator > 0:
        curve.append((float(grid_x), numerator / denominator))

if not curve:
    raise SystemExit("No fitted LD curve could be calculated.")

# Search for decay only after the maximum fitted r2. A crossing must remain
# below the threshold for the following 20 kb to avoid selecting a local dip.
peak_index = max(range(len(curve)), key=lambda i: curve[i][1])
initial_r2 = curve[peak_index][1]
half_threshold = initial_r2 / 2.0

def sustained_crossing(level, width_kb=20):
    for i in range(peak_index, len(curve)):
        if curve[i][1] > level:
            continue
        end_x = curve[i][0] + width_kb
        following = [y for x, y in curve[i:] if x <= end_x]
        if following and max(following) <= level:
            return curve[i][0]
    return None

decay_at_threshold = sustained_crossing(threshold)
decay_at_half = sustained_crossing(half_threshold)

curve_file = os.path.join(output_dir, "04_LD_decay_fitted_curve.csv")
with open(curve_file, "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["distance_kb", "fitted_r2"])
    writer.writerows(curve)

def distance_text(value):
    if value is None:
        return f"not reached within {max_distance:g} kb"
    return f"{value:.1f} kb"

summary_lines = [
    f"Genome-wide LD decay at r2 <= {threshold:g}: {distance_text(decay_at_threshold)}",
    f"Maximum fitted r2: {initial_r2:.4f}",
    f"Half-maximum r2: {half_threshold:.4f}",
    f"LD half-decay distance: {distance_text(decay_at_half)}",
    f"Smoothing method: Gaussian-kernel regression with {bandwidth:g}-kb bandwidth",
]

with open(os.path.join(output_dir, "05_LD_decay_estimates.txt"), "w") as handle:
    handle.write("\n".join(summary_lines) + "\n")

# Always create a standalone SVG figure with no plotting-library dependency.
width, height = 1200, 760
left, right, top, bottom = 110, 45, 80, 100
plot_w = width - left - right
plot_h = height - top - bottom
xmax = max(x for x, _ in curve)
ymax = max(max(y for _, y, _ in rows), max(y for _, y in curve), threshold) * 1.08

def sx(x):
    return left + (x / xmax) * plot_w

def sy(y):
    return top + plot_h - (y / ymax) * plot_h

svg = []
svg.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">')
svg.append('<rect width="100%" height="100%" fill="white"/>')
svg.append('<style>text{font-family:Arial,sans-serif;fill:#222}.axis{stroke:#222;stroke-width:2}.grid{stroke:#dddddd;stroke-width:1}.curve{fill:none;stroke:#d7301f;stroke-width:4}.threshold{stroke:#555;stroke-width:2;stroke-dasharray:9 7}.point{fill:#377eb8;fill-opacity:.55}</style>')
svg.append(f'<text x="{width/2}" y="40" text-anchor="middle" font-size="28" font-weight="bold">Genome-wide LD decay in the 372-accession rice panel</text>')

for i in range(6):
    y = ymax * i / 5
    py = sy(y)
    svg.append(f'<line class="grid" x1="{left}" x2="{left+plot_w}" y1="{py:.1f}" y2="{py:.1f}"/>')
    svg.append(f'<text x="{left-15}" y="{py+6:.1f}" text-anchor="end" font-size="18">{y:.2f}</text>')
for x in range(0, int(xmax) + 1, 100):
    px = sx(x)
    svg.append(f'<line class="grid" x1="{px:.1f}" x2="{px:.1f}" y1="{top}" y2="{top+plot_h}"/>')
    svg.append(f'<text x="{px:.1f}" y="{top+plot_h+32}" text-anchor="middle" font-size="18">{x}</text>')

svg.append(f'<line class="axis" x1="{left}" x2="{left+plot_w}" y1="{top+plot_h}" y2="{top+plot_h}"/>')
svg.append(f'<line class="axis" x1="{left}" x2="{left}" y1="{top}" y2="{top+plot_h}"/>')
svg.append(f'<text x="{left+plot_w/2}" y="{height-25}" text-anchor="middle" font-size="23">Physical distance between SNPs (kb)</text>')
svg.append(f'<text x="30" y="{top+plot_h/2}" text-anchor="middle" font-size="23" transform="rotate(-90 30 {top+plot_h/2})">Mean r²</text>')

for x, y, _ in rows:
    svg.append(f'<circle class="point" cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="4"/>')

path = " ".join(("M" if i == 0 else "L") + f" {sx(x):.1f} {sy(y):.1f}" for i, (x, y) in enumerate(curve))
svg.append(f'<path class="curve" d="{path}"/>')
svg.append(f'<line class="threshold" x1="{left}" x2="{left+plot_w}" y1="{sy(threshold):.1f}" y2="{sy(threshold):.1f}"/>')
svg.append(f'<text x="{left+plot_w-8}" y="{sy(threshold)-10:.1f}" text-anchor="end" font-size="19">r² = {threshold:g}</text>')

if decay_at_threshold is not None:
    px = sx(decay_at_threshold)
    svg.append(f'<line class="threshold" x1="{px:.1f}" x2="{px:.1f}" y1="{top}" y2="{top+plot_h}"/>')
    svg.append(f'<text x="{px+8:.1f}" y="{top+28}" font-size="19">{decay_at_threshold:.1f} kb</text>')

svg.append('</svg>')
with open(os.path.join(output_dir, "LD_decay_full_panel.svg"), "w") as handle:
    handle.write("\n".join(svg) + "\n")

# Save PNG and PDF as well when matplotlib happens to be available, but do
# not make it a requirement for completing the scientific calculation.
try:
    import matplotlib.pyplot as plt
    xs = [x for x, _, _ in rows]
    ys = [y for _, y, _ in rows]
    curve_x = [x for x, _ in curve]
    curve_y = [y for _, y in curve]
    fig, ax = plt.subplots(figsize=(9.6, 6.4))
    ax.scatter(xs, ys, s=20, alpha=0.55, color="#377eb8", label="10-kb bin mean")
    ax.plot(curve_x, curve_y, linewidth=3, color="#d7301f", label="Smoothed curve")
    ax.axhline(threshold, linestyle="--", color="0.3", label=f"r² = {threshold:g}")
    if decay_at_threshold is not None:
        ax.axvline(decay_at_threshold, linestyle="--", color="0.3")
    ax.set(xlabel="Physical distance between SNPs (kb)", ylabel="Mean r²",
           title="Genome-wide LD decay in the 372-accession rice panel")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(output_dir, "LD_decay_full_panel.png"), dpi=250)
    fig.savefig(os.path.join(output_dir, "LD_decay_full_panel.pdf"))
    plt.close(fig)
except Exception as error:
    print(f"NOTE: matplotlib plots were skipped ({error}). The SVG plot was still created.")

print("\n".join(summary_lines))
PYTHON_SCRIPT

"$PYTHON_BIN" "$OUT_DIR/summarize_ld_decay.py" \
    "$OUT_DIR/03_LD_decay_binned.tsv" \
    "$OUT_DIR" \
    "$R2_DECAY_THRESHOLD" \
    "$MAX_PAIR_DISTANCE_KB"

# The decompressed pair table can be very large. The compressed PLINK output
# is retained, while the temporary uncompressed copy is removed.
rm -f "$LD_TEXT"

{
    echo "Samples: $SAMPLES"
    echo "Unpruned QC source SNPs: $(grep -vc '^#' "${INPUT_PREFIX}.pvar")"
    echo "Physically sampled SNPs used for LD: $SAMPLED_SNPS"
    echo "Maximum pair distance: ${MAX_PAIR_DISTANCE_KB} kb"
    echo "Distance-bin width: ${DISTANCE_BIN_KB} kb"
    cat "$OUT_DIR/05_LD_decay_estimates.txt"
} | tee "$OUT_DIR/06_LD_decay_workflow_summary.txt"

echo "LD-decay analysis completed successfully."
echo "Main estimate: $OUT_DIR/05_LD_decay_estimates.txt"
echo "Plot: $OUT_DIR/LD_decay_full_panel.svg"
