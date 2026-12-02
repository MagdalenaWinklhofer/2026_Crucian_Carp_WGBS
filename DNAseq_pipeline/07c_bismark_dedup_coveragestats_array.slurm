#!/bin/bash
#SBATCH --account=nn8014k
#SBATCH --job-name=methyl_coverage
#SBATCH --array=0-35
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00

set -euo pipefail

# Parent directory containing one folder per sample
INPUT_DIR="/cluster/work/users/sjannies/bismark_alignment/methyldackel"

# Output directory for coverage-summary files
OUT_DIR="coverage_stats"

mkdir -p "$OUT_DIR"

samples=(
    "24R2"
    "24R3"
    "24R7"
    "24R8"
    "A1"
    "A2"
    "A4"
    "A7"
    "N1"
    "N2"
    "N3"
    "N7"
)

contexts=(
    "CpG"
    "CHG"
    "CHH"
)

# Each sample has three contexts.
# Array IDs 0,1,2 process CpG/CHG/CHH for sample 1;
# array IDs 3,4,5 process CpG/CHG/CHH for sample 2; etc.
sample_index=$((SLURM_ARRAY_TASK_ID / 3))
context_index=$((SLURM_ARRAY_TASK_ID % 3))

sample="${samples[$sample_index]}"
context="${contexts[$context_index]}"

input="${INPUT_DIR}/${sample}/${sample}_${context}.bedGraph"
output="${OUT_DIR}/${sample}_${context}.coverage.tsv"

echo "Processing sample:  ${sample}"
echo "Context:            ${context}"
echo "Input:              ${input}"
echo "Output:             ${output}"

if [[ ! -s "$input" ]]
then
    echo "ERROR: Input file is missing or empty: $input" >&2
    exit 1
fi

# MethylDackel default bedGraph columns:
# $1 = chromosome
# $2 = start coordinate
# $3 = end coordinate
# $4 = methylation percentage
# $5 = methylated read count
# $6 = unmethylated read count
awk -v sample="$sample" -v context="$context" '
BEGIN {
    maxbin = 100
}

!/^#/ && !/^track/ && NF >= 6 {
    cov = $5 + $6

    n++
    sum += cov

    if (min == "" || cov < min)
        min = cov

    if (cov > max)
        max = cov

    # Histogram used to calculate median coverage up to 100x.
    if (cov <= maxbin)
        hist[cov]++
    else
        over100++

    # Number of cytosines with coverage at or above each threshold.
    if (cov >= 1)  ge1++
    if (cov >= 5)  ge5++
    if (cov >= 10) ge10++
    if (cov >= 20) ge20++
    if (cov >= 30) ge30++
    if (cov >= 50) ge50++
}

END {
    if (n == 0) {
        printf "sample\t%s\n", sample
        printf "context\t%s\n", context
        printf "sites\t0\n"
        printf "WARNING\tNo valid sites found\n"
        exit
    }

    # Determine median from the coverage histogram.
    target1 = int((n + 1) / 2)
    target2 = int((n + 2) / 2)

    cumulative = 0
    median1 = ""
    median2 = ""

    for (i = 0; i <= maxbin; i++) {
        cumulative += hist[i]

        if (median1 == "" && cumulative >= target1)
            median1 = i

        if (median2 == "" && cumulative >= target2)
            median2 = i
    }

    # The current histogram records coverage only through 100x.
    if (median1 == "")
        median1 = ">100"

    if (median2 == "")
        median2 = ">100"

    if (median1 == ">100" || median2 == ">100")
        median = ">100"
    else
        median = (median1 + median2) / 2

    printf "sample\t%s\n", sample
    printf "context\t%s\n", context

    # "sites" means cytosines in this context, not always CpGs.
    printf "sites\t%d\n", n
    printf "mean_coverage\t%.3f\n", sum / n
    printf "median_coverage\t%s\n", median
    printf "min_coverage\t%d\n", min
    printf "max_coverage\t%d\n", max

    printf "sites_ge_1x\t%d\n", ge1
    printf "sites_ge_5x\t%d\n", ge5
    printf "sites_ge_10x\t%d\n", ge10
    printf "sites_ge_20x\t%d\n", ge20
    printf "sites_ge_30x\t%d\n", ge30
    printf "sites_ge_50x\t%d\n", ge50

    printf "fraction_ge_5x\t%.6f\n", ge5 / n
    printf "fraction_ge_10x\t%.6f\n", ge10 / n
    printf "fraction_ge_20x\t%.6f\n", ge20 / n
    printf "fraction_ge_30x\t%.6f\n", ge30 / n
    printf "fraction_ge_50x\t%.6f\n", ge50 / n
}
' "$input" > "$output"

echo "Finished: ${sample} ${context}"
cat "$output"
