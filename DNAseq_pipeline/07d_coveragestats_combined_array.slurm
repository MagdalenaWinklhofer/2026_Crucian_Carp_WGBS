#!/bin/bash
#SBATCH --account=nn8014k
#SBATCH --job-name=methyl_coverage
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00

#!/usr/bin/env bash
set -euo pipefail

INPUT_DIR="coverage_stats"
OUTPUT_DIR="coverage_stats/combined"

mkdir -p "$OUTPUT_DIR"

# Function: convert one vertical coverage report into one tab-separated row.
# The output order is controlled by the header written below.
extract_row() {
    awk '
        BEGIN {
            FS = OFS = "\t"
        }

        {
            value[$1] = $2
        }

        END {
            printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", \
                value["sample"], \
                value["context"], \
                value["sites"], \
                value["mean_coverage"], \
                value["median_coverage"], \
                value["min_coverage"], \
                value["max_coverage"], \
                value["sites_ge_1x"], \
                value["sites_ge_5x"], \
                value["sites_ge_10x"], \
                value["sites_ge_20x"], \
                value["sites_ge_30x"], \
                value["sites_ge_50x"], \
                value["fraction_ge_5x"], \
                value["fraction_ge_10x"], \
                value["fraction_ge_20x"], \
                value["fraction_ge_30x"], \
                value["fraction_ge_50x"]
        }
    ' "$1"
}

header=$(
    echo -e \
"sample\tcontext\tsites\tmean_coverage\tmedian_coverage\tmin_coverage\tmax_coverage\tsites_ge_1x\tsites_ge_5x\tsites_ge_10x\tsites_ge_20x\tsites_ge_30x\tsites_ge_50x\tfraction_ge_5x\tfraction_ge_10x\tfraction_ge_20x\tfraction_ge_30x\tfraction_ge_50x"
)

# ------------------------------------------------------------
# One combined file containing all samples and all contexts
# ------------------------------------------------------------
all_output="${OUTPUT_DIR}/all_contexts_coverage_summary.tsv"

echo "$header" > "$all_output"

for file in "$INPUT_DIR"/*_CpG.coverage.tsv \
            "$INPUT_DIR"/*_CHG.coverage.tsv \
            "$INPUT_DIR"/*_CHH.coverage.tsv
do
    [[ -e "$file" ]] || continue
    extract_row "$file" >> "$all_output"
done

# Sort by context, then sample; retain header.
{
    head -n 1 "$all_output"
    tail -n +2 "$all_output" | sort -k2,2 -k1,1
} > "${all_output}.tmp"

mv "${all_output}.tmp" "$all_output"

# ------------------------------------------------------------
# One combined file for each methylation context
# ------------------------------------------------------------
for context in CpG CHG CHH
do
    output="${OUTPUT_DIR}/${context}_coverage_summary.tsv"

    echo "$header" > "$output"

    for file in "$INPUT_DIR"/*_"${context}".coverage.tsv
    do
        [[ -e "$file" ]] || continue
        extract_row "$file" >> "$output"
    done

    # Sort rows alphabetically by sample, retaining header.
    {
        head -n 1 "$output"
        tail -n +2 "$output" | sort -k1,1
    } > "${output}.tmp"

    mv "${output}.tmp" "$output"
done
