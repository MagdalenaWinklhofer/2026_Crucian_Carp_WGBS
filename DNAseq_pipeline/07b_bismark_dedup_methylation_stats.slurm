#!/bin/bash
#SBATCH --account=nn8014k
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --job-name=stats


set -o errexit  # Exit the script on any error
set -o nounset  # Treat any unset variables as an error
set -euf -o pipefail # settings to catch errors in bash scripts

module --quiet purge  # Reset the modules to the system default

SAMPLE_LIST="/cluster/work/users/sjannies/samples.list"
RESULTS_DIR="/cluster/work/users/sjannies/bismark_alignment/methyldackel/not_merged/"
OUTPUT="bismark_dedup_methylation_context_summary.tsv"

echo parse methyldackel results to a summary

{
    echo -e "sample\tcontext\tmethylated_reads\tunmethylated_reads\ttotal_reads\toverall_methylation_percent"

    while IFS= read -r sample || [[ -n "$sample" ]]
    do
        # Remove Windows carriage return, if present
        sample="${sample%$'\r'}"

        # Skip blank lines and comments
        [[ -z "$sample" || "$sample" =~ ^# ]] && continue

        for context in CpG CHG CHH
        do
            # Adjust this path if your folder/file naming differs
            file="${RESULTS_DIR}/${sample}/${sample}_${context}.bedGraph"

            if [[ ! -s "$file" ]]
            then
                echo "WARNING: Missing or empty file: $file" >&2
                printf "%s\t%s\tNA\tNA\tNA\tNA\n" \
                    "$sample" "$context"
                continue
            fi

            # MethylDackel default bedGraph columns:
            # 1 chromosome
            # 2 start
            # 3 end
            # 4 methylation percentage
            # 5 methylated reads
            # 6 unmethylated reads
            awk -v sample="$sample" -v context="$context" '
                !/^#/ && NF >= 6 {
                    methylated += $5
                    unmethylated += $6
                }

                END {
                    total = methylated + unmethylated

                    if (total > 0) {
                        printf "%s\t%s\t%.0f\t%.0f\t%.0f\t%.4f\n", \
                            sample, context, methylated, unmethylated, total, \
                            100 * methylated / total
                    } else {
                        printf "%s\t%s\tNA\tNA\tNA\tNA\n", sample, context
                    }
                }
            ' "$file"

        done
    done < "$SAMPLE_LIST"

} > "$OUTPUT"


echo finished summarising methylation status