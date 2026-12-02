#!/bin/bash
#SBATCH --account=nn8014k
#SBATCH --time=05:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --job-name=samtools_stats
#SBATCH --array=0-11

set -o errexit  # Exit the script on any error
set -o nounset  # Treat any unset variables as an error

# settings to catch errors in bash scripts
set -euf -o pipefail

module --quiet purge  # Reset the modules to the system default

echo load samtools

module load SAMtools/1.23.1-GCC-15.2.0

echo samtools version:

which samtools


NAMES=($(cat /cluster/work/users/sjannies/samples.list))



echo running stats on ${NAMES[${SLURM_ARRAY_TASK_ID}]}

samtools flagstat /cluster/work/users/sjannies/bismark_alignment/csort/${NAMES[${SLURM_ARRAY_TASK_ID}]}.bismark.dedup.csort.bam > ${NAMES[${SLURM_ARRAY_TASK_ID}]}.bismark.dedup.flagstat.txt

samtools stats /cluster/work/users/sjannies/bismark_alignment/csort/${NAMES[${SLURM_ARRAY_TASK_ID}]}.bismark.dedup.csort.bam > ${NAMES[${SLURM_ARRAY_TASK_ID}]}.bismark.dedup.stats.txt

samtools idxstats /cluster/work/users/sjannies/bismark_alignment/csort/${NAMES[${SLURM_ARRAY_TASK_ID}]}.bismark.dedup.csort.bam > ${NAMES[${SLURM_ARRAY_TASK_ID}]}.bismark.dedup.idxstats.txt

echo finished stats