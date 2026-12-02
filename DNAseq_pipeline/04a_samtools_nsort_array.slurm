#!/bin/bash
#SBATCH --account=nn8014k
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=10
#SBATCH --mem-per-cpu=4G
#SBATCH --job-name=nsort
#SBATCH --array=0-11

set -o errexit  # Exit the script on any error
set -o nounset  # Treat any unset variables as an error

# settings to catch errors in bash scripts
set -euf -o pipefail

module --quiet purge  # Reset the modules to the system default

NAMES=($(cat /cluster/work/users/sjannies/samples.list))

echo load samtools

module load SAMtools/1.23.1-GCC-15.2.0

echo samtools version:

which samtools


echo running samtools name sort on ${NAMES[${SLURM_ARRAY_TASK_ID}]}

samtools sort -n -@ 10 -m 3G -o ${NAMES[${SLURM_ARRAY_TASK_ID}]}.bismark.nsort.bam /cluster/work/users/sjannies/bismark_alignment/${NAMES[${SLURM_ARRAY_TASK_ID}]}_R1_val_1_bismark_bt2_pe.bam


echo finished samtools nsort