#!/bin/bash
#SBATCH --account=nn8014k
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=28G
#SBATCH --job-name=dupsifter
#SBATCH --partition=bigmem
#SBATCH --array=0-11

set -o errexit  # Exit the script on any error
set -o nounset  # Treat any unset variables as an error

# settings to catch errors in bash scripts
set -euf -o pipefail

module --quiet purge  # Reset the modules to the system default

NAMES=($(cat /cluster/work/users/sjannies/samples.list))

echo activate environment
source /cluster/projects/nn8014k/sjannies/miniconda3/bin/activate
conda activate /cluster/projects/nn8014k/sjannies/miniconda3/envs/dupsifter/

echo finished activating environment

echo Installed packages:
conda list

echo running dupsifter on ${NAMES[${SLURM_ARRAY_TASK_ID}]}

dupsifter --remove-dups -o ${NAMES[${SLURM_ARRAY_TASK_ID}]}.bismark.nsort.dedup.bam -O ${NAMES[${SLURM_ARRAY_TASK_ID}]}.dupsifter.stat /cluster/projects/nn8014k/ccar_latest_annotation/ccar_genome_v1_262scaffolds.fasta /cluster/work/users/sjannies/nsort/${NAMES[${SLURM_ARRAY_TASK_ID}]}.bismark.nsort.bam

echo deactivate environment

conda deactivate
conda deactivate

echo finished run dupsifter