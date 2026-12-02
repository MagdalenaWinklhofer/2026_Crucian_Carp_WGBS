#!/bin/bash
#SBATCH --account=nn8014k
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=10
#SBATCH --mem-per-cpu=4G
#SBATCH --job-name=methyldackel
#SBATCH --array=0-11

set -o errexit  # Exit the script on any error
set -o nounset  # Treat any unset variables as an error

# settings to catch errors in bash scripts
set -euf -o pipefail

module --quiet purge  # Reset the modules to the system default

NAMES=($(cat /cluster/work/users/sjannies/samples.list))


echo make and enter directory directory
mkdir ${NAMES[${SLURM_ARRAY_TASK_ID}]}
cd ${NAMES[${SLURM_ARRAY_TASK_ID}]}

echo activate environment
source /cluster/projects/nn8014k/sjannies/miniconda3/bin/activate
conda activate /cluster/projects/nn8014k/sjannies/miniconda3/envs/methyldackel/

echo finished activating environment

echo Installed packages:
conda list



echo running methyldackel on ${NAMES[${SLURM_ARRAY_TASK_ID}]}

MethylDackel extract --methylKit --CHG --CHH -@ 10 --chunkSize 4000000 -o ${NAMES[${SLURM_ARRAY_TASK_ID}]} /cluster/projects/nn8014k/ccar_latest_annotation/ccar_genome_v1_262scaffolds.fasta /cluster/work/users/sjannies/bismark_alignment/csort/${NAMES[${SLURM_ARRAY_TASK_ID}]}.bismark.dedup.csort.bam

echo deactivate environment

conda deactivate
conda deactivate

echo finished run methyldackel