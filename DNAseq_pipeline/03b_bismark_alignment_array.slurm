#!/bin/bash
#SBATCH --account=nn8014k
#SBATCH --time=168:00:00
#SBATCH --cpus-per-task=40
#SBATCH --mem=40G
#SBATCH --job-name=bismark
#SBATCH --array=0-11

set -o errexit  # Exit the script on any error
set -o nounset  # Treat any unset variables as an error

# settings to catch errors in bash scripts
set -euf -o pipefail

module --quiet purge  # Reset the modules to the system default

echo Activate miniconda and bismark environment
source /cluster/projects/nn8014k/sjannies/miniconda3/bin/activate

echo Activating conda bismark environment
conda activate /cluster/projects/nn8014k/sjannies/miniconda3/envs/bismark_rust/

echo Loaded modules
module list

echo Loaded packages:
conda list

echo Load Bowtie2/2.5.4-GCC-14.3.0 module
module load Bowtie2/2.5.4-GCC-14.3.0

echo Confirm bowtie and bismark:
which bowtie2
bismark --version

NAMES=($(cat /cluster/work/users/sjannies/samples.list))

echo Running bismark alignment on sample ${NAMES[${SLURM_ARRAY_TASK_ID}]}

bismark --bowtie2 --path_to_bowtie2 /cluster/software/Bowtie2/2.5.4-GCC-14.3.0/bin/ --non_directional --local -p 8 --temp_dir ${SCRATCH}/bismark_tmp -o /cluster/work/users/sjannies/bismark_alignment --genome /cluster/projects/nn8014k/ccar_latest_annotation/ccar_bismark_small_index/ -1 /cluster/work/users/sjannies/quality_trimming/${NAMES[${SLURM_ARRAY_TASK_ID}]}_R1_val_1.fq.gz -2 /cluster/work/users/sjannies/quality_trimming/${NAMES[${SLURM_ARRAY_TASK_ID}]}_R2_val_2.fq.gz

conda deactivate
conda deactivate

echo Finished bismark alignment
