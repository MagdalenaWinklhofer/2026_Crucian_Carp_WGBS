#!/bin/bash
#SBATCH --account=nn8014k
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=10
#SBATCH --mem-per-cpu=4G
#SBATCH --job-name=trimgalore
#SBATCH --array=0-11

set -o errexit  # Exit the script on any error
set -o nounset  # Treat any unset variables as an error

# settings to catch errors in bash scripts
set -euf -o pipefail

module --quiet purge  # Reset the modules to the system default


# load the needed modules
ml load Trim_Galore/0.6.10-GCCcore-11.2.0
ml load cutadapt/3.5-GCCcore-11.2.0
ml load FastQC/0.11.9-Java-11

# show me the loaded modules in a list
echo Loaded modules
module list


NAMES=($(cat /cluster/work/users/sjannies/samples.list))

echo running Trimgalore on ${NAMES[${SLURM_ARRAY_TASK_ID}]}

trim_galore --cores 10 --paired --quality 20 --length 20 --fastqc --clip_R1 10 --clip_R2 10 --three_prime_clip_R1 10 --three_prime_clip_R2 10 -o /cluster/work/users/sjannies/quality_trimming/ /cluster/work/users/sjannies/merged_fastq/${NAMES[${SLURM_ARRAY_TASK_ID}]}_R1.fastq.gz /cluster/work/users/sjannies/merged_fastq/${NAMES[${SLURM_ARRAY_TASK_ID}]}_R2.fastq.gz

echo finished trimming
# the quality setting is the default 
# run fastqc after trimming 
# length: is default (cut if the length of the reads gets shorter than 20 bps)
# clipping settings are recommended by Bismark for the library type (Zymo Pico-Methyl)

