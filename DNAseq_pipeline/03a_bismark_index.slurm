#!/bin/bash
#SBATCH --account=nn8014k
#SBATCH --time=10:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=4G
#SBATCH --job-name=bismark_index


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

bismark prepare /cluster/projects/nn8014k/ccar_latest_annotation/ccar_bismark_small_combined_index --bowtie2 --path_to_aligner /cluster/software/Bowtie2/2.5.4-GCC-14.3.0/bin/ --parallel 4 --combined_genome --verbose

echo Finished indexing genome for bowtie2 alignment