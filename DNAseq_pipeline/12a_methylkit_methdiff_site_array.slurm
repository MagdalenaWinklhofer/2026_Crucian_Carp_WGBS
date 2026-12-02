#!/bin/bash
#SBATCH --account=nn8014k
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=85G
#SBATCH --job-name=methylkit
#SBATCH --partition=bigmem
#SBATCH --array=0-2

set -o errexit  # Exit the script on any error
set -o nounset  # Treat any unset variables as an error

# settings to catch errors in bash scripts
set -euf -o pipefail

module --quiet purge  # Reset the modules to the system default


NAMES=($(cat /cluster/work/users/sjannies/contrasts.list))


echo load R bundle
module load R-bundle-Bioconductor/3.23-foss-2026.1-R-4.6.1

cd /cluster/work/users/sjannies/bismark_alignment/methyldackel/methylkit/per_site/${NAMES[${SLURM_ARRAY_TASK_ID}]}

Rscript methylkit_methdiff_site_${NAMES[${SLURM_ARRAY_TASK_ID}]}.R > methylkit_methdiff_site_${NAMES[${SLURM_ARRAY_TASK_ID}]}.Rout

echo finished all contrasts
