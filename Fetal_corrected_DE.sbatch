#!/bin/bash
#SBATCH --account=def-vasilisa
#SBATCH --job-name=Brain_Fetal_DE
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=revision_20261210/R01_strandedness/logs/Fetal_DE_%j.out
#SBATCH --error=revision_20261210/R01_strandedness/logs/Fetal_DE_%j.err

set -euo pipefail

module load StdEnv/2023
module load gcc/12.3
module load r/4.4.0
module load r-bundle-bioconductor/3.20

cd /scratch/vasilisa/forebrain_hindbrain_ncrna

Rscript revision_20261210/R01_strandedness/scripts/Fetal_corrected_DE.R
