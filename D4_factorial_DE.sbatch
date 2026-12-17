#!/bin/bash
#SBATCH --account=def-vasilisa
#SBATCH --job-name=Brain_D4_DE
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=developmental_memory/D4_strict/logs/DE_%j.out
#SBATCH --error=developmental_memory/D4_strict/logs/DE_%j.err

set -euo pipefail

module load StdEnv/2023
module load gcc/12.3
module load r/4.4.0
module load r-bundle-bioconductor/3.20

cd /scratch/vasilisa/forebrain_hindbrain_ncrna

Rscript developmental_memory/D4_strict/scripts/D4_factorial_DE.R
