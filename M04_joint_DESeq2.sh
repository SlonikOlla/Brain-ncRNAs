#!/bin/bash
#SBATCH --account=def-vasilisa
#SBATCH --job-name=M04_DESeq
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=developmental_memory/logs/M04_joint_%j.log

set -euo pipefail

module load StdEnv/2023 gcc/12.3 r/4.4.0 r-bundle-bioconductor/3.20

cd /scratch/vasilisa/forebrain_hindbrain_ncrna

Rscript developmental_memory/scripts/M04_joint_DESeq2.R
