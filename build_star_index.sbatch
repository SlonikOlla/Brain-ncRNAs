#!/bin/bash
#SBATCH --account=def-vasilisa
#SBATCH --job-name=Brain_STAR_index
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=revision_20261210/R01_strandedness/logs/STAR_index_%j.out
#SBATCH --error=revision_20261210/R01_strandedness/logs/STAR_index_%j.err

set -euo pipefail

module load StdEnv/2023 star/2.7.11b

cd /scratch/vasilisa/forebrain_hindbrain_ncrna

R=revision_20261210/R01_strandedness

mkdir -p "$R/ref/STAR_index"

gzip -dc GSE163044/ref/GRCh38.p14.genome.fa.gz \
    > "$R/ref/genome.fa"

gzip -dc GSE163044/ref/gencode.v50.annotation.gtf.gz \
    > "$R/ref/annotation.gtf"

STAR --runMode genomeGenerate \
    --runThreadN "$SLURM_CPUS_PER_TASK" \
    --genomeDir "$R/ref/STAR_index" \
    --genomeFastaFiles "$R/ref/genome.fa" \
    --sjdbGTFfile "$R/ref/annotation.gtf" \
    --sjdbOverhang 149 \
    --limitGenomeGenerateRAM 60000000000

echo "===== INDEX COMPLETE ====="
du -sh "$R/ref/STAR_index"
