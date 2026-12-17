#!/bin/bash
#SBATCH --account=def-vasilisa
#SBATCH --job-name=Brain_D4_align
#SBATCH --cpus-per-task=12
#SBATCH --mem=80G
#SBATCH --time=08:00:00
#SBATCH --array=1-12%3
#SBATCH --output=developmental_memory/D4_strict/logs/align_%A_%a.out
#SBATCH --error=developmental_memory/D4_strict/logs/align_%A_%a.err

set -euo pipefail

module load StdEnv/2023
module load star/2.7.11b
module load subread/2.0.6
module load samtools/1.20

cd /scratch/vasilisa/forebrain_hindbrain_ncrna

R=developmental_memory/D4_strict
T=$SLURM_CPUS_PER_TASK

LINE=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" \
    "$R/metadata/D4_download_manifest.tsv")

IFS=$'\t' read -r S STRAND URL1 URL2 MD1 MD2 <<< "$LINE"

[[ "$S" =~ ^SRR[0-9]+$ ]]
[[ "$STRAND" == 0 || "$STRAND" == 2 ]]

mkdir -p "$R"/{fastq,alignments,counts,qc}

exec 9>"$R/fastq/${S}.lock"
flock -n 9 || exit 1

echo "===== SAMPLE $S ====="
echo "Strandedness: $STRAND"
date

printf '%s  %s_1.fastq.gz\n%s  %s_2.fastq.gz\n' \
    "$MD1" "$S" "$MD2" "$S" > "$R/qc/${S}.md5"

(
    cd "$R/fastq"
    md5sum -c "../qc/${S}.md5"
)

echo "===== STAR ALIGNMENT ====="

STAR \
    --runThreadN "$T" \
    --genomeDir "revision_20261210/R01_strandedness/ref/STAR_index" \
    --readFilesIn \
        "$R/fastq/${S}_1.fastq.gz" \
        "$R/fastq/${S}_2.fastq.gz" \
    --readFilesCommand zcat \
    --outFileNamePrefix "$R/alignments/${S}." \
    --outSAMtype BAM SortedByCoordinate \
    --outFilterMultimapNmax 1 \
    --outSAMattributes NH HI AS nM \
    --limitBAMsortRAM 16000000000

BAM="$R/alignments/${S}.Aligned.sortedByCoord.out.bam"

samtools quickcheck -v "$BAM"
samtools index -@ 4 "$BAM"
samtools flagstat -@ 4 "$BAM" > "$R/qc/${S}.flagstat.txt"

echo "===== STANDARD COUNTS ====="

featureCounts \
    -T "$T" -F SAF \
    -a "revision_20261210/R01_strandedness/ref/standard_exons.saf" \
    -o "$R/counts/${S}.standard.tsv" \
    -p --countReadPairs -B -C \
    --primary -s "$STRAND" "$BAM"

echo "===== NONOVERLAPPING COUNTS ====="

featureCounts \
    -T "$T" -F SAF \
    -a "revision_20261210/R01_strandedness/ref/nonoverlapping_exons.saf" \
    -o "$R/counts/${S}.nonoverlapping.tsv" \
    -p --countReadPairs -B -C \
    --primary -s "$STRAND" "$BAM"

echo "===== STRINGENT NONOVERLAPPING COUNTS ====="

featureCounts \
    -T "$T" -F SAF \
    -a "revision_20261210/R01_strandedness/ref/nonoverlapping_exons.saf" \
    -o "$R/counts/${S}.nonoverlapping90.tsv" \
    -p --countReadPairs -B -C \
    --primary -s "$STRAND" \
    --fracOverlap 0.90 "$BAM"

echo "===== SAVE QC ====="

cp "$R/alignments/${S}.Log.final.out" "$R/qc/"
cp "$R/alignments/${S}.SJ.out.tab" "$R/qc/"

for mode in standard nonoverlapping nonoverlapping90; do
    test -s "$R/counts/${S}.${mode}.tsv"
    test -s "$R/counts/${S}.${mode}.tsv.summary"
    cat "$R/counts/${S}.${mode}.tsv.summary"
done

echo "===== SAMPLE $S COMPLETED ====="
date > "$R/qc/${S}.complete"
date

